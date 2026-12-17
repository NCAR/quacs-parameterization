"""Checks for the pinned GEOS-Chem dust-only uptake chain."""

import sys
import warnings
from dataclasses import fields, replace
from pathlib import Path

import numpy as np
import pytest

from quacs.heterogeneous_chem.dust_uptake_geoschem.dust_uptake_geoschem import (
    DustUptakeGeoschemInputWarning,
    DustUptakeGeoschemSettings,
    _round2,
    _round_species,
    ars_l1k,
    dust_uptake_geoschem,
    dust_uptake_geoschem_from_kg_box,
    is_safe_div,
    k_iir1_ltd,
    safe_div,
    tunable_names,
)

SOURCES = Path(__file__).resolve().parents[1] / "sources"
# These tests compare the defaults with the original files.
needs_sources = pytest.mark.skipif(
    not SOURCES.is_dir(), reason="the original GEOS-Chem files are not in this repository"
)


def cell(**updates):
    values = dict(
        dust_molmol_dry=np.full(7, 1e-12),
        ad=1e6,
        airvol=1e9,
        numden=2.5e19,
        temp=298.0,
        cloud_fraction=0.3,
        c_n2o5=1e9,
        c_h2o=1e17,
    )
    return {**values, **updates}


def test_one_bin_area_and_ars_l1k_follow_the_written_formula():
    dust = np.array([1e-6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    out = dust_uptake_geoschem_from_kg_box(dust, 1e9, 2.5e19, 298.0, 0.3, 1e9, 1e17)
    radius = 0.151 * 1e-4
    area = 3.0 / radius * (1e-6 / 1e9) / 2500.0
    sr_mw = np.sqrt(33.01)
    sr_temp = np.sqrt(298.0)
    dfkg = 9.45e17 / 2.5e19 * sr_temp * np.sqrt(3.472e-2 + 1 / sr_mw**2)
    expected = area / (radius / dfkg + 2.749064e-4 * sr_mw / (0.2 * sr_temp))
    assert out["radius"][0] == pytest.approx(radius)
    assert out["area"][0] == pytest.approx(area)
    assert out["k_ho2"] == pytest.approx(expected)
    assert ars_l1k(area, radius, 0.2, sr_mw, 2.5e19, sr_temp) == pytest.approx(expected)


def test_each_bin_uses_its_own_radius_in_ho2_uptake():
    radii_um = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
    settings = replace(DustUptakeGeoschemSettings(), radii_um=radii_um)
    result = dust_uptake_geoschem_from_kg_box(
        np.eye(7) * 1e-6, 1e9, 2.5e19, 298.0, 0.0, 1e9, 1e17, settings=settings
    )
    sr_mw = np.sqrt(33.01)
    sr_temp = np.sqrt(298.0)
    dfkg = 9.45e17 / 2.5e19 * sr_temp * np.sqrt(3.472e-2 + 1.0 / sr_mw**2)
    expected = []
    for radius_um, density in zip(radii_um, settings.densities):
        radius = radius_um * 1e-4
        area = 3.0 / radius * (1e-6 / 1e9) / density
        expected.append(area / (radius / dfkg + 2.749064e-4 * sr_mw / (0.2 * sr_temp)))
    np.testing.assert_allclose(result["k_ho2"], expected, rtol=1e-12, atol=0.0)


def test_density_area_uses_f4_cast_before_decimal_rounding():
    settings = replace(
        DustUptakeGeoschemSettings(),
        densities=(2400.0845, *DustUptakeGeoschemSettings().densities[1:]),
    )
    dust = np.array([1e-6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    result = dust_uptake_geoschem_from_kg_box(
        dust, 1e9, 2.5e19, 298.0, 0.0, 1e9, 1e17, settings=settings
    )
    expected = 3.0 / (0.151e-4) * (1e-6 / 1e9) / 2400.08
    assert result["area"][0] == pytest.approx(expected, rel=1e-12, abs=0.0)


def test_one_bin_molmol_dry_to_kg_conversion_uses_air_mass_and_molar_ratio_in_source_order():
    mixing_ratio, ad = 2e-12, 3e6
    molmol = np.array([mixing_ratio, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    kg_box = mixing_ratio * ad / (28.9644 / 29.0)
    expected_area = 3.0 / (0.151e-4) * (kg_box / 1e9) / 2500.0
    result = dust_uptake_geoschem(**cell(dust_molmol_dry=molmol, ad=ad))
    direct = dust_uptake_geoschem_from_kg_box(
        np.array([kg_box, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 1e9, 2.5e19, 298.0, 0.3, 1e9, 1e17
    )
    assert result["area"][0] == pytest.approx(expected_area)
    np.testing.assert_allclose(result["area"], direct["area"], rtol=1e-14)
    assert result["k_ho2"] == pytest.approx(direct["k_ho2"])


@needs_sources
def test_default_radii_and_densities_are_read_from_the_pinned_tables():
    settings = DustUptakeGeoschemSettings()
    data = (SOURCES / "CHEM_INPUTS__Aerosol_Optics__v2025-03__dust.dat").read_text().splitlines()
    radii = tuple(float(data[line - 1].split()[9]) for line in (4, 45, 86, 127, 168, 209, 250))
    species = (SOURCES / "run__shared__species_database.yml").read_text().splitlines()
    densities = tuple(
        float(species[line - 1].split(":")[1])
        for line in (1294, 1302, 1310, 1318, 1326, 1334, 1342)
    )
    dust_mw = tuple(
        float(species[line - 1].split(":")[1])
        for line in (1296, 1304, 1312, 1320, 1328, 1336, 1344)
    )
    assert settings.radii_um == radii
    assert settings.densities == densities
    assert settings.dust_mw_g == dust_mw
    physconstants = (SOURCES / "Headers__physconstants.F90").read_text().splitlines()
    assert settings.air_mw == float(physconstants[25].split("=")[1].split("_fp")[0])


def test_defaults_and_their_source_notes():
    settings = DustUptakeGeoschemSettings()
    assert (
        next(item.metadata["source"] for item in fields(settings) if item.name == "air_mw")
        == "PC:26"
    )
    assert len(fields(settings)) == 37
    assert all({"source", "what"} <= set(item.metadata) for item in fields(settings))
    assert settings.gamma_floor == 1e-30
    assert settings.radius_floor == 1e-30
    assert settings.diffusion_prefactor == 9.45e17
    assert settings.mass_term_offset == 3.472e-2
    assert settings.kinetic_constant == 2.749064e-4
    assert settings.educt_minimum == 1.0
    assert settings.het_min_life == 1e-3
    assert settings.het_rate_numerator == 1.0
    assert (settings.safe_exp_lower, settings.safe_exp_upper) == (-1020, 1023)
    assert (
        settings.division_numerator,
        settings.diffusion_numerator,
        settings.gamma_rounding_places,
        settings.mw_rounding_places,
        settings.density_rounding_places,
    ) == (1.0, 1.0, 2, 2, 2)
    assert (
        settings.clear_fraction_one,
        settings.positive_rate_floor,
        settings.life_a_alt,
        settings.life_b_alt,
        settings.first_cap_alt,
        settings.second_cap_alt,
    ) == (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    assert (settings.gamma_ho2, settings.gamma_n2o5, settings.gamma_no2, settings.gamma_no3) == (
        0.2,
        0.02,
        1e-8,
        0.01,
    )
    assert (settings.mw_ho2, settings.mw_n2o5, settings.mw_no2, settings.mw_no3) == (
        33.01,
        108.02,
        46.01,
        62.01,
    )
    assert (
        settings.um_to_cm,
        settings.area_factor,
        settings.cloud_floor,
        settings.cloud_ceiling,
    ) == (1e-4, 3.0, 0.0, 1.0)


def test_rounding_is_half_away_from_zero_for_host_properties():
    np.testing.assert_array_equal(_round2([0.205, -0.205, 33.014]), [0.21, -0.21, 33.01])
    np.testing.assert_array_equal(_round2([0.2349, 1.005, -0.2349]), [0.24, 1.01, -0.24])
    np.testing.assert_array_equal(
        _round_species([2500.555, 29.555, 33.015], 2), [2500.56, 29.56, 33.02]
    )
    assert dust_uptake_geoschem(
        **cell(), settings=replace(DustUptakeGeoschemSettings(), gamma_ho2=0.204)
    )["k_ho2"] == pytest.approx(dust_uptake_geoschem(**cell())["k_ho2"])


def test_cast_and_roundoff_skips_rounding_when_places_are_nonpositive():
    assert _round2(0.2349, 0) == 0.2349
    assert _round2(0.2349, -1) == 0.2349
    assert _round_species(20.0845, 0) == float(np.float32(20.0845))
    settings = replace(DustUptakeGeoschemSettings(), gamma_ho2=0.2349, gamma_rounding_places=0)
    assert (
        dust_uptake_geoschem(**cell(), settings=settings)["k_ho2"]
        < dust_uptake_geoschem(**cell(), settings=replace(settings, gamma_rounding_places=2))[
            "k_ho2"
        ]
    )


def test_f4_cast_precedes_f8_rounding_at_each_species_site():
    raw = np.array([20.0845, 100.3445, 2400.0845])
    np.testing.assert_array_equal(_round2(raw), [20.09, 100.35, 2400.09])
    np.testing.assert_array_equal(_round_species(raw, 2), [20.08, 100.34, 2400.08])


def test_four_byte_nint_wrap_warns_and_matches_density_box_case():
    with pytest.warns(DustUptakeGeoschemInputWarning, match="NINT overflow"):
        assert _round_species(1e7, 2) == 1410065.41
    settings = replace(
        DustUptakeGeoschemSettings(), densities=(1e7, *DustUptakeGeoschemSettings().densities[1:])
    )
    with pytest.warns(DustUptakeGeoschemInputWarning, match="NINT overflow"):
        result = dust_uptake_geoschem(**cell(), settings=settings)
    assert result["area"][0] < dust_uptake_geoschem(**cell())["area"][0]


def test_k_iir1_ltd_covers_water_guard_both_lifetime_caps_and_safe_exponents():
    assert k_iir1_ltd(1e9, 0.5, 2.0) == 0.0
    assert k_iir1_ltd(1.0, 10.0, 2.0) == pytest.approx(0.2)
    assert k_iir1_ltd(1.0, 10.0, 2000.0) == pytest.approx(100.0)
    assert k_iir1_ltd(10.0, 1.0, 2000.0) == pytest.approx(100.0)
    assert k_iir1_ltd(0.0, 10.0, 2000.0) == 0.0
    assert k_iir1_ltd(1e-300, 1e100, 1.0) == 0.0
    assert k_iir1_ltd(1e9, 1.0, 2.0, replace(DustUptakeGeoschemSettings(), safe_exp_upper=0)) == 0.0


def test_safe_div_covers_zero_denominator_and_both_exponent_guards():
    assert safe_div(1.0, 0.0, -7.0) == -7.0
    assert safe_div(1e300, 1e-100, -7.0) == -7.0
    assert safe_div(1e-300, 1e100, -7.0) == 0.0
    assert safe_div(4.0, 2.0, -7.0) == 2.0
    assert not is_safe_div(1.0, 0.0)
    assert not is_safe_div(1e300, 1e-100)
    assert not is_safe_div(1e-300, 1e100)
    assert is_safe_div(4.0, 2.0)
    assert np.frexp(0.0)[1] == 0


def test_division_boundary_settings_and_negative_source_keep_fortran_branches():
    at_floor = np.ldexp(1.0, -1020)
    below_floor = np.ldexp(1.0, -1021)
    assert is_safe_div(at_floor, 1.0)
    assert not is_safe_div(below_floor, 1.0)
    assert safe_div(at_floor, 1.0, -7.0) == at_floor
    assert safe_div(below_floor, 1.0, -7.0) == 0.0
    changed = replace(DustUptakeGeoschemSettings(), safe_exp_lower=-1021)
    assert safe_div(below_floor, 1.0, -7.0, changed) == below_floor
    assert k_iir1_ltd(10.0, 1.0, -2000.0) == -2000.0


def test_nonfinite_safe_division_matches_pinned_fortran():
    for value in (np.inf, np.nan):
        assert safe_div(value, 1.0, -7.0) == -7.0
        assert safe_div(1.0, value, -7.0) == 0.0
        assert not is_safe_div(value, 1.0)
        assert not is_safe_div(1.0, value)


def test_cloud_clamp_and_other_n2o5_input_affect_only_n2o5():
    low = dust_uptake_geoschem(**cell(cloud_fraction=-1.0))
    clear = dust_uptake_geoschem(**cell(cloud_fraction=0.0))
    high = dust_uptake_geoschem(**cell(cloud_fraction=2.0))
    assert low["k_n2o5_first_order"] == clear["k_n2o5_first_order"]
    assert high["k_n2o5_first_order"] == 0.0
    assert high["k_ho2"] == clear["k_ho2"]
    assert high["k_no2"] == clear["k_no2"]
    assert high["k_no3"] == clear["k_no3"]
    other = dust_uptake_geoschem(**cell(k_n2o5_other=2.0))
    assert other["k_n2o5"] > clear["k_n2o5"]
    nan_cloud = dust_uptake_geoschem(**cell(cloud_fraction=np.nan))
    assert nan_cloud["k_n2o5_first_order"] == clear["k_n2o5_first_order"]


def test_cap_applies_once_to_dust_plus_other_so_capped_rates_do_not_add():
    # GEOS-Chem applies kIIR1Ltd once to the N2O5 rate summed over all surfaces.
    # A caller who adds a capped rate from another scheme gets a different number.
    inputs = cell(dust_molmol_dry=np.full(7, 1e-5), cloud_fraction=0.0, c_n2o5=10.0, c_h2o=1.0)
    other = 1500.0  # above 1000 /s, so the lifetime cap is active
    dust_alone = dust_uptake_geoschem(**inputs)
    combined = dust_uptake_geoschem(**inputs, k_n2o5_other=other)
    first_order = dust_alone["k_n2o5_first_order"]
    assert first_order + other > 1000.0
    assert combined["k_n2o5"] == k_iir1_ltd(10.0, 1.0, first_order + other)
    added_after_cap = dust_alone["k_n2o5"] + k_iir1_ltd(10.0, 1.0, other)
    assert combined["k_n2o5"] == pytest.approx(100.0)
    assert added_after_cap - combined["k_n2o5"] > 1e-4


def test_inactive_chemistry_cells_return_zero_for_every_output():
    inputs = cell(
        dust_molmol_dry=np.full((2, 7), 1e-12),
        cloud_fraction=np.array([0.2, 0.8]),
        k_n2o5_other=2000.0,
    )
    active = dust_uptake_geoschem(**inputs)
    masked = dust_uptake_geoschem(**inputs, in_chem_grid=np.array([True, False]))
    for name in active:
        np.testing.assert_array_equal(masked[name][0], active[name][0])
        np.testing.assert_array_equal(masked[name][1], 0.0)
    direct = dust_uptake_geoschem_from_kg_box(
        np.full((2, 7), 1e-6),
        1e9,
        2.5e19,
        298.0,
        0.2,
        1e9,
        1e17,
        in_chem_grid=np.array([False, True]),
    )
    for value in direct.values():
        np.testing.assert_array_equal(value[0], 0.0)


def test_mask_only_array_sets_output_shape_and_zeros_inactive_cell():
    baseline = dust_uptake_geoschem(**cell())
    masked = dust_uptake_geoschem(**cell(), in_chem_grid=np.array([True, False]))
    for name, value in masked.items():
        assert value.shape == ((2, 7) if name in {"area", "radius"} else (2,))
        np.testing.assert_array_equal(value[0], baseline[name])
        np.testing.assert_array_equal(value[1], 0.0)


def test_invalid_values_only_in_masked_cells_do_not_warn():
    mask = np.array([True, False])
    dust = np.full((2, 7), 1e-12)
    dust[1, 0] = -1e-12
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", DustUptakeGeoschemInputWarning)
        dust_uptake_geoschem(
            **cell(
                dust_molmol_dry=dust,
                ad=np.array([1e6, 0.0]),
                airvol=np.array([1e9, 0.0]),
                numden=np.array([2.5e19, 0.0]),
                temp=np.array([298.0, 0.0]),
                c_n2o5=np.array([1e9, -1.0]),
                c_h2o=np.array([1e17, -1.0]),
            ),
            in_chem_grid=mask,
        )
    assert not [
        item for item in caught if issubclass(item.category, DustUptakeGeoschemInputWarning)
    ]
    kg_dust = np.full((2, 7), 1e-6)
    kg_dust[1, 0] = -1e-6
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", DustUptakeGeoschemInputWarning)
        dust_uptake_geoschem_from_kg_box(
            kg_dust,
            np.array([1e9, 0.0]),
            np.array([2.5e19, 0.0]),
            np.array([298.0, 0.0]),
            0.3,
            np.array([1e9, -1.0]),
            np.array([1e17, -1.0]),
            in_chem_grid=mask,
        )
    assert not [
        item for item in caught if issubclass(item.category, DustUptakeGeoschemInputWarning)
    ]


def test_changing_only_ho2_molar_mass_moves_only_ho2_rate():
    baseline = dust_uptake_geoschem(**cell())
    changed = dust_uptake_geoschem(
        **cell(), settings=replace(DustUptakeGeoschemSettings(), mw_ho2=34.01)
    )
    assert changed["k_ho2"] != baseline["k_ho2"]
    for name in baseline.keys() - {"k_ho2"}:
        np.testing.assert_array_equal(changed[name], baseline[name])


def test_positive_rate_floor_above_source_disables_second_lifetime_cap():
    settings = DustUptakeGeoschemSettings()
    assert k_iir1_ltd(10.0, 1.0, 2000.0, settings) == 100.0
    assert k_iir1_ltd(10.0, 1.0, 2000.0, replace(settings, positive_rate_floor=3000.0)) == 2000.0


def test_each_dust_bin_contributes_to_each_gas_sum():
    zero = dust_uptake_geoschem(**cell(dust_molmol_dry=np.zeros(7)))
    for bin_index in range(7):
        dust = np.zeros(7)
        dust[bin_index] = 1e-12
        result = dust_uptake_geoschem(**cell(dust_molmol_dry=dust))
        for name in ("k_ho2", "k_n2o5_first_order", "k_no2", "k_no3"):
            assert result[name] > zero[name], (bin_index, name)


def test_species_rounding_changes_density_dust_mass_and_gas_mass_paths():
    settings = DustUptakeGeoschemSettings()
    dust = np.array([1e-12, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    changed = replace(
        settings,
        densities=(2500.555, *settings.densities[1:]),
        dust_mw_g=(29.555, *settings.dust_mw_g[1:]),
        mw_ho2=33.015,
    )
    result = dust_uptake_geoschem(**cell(dust_molmol_dry=dust), settings=changed)
    kg_box = dust[0] * 1e6 / (settings.air_mw / 29.56)
    area = 3.0 / (0.151e-4) * (kg_box / 1e9) / 2500.56
    assert result["area"][0] == pytest.approx(area, rel=1e-9, abs=0)
    raw_dust_area = (
        3.0 / (0.151e-4) * ((dust[0] * 1e6 / (settings.air_mw / 29.555)) / 1e9) / 2500.56
    )
    raw_density_area = 3.0 / (0.151e-4) * (kg_box / 1e9) / 2500.555
    assert not np.isclose(result["area"][0], raw_dust_area, rtol=1e-9, atol=0)
    assert not np.isclose(result["area"][0], raw_density_area, rtol=1e-9, atol=0)
    sr_mw = np.sqrt(33.02)
    sr_temp = np.sqrt(298.0)
    dfkg = 9.45e17 / 2.5e19 * sr_temp * np.sqrt(3.472e-2 + 1.0 / sr_mw**2)
    rate = area / ((0.151e-4 / dfkg) + 2.749064e-4 * sr_mw / (0.2 * sr_temp))
    assert result["k_ho2"] == pytest.approx(rate, rel=1e-9, abs=0)
    raw_sr_mw = np.sqrt(33.015)
    raw_dfkg = 9.45e17 / 2.5e19 * sr_temp * np.sqrt(3.472e-2 + 1.0 / raw_sr_mw**2)
    raw_rate = area / ((0.151e-4 / raw_dfkg) + 2.749064e-4 * raw_sr_mw / (0.2 * sr_temp))
    assert not np.isclose(result["k_ho2"], raw_rate, rtol=1e-9, atol=0)


def test_scalar_and_multidimensional_inputs_broadcast_over_seven_bins():
    inputs = cell(
        dust_molmol_dry=np.full((2, 3, 7), 1e-12),
        temp=np.full((2, 3), 298.0),
        cloud_fraction=np.array([[0.0], [0.5]]),
    )
    out = dust_uptake_geoschem(**inputs)
    assert out["area"].shape == (2, 3, 7)
    assert out["radius"].shape == (2, 3, 7)
    assert out["k_no3"].shape == (2, 3)
    assert out["k_no3"][0, 0] == pytest.approx(dust_uptake_geoschem(**cell())["k_no3"])


@pytest.mark.parametrize(
    "change",
    [
        {"dust_molmol_dry": np.array([-1e-12, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])},
        {"temp": 0.0},
        {"airvol": 0.0},
        {"numden": 0.0},
        {"ad": 0.0},
        {"c_n2o5": -1.0},
        {"c_h2o": -1.0},
    ],
)
def test_impossible_inputs_warn_and_still_follow_fortran_arithmetic(change):
    with pytest.warns(DustUptakeGeoschemInputWarning):
        dust_uptake_geoschem(**cell(**change))


CHANGES = {
    "gamma_floor": 1.0,
    "radius_floor": 1.0,
    "diffusion_prefactor": 8e17,
    "mass_term_offset": 0.2,
    "kinetic_constant": 1e-4,
    "educt_minimum": 1e20,
    "het_min_life": 1e10,
    "het_rate_numerator": 2.0,
    "safe_exp_upper": -100,
    "safe_exp_lower": 0,
    "division_numerator": 2.0,
    "diffusion_numerator": 2.0,
    "gamma_rounding_places": 1,
    "mw_rounding_places": 1,
    "density_rounding_places": 1,
    "clear_fraction_one": 2.0,
    "positive_rate_floor": 3000.0,
    "life_a_alt": -1.0,
    "life_b_alt": 2.0,
    "first_cap_alt": 7.0,
    "second_cap_alt": 7.0,
    "gamma_ho2": 0.31,
    "gamma_n2o5": 0.03,
    "gamma_no2": 2e-8,
    "gamma_no3": 0.02,
    "mw_ho2": 34.01,
    "mw_n2o5": 109.02,
    "mw_no2": 47.01,
    "mw_no3": 63.01,
    "um_to_cm": 2e-4,
    "area_factor": 4.0,
    "cloud_floor": 0.5,
    "cloud_ceiling": 0.05,
    "radii_um": (0.2, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721),
    "densities": (2600.0, 2500.0, 2500.0, 2500.0, 2650.0, 2650.0, 2650.0),
    "air_mw": 29.97,
    "dust_mw_g": (30.0, 29.0, 29.0, 29.0, 29.0, 29.0, 29.0),
}


@pytest.mark.parametrize("name", tunable_names())
def test_each_setting_changes_a_quantity_it_feeds(name):
    assert name in CHANGES, name
    settings = DustUptakeGeoschemSettings()
    inputs = cell(
        cloud_fraction=0.1,
        c_h2o=10.0,
        c_n2o5=1.0,
        k_n2o5_other=1500.0
        if name == "division_numerator"
        else 2000.0
        if name in {"het_min_life", "het_rate_numerator"}
        else 0.0,
    )
    if name == "gamma_rounding_places":
        settings = replace(settings, gamma_ho2=0.2349)
    elif name == "mw_rounding_places":
        settings = replace(settings, dust_mw_g=(20.0845, *settings.dust_mw_g[1:]), mw_ho2=100.3445)
    elif name == "density_rounding_places":
        settings = replace(settings, densities=(2400.0845, *settings.densities[1:]))
    elif name in {"life_a_alt", "life_b_alt"}:
        settings = replace(settings, positive_rate_floor=-1.0)
        inputs = cell(dust_molmol_dry=np.zeros(7), c_n2o5=1.0, c_h2o=10.0)
    elif name == "first_cap_alt":
        settings = replace(settings, safe_exp_upper=5)
        inputs = cell(dust_molmol_dry=np.zeros(7), c_n2o5=0.25, c_h2o=10.0, k_n2o5_other=2000.0)
    elif name == "second_cap_alt":
        inputs = cell(dust_molmol_dry=np.zeros(7), c_n2o5=0.0, c_h2o=1.0, k_n2o5_other=2000.0)
    elif name == "positive_rate_floor":
        inputs = cell(dust_molmol_dry=np.zeros(7), c_n2o5=10.0, c_h2o=1.0, k_n2o5_other=2000.0)
    changed = replace(settings, **{name: CHANGES[name]})
    before = dust_uptake_geoschem(**inputs, settings=settings)
    after = dust_uptake_geoschem(**inputs, settings=changed)
    outputs = ("k_ho2", "k_n2o5", "k_no2", "k_no3", "k_n2o5_first_order", "area", "radius")
    assert any(np.any(np.asarray(before[key]) != np.asarray(after[key])) for key in outputs), name


def test_shared_division_bounds_move_both_safe_div_and_is_safe_div_sites():
    settings = DustUptakeGeoschemSettings()
    tight_upper = replace(settings, safe_exp_upper=0)
    assert safe_div(2.0, 1.0, -7.0, settings) == 2.0
    assert safe_div(2.0, 1.0, -7.0, tight_upper) == -7.0
    assert is_safe_div(2.0, 1.0, settings)
    assert not is_safe_div(2.0, 1.0, tight_upper)
    low = np.ldexp(1.0, -1021)
    loose_lower = replace(settings, safe_exp_lower=-1021)
    assert safe_div(low, 1.0, -7.0, settings) == 0.0
    assert safe_div(low, 1.0, -7.0, loose_lower) == low
    assert not is_safe_div(low, 1.0, settings)
    assert is_safe_div(low, 1.0, loose_lower)


def test_division_numerator_moves_life_a_and_life_b_cap_decisions():
    settings = DustUptakeGeoschemSettings()
    assert k_iir1_ltd(1.0, 10.0, 1500.0, settings) == 100.0
    assert k_iir1_ltd(1.0, 10.0, 1500.0, replace(settings, division_numerator=2.0)) == 150.0
    assert k_iir1_ltd(10.0, 1.0, 1500.0, settings) == 100.0
    assert k_iir1_ltd(10.0, 1.0, 1500.0, replace(settings, division_numerator=20.0)) == 1500.0


@pytest.mark.parametrize(
    ("name", "gas", "water", "source", "baseline"),
    [
        ("life_a_alt", 1.0, 10.0, 0.0, {"positive_rate_floor": -1.0}),
        ("life_b_alt", 1.0, 10.0, 0.0, {"positive_rate_floor": -1.0}),
        ("first_cap_alt", 0.25, 10.0, 2000.0, {"safe_exp_upper": 5}),
        ("second_cap_alt", 0.0, 1.0, 2000.0, {}),
    ],
)
def test_each_safe_div_alternate_moves_its_call_site(name, gas, water, source, baseline):
    settings = replace(DustUptakeGeoschemSettings(), **baseline)
    before = k_iir1_ltd(gas, water, source, settings)
    after = k_iir1_ltd(gas, water, source, replace(settings, **{name: CHANGES[name]}))
    assert before != after


def test_each_rounding_places_setting_moves_its_own_source_site():
    settings = DustUptakeGeoschemSettings()
    gamma = replace(settings, gamma_ho2=0.2349)
    assert (
        dust_uptake_geoschem(**cell(), settings=gamma)["k_ho2"]
        != dust_uptake_geoschem(**cell(), settings=replace(gamma, gamma_rounding_places=1))["k_ho2"]
    )
    mw = replace(settings, dust_mw_g=(20.0845, *settings.dust_mw_g[1:]), mw_ho2=100.3445)
    rounded = dust_uptake_geoschem(**cell(), settings=mw)
    one_place = dust_uptake_geoschem(**cell(), settings=replace(mw, mw_rounding_places=1))
    assert rounded["area"][0] != one_place["area"][0]
    assert rounded["k_ho2"] != one_place["k_ho2"]
    density = replace(settings, densities=(2400.0845, *settings.densities[1:]))
    assert (
        dust_uptake_geoschem(**cell(), settings=density)["area"][0]
        != dust_uptake_geoschem(**cell(), settings=replace(density, density_rounding_places=1))[
            "area"
        ][0]
    )


def test_package_exports_the_same_objects_as_the_submodule():
    import quacs.heterogeneous_chem.dust_uptake_geoschem as package
    from quacs.heterogeneous_chem.dust_uptake_geoschem import (
        dust_uptake_geoschem as short_path_function,
    )

    assert short_path_function is dust_uptake_geoschem
    assert package.__all__
    for name in package.__all__:
        assert getattr(package, name) is getattr(
            sys.modules[dust_uptake_geoschem.__module__], name
        ), name
