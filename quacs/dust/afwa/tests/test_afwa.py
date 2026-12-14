"""Tests for quacs.dust.afwa."""

import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import quacs.dust.afwa.afwa as afwa
from quacs.dust.afwa.afwa import (
    ALPHA_DEFAULT,
    BETAMAX,
    CMB,
    DEN_SALT,
    DISTR_DUST,
    FRAC_SALT,
    GAMMA_DEFAULT,
    GRAV,
    LAND,
    NDUST,
    NGSALT,
    NONERODIBLE_SOIL,
    POROSITY_TABLE,
    REFF_SALT,
    SPOINT,
    AfwaInputWarning,
    AfwaSettings,
    afwa_dust_driver,
    dust_emission_afwa,
    initialize,
    saltation_area_fraction,
    threshold_friction_velocity,
    tunable_names,
)


def _afwa_cell():
    """Single erodible land cell, dry soil, strong friction velocity."""
    return dict(
        ustar=np.array([[0.6]]),
        volsm=np.array([[0.02]]),
        airden=np.array([[1.225]]),
        znt=np.array([[0.01]]),
        snowh=np.array([[0.0]]),
        erod=np.array([[[0.8, 0.0, 0.0]]]),
        clay=np.array([[0.20]]),
        sand=np.array([[0.60]]),
        oro=np.array([[LAND]]),
        isltyp=np.array([[3]]),
    )


@pytest.fixture
def cell():
    return _afwa_cell()


# --- shape and basic contract ---


def test_output_shape(cell):
    """F_p must have shape [x, y, n_dust]."""
    assert dust_emission_afwa(**cell).shape == (1, 1, NDUST)


def test_all_fluxes_nonnegative(cell):
    """No negative emission fluxes anywhere."""
    assert (dust_emission_afwa(**cell) >= 0.0).all()


def test_invalid_land_texture_warns_but_preserves_wrf_result(cell):
    """Unphysical land texture needs a warning without changing WRF arithmetic."""
    altered = {**cell, "clay": np.array([[0.6]]), "sand": np.array([[0.6]])}
    with pytest.warns(UserWarning, match="clay|sand"):
        result = dust_emission_afwa(**altered)
    assert result.shape == (1, 1, NDUST)


def test_invalid_sea_texture_does_not_warn(cell):
    """WRF skips water cells before reading their texture inputs."""
    import warnings

    altered = {
        **cell,
        "oro": np.array([[2.0]]),
        "clay": np.array([[-1.0]]),
        "sand": np.array([[2.0]]),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert (dust_emission_afwa(**altered) == 0).all()


def test_invalid_land_erod_warns_without_rejecting(cell):
    """Out-of-range land erodibility is reported while WRF still computes."""
    altered = {**cell, "erod": np.array([[[1.2, 0.0, 0.0]]])}
    with pytest.warns(UserWarning, match="erod"):
        assert dust_emission_afwa(**altered).sum() > 0


def test_invalid_land_volsm_warns_without_rejecting(cell):
    """Volumetric moisture above one is diagnosed but follows WRF physics."""
    altered = {**cell, "volsm": np.array([[1.2]])}
    with pytest.warns(UserWarning, match="volsm"):
        assert dust_emission_afwa(**altered).shape == (1, 1, NDUST)


def test_missing_selected_dataset_stays_an_error_over_sea(cell):
    """A selected regional dataset remains required for an all-sea grid."""
    altered = {**cell, "oro": np.array([[2.0]])}
    with pytest.raises(ValueError, match="erod_dri"):
        dust_emission_afwa(**altered, dust_dsr=1)


def test_wrong_selected_dataset_shape_stays_an_error(cell):
    """A chosen regional erodibility array must match the grid and bins."""
    with pytest.raises(ValueError, match="erod_dri"):
        dust_emission_afwa(**cell, dust_dsr=1, erod_dri=np.ones((2, 1, 3)))


def test_emission_is_positive_for_strong_wind(cell):
    """A dry, erodible, windy cell must emit."""
    assert dust_emission_afwa(**cell).sum() > 0.0


# --- bin distribution ---


def test_bin_distribution_matches_distr_dust(cell):
    """Each dust bin must carry exactly distr_dust[m] of the total emission."""
    F_p = dust_emission_afwa(**cell)[0, 0, :]
    total = F_p.sum()
    assert np.allclose(F_p / total, DISTR_DUST, rtol=1e-10)


def test_distr_dust_sums_to_one():
    """distr_dust (Kok 2011) must sum to 1.0 (source: module_data_gocart_dust.F)."""
    assert np.isclose(DISTR_DUST.sum(), 1.0, atol=1e-4)


def test_total_flux_equals_emit(cell):
    """Sum over dust bins equals the total emitted flux (distr_dust sums to 1)."""
    F_p = dust_emission_afwa(**cell)
    # recompute emit independently
    us = cell["ustar"][0, 0]
    rhoa = cell["airden"][0, 0]
    u_ts0 = threshold_friction_velocity(REFF_SALT, DEN_SALT, cell["airden"])[0, 0, :]
    ds_rel = saltation_area_fraction(cell["clay"], cell["sand"])[0, 0, :]
    salt = np.where(
        us > u_ts0,
        CMB * ds_rel * (rhoa / GRAV) * us**3 * (1.0 + u_ts0 / us) * (1.0 - u_ts0**2 / us**2),
        0.0,
    )
    beta = min(10.0 ** (13.6 * cell["clay"][0, 0] - 6.0), BETAMAX)
    emit = salt.sum() * cell["erod"][0, 0].sum() ** GAMMA_DEFAULT * ALPHA_DEFAULT * beta
    assert np.isclose(F_p.sum(), emit, rtol=1e-9)


# --- emission cutoffs ---


def test_zero_flux_over_ocean(cell):
    """Emission must be zero over non-land cells."""
    F_p = dust_emission_afwa(**{**cell, "oro": np.array([[2.0]])})
    assert (F_p == 0.0).all()


def test_zero_flux_zero_erodibility(cell):
    """erod = 0 must give zero flux."""
    F_p = dust_emission_afwa(**{**cell, "erod": np.array([[[0.0, 0.0, 0.0]]])})
    assert (F_p == 0.0).all()


def test_zero_flux_below_threshold(cell):
    """u* below the threshold friction velocity must give zero flux."""
    F_p = dust_emission_afwa(**{**cell, "ustar": np.array([[0.05]])})
    assert (F_p == 0.0).all()


def test_zero_flux_rough_surface(cell):
    """Roughness length above ZNT_MAX must suppress emission."""
    F_p = dust_emission_afwa(**{**cell, "znt": np.array([[0.5]])})
    assert (F_p == 0.0).all()


def test_zero_flux_snow_cover(cell):
    """Snow depth above SNOW_MAX must suppress emission."""
    F_p = dust_emission_afwa(**{**cell, "snowh": np.array([[0.05]])})
    assert (F_p == 0.0).all()


def test_zero_flux_vegetated(cell):
    """A zero LAI mask (fully vegetated) must give zero flux."""
    F_p = dust_emission_afwa(**{**cell, "dust_veg": 2, "lai_vegmask": np.array([[0.0]])})
    assert (F_p == 0.0).all()


def test_zero_flux_nonerodible_soil(cell):
    """Bedrock / land-ice / lava soil types must give zero flux."""
    for st in NONERODIBLE_SOIL:
        F_p = dust_emission_afwa(**{**cell, "isltyp": np.array([[st]])})
        assert (F_p == 0.0).all(), f"soil type {st} should not loft"


# --- soil moisture ---


def test_moisture_raises_threshold_reduces_flux(cell):
    """Wetter soil (above dry limit) must raise the threshold and reduce flux."""
    F_dry = dust_emission_afwa(**{**cell, "volsm": np.array([[0.02]])}).sum()
    F_wet = dust_emission_afwa(**{**cell, "volsm": np.array([[0.25]])}).sum()
    assert F_wet < F_dry


# --- scaling laws ---


def test_flux_scales_linearly_with_alpha(cell):
    """Doubling alpha must exactly double the total flux."""
    F1 = dust_emission_afwa(**cell).sum()
    F2 = dust_emission_afwa(**cell, settings=AfwaSettings(alpha=2.0 * ALPHA_DEFAULT)).sum()
    assert np.isclose(F2, F1 * 2.0, rtol=1e-10)


def test_higher_erodibility_increases_flux(cell):
    """With gamma = 1, higher erodibility must increase flux monotonically."""
    F_lo = dust_emission_afwa(**{**cell, "erod": np.array([[[0.3, 0.0, 0.0]]])}).sum()
    F_hi = dust_emission_afwa(**{**cell, "erod": np.array([[[0.9, 0.0, 0.0]]])}).sum()
    assert F_hi > F_lo


# --- sandblasting efficiency beta ---


def test_beta_formula_below_cap():
    """beta = 10^(13.6*clay - 6) below the cap (clay = 0.05)."""
    clay = 0.05
    expected = 10.0 ** (13.6 * clay - 6.0)
    assert expected < BETAMAX
    beta = min(10.0 ** (13.6 * clay - 6.0), BETAMAX)
    assert np.isclose(beta, expected)


def test_beta_saturates_at_betamax():
    """High clay (>= ~0.20) must saturate beta at BETAMAX (afwa.F)."""
    clay = 0.30
    beta = min(10.0 ** (13.6 * clay - 6.0), BETAMAX)
    assert np.isclose(beta, BETAMAX)


# --- threshold_friction_velocity ---


def test_threshold_shape():
    """threshold_friction_velocity must return shape [x, y, smx]."""
    u = threshold_friction_velocity(REFF_SALT, DEN_SALT, np.ones((4, 6)) * 1.2)
    assert u.shape == (4, 6, NGSALT)


def test_threshold_positive():
    """All threshold friction velocities must be positive."""
    u = threshold_friction_velocity(REFF_SALT, DEN_SALT, np.ones((3, 3)) * 1.2)
    assert (u > 0.0).all()


def test_threshold_is_u_shaped():
    """
    Across the 9 saltation bins (0.71-125 um) the threshold is U-shaped:
    it has an interior minimum (Iversen-White), not a monotonic trend.
    """
    u = threshold_friction_velocity(REFF_SALT, DEN_SALT, np.ones((1, 1)) * 1.225)[0, 0, :]
    imin = int(np.argmin(u))
    assert 0 < imin < NGSALT - 1, f"expected interior minimum, got bin {imin}"


# --- saltation_area_fraction ---


def test_ds_rel_sums_to_one():
    """Relative surface-area fractions must sum to 1 over saltation bins."""
    ds = saltation_area_fraction(np.array([[0.2]]), np.array([[0.6]]))
    assert np.isclose(ds.sum(), 1.0, rtol=1e-12)


# --- source-verified parameter guards ---


def test_ngsalt_is_nine():
    """ngsalt must be 9 (module_data_gocart_dust.F)."""
    assert NGSALT == 9
    assert REFF_SALT.shape == (9,) and DEN_SALT.shape == (9,)
    assert SPOINT.shape == (9,) and FRAC_SALT.shape == (9,)


def test_spoint_matches_source():
    """spoint must be (1,2,2,2,2,2,3,3,3) (module_data_gocart_dust.F)."""
    assert np.array_equal(SPOINT, np.array([1, 2, 2, 2, 2, 2, 3, 3, 3]))


def test_reff_salt_endpoints():
    """First/last saltation radii must be 0.71 um and 125 um."""
    assert np.isclose(REFF_SALT[0], 0.71e-6)
    assert np.isclose(REFF_SALT[-1], 125.0e-6)


def test_distr_dust_matches_source():
    """distr_dust must match the hardcoded Kok values in module_data_gocart_dust.F."""
    expected = np.array([1.074e-1, 1.012e-1, 2.078e-1, 4.817e-1, 1.019e-1])
    assert np.allclose(DISTR_DUST, expected)


def test_betamax_and_cmb():
    """betamax and active cmb must match afwa.F."""
    assert np.isclose(BETAMAX, 5.25e-4)
    assert np.isclose(CMB, 1.0)  # White (1979) 2.61 is commented out in source


# --- vectorized grid ---


def test_vectorized_grid():
    """Must run correctly on a full 2D grid with mixed land/ocean cells."""
    nx, ny = 12, 10
    rng = np.random.default_rng(0)
    F_p = dust_emission_afwa(
        ustar=rng.uniform(0.0, 1.0, (nx, ny)),
        volsm=rng.uniform(0.0, 0.3, (nx, ny)),
        airden=rng.uniform(1.0, 1.3, (nx, ny)),
        znt=rng.uniform(0.0, 0.3, (nx, ny)),
        snowh=rng.uniform(0.0, 0.05, (nx, ny)),
        erod=rng.uniform(0.0, 1.0, (nx, ny, 3)),
        clay=rng.uniform(0.0, 0.4, (nx, ny)),
        sand=rng.uniform(0.3, 0.7, (nx, ny)),
        oro=rng.choice([LAND, 2.0], (nx, ny)),
        isltyp=np.full((nx, ny), 3),
    )
    assert F_p.shape == (nx, ny, NDUST)
    assert (F_p >= 0.0).all()
    assert np.isfinite(F_p).all()


# --- initialize() ---


def test_initialize_missing_file():
    with pytest.raises(FileNotFoundError):
        initialize("no_e.npy", "no_c.npy", "no_s.npy", "no_i.npy", "no_o.npy")


def test_initialize_valid(tmp_path):
    """initialize() retains WRF soil types for the timestep porosity lookup."""
    paths = {n: tmp_path / f"{n}.npy" for n in ["erod", "clay", "sand", "isltyp", "oro"]}
    np.save(paths["erod"], np.ones((6, 6, 3)) * 0.5)
    np.save(paths["clay"], np.ones((6, 6)) * 0.2)
    np.save(paths["sand"], np.ones((6, 6)) * 0.6)
    np.save(paths["isltyp"], np.full((6, 6), 3))  # -> porosity 0.434
    np.save(paths["oro"], np.ones((6, 6)))
    erod, clay, sand, soil, oro, vegfra, lai, dri, cnga, snga = initialize(
        str(paths["erod"]),
        str(paths["clay"]),
        str(paths["sand"]),
        str(paths["isltyp"]),
        str(paths["oro"]),
    )
    assert erod.shape == (6, 6, 3)
    assert np.allclose(soil, 3)  # WRF soil type 3 is retained
    assert vegfra is None and lai is None


def test_initialize_preserves_clay_plus_sand_above_one(tmp_path):
    """WRF texture inputs must be loaded even when clay + sand exceeds one."""
    paths = {n: tmp_path / f"{n}.npy" for n in ["erod", "clay", "sand", "isltyp", "oro"]}
    np.save(paths["erod"], np.ones((4, 4, 3)) * 0.5)
    np.save(paths["clay"], np.ones((4, 4)) * 0.6)
    np.save(paths["sand"], np.ones((4, 4)) * 0.6)  # 0.6 + 0.6 > 1
    np.save(paths["isltyp"], np.full((4, 4), 3))
    np.save(paths["oro"], np.ones((4, 4)))
    result = initialize(
        str(paths["erod"]),
        str(paths["clay"]),
        str(paths["sand"]),
        str(paths["isltyp"]),
        str(paths["oro"]),
    )
    assert result[1][0, 0] + result[2][0, 0] == 1.2


# --- AFWA regression tests (A1-A5, A9, A11, A12) ---


def test_port_gravity_preserves_wrf_flux(cell):
    """A1: WRF gravity must reproduce the pinned 8-byte emission without overrides."""
    expected = np.array(
        [
            6.58893048854812215e-8,
            6.20856392403230911e-8,
            1.27484148558687142e-7,
            2.95520280850431189e-7,
            6.25150853615506318e-8,
        ]
    )
    np.testing.assert_allclose(dust_emission_afwa(**cell)[0, 0], expected, rtol=1e-12, atol=0)


def test_port_fractional_land_preserves_wrf_emission(cell):
    """A2: Fractional xland below 1.5 must retain land emission."""
    reference = dust_emission_afwa(**cell)
    for land in [1.25, 1.49]:
        np.testing.assert_array_equal(
            dust_emission_afwa(**{**cell, "oro": np.array([[land]])}), reference
        )
    for land in [1.5, 2.0]:
        assert (dust_emission_afwa(**{**cell, "oro": np.array([[land]])}) == 0).all()


def test_port_initializer_documents_unmodified_erodibility():
    """A3: Callers must know initialization returns raw erodibility."""
    doc = initialize.__doc__
    assert "raw erodibility" in doc and "does not apply" in doc


def test_port_required_soil_mask_documents_wrf_exclusions():
    """A4: Callers must know the required soil mask preserves WRF exclusions."""
    doc = dust_emission_afwa.__doc__
    assert "15, 16, 18" in doc and "isltyp is required" in doc
    assert "238-241" in doc


def test_port_required_vegetation_documents_ginoux_default():
    """A5: Callers must know an omitted mask cannot recover Ginoux bin 1."""
    doc = dust_emission_afwa.__doc__
    assert "Ginoux" in doc and "internally constructed mask" in doc
    assert "185-191" in doc


def test_port_invalid_area_does_not_silently_suppress_dust(cell):
    """A9: Direct Fortran division must not turn invalid negative area into zero."""
    invalid = {
        **cell,
        "clay": np.array([[-1.0]]),
        "sand": np.array([[0.0]]),
        "volsm": np.array([[0.0]]),
        "ustar": np.array([[10.0]]),
    }
    fractions = saltation_area_fraction(invalid["clay"], invalid["sand"])
    assert np.isclose(fractions.sum(), 1.0)
    assert (dust_emission_afwa(**invalid) > 0).all()


def test_port_calm_wind_is_warning_free(cell):
    """A11: Calm cells must skip saltation divisions and keep emitting cells exact."""
    mixed = {k: np.repeat(v, 2, axis=1) for k, v in cell.items()}
    mixed["ustar"][0, 0] = 0.0
    with np.errstate(divide="raise", invalid="raise"):
        flux = dust_emission_afwa(**mixed)
    assert (flux[:, 0] == 0).all()
    np.testing.assert_array_equal(flux[:, 1], dust_emission_afwa(**cell)[:, 0])


def test_port_numpy_only_import_keeps_scheme_usable():
    """A12: Model users must be able to import and run without pytest installed."""
    import subprocess
    import sys
    from textwrap import dedent

    code = """
import builtins
import runpy
import sys
import numpy as np
original = builtins.__import__
def without_pytest(name, *args, **kwargs):
    if name == 'pytest' or name.startswith('pytest.'):
        raise ImportError('pytest unavailable in model environment')
    return original(name, *args, **kwargs)
builtins.__import__ = without_pytest
scheme = runpy.run_path(sys.argv[1], run_name='afwa_dependency_probe')
a = lambda x: np.array([[x]])
flux = scheme['dust_emission_afwa'](
    a(.6), a(.02), a(1.225), a(.01), a(0),
    np.array([[[.8, 0, 0]]]), a(.2), a(.6), a(1), a(3))
assert flux.shape == (1, 1, 5) and (flux > 0).all()
"""
    result = subprocess.run(
        [sys.executable, "-B", "-c", dedent(code), str(Path(afwa.__file__))],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


# --- WRF soil and vegetation gates ---


def test_a4a5_missing_soil_type_cannot_skip_wrf_exclusions(cell):
    """A4: Missing isltyp must fail before excluded soils can emit."""
    fields = dict(cell)
    fields.pop("isltyp", None)
    with pytest.raises(TypeError, match="isltyp"):
        dust_emission_afwa(**fields)


def test_a4a5_bedrock_ice_and_lava_cannot_emit(cell):
    """A4: WRF soil types 15, 16 and 18 must suppress wind-driven dust."""
    for soil in [15, 16, 18]:
        fields = {**cell, "erod": np.array([[[0.8, 0.0, 0.0]]]), "isltyp": np.array([[soil]])}
        assert (dust_emission_afwa(**fields) == 0).all()


def test_a4a5_ginoux_first_bin_controls_default_vegetation(cell):
    """A5: Nonzero total erodibility cannot override a zero Ginoux first bin."""
    fields = {
        **cell,
        "erod": np.array([[[0.0, 0.3, 0.5]]]),
        "isltyp": np.array([[3]]),
        "dust_veg": 0,
    }
    assert (dust_emission_afwa(**fields) == 0).all()


def test_a4a5_greenfrac_five_percent_suppresses_dust(cell):
    """A5: The WRF green-fraction cutoff is inclusive at five percent."""
    fields = {
        **cell,
        "erod": np.array([[[0.8, 0.0, 0.0]]]),
        "isltyp": np.array([[3]]),
        "dust_veg": 1,
    }
    assert (dust_emission_afwa(**{**fields, "vegfra": np.array([[5.0]])}) == 0).all()
    assert (dust_emission_afwa(**{**fields, "vegfra": np.array([[4.9]])}) > 0).all()


def test_a4a5_lai_mask_suppresses_vegetated_dust(cell):
    """A5: A zero MODIS LAI mask must suppress otherwise erodible soil."""
    fields = {
        **cell,
        "erod": np.array([[[0.8, 0.0, 0.0]]]),
        "isltyp": np.array([[3]]),
        "dust_veg": 2,
        "lai_vegmask": np.array([[0.0]]),
    }
    assert (dust_emission_afwa(**fields) == 0).all()


def test_a4a5_greenfrac_option_requires_vegetation_data(cell):
    """A5: Selecting green fraction must not silently invent its dataset."""
    with pytest.raises(ValueError, match="vegfra"):
        dust_emission_afwa(
            **{
                **cell,
                "erod": np.array([[[0.8, 0.0, 0.0]]]),
                "isltyp": np.array([[3]]),
                "dust_veg": 1,
            }
        )


def test_a4a5_lai_option_requires_vegetation_data(cell):
    """A5: Selecting LAI must not silently invent its mask dataset."""
    with pytest.raises(ValueError, match="lai_vegmask"):
        dust_emission_afwa(
            **{
                **cell,
                "erod": np.array([[[0.8, 0.0, 0.0]]]),
                "isltyp": np.array([[3]]),
                "dust_veg": 2,
            }
        )


def test_a4a5_unknown_option_retains_wrf_default_mask(cell):
    """New 2: An unknown selector must preserve the WRF Ginoux fallback."""
    np.testing.assert_array_equal(
        dust_emission_afwa(**cell, dust_veg=3), dust_emission_afwa(**cell)
    )


def test_a4a5_initialization_loads_only_selected_vegetation(tmp_path):
    """A5: Initialization must load the selected WRF dataset without inventing a mask."""
    paths = [tmp_path / (name + ".npy") for name in ["erod", "clay", "sand", "isltyp", "oro"]]
    values = [
        np.array([[[0.8, 0.0, 0.0]]]),
        np.array([[0.2]]),
        np.array([[0.6]]),
        np.array([[3]]),
        np.array([[1.0]]),
    ]
    for path, value in zip(paths, values):
        np.save(path, value)
    green = tmp_path / "green.npy"
    lai = tmp_path / "lai.npy"
    np.save(green, np.array([[4.9]]))
    np.save(lai, np.array([[0.25]]))
    missing = tmp_path / "unselected.npy"
    for option in (0, 1, 2):
        result = initialize(
            *paths,
            dust_veg=option,
            vegfra_file=green if option == 1 else missing,
            lai_vegmask_file=lai if option == 2 else missing,
        )
        np.testing.assert_array_equal(result[0], values[0])
        if option == 1:
            np.testing.assert_array_equal(result[5], np.array([[4.9]]))
            assert result[6] is None
        elif option == 2:
            assert result[5] is None
            np.testing.assert_array_equal(result[6], np.array([[0.25]]))
        else:
            assert result[5] is None and result[6] is None


def test_a4a5_initialization_requires_selected_dataset(tmp_path):
    """A5: Initialization must fail when the selected vegetation file is absent."""
    paths = [tmp_path / (name + ".npy") for name in ["erod", "clay", "sand", "isltyp", "oro"]]
    values = [
        np.array([[[0.8, 0.0, 0.0]]]),
        np.array([[0.2]]),
        np.array([[0.6]]),
        np.array([[3]]),
        np.array([[1.0]]),
    ]
    for path, value in zip(paths, values):
        np.save(path, value)
    for option, field in [(1, "vegfra_file"), (2, "lai_vegmask_file")]:
        with pytest.raises(ValueError, match=field):
            initialize(*paths, dust_veg=option)


# --- Remaining WRF driver options ---


def test_rest_soil_type_controls_porosity_without_override(cell):
    """New 1: Soil type must determine porosity without an inconsistent caller override."""
    import inspect

    assert "poros" not in inspect.signature(dust_emission_afwa).parameters
    fields = {k: v for k, v in cell.items() if k != "poros"}
    expected = np.array(
        [
            6.58893048854812215e-8,
            6.20856392403230911e-8,
            1.27484148558687142e-7,
            2.95520280850431189e-7,
            6.25150853615506318e-8,
        ]
    )
    np.testing.assert_allclose(dust_emission_afwa(**fields)[0, 0], expected, rtol=1e-12, atol=0)


def test_rest_unknown_vegetation_options_use_ginoux(cell):
    """New 2: Unknown selectors must retain WRF's Ginoux fallback."""
    for erod in [np.array([[[0.8, 0, 0]]]), np.array([[[0, 0.3, 0.5]]])]:
        fields = {**cell, "erod": erod}
        reference = dust_emission_afwa(**fields, dust_veg=0)
        for option in (-1, 3):
            np.testing.assert_array_equal(dust_emission_afwa(**fields, dust_veg=option), reference)


def test_rest_ruc_moisture_uses_volumetric_threshold(cell):
    """A6: RUC must use percent volumetric moisture above its dry limit."""
    fields = {**cell, "volsm": np.array([[0.05]])}
    assert (
        dust_emission_afwa(**fields, dust_smois=1, sf_surface_physics=3).sum()
        < dust_emission_afwa(**fields).sum()
    )


def test_rest_px_moisture_uses_volumetric_threshold(cell):
    """A6: PX must use the RUC/PX volumetric branch with Registry value 7."""
    fields = {**cell, "volsm": np.array([[0.05]])}
    assert (
        dust_emission_afwa(**fields, dust_smois=1, sf_surface_physics=7).sum()
        < dust_emission_afwa(**fields).sum()
    )


def test_rest_noah_moisture_uses_cosby_dry_limit(cell):
    """A6: Noah must use its own volumetric dry limit with Registry value 2."""
    fields = {**cell, "volsm": np.array([[0.055]])}
    assert (
        dust_emission_afwa(**fields, dust_smois=1, sf_surface_physics=2).sum()
        < dust_emission_afwa(**fields).sum()
    )


def test_rest_other_surface_model_retains_gravimetric_moisture(cell):
    """A6: Unsupported surface models must fall back to gravimetric moisture."""
    fields = {**cell, "volsm": np.array([[0.06]])}
    np.testing.assert_array_equal(
        dust_emission_afwa(**fields, dust_smois=1, sf_surface_physics=4),
        dust_emission_afwa(**fields),
    )


def test_rest_other_moisture_selector_retains_gravimetric_moisture(cell):
    """A6: Only dust_smois=1 may select a volumetric branch."""
    np.testing.assert_array_equal(
        dust_emission_afwa(**cell, dust_smois=2, sf_surface_physics=3), dust_emission_afwa(**cell)
    )


def test_rest_dri_present_selects_regional_erodibility(cell):
    """A7: Available DRI data must replace total erodibility but not the Ginoux mask."""
    dri = np.array([[[0.2, 0.2, 0.2]]])
    reference = dust_emission_afwa(**{**cell, "erod": np.array([[[0.6, 0, 0]]])})
    np.testing.assert_allclose(
        dust_emission_afwa(**cell, dust_dsr=1, erod_dri=dri), reference, rtol=1e-14, atol=0
    )
    assert (
        dust_emission_afwa(
            **{**cell, "erod": np.array([[[0, 0.3, 0.5]]])}, dust_dsr=1, erod_dri=dri
        )
        == 0
    ).all()


def test_rest_dri_missing_region_falls_back_to_ginoux(cell):
    """A7: A negative DRI first bin must select the original Ginoux total."""
    np.testing.assert_array_equal(
        dust_emission_afwa(**cell, dust_dsr=1, erod_dri=np.array([[[-1, 0.9, 0.9]]])),
        dust_emission_afwa(**cell),
    )


def test_rest_nga_present_controls_all_texture_physics(cell):
    """A7: NGA textures must reach weighting, beta and both moisture paths."""
    clay, sand = np.array([[0.05]]), np.array([[0.8]])
    for options in [{}, {"dust_smois": 1, "sf_surface_physics": 3}]:
        np.testing.assert_array_equal(
            dust_emission_afwa(**cell, dust_soils=1, clay_nga=clay, sand_nga=sand, **options),
            dust_emission_afwa(**{**cell, "clay": clay, "sand": sand}, **options),
        )


def test_rest_nga_missing_region_falls_back_to_normal_texture(cell):
    """A7: Negative NGA clay must fall back for both clay and sand."""
    np.testing.assert_array_equal(
        dust_emission_afwa(
            **cell, dust_soils=1, clay_nga=np.array([[-1]]), sand_nga=np.array([[0.9]])
        ),
        dust_emission_afwa(**cell),
    )


def test_rest_cmb_cannot_override_wrf_saltation(cell):
    """A8: The source's fixed saltation coefficient must reject caller overrides."""
    with pytest.raises(TypeError, match="cmb"):
        dust_emission_afwa(**cell, cmb=2.61)


def test_rest_selected_regional_options_require_datasets(cell):
    """A7: Selected regional options must not silently replace missing datasets."""
    for options, name in [({"dust_dsr": 1}, "erod_dri"), ({"dust_soils": 1}, "clay_nga")]:
        with pytest.raises(ValueError, match=name):
            dust_emission_afwa(**cell, **options)


def test_rest_initializer_loads_only_selected_regional_data(tmp_path):
    """A7: Static initialization must preserve regional fallback sentinels and ignore unused files."""
    names = ["erod", "clay", "sand", "isltyp", "oro", "erod_dri", "clay_nga", "sand_nga"]
    values = [
        np.array([[[0.8, 0, 0]]]),
        np.array([[0.2]]),
        np.array([[0.6]]),
        np.array([[3]]),
        np.array([[1.0]]),
        np.array([[[-1.0, 0.2, 0.3]]]),
        np.array([[-1.0]]),
        np.array([[0.9]]),
    ]
    paths = [tmp_path / (name + ".npy") for name in names]
    for path, value in zip(paths, values):
        np.save(path, value)
    selected = initialize(
        *paths[:5],
        dust_dsr=1,
        erod_dri_file=paths[5],
        dust_soils=1,
        clay_nga_file=paths[6],
        sand_nga_file=paths[7],
    )
    for actual, expected in zip(selected[7:], values[5:]):
        np.testing.assert_array_equal(actual, expected)
    missing = tmp_path / "unused.npy"
    unused = initialize(
        *paths[:5], dust_veg=-1, erod_dri_file=missing, clay_nga_file=missing, sand_nga_file=missing
    )
    assert all(value is None for value in unused[5:])
    with pytest.raises(ValueError, match="erod_dri_file"):
        initialize(*paths[:5], dust_dsr=1)
    with pytest.raises(ValueError, match="clay_nga_file"):
        initialize(*paths[:5], dust_soils=1)


def test_rest_fractional_soil_type_cannot_bypass_exclusions(cell):
    """New 1: Fractional soil types must not use one class's porosity and another mask."""
    with pytest.raises(ValueError, match="integer"):
        dust_emission_afwa(**{**cell, "isltyp": np.array([[15.5]])})


# --- Review findings: preserve WRF's inactive-cell and comparison semantics ---


def test_review_water_soil_values_cannot_trigger_land_lookup(cell):
    """Water cells must emit zero without validating or looking up their soil class."""
    for soil in [0, -1, 20, 15.5, np.nan]:
        flux = dust_emission_afwa(
            **{**cell, "oro": np.array([[2.0]]), "isltyp": np.array([[soil]])}
        )
        assert (flux == 0).all()


def test_review_initializer_preserves_arbitrary_water_soil(tmp_path):
    """Initialization must not reject a soil value WRF never reads over water."""
    names = ["erod", "clay", "sand", "isltyp", "oro"]
    values = [
        np.array([[[0.8, 0, 0]]]),
        np.array([[0.2]]),
        np.array([[0.6]]),
        np.array([[0.0]]),
        np.array([[2.0]]),
    ]
    paths = [tmp_path / (name + ".npy") for name in names]
    for path, value in zip(paths, values):
        np.save(path, value)
    result = initialize(*paths)
    assert result[3][0, 0] == 0


def test_review_initializer_accepts_wrf_texture_and_erodibility_values(tmp_path):
    """Loading must preserve WRF inputs instead of imposing new physical range checks."""
    names = ["erod", "clay", "sand", "isltyp", "oro"]
    paths = [tmp_path / (name + ".npy") for name in names]
    for erod, clay, sand in [(2.0, 0.6, 0.6), (-0.1, -1.0, 1.2)]:
        values = [
            np.array([[[erod, 0, 0]]]),
            np.array([[clay]]),
            np.array([[sand]]),
            np.array([[3]]),
            np.array([[1.0]]),
        ]
        for path, value in zip(paths, values):
            np.save(path, value)
        actual = initialize(*paths)
        for loaded, expected in zip(actual[:3], values[:3]):
            np.testing.assert_array_equal(loaded, expected)


def test_review_nan_roughness_does_not_satisfy_wrf_suppression(cell):
    """NaN roughness must retain emission because WRF only masks znt above 0.2."""
    np.testing.assert_array_equal(
        dust_emission_afwa(**{**cell, "znt": np.array([[np.nan]])}), dust_emission_afwa(**cell)
    )


def test_review_nan_snow_does_not_satisfy_wrf_suppression(cell):
    """NaN snow must retain emission because WRF only masks snowh above 0.01."""
    np.testing.assert_array_equal(
        dust_emission_afwa(**{**cell, "snowh": np.array([[np.nan]])}), dust_emission_afwa(**cell)
    )


def _driver_test_inputs(cell):
    fields = dict(cell)
    density = fields.pop("airden")
    moisture = fields.pop("volsm")
    return dict(
        dust=np.array([[[[10.0, 20.0, 30.0, 40.0, 50.0]], [[2.0, 4.0, 6.0, 8.0, 10.0]]]]),
        rho_phy=np.stack([density, density * 0.8], axis=1),
        dz8w=np.array([[[50.0], [500.0]]]),
        smois=np.stack([moisture, moisture * 4], axis=1),
        dt=120.0,
        u10=np.array([[10.0]]),
        v10=np.array([[3.0]]),
        emis_dust=np.array([[[1.0, 2.0, 3.0, 4.0, 5.0]]]),
        tot_edust=np.array([[20.0]]),
        dustin=np.array([[[6.0, 7.0, 8.0, 9.0, 10.0]]]),
        **fields,
    )


def test_explicit_default_settings_equal_implicit_defaults(cell):
    np.testing.assert_array_equal(
        dust_emission_afwa(**cell), dust_emission_afwa(**cell, settings=AfwaSettings())
    )


def _scale(value):
    return value * 1.2


def _scale_first(value):
    return (value[0] * 1.2, *value[1:])


# One entry per setting. A setting without an entry fails the test below,
# so a renamed or forgotten case cannot pass silently.
AFWA_SETTING_CHANGES = {
    "alpha": _scale,
    "gamma": _scale,
    "smtune": _scale,
    "ustune": _scale,
    "znt_max": lambda value: 0.005,
    "snow_max": lambda value: -0.001,
    "nonerodible_soil": lambda value: (*value, 3),
    "reff_salt": _scale_first,
    "den_salt": _scale_first,
    "spoint": lambda value: (2, *value[1:]),
    "frac_salt": _scale_first,
    "distr_dust": _scale_first,
    "porosity_table": lambda value: (*value[:2], value[2] * 1.2, *value[3:]),
    "betamax": _scale,
    "cmb": _scale,
    "beta_clay": _scale,
    "beta_offset": _scale,
    "veg_cutoff": lambda value: 6.0,
    "dry_ruc_scale": _scale,
    "dry_ruc_clay": _scale,
    "dry_ruc_offset": _scale,
    "dry_ruc_power": _scale,
    "dry_noah_scale": _scale,
    "dry_noah_clay": _scale,
    "dry_noah_offset": _scale,
    "dry_noah_power": _scale,
    "dry_base_quad": _scale,
    "dry_base_linear": _scale,
    "soil_dens_sand": _scale,
    "soil_dens_clay": _scale,
    "moist_scale": _scale,
    "moist_power": _scale,
    "iw_scale": _scale,
    "iw_cohesion": _scale,
    "iw_drag": _scale,
    "iw_size": _scale,
    "iw_offset": _scale,
    "iw_size_power": _scale,
    "iw_drag_power": _scale,
    "iw_diam_power": _scale,
    "loft_height": _scale,
    "extinction": _scale_first,
    "visibility_scale": _scale,
}


def _afwa_outputs(settings):
    wet = {
        **_afwa_cell(),
        "ustar": np.array([[1.5]]),
        "volsm": np.array([[0.12]]),
        "clay": np.array([[0.1]]),
    }
    cases = [
        wet,
        {**wet, "clay": np.array([[0.3]])},
        {**wet, "dust_smois": 1, "sf_surface_physics": 3},
        {**wet, "dust_smois": 1, "sf_surface_physics": 2},
        {**wet, "dust_veg": 1, "vegfra": np.array([[5.5]])},
    ]
    result = [dust_emission_afwa(**sample, settings=settings).ravel() for sample in cases]
    driver = afwa_dust_driver(**_driver_test_inputs(wet), settings=settings)
    result.extend(driver[name].ravel() for name in ("afwa_dustloft", "vis_dust"))
    calm = {**wet, "ustar": np.array([[0.0]])}
    result.append(
        afwa_dust_driver(**_driver_test_inputs(calm), settings=settings)["afwa_dustloft"].ravel()
    )
    return np.concatenate(result)


# Scaling it cancels in the normalized area fraction, and 0 (0/0 = NaN) is now refused, so no
# valid value changes an output. `test_surface_geometry_cancels_in_the_area_fraction...` covers it.
AFWA_SETTING_CANCELS = {"surface_geometry"}


@pytest.mark.parametrize("name", sorted(set(tunable_names(AfwaSettings)) - AFWA_SETTING_CANCELS))
def test_each_setting_reaches_an_output_so_tuning_it_is_never_silently_ignored(name):
    base = AfwaSettings()
    changed = AFWA_SETTING_CHANGES[name](getattr(base, name))
    assert not np.array_equal(
        _afwa_outputs(replace(base, **{name: changed})), _afwa_outputs(base), equal_nan=True
    ), name


def test_every_setting_case_names_a_real_setting():
    assert set(AFWA_SETTING_CHANGES) <= set(tunable_names(AfwaSettings))


def test_loft_height_enters_both_log_terms_of_the_lofting_potential(cell):
    """The reference height must set the log term and psi, or a tuned height is half applied."""
    height = 20.0
    inputs = _driver_test_inputs(cell)
    inputs.update(
        settings=AfwaSettings(ustune=0.7, loft_height=height), smois=np.array([[[0.2], [0.8]]])
    )
    result = afwa_dust_driver(**inputs)
    clay = cell["clay"]
    moisture = (
        100
        * inputs["smois"][:, 0, :]
        / ((1 - POROSITY_TABLE[2]) * (2.65 * (1 - clay) + 2.5 * clay))
    )
    drylimit = 14 * clay**2 + 17 * clay
    threshold = threshold_friction_velocity(REFF_SALT, DEN_SALT, cell["airden"])[..., 6]
    threshold *= np.sqrt(1 + 1.21 * (moisture - drylimit) ** 0.68)
    wind = np.sqrt(inputs["u10"] ** 2 + inputs["v10"] ** 2)
    psi = 0.4 * wind / (cell["ustar"] * 0.7) - np.log(height / cell["znt"])
    expected = 0.7 * wind - threshold * (np.log(height / cell["znt"]) + psi) / 0.4
    np.testing.assert_allclose(result["afwa_dustloft"], expected, rtol=1e-14)


def test_default_emission_and_driver_numbers_are_pinned_so_a_default_drift_fails(cell):
    """Defaults are the Fortran values; a 1e-6 drift in any of them must show here."""
    wet = {
        **cell,
        "ustar": np.array([[1.5]]),
        "volsm": np.array([[0.12]]),
        "clay": np.array([[0.1]]),
    }
    pinned = [
        (
            cell,
            [
                6.588930488548123e-08,
                6.20856392403231e-08,
                1.2748414855868717e-07,
                2.9552028085043124e-07,
                6.251508536155063e-08,
            ],
        ),
        (
            wet,
            [
                9.308717984297907e-08,
                8.771343203081455e-08,
                1.8010722505932077e-07,
                4.1750553566446017e-07,
                8.832014549347828e-08,
            ],
        ),
        (
            {**wet, "dust_smois": 1, "sf_surface_physics": 3},
            [
                7.486789869226266e-08,
                7.054591571375215e-08,
                1.448561391829812e-07,
                3.3579019366911477e-07,
                7.103388153390656e-08,
            ],
        ),
        (
            {**wet, "dust_smois": 1, "sf_surface_physics": 2},
            [
                7.531725783413496e-08,
                7.096933419752754e-08,
                1.4572556962693897e-07,
                3.378056154441602e-07,
                7.146022880166063e-08,
            ],
        ),
    ]
    for sample, expected in pinned:
        flux = dust_emission_afwa(**sample).ravel()
        assert flux.min() > 0
        np.testing.assert_allclose(flux, expected, rtol=1e-9, atol=0)
    driver = afwa_dust_driver(**_driver_test_inputs(wet))
    np.testing.assert_allclose(
        driver["afwa_dustloft"].ravel(), [7.165410841688542], rtol=1e-9, atol=0
    )
    np.testing.assert_allclose(
        driver["vis_dust"].ravel(), [3755.9521511204407, 327339.2540012035], rtol=1e-9, atol=0
    )


def test_driver_dust_updates_only_lowest_level_in_ug_per_kg(cell):
    """Emitted mass must increase the lowest tracers without changing higher levels."""
    inputs = _driver_test_inputs(cell)
    output = afwa_dust_driver(**inputs)
    flux = dust_emission_afwa(**cell)
    expected = (
        inputs["dust"][:, 0, :, :] * 1.0e-9
        + flux * inputs["dt"] / inputs["dz8w"][:, 0, :, None] / cell["airden"][..., None]
    ) * 1.0e9
    np.testing.assert_array_equal(output["dust"][:, 0, :, :], expected)
    np.testing.assert_array_equal(output["dust"][:, 1, :, :], inputs["dust"][:, 1, :, :])
    np.testing.assert_array_equal(inputs["dust"][0, 0, 0], [10.0, 20.0, 30.0, 40.0, 50.0])


def test_driver_loft_uses_bin_seven_moisture_threshold(cell):
    """Lofting potential must use the wet small-sand threshold, even below emission cutoff."""
    inputs = _driver_test_inputs(cell)
    inputs.update(settings=AfwaSettings(ustune=0.7), smois=np.array([[[0.2], [0.8]]]))
    result = afwa_dust_driver(**inputs)
    clay = cell["clay"]
    moisture = (
        100
        * inputs["smois"][:, 0, :]
        / ((1 - POROSITY_TABLE[2]) * (2.65 * (1 - clay) + 2.5 * clay))
    )
    drylimit = 14 * clay**2 + 17 * clay
    threshold = threshold_friction_velocity(REFF_SALT, DEN_SALT, cell["airden"])[..., 6]
    threshold *= np.sqrt(1 + 1.21 * (moisture - drylimit) ** 0.68)
    wind = np.sqrt(inputs["u10"] ** 2 + inputs["v10"] ** 2)
    psi = 0.4 * wind / (cell["ustar"] * 0.7) - np.log(10 / cell["znt"])
    expected = 0.7 * wind - threshold * (np.log(10 / cell["znt"]) + psi) / 0.4
    np.testing.assert_allclose(result["afwa_dustloft"], expected, rtol=1e-14)


def test_driver_emis_dust_accumulates_mass_not_flux(cell):
    """Each emitted-bin total must retain its initial mass and add flux times dt."""
    inputs = _driver_test_inputs(cell)
    result = afwa_dust_driver(**inputs)
    np.testing.assert_array_equal(
        result["emis_dust"], inputs["emis_dust"] + dust_emission_afwa(**cell) * 120.0
    )


def test_driver_tot_edust_retains_running_total(cell):
    """Total emitted dust must add all five bin masses to the existing accumulator."""
    inputs = _driver_test_inputs(cell)
    result = afwa_dust_driver(**inputs)
    np.testing.assert_array_equal(
        result["tot_edust"], inputs["tot_edust"] + (dust_emission_afwa(**cell) * 120.0).sum(axis=-1)
    )


def test_driver_tot_dust_uses_all_levels_and_density(cell):
    """Concentration diagnostics must use updated chemistry and density at every level."""
    inputs = _driver_test_inputs(cell)
    result = afwa_dust_driver(**inputs)
    np.testing.assert_array_equal(
        result["tot_dust"], result["dust"].sum(axis=-1) * inputs["rho_phy"]
    )


def test_driver_visibility_uses_extinction_and_actual_wrf_cap(cell):
    """Visibility must follow the five-bin extinction coefficients and 999999 m cap."""
    inputs = _driver_test_inputs(cell)
    result = afwa_dust_driver(**inputs)
    coeff = np.array([1.470e-6, 7.877e-7, 4.623e-7, 2.429e-7, 1.387e-7])
    expected = np.minimum(
        3.912 / ((result["dust"] * coeff).sum(axis=-1) * inputs["rho_phy"]), 999999.0
    )
    np.testing.assert_allclose(result["vis_dust"], expected, rtol=1e-14)
    inputs["dust"] = np.zeros_like(inputs["dust"])
    inputs["ustar"] = np.zeros_like(inputs["ustar"])
    np.testing.assert_array_equal(afwa_dust_driver(**inputs)["vis_dust"], 999999.0)


@pytest.mark.parametrize("chem_opt", [2, 11])
def test_driver_dustin_routes_updated_tracers_without_changing_chemistry(cell, chem_opt):
    """Chemistry options 2 and 11 update dustin while concentration uses unchanged chem."""
    inputs = _driver_test_inputs(cell)
    result = afwa_dust_driver(**inputs, chem_opt=chem_opt)
    expected = (
        inputs["dust"][:, 0, :, :] * 1.0e-9
        + dust_emission_afwa(**cell) * 120.0 / 50.0 / cell["airden"][..., None]
    ) * 1.0e9
    np.testing.assert_array_equal(result["dustin"], expected)
    np.testing.assert_array_equal(result["dust"], inputs["dust"])
    np.testing.assert_array_equal(
        result["tot_dust"], inputs["dust"].sum(axis=-1) * inputs["rho_phy"]
    )


@pytest.mark.parametrize("density", [0.0, -1.0])
def test_driver_sea_skips_invalid_texture_density_without_warnings(cell, density):
    """Sea emission work must be skipped while retaining WRF's sea diagnostics and state."""
    import warnings

    sea = dict(
        cell,
        oro=np.array([[2.0]]),
        isltyp=np.array([[0]]),
        clay=np.array([[np.nan]]),
        sand=np.array([[np.inf]]),
        airden=np.array([[density]]),
    )
    inputs = _driver_test_inputs(sea)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        flux = dust_emission_afwa(**sea)
        result = afwa_dust_driver(**inputs)
    np.testing.assert_array_equal(flux, 0.0)
    for name in ("dust", "emis_dust", "tot_edust", "dustin"):
        np.testing.assert_array_equal(result[name], inputs[name])
    np.testing.assert_array_equal(result["afwa_dustloft"], -99.0)
    np.testing.assert_array_equal(
        result["tot_dust"], inputs["dust"].sum(axis=-1) * inputs["rho_phy"]
    )
    np.testing.assert_array_equal(result["vis_dust"], 999999.0)
    assert all(np.isfinite(value).all() for value in result.values())


def test_driver_mixed_grid_keeps_land_tuning_separate_from_invalid_sea(cell):
    """Packing land cells must preserve both horizontal axes and each cell's dt/tuning."""
    import warnings

    inputs = _driver_test_inputs(cell)
    for name, value in list(inputs.items()):
        if np.ndim(value) == 0:
            continue
        shape = (
            (2, 2, 2, 5)
            if name == "dust"
            else (2, 2, 2)
            if name in ("rho_phy", "dz8w", "smois")
            else (2, 2) + value.shape[2:]
        )
        inputs[name] = np.broadcast_to(value, shape).copy()
    sea = np.array([[False, True], [True, False]])
    inputs["oro"][sea] = 2.0
    inputs["isltyp"][sea] = 0
    inputs["clay"][sea] = np.nan
    inputs["sand"][sea] = np.inf
    inputs["rho_phy"][:, 0, :][sea] = [0.0, -1.0]
    inputs["settings"] = AfwaSettings(ustune=np.array([[1.0, np.nan], [np.inf, 0.7]]))
    inputs["dt"] = np.array([[120.0, np.nan], [np.inf, 60.0]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = afwa_dust_driver(**inputs)
    for i, j in ((0, 0), (1, 1)):
        single = _driver_test_inputs(cell)
        single.update(
            dt=inputs["dt"][i, j], settings=AfwaSettings(ustune=inputs["settings"].ustune[i, j])
        )
        expected = afwa_dust_driver(**single)
        for name in result:
            actual = (
                result[name][i, :, j, ...]
                if name in ("dust", "tot_dust", "vis_dust")
                else result[name][i, j, ...]
            )
            target = (
                expected[name][0, :, 0, ...]
                if name in ("dust", "tot_dust", "vis_dust")
                else expected[name][0, 0, ...]
            )
            np.testing.assert_array_equal(actual, target)
    np.testing.assert_array_equal(result["flux"][sea], 0.0)
    np.testing.assert_array_equal(result["afwa_dustloft"][sea], -99.0)


def test_driver_uses_lowest_dz8w_level(cell):
    inputs = _driver_test_inputs(cell)
    base = afwa_dust_driver(**inputs)
    changed = dict(inputs, dz8w=inputs["dz8w"].copy())
    changed["dz8w"][:, 1, :] = 5.0
    same = afwa_dust_driver(**changed)
    np.testing.assert_array_equal(same["dust"], base["dust"])
    changed["dz8w"][:, 0, :] = 100.0
    assert not np.array_equal(afwa_dust_driver(**changed)["dust"], base["dust"])


def test_driver_uses_first_soil_layer(cell):
    inputs = _driver_test_inputs(cell)
    base = afwa_dust_driver(**inputs)
    changed = dict(inputs, smois=inputs["smois"].copy())
    changed["smois"][:, 1, :] = 0.9
    np.testing.assert_array_equal(afwa_dust_driver(**changed)["flux"], base["flux"])
    changed["smois"][:, 0, :] = 0.2
    assert not np.array_equal(afwa_dust_driver(**changed)["flux"], base["flux"])


# ---------------------------------------------------------------------------
# Missing inputs: one warning per call, no change of any number
# ---------------------------------------------------------------------------
def _calls(function, **kwargs):
    """Result of `function` and the warnings of the scheme (UserWarning) that it gave."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = function(**kwargs)
    return result, [w for w in caught if issubclass(w.category, UserWarning)]


def _grid(cell, n):
    """`n` copies of the cell along x, so a test can break one cell and keep the others."""
    out = {}
    for name, value in cell.items():
        value = np.asarray(value)
        out[name] = np.repeat(value, n, axis=0)
    return out


def _driver_grid(cell, n):
    """Driver inputs for `n` identical cells along x."""
    inputs = _driver_test_inputs(_grid(cell, n))
    for name in ("dust", "dz8w", "u10", "v10", "emis_dust", "tot_edust", "dustin"):
        inputs[name] = np.repeat(inputs[name], n, axis=0)
    return inputs


def _gap(value, fill=np.nan):
    return np.full_like(np.asarray(value, dtype=float), fill)


# (input, extra arguments that select it). Each input is set missing on a land cell that emits.
MISSING_CASES = [
    ("ustar", {}),
    ("volsm", {}),
    ("airden", {}),
    ("znt", {}),
    ("snowh", {}),
    ("erod", {}),
    ("clay", {}),
    ("sand", {}),
    ("oro", {}),
    ("vegfra", dict(dust_veg=1, vegfra=np.array([[2.0]]))),
    ("lai_vegmask", dict(dust_veg=2, lai_vegmask=np.array([[1.0]]))),
    ("erod_dri", dict(dust_dsr=1, erod_dri=np.array([[[0.2, 0.1, 0.1]]]))),
    ("clay_nga", dict(dust_soils=1, clay_nga=np.array([[0.1]]), sand_nga=np.array([[0.6]]))),
    ("sand_nga", dict(dust_soils=1, clay_nga=np.array([[0.1]]), sand_nga=np.array([[0.6]]))),
]


@pytest.mark.parametrize("name,extra", MISSING_CASES)
def test_a_missing_flux_input_warns_once_by_name_and_leaves_the_flux_unchanged(cell, name, extra):
    """A NaN input used to give a quiet wrong flux; the warning must name it, and only it."""
    inputs = {**cell, **extra}
    inputs[name] = _gap(inputs[name])
    result, caught = _calls(dust_emission_afwa, **inputs)
    assert [str(w.message) for w in caught] == [f"missing values in: {name} (1 cell)"]
    assert caught[0].category is AfwaInputWarning
    np.testing.assert_array_equal(result, afwa._dust_emission_afwa(**inputs))


@pytest.mark.parametrize("fill", [1.0e36, np.inf, -1.0e30])
def test_fill_values_count_as_missing_because_host_files_use_1e36(cell, fill):
    inputs = {**cell, "ustar": _gap(cell["ustar"], fill)}
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: ustar (1 cell)"]


def test_the_message_counts_cells_per_input_in_one_warning(cell):
    inputs = _grid(cell, 4)
    inputs["ustar"][:3] = np.nan
    inputs["znt"][2] = np.nan
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: ustar (3 cells), znt (1 cell)"]


def test_one_missing_value_gives_no_second_warning_from_the_old_range_checks(cell):
    """Texture, erodibility and moisture used to warn 'outside' for NaN: one cause, one message."""
    for name in ("clay", "sand", "erod", "volsm"):
        _, caught = _calls(dust_emission_afwa, **{**cell, name: _gap(cell[name])})
        assert len(caught) == 1, name
    _, caught = _calls(dust_emission_afwa, **{**cell, "clay": _gap(cell["clay"], 1.0e36)})
    assert len(caught) == 1


def test_unselected_optional_inputs_do_not_warn_because_the_scheme_ignores_them(cell):
    inputs = {
        **cell,
        "vegfra": _gap(cell["oro"]),
        "lai_vegmask": _gap(cell["oro"]),
        "erod_dri": _gap(cell["erod"]),
        "clay_nga": _gap(cell["oro"]),
        "sand_nga": _gap(cell["oro"]),
    }
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert caught == []


def test_missing_values_on_water_cells_do_not_warn_because_nothing_is_calculated_there(cell):
    inputs = _grid(cell, 2)
    inputs["oro"][1] = 2.0
    for name in ("ustar", "volsm", "airden", "znt", "snowh", "erod", "clay", "sand"):
        inputs[name][1] = np.nan
    flux, caught = _calls(dust_emission_afwa, **inputs)
    assert caught == []
    assert flux[1].sum() == 0.0
    np.testing.assert_array_equal(flux[0], dust_emission_afwa(**cell)[0])


@pytest.mark.parametrize(
    "block",
    [
        pytest.param(dict(isltyp=np.array([[3], [16]])), id="masked soil type 16"),
        pytest.param(dict(snowh=np.array([[0.0], [0.5]])), id="snow above 0.01 m"),
        pytest.param(dict(znt=np.array([[0.01], [0.5]])), id="roughness above 0.2 m"),
        pytest.param(dict(erod=np.array([[[0.8, 0, 0]], [[0, 0, 0]]])), id="no erodibility"),
    ],
)
def test_missing_values_on_cells_that_cannot_emit_do_not_warn(cell, block):
    inputs = {**_grid(cell, 2), **block}
    for name in ("ustar", "volsm", "airden", "clay", "sand"):
        inputs[name] = inputs[name].astype(float)
        inputs[name][1] = np.nan
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert caught == []


def test_a_missing_mask_input_counts_only_where_the_other_masks_leave_the_cell_open(cell):
    """Missing snow decides whether the cell emits, so it counts, unless the cell is closed."""
    inputs = _grid(cell, 3)
    inputs["snowh"][:] = np.nan
    inputs["znt"][1] = 0.5  # closed by roughness: its snow depth is not used
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: snowh (2 cells)"]


def test_a_missing_land_mask_counts_on_every_cell_because_it_decides_if_the_cell_is_land(cell):
    inputs = _grid(cell, 2)
    inputs["oro"][:] = np.nan
    _, caught = _calls(dust_emission_afwa, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: oro (2 cells)"]


@pytest.mark.parametrize(
    "name", ["dust_veg", "dust_smois", "sf_surface_physics", "dust_dsr", "dust_soils"]
)
def test_a_missing_option_switch_is_an_error_because_it_selects_a_formula(cell, name):
    with pytest.raises(ValueError, match=name):
        dust_emission_afwa(**cell, **{name: np.nan})


@pytest.mark.parametrize("value", [-1, 3, 99])
def test_an_unknown_switch_number_still_takes_the_fortran_default_branch(cell, value):
    """WRF's ELSE branch covers every other number; only a missing switch is an error."""
    base = dust_emission_afwa(**cell)
    for name in ("dust_veg", "dust_smois", "sf_surface_physics"):
        np.testing.assert_array_equal(dust_emission_afwa(**cell, **{name: value}), base)


# --- driver ---
def _driver_gap(inputs, name):
    changed = dict(inputs)
    value = inputs[name]
    if name == "dust":
        changed[name] = value.copy()
        changed[name][:, 1, :, 2] = np.nan  # upper level, one bin
    elif name == "rho_phy":
        changed[name] = value.copy()
        changed[name][:, 1, :] = np.nan
    else:
        changed[name] = _gap(value)
    return changed


@pytest.mark.parametrize(
    "name",
    [
        "dust",
        "rho_phy",
        "dz8w",
        "smois",
        "dt",
        "u10",
        "v10",
        "emis_dust",
        "tot_edust",
        "ustar",
        "znt",
        "snowh",
        "erod",
        "clay",
        "sand",
        "oro",
    ],
)
def test_driver_warns_once_by_name_for_each_missing_input_and_not_twice(cell, name):
    """The driver calls the flux function inside; a user must not see two warnings."""
    inputs = _driver_test_inputs(cell)
    changed = _driver_gap(inputs, name)
    _, caught = _calls(afwa_dust_driver, **changed)
    assert [str(w.message) for w in caught] == [f"missing values in: {name} (1 cell)"]
    assert caught[0].category is AfwaInputWarning


def test_driver_numbers_do_not_change_when_the_check_is_added(cell):
    """The result of the driver with NaN inputs is what the calculation gives, bit for bit."""
    inputs = _driver_test_inputs(cell)
    changed = _driver_gap(inputs, "ustar")
    result, _ = _calls(afwa_dust_driver, **changed)
    with np.errstate(all="ignore"):
        flux = afwa._dust_emission_afwa(**{**cell, "ustar": changed["ustar"]})
    np.testing.assert_array_equal(result["flux"], flux)


def test_driver_dustin_is_only_handed_back_so_a_missing_value_in_it_does_not_warn(cell):
    inputs = _driver_test_inputs(cell)
    _, caught = _calls(afwa_dust_driver, **{**inputs, "dustin": _gap(inputs["dustin"])})
    assert caught == []


def test_driver_counts_air_and_tracers_over_sea_because_the_diagnostics_use_them(cell):
    inputs = _driver_test_inputs({**cell, "oro": np.array([[2.0]])})
    changed = _driver_gap(inputs, "rho_phy")
    _, caught = _calls(afwa_dust_driver, **changed)
    assert [str(w.message) for w in caught] == ["missing values in: rho_phy (1 cell)"]
    changed = _driver_gap(inputs, "ustar")
    _, caught = _calls(afwa_dust_driver, **changed)
    assert caught == []


def test_driver_loft_inputs_count_on_snowy_cells_because_the_lofting_is_calculated_there(cell):
    """Snow blocks the flux but not the lofting diagnostic, which reads u10 and ustar."""
    snowy = {**cell, "snowh": np.array([[0.5]])}
    inputs = _driver_test_inputs(snowy)
    _, caught = _calls(afwa_dust_driver, **_driver_gap(inputs, "u10"))
    assert [str(w.message) for w in caught] == ["missing values in: u10 (1 cell)"]
    _, caught = _calls(afwa_dust_driver, **_driver_gap(inputs, "ustar"))
    assert [str(w.message) for w in caught] == ["missing values in: ustar (1 cell)"]
    # The flux function alone reads neither of them on a cell that the snow closes.
    _, caught = _calls(dust_emission_afwa, **{**snowy, "ustar": _gap(snowy["ustar"])})
    assert caught == []


def test_driver_missing_chem_opt_is_an_error_because_it_selects_the_output(cell):
    with pytest.raises(ValueError, match="chem_opt"):
        afwa_dust_driver(**_driver_test_inputs(cell), chem_opt=np.nan)


def test_driver_missing_option_switch_is_an_error(cell):
    with pytest.raises(ValueError, match="dust_dsr"):
        afwa_dust_driver(**_driver_test_inputs(cell), dust_dsr=np.nan)


# ---------------------------------------------------------------------------
# Settings check
# ---------------------------------------------------------------------------
def _sum_to_two(value):
    return tuple(2.0 * np.asarray(value))


EXTINCTION_TABLE = afwa.EXTINCTION

# Every field has an entry. `limits`: (kind, bad value) pairs, kind "error" or "warn".
# `good`: a value that is not the default and must give no warning. `why`: why a field has no
# limit besides "finite number".
AFWA_SETTING_RULES = {
    "alpha": dict(limits=[("warn", -1.0), ("warn", np.inf)], good=2.0),
    "gamma": dict(
        limits=[("warn", np.inf)],
        why="an exponent of the erodibility: negative values are meaningful",
        good=0.5,
    ),
    "smtune": dict(limits=[("warn", -1.0)], good=0.5),
    "ustune": dict(limits=[("warn", -1.0)], good=0.7),
    "znt_max": dict(limits=[("error", 0.0), ("error", -0.2)], good=0.1),
    "snow_max": dict(
        why="a cutoff: 0 means no snow is allowed, below 0 closes every cell", good=0.0
    ),
    "nonerodible_soil": dict(
        limits=[("error", (0, 16)), ("error", (20,)), ("error", (15.5,))], good=(15, 16)
    ),
    "reff_salt": dict(
        limits=[("error", (-1e-6, *REFF_SALT[1:])), ("error", (1e-6,) * 3)],
        good=tuple(REFF_SALT * 1.1),
    ),
    "den_salt": dict(
        limits=[("error", (0.0, *DEN_SALT[1:])), ("error", (2650.0,) * 3)],
        good=tuple(DEN_SALT * 1.1),
    ),
    "spoint": dict(
        # The class sums of frac_salt must follow, so the good value carries its own frac_salt.
        extra=dict(frac_salt=(0.5, 0.5, 0.25, 0.25, 0.25, 0.25, 0.333, 0.333, 0.333)),
        limits=[
            ("error", (0, 2, 2, 2, 2, 2, 3, 3, 3)),
            ("error", (1, 2, 2, 2, 2, 2, 3, 3, 4)),
            ("error", tuple(np.array(SPOINT, dtype=float))),
        ],
        good=(1, 1, 2, 2, 2, 2, 3, 3, 3),
    ),
    "frac_salt": dict(
        limits=[
            ("error", (-0.1, *FRAC_SALT[1:])),
            ("warn", _sum_to_two(FRAC_SALT)),
            ("error", (1.0,) * 4),
        ],
        good=(1.0, 0.1, 0.3, 0.2, 0.2, 0.2, 0.333, 0.333, 0.333),
    ),
    "distr_dust": dict(
        limits=[
            ("error", (-0.1074, *DISTR_DUST[1:])),
            ("warn", _sum_to_two(DISTR_DUST)),
            ("error", (1.0,)),
        ],
        good=(0.2, 0.2, 0.2, 0.2, 0.2),
    ),
    "porosity_table": dict(
        limits=[("error", (*POROSITY_TABLE[:-1], 1.5)), ("error", (0.4,) * 5)],
        good=tuple(POROSITY_TABLE * 0.9),
    ),
    "betamax": dict(limits=[("error", -1e-4)], good=4.0e-4),
    "cmb": dict(limits=[("error", -1.0)], good=2.0),
    "beta_clay": dict(why="a slope of the clay exponent: any sign works", good=10.0),
    "beta_offset": dict(why="an offset of the clay exponent: any sign works", good=-5.0),
    "veg_cutoff": dict(limits=[("error", 0.0), ("error", -5.0)], good=8.0),
    "dry_ruc_scale": dict(limits=[("error", -0.1)], good=0.04),
    "dry_ruc_clay": dict(why="a slope: any sign works", good=10.0),
    "dry_ruc_offset": dict(why="an offset: any sign works", good=4.0),
    "dry_ruc_power": dict(why="an exponent: any sign works", good=2.0),
    "dry_noah_scale": dict(limits=[("error", -0.1)], good=0.08),
    "dry_noah_clay": dict(why="a slope: any sign works", good=12.0),
    "dry_noah_offset": dict(why="an offset: any sign works", good=3.5),
    "dry_noah_power": dict(why="an exponent: any sign works", good=2.0),
    "dry_base_quad": dict(why="a coefficient of the clay polynomial: any sign works", good=12.0),
    "dry_base_linear": dict(why="a coefficient of the clay polynomial: any sign works", good=15.0),
    "soil_dens_sand": dict(limits=[("error", 0.0), ("error", -2.65)], good=2.6),
    "soil_dens_clay": dict(limits=[("error", 0.0), ("error", -2.5)], good=2.4),
    "moist_scale": dict(limits=[("error", -1.21)], good=1.0),
    "moist_power": dict(why="an exponent: any sign works", good=0.7),
    "iw_scale": dict(limits=[("error", -0.001)], good=0.0014),
    "iw_cohesion": dict(limits=[("error", -0.006)], good=0.005),
    "iw_drag": dict(limits=[("error", 0.0), ("error", -1.9)], good=1.9),
    "iw_size": dict(limits=[("error", -1331.0)], good=1300.0),
    "iw_offset": dict(why="an offset: any sign works", good=0.4),
    "iw_size_power": dict(why="an exponent: any sign works", good=1.5),
    "iw_drag_power": dict(why="an exponent: any sign works", good=0.09),
    "iw_diam_power": dict(why="an exponent: any sign works", good=2.4),
    "surface_geometry": dict(limits=[("error", 0.0), ("error", -0.75)], good=1.5),
    "loft_height": dict(limits=[("error", 0.0), ("error", -10.0)], good=20.0),
    "extinction": dict(
        limits=[("error", (-1e-6, *EXTINCTION_TABLE[1:])), ("error", (1e-6,) * 3)],
        good=tuple(np.array(EXTINCTION_TABLE) * 1.1),
    ),
    "visibility_scale": dict(limits=[("error", -3.9)], good=4.0),
}


def test_every_setting_has_an_entry_in_the_limit_table():
    """A new field without a rule must fail here, so no setting is left unchecked by accident."""
    assert set(tunable_names(AfwaSettings)) == set(AFWA_SETTING_RULES)
    for name, rule in AFWA_SETTING_RULES.items():
        assert rule.get("limits") or rule.get("why"), f"{name}: give a limit or say why none"


def test_default_settings_give_no_warning_and_no_error():
    """The source tables do not all sum to 1 (sand is 0.999); the defaults must stay silent."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        AfwaSettings()


@pytest.mark.parametrize("name", sorted(AFWA_SETTING_RULES))
def test_a_good_value_that_is_not_the_default_gives_no_warning(name):
    rule = AFWA_SETTING_RULES[name]
    good = rule["good"]
    assert not np.array_equal(good, getattr(AfwaSettings(), name))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        made = AfwaSettings(**{name: good, **rule.get("extra", {})})
    assert np.array_equal(getattr(made, name), good)


def _limit_cases():
    for name, rule in AFWA_SETTING_RULES.items():
        for index, (kind, value) in enumerate(rule.get("limits", [])):
            yield pytest.param(name, kind, value, id=f"{name}-{kind}-{index}")


@pytest.mark.parametrize("name,kind,value", list(_limit_cases()))
def test_an_impossible_setting_is_refused_and_a_namelist_number_only_warns(name, kind, value):
    """Constants fixed in the Fortran raise with name and value. Namelist numbers warn."""
    if kind == "error":
        with pytest.raises(ValueError, match=name):
            AfwaSettings(**{name: value})
    else:
        with pytest.warns(AfwaInputWarning, match=name):
            AfwaSettings(**{name: value})


NUMBER_SETTINGS = [
    name
    for name in AFWA_SETTING_RULES
    if np.ndim(getattr(AfwaSettings(), name)) == 0 and name != "nonerodible_soil"
]


@pytest.mark.parametrize("name", NUMBER_SETTINGS)
def test_nan_in_any_numeric_setting_raises_because_no_result_follows_from_it(name):
    with pytest.raises(ValueError, match=name):
        AfwaSettings(**{name: np.nan})


def test_a_namelist_number_follows_the_fortran_after_the_warning(cell):
    """WRF calculates with any alpha, smtune or ustune: the Python must give the same numbers."""
    base = dust_emission_afwa(**cell)
    with pytest.warns(AfwaInputWarning, match="alpha"):
        negative = AfwaSettings(alpha=-1.0)
    assert (dust_emission_afwa(**cell, settings=negative) == 0.0).all()
    with pytest.warns(AfwaInputWarning, match="smtune"):
        negative = AfwaSettings(smtune=-1.0)
    np.testing.assert_array_equal(
        dust_emission_afwa(**cell, settings=negative),
        dust_emission_afwa(**cell, settings=AfwaSettings(smtune=0.0)),
    )
    with pytest.warns(AfwaInputWarning, match="ustune"):
        negative = AfwaSettings(ustune=-1.0)
    assert (dust_emission_afwa(**cell, settings=negative) == 0.0).all()
    assert base.sum() > 0


def test_gamma_may_be_negative_because_it_is_an_exponent():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        AfwaSettings(gamma=-1.0)


def test_distr_dust_that_does_not_sum_to_one_warns_and_still_scales_the_flux(cell):
    """The flux is split by distr_dust, so a sum of 2 doubles it: the user must be told."""
    with pytest.warns(AfwaInputWarning, match="sum to 2, not 1"):
        doubled = AfwaSettings(distr_dust=_sum_to_two(DISTR_DUST))
    np.testing.assert_allclose(
        dust_emission_afwa(**cell, settings=doubled), 2.0 * dust_emission_afwa(**cell), rtol=1e-14
    )


def test_frac_salt_sum_is_checked_per_soil_class_with_the_source_sand_value_allowed():
    with pytest.warns(AfwaInputWarning, match="soil class 3"):
        AfwaSettings(frac_salt=(1.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.4, 0.4, 0.4))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        AfwaSettings(frac_salt=(1.0, 0.2, 0.2, 0.2, 0.2, 0.2, 0.3333, 0.3333, 0.3334))


def test_spoint_zero_would_have_taken_the_last_soil_class_so_it_is_refused():
    """The code subtracts 1, so 0 became index -1 (sand) without notice."""
    with pytest.raises(ValueError, match="spoint"):
        AfwaSettings(spoint=(0, 2, 2, 2, 2, 2, 3, 3, 3))


def test_array_settings_work_per_cell_and_sea_cell_values_are_not_checked(cell):
    """Sensitivity runs give one value per cell. A NaN on a water cell is never used."""
    grid = _grid(cell, 3)
    grid["oro"][2] = 2.0
    alpha = np.array([[1.0], [2.0], [np.nan]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        settings = AfwaSettings(alpha=alpha)
        flux = dust_emission_afwa(**grid, settings=settings)
    base = dust_emission_afwa(**cell)
    np.testing.assert_array_equal(flux[0], base[0])
    np.testing.assert_allclose(flux[1], 2.0 * base[0], rtol=1e-14)
    assert (flux[2] == 0).all()


def test_array_setting_with_nan_on_a_land_cell_raises_at_the_call(cell):
    grid = _grid(cell, 2)
    settings = AfwaSettings(alpha=np.array([[1.0], [np.nan]]))
    with pytest.raises(ValueError, match="alpha"):
        dust_emission_afwa(**grid, settings=settings)
    with pytest.raises(ValueError, match="alpha"):
        afwa_dust_driver(**_driver_grid(cell, 2), settings=settings)


def test_array_namelist_number_below_zero_on_land_warns_once_per_call(cell):
    grid = _grid(cell, 2)
    settings = AfwaSettings(ustune=np.array([[1.0], [-1.0]]))
    flux, caught = _calls(dust_emission_afwa, **grid, settings=settings)
    assert len(caught) == 1 and "ustune" in str(caught[0].message)
    assert (flux[1] == 0).all()
    _, caught = _calls(afwa_dust_driver, **_driver_grid(cell, 2), settings=settings)
    assert len(caught) == 1


def test_surface_geometry_cancels_in_the_area_fraction_so_only_zero_changes_anything(cell):
    """The factor divides out of ds_rel; 0 would give 0/0, so it is refused instead."""
    clay, sand = cell["clay"], cell["sand"]
    np.testing.assert_allclose(
        saltation_area_fraction(clay, sand, AfwaSettings(surface_geometry=1.5)),
        saltation_area_fraction(clay, sand),
        rtol=1e-14,
    )
    with pytest.raises(ValueError, match="surface_geometry"):
        AfwaSettings(surface_geometry=0.0)


def test_replace_checks_the_new_settings(cell):
    """Sensitivity runs use dataclasses.replace; a bad value must not slip in that way."""
    with pytest.raises(ValueError, match="cmb"):
        replace(AfwaSettings(), cmb=-1.0)
