"""Checks for the dust uptake of Kumar et al. (2014)."""

import warnings
from dataclasses import fields, replace

import numpy as np
import pytest

from quacs.heterogeneous_chem.dust_uptake_kumar2014 import (
    AGING,
    GASES,
    DustUptakeKumar2014InputWarning,
    DustUptakeKumar2014Settings,
    age_dust,
    dust_hetcalc,
    dust_uptake_kumar2014,
    dust_uptake_kumar2014_from_rh,
    relative_humidity,
    tunable_names,
    uptake_coefficient,
)

DEFAULT = DustUptakeKumar2014Settings()
DUST = np.array([5.0, 15.0, 20.0, 30.0, 15.0])  # ug/kg
C_M = 2.43e19  # molecule/cm3


def run(settings=None, **changes):
    values = dict(dust_ugkg=DUST, qv=0.006, temp=298.0, pressure=1e5, rho_air=1.17, j_no2=0.008)
    return dust_uptake_kumar2014(**{**values, **changes}, settings=settings)


def test_one_bin_o3_rate_follows_the_written_formula():
    dust = np.array([0.0, 50.0, 0.0, 0.0, 0.0])
    rho = C_M / 6.022e23 * 28.97
    d2 = 3.67e-8**2
    dv = 5 / (16 * 6.022e23 * d2 * rho) * np.sqrt(
        8.31451e7 * 298 * 28.97 / (2 * 3.1415926) * (28.97 + 48) / 48
    )  # fmt: skip
    eta = 5 / (16 * 6.022e23 * d2) * np.sqrt(8.31451e7 * 298 * 28.97 / 3.1415926)
    path = 2 * eta / (rho * np.sqrt(8 * 1.380658e-16 * 298 / (3.1415926 * 4.82069e-23)))
    number = 50e-9 * rho / (2.65 * 4 / 3 * 3.1415926 * 1.4e-4**3)
    kn = path / 1.4e-4
    chi = (4 / 3 * kn + 0.71) / (kn + 1)
    g = 2.7e-5
    expected = 4 * 3.1415926 * 1.4e-4 * dv * number / (1 + kn * (chi + 4 * (1 - g) / (3 * g)))
    out = dust_uptake_kumar2014_from_rh(dust, 0.0, 298.0, C_M, gases="o3")
    assert out["k_o3"] == pytest.approx(expected, rel=1e-12)
    assert out["number"][1] == pytest.approx(number, rel=1e-12)


@pytest.mark.parametrize("gas", GASES)
def test_gas_mean_free_path_gives_kinetic_theory_for_slow_uptake_but_the_source_does_not(gas):
    """The README tells users the source rate is 1.3 to 2.3 times the kinetic theory rate."""
    mw, gamma = getattr(DEFAULT, f"mw_{gas}"), 1e-8
    speed = np.sqrt(8 * 8.31451e7 * 298 / (np.pi * mw))
    corrected = replace(DEFAULT, mean_free_path="gas")
    rate, number, _, _ = dust_hetcalc(DUST, gamma, mw, 298.0, C_M, settings=corrected)
    kinetic = np.sum(np.pi * np.array(DEFAULT.radii_cm) ** 2 * number) * gamma * speed
    assert rate == pytest.approx(kinetic, rel=1e-5)
    source = dust_hetcalc(DUST, gamma, mw, 298.0, C_M)[0]
    assert source / kinetic == pytest.approx(1.5 * np.sqrt((28.97 + mw) / (2 * 28.97)), rel=2e-3)


def test_source_saturation_ratio_is_62_percent_of_the_true_one_until_corrected():
    es = 611.2 * np.exp(17.67 * 25 / (298.15 - 29.65))
    qv_saturated = 0.622 * es / (1e5 - es)
    assert relative_humidity(qv_saturated, 298.15, 1e5) == pytest.approx(0.622)
    corrected = replace(DEFAULT, qvs_factor=0.622)
    assert relative_humidity(qv_saturated, 298.15, 1e5, corrected) == pytest.approx(1.0)
    half = relative_humidity(0.5 * qv_saturated, 298.15, 1e5, corrected)
    assert half == pytest.approx(0.5)  # a ratio of mixing ratios, not of vapour pressures


@pytest.mark.parametrize("gas", [g for g in GASES if getattr(DEFAULT, f"{g}_rh_edges", ())])
def test_each_uptake_step_starts_at_its_own_humidity_edge(gas):
    edges, gammas = getattr(DEFAULT, f"{gas}_rh_edges"), getattr(DEFAULT, f"{gas}_gammas")
    for i, edge in enumerate(edges):
        assert uptake_coefficient(gas, np.nextafter(edge, 0)) == gammas[i]
        assert uptake_coefficient(gas, edge) == gammas[i + 1]


def test_default_uptake_values_and_yields_are_those_of_the_authors_code():
    dry = {g: float(uptake_coefficient(g, 0.0)) for g in GASES}
    assert dry == pytest.approx(
        dict(o3=2.7e-5, hno3=2e-3, no2=2.1e-6, no3=0.1, n2o5=0.03, oh=0.18, ho2=1.2 / 18.7,
             h2o2=2e-3, so2=3e-5, ch3cooh=1e-3, ch3oh=1e-5, ch2o=1e-5)
    )  # fmt: skip
    humid = {g: float(uptake_coefficient(g, 1.0)) for g in ("o3", "hno3", "h2o2", "so2")}
    assert humid == dict(o3=6.48e-7, hno3=0.21, h2o2=3.04e-3, so2=6.89e-4)
    # The paper prints 0.05 and 0.1. The code and the lab studies have them the other way round.
    assert (DEFAULT.h2o2_per_oh, DEFAULT.h2o2_per_ho2) == (0.1, 0.05)


def test_hno3_returns_no2_only_in_daylight_cells():
    out = run(j_no2=np.array([0.0, 1e-12, 0.008]))
    np.testing.assert_allclose(out["k_hno3_to_no2"] / out["k_hno3"], [0.0, 0.5, 0.5])


def test_picked_gases_match_the_full_run_so_schemes_can_share_the_gases():
    full, part = run(), run(gases=("O3", "H2O2"), j_no2=None)
    assert {k for k in part if k.startswith("k_")} == {"k_o3", "k_h2o2"}
    assert part["k_o3"] == full["k_o3"] and part["k_h2o2"] == full["k_h2o2"]


def test_wrong_gas_or_missing_daylight_input_stops_with_an_error():
    with pytest.raises(ValueError, match="unknown gases"):
        run(gases=("o3", "co"))
    with pytest.raises(ValueError, match="unknown gases"):
        run(gases=())
    with pytest.raises(ValueError, match="j_no2"):
        run(j_no2=None)


def test_bad_settings_and_bin_count_stop_with_an_error():
    with pytest.raises(ValueError, match="five bins"):
        run(dust_ugkg=np.ones(4))
    with pytest.raises(ValueError, match="mean_free_path"):
        run(settings=replace(DEFAULT, mean_free_path="water"))
    for name in ("radii_cm", "densities"):  # a short table must not drop a bin silently
        with pytest.raises(ValueError, match="five values"):
            run(settings=replace(DEFAULT, **{name: getattr(DEFAULT, name)[:4]}))
    with pytest.raises(ValueError, match="one value more"):
        run(settings=replace(DEFAULT, o3_gammas=(1e-5,)))
    with pytest.raises(ValueError, match="must increase"):
        run(settings=replace(DEFAULT, so2_rh_edges=(0.5, 0.4, 0.8)))


def test_grid_cells_with_different_branches_match_single_cell_runs():
    qv = np.array([[0.0, 0.004, 0.02], [0.01, 0.03, 0.001]])
    temp = np.array([[250.0, 280.0, 300.0], [310.0, 298.0, 220.0]])
    j_no2 = np.array([[0.0, 0.01, 0.0], [0.01, 0.0, 0.01]])
    dust = DUST * np.arange(6).reshape(2, 3, 1)
    grid = run(dust_ugkg=dust, qv=qv, temp=temp, j_no2=j_no2)
    for i in np.ndindex(2, 3):
        cell = run(dust_ugkg=dust[i], qv=qv[i], temp=temp[i], j_no2=j_no2[i])
        for name in cell:
            np.testing.assert_array_equal(grid[name][i], cell[name], err_msg=name)


def test_coated_particles_times_a_full_layer_equal_the_gas_molecules_lost():
    gas, dt = 1e10, 180.0
    rate, _, _, coated = dust_hetcalc(DUST, 2e-3, 63.01, 298.0, C_M, gas_conc=gas, dt=dt)
    full_layer = 4 * np.array(DEFAULT.radii_cm) ** 2 / 3.67e-8**2
    assert np.sum(coated * full_layer) == pytest.approx(rate * gas * dt, rel=1e-12)


@pytest.mark.parametrize(
    "change, text",
    [
        (dict(dust_ugkg=-DUST), "negative dust"),
        (dict(qv=-1e-3), "negative water vapour"),
        (dict(temp=-1.0), "temperature"),
        (dict(pressure=0.0), "pressure"),
        (dict(rho_air=0.0), "air density"),
    ],
)
def test_impossible_inputs_warn(change, text):
    with pytest.warns(DustUptakeKumar2014InputWarning, match=text):
        run(**change)


def test_humidity_in_percent_warns_and_missing_humidity_gives_no_number():
    with pytest.warns(DustUptakeKumar2014InputWarning, match="not percent"):
        dust_uptake_kumar2014_from_rh(DUST, 40.0, 298.0, C_M, gases="o3")
    assert np.isnan(dust_uptake_kumar2014_from_rh(DUST, np.nan, 298.0, C_M, gases="o3")["k_o3"])


def test_low_precision_air_density_does_not_overflow():
    low = run(rho_air=np.array([1.0], dtype=np.float16))
    np.testing.assert_allclose(low["k_o3"], run(rho_air=1.0)["k_o3"])


def test_product_rates_are_the_yield_times_the_loss_rate():
    out = run()
    assert out["k_oh_to_h2o2"] == pytest.approx(0.1 * out["k_oh"])
    assert out["k_ho2_to_h2o2"] == pytest.approx(0.05 * out["k_ho2"])


def test_normal_inputs_do_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        run()


COAT_PPMV = dict(hno3=1e-3, no2=1e-3, no3=1e-6, n2o5=1e-5, so2=1e-3)


def run_aging(aging, gas_ppmv=COAT_PPMV, dt=180.0, settings=DEFAULT, **changes):
    amounts = dict(fresh_dust=0.5 * DUST, nitrate_dust=0.3 * DUST, sulfate_dust=0.2 * DUST)
    return run(replace(settings, aging=aging), **{**amounts, **changes}, gas_ppmv=gas_ppmv, dt=dt)


def test_aging_off_ignores_the_aging_inputs_so_the_main_scheme_stays_the_same():
    plain, off = run(), run_aging("off")
    assert plain.keys() == off.keys()
    for name in plain:
        np.testing.assert_array_equal(plain[name], off[name])


@pytest.mark.parametrize("aging", AGING[1:])
@pytest.mark.parametrize("more_gas", [1.0, 1e8])
def test_aging_moves_dust_from_fresh_to_coated_and_loses_none(aging, more_gas):
    out = run_aging(aging, {gas: more_gas * x for gas, x in COAT_PPMV.items()})
    new = out["new_nitrate_dust"] + out["new_sulfate_dust"]
    np.testing.assert_allclose(out["fresh_dust"] + new, 0.5 * DUST, rtol=1e-12)
    assert np.all(new > 0)
    assert np.all(out["fresh_dust"] == 0) == (more_gas > 1)
    assert np.any(out["new_nitrate_dust"]) == (aging != "sulfate")
    assert np.any(out["new_sulfate_dust"]) == (aging != "nitrate")


def test_coats_change_only_o3_by_the_authors_factors():
    fresh = dict(fresh_dust=DUST, nitrate_dust=0 * DUST, sulfate_dust=0 * DUST)
    nitrate = {**fresh, "fresh_dust": 0 * DUST, "nitrate_dust": DUST}
    sulfate = {**fresh, "fresh_dust": 0 * DUST, "sulfate_dust": DUST}
    base = run()
    assert run_aging("both", **fresh)["k_o3"] == pytest.approx(base["k_o3"], rel=1e-12)
    assert run_aging("both", **nitrate)["k_o3"] / base["k_o3"] == pytest.approx(0.3, rel=1e-3)
    assert run_aging("both", **sulfate)["k_o3"] / base["k_o3"] == pytest.approx(1.4, rel=1e-3)
    for gas in GASES[1:]:
        assert run_aging("both", **nitrate)[f"k_{gas}"] == base[f"k_{gas}"]


def test_one_factor_replaces_the_coated_o3_table():
    coated = dict(fresh_dust=0 * DUST, nitrate_dust=DUST, sulfate_dust=0 * DUST)
    out = run_aging("both", settings=replace(DEFAULT, o3_nitrate_factor=0.5), **coated)
    assert out["k_o3"] / run()["k_o3"] == pytest.approx(0.5, rel=1e-4)


def test_saturated_dust_stops_seven_gases_but_not_the_coating_gases():
    base, out = run(), run_aging("saturated", fresh_dust=0 * DUST)
    blocked = {gas for gas in GASES if out[f"k_{gas}"] == 0}
    assert blocked == {"o3", "oh", "ho2", "h2o2", "ch3cooh", "ch3oh", "ch2o"}
    assert all(out[f"k_{gas}"] == base[f"k_{gas}"] for gas in set(GASES) - blocked)


def test_two_coat_layers_coat_half_the_dust():
    one = run_aging("sulfate")["new_sulfate_dust"]
    two = run_aging("sulfate", settings=replace(DEFAULT, coat_layers=2.0))["new_sulfate_dust"]
    np.testing.assert_allclose(two, one / 2)


def test_daylight_factor_halves_only_the_hno3_coat_in_daylight():
    half = replace(DEFAULT, day_hno3_coat_factor=0.5, nitrate_coat_gases=("hno3",))
    light = np.array([0.0, 0.008])
    full = run_aging("nitrate", settings=replace(half, day_hno3_coat_factor=1.0), j_no2=light)
    out = run_aging("nitrate", settings=half, j_no2=light)
    ratio = out["new_nitrate_dust"] / full["new_nitrate_dust"]
    np.testing.assert_allclose(ratio, [[1.0] * 5, [0.5] * 5])


def test_aging_without_its_inputs_stops_with_an_error():
    for missing in ("fresh_dust", "nitrate_dust", "sulfate_dust"):
        with pytest.raises(ValueError, match=missing):
            run_aging("both", **{missing: None})
    with pytest.raises(ValueError, match="gas amounts"):
        run_aging("both", gas_ppmv=None)
    with pytest.raises(ValueError, match="dt"):
        run_aging("both", dt=None)
    with pytest.raises(ValueError, match="so2"):
        run_aging("sulfate", gas_ppmv=dict(hno3=1e-3))
    with pytest.raises(ValueError, match="aging must be"):
        run_aging("old")
    with pytest.raises(ValueError, match="unknown coating gases"):
        run_aging("nitrate", settings=replace(DEFAULT, nitrate_coat_gases=("nh3",)))
    with pytest.raises(ValueError, match="needs the setting aging"):
        age_dust(DUST, 0.3, 298.0, C_M, {}, 180.0)


def test_impossible_aging_inputs_stop_with_an_error_not_negative_or_missing_dust():
    for dt in (-1.0, np.nan):
        with pytest.raises(ValueError, match="dt must be"):
            run_aging("both", dt=dt)
    for name in ("coat_layers", "coat_molecule_diameter"):
        with pytest.raises(ValueError, match="above zero"):
            run_aging("both", settings=replace(DEFAULT, **{name: 0.0}))
    with pytest.raises(ValueError, match="saturated_gases"):
        run_aging("saturated", settings=replace(DEFAULT, saturated_gases=("ozone",)))
    for name in ("fresh_dust", "nitrate_dust", "sulfate_dust"):
        with pytest.raises(ValueError, match=f"{name} needs a trailing axis"):
            run_aging("both", gases="so2", **{name: np.ones(4)})


def test_o3_loss_is_the_sum_over_fresh_and_coated_dust():
    out = run_aging("both")
    parts = out["k_o3_fresh"], out["k_o3_nitrate"], out["k_o3_sulfate"]
    assert all(part > 0 for part in parts)
    assert out["k_o3"] == pytest.approx(sum(parts), rel=1e-14)


# Each part of dust aging: a changed value, and the aging option that uses it.
AGING_PARTS = dict(
    o3_nitrate_factor=(0.5, "nitrate"),
    o3_sulfate_factor=(2.0, "sulfate"),
    o3_nitrate_gammas=((1e-6,) * 7, "both"),
    o3_sulfate_gammas=((1e-6,) * 7, "both"),
    nitrate_coat_gases=(("hno3",), "both"),
    sulfate_coat_gases=(("so2", "h2o2"), "both"),
    saturated_gases=(("o3",), "saturated"),
    coat_layers=(2.0, "both"),
    coat_molecule_diameter=(4e-8, "both"),
    day_hno3_coat_factor=(0.5, "both"),
    gas_floor=(1e12, "both"),
    ppmv_unit=(2e-6, "both"),
)


@pytest.mark.parametrize("name", AGING_PARTS)
def test_each_aging_part_works_when_aging_is_on_and_does_nothing_when_off(name):
    value, aging = AGING_PARTS[name]
    settings, gas = replace(DEFAULT, **{name: value}), {**COAT_PPMV, "h2o2": 1e-3}
    base, out = run_aging(aging, gas), run_aging(aging, gas, settings=settings)
    assert any(np.any(base[k] != out[k]) for k in base)
    base, out = run_aging("off", gas), run_aging("off", gas, settings=settings)
    assert all(np.all(base[k] == out[k]) for k in base)


def changed(name):
    value = getattr(DEFAULT, name)
    if name == "mean_free_path":
        return "gas"
    if name.endswith("_rh_edges"):  # move every edge, or give a constant gas an edge
        return tuple(0.9 * x for x in value) or (0.1,)
    if isinstance(value, tuple):
        return tuple(1.1 * x for x in value)
    return 1.1 * value if value else 0.05


@pytest.mark.parametrize("name", [n for n in tunable_names() if n not in {"aging", *AGING_PARTS}])
def test_each_setting_changes_an_output_so_tuning_is_never_ignored(name):
    settings, base = replace(DEFAULT, **{name: changed(name)}), DEFAULT
    if name == "gas_mean_free_path_factor":
        base, settings = (replace(x, mean_free_path="gas") for x in (base, settings))
    if name == "layer_factor":
        pair = [
            dust_hetcalc(DUST, 0.1, 48.0, 298.0, C_M, 1e10, 180.0, settings=s)[3]
            for s in (base, settings)
        ]
        assert np.all(pair[0] != pair[1])
        return
    if name.endswith("_rh_edges"):
        gas = name[: -len("_rh_edges")]
        if not getattr(DEFAULT, name):
            value = getattr(DEFAULT, f"{gas}_gammas")[0]
            settings = replace(settings, **{f"{gas}_gammas": (value, 2 * value)})
        rh = np.linspace(0, 1, 2001)
        assert np.any(uptake_coefficient(gas, rh, base) != uptake_coefficient(gas, rh, settings))
        return
    # Cells: normal, dry, saturated, and one with empty bins and weak light.
    cells = dict(
        dust_ugkg=np.array([DUST, DUST, DUST, [0.0, 1.0, 1.0, 1.0, 1.0]]),
        qv=np.array([0.006, 0.0, 0.05, 0.006]),
        j_no2=np.array([0.008, 0.008, 0.008, 0.05]),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a, b = run(base, **cells), run(settings, **cells)
    assert any(np.any(a[k] != b[k]) for k in a), name


def test_each_setting_names_its_source():
    assert all(item.metadata["source"] and item.metadata["what"] for item in fields(DEFAULT))
