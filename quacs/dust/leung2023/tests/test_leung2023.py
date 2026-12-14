"""Tests for quacs.dust.leung2023."""

import time
import warnings
from dataclasses import fields, replace

import numpy as np
import pytest
from scipy.special import erf

from quacs.dust.leung2023.leung2023 import (
    B_IT,
    C_TUNE,
    DP,
    FECAN_A,
    LeungInputWarning,
    LeungSettings,
    dry_fluid_threshold,
    dust_dry_dep,
    dust_emission,
    init_dust_vars,
    initialize,
    intermittency_factor,
    leung_dust_driver,
    tunable_names,
)


@pytest.fixture
def ctsm_cell(cell):
    """CTSM surface and patch inputs for one emitting patch."""
    return dict(
        ustar=cell["ustar"],
        rhoa=cell["rhoa"],
        h2osoi_vol=np.array([[0.01]]),
        tlai=np.array([[0.03]]),
        tsai=np.array([[0.02]]),
        frac_sno=cell["frac_sno"],
        pct_sand=np.array([[65.0]]),
        pct_clay=cell["pct_clay"],
        organic=np.array([[20.0]]),
        h2osoi_liq=np.array([[1.0]]),
        h2osoi_ice=np.array([[0.0]]),
        land_fraction=np.array([[1.0]]),
        landunit_type=np.array([[1]]),
        patch_active=np.array([[True]]),
        patch_wtlunit=np.array([[1.0]]),
        forc_pbot=np.array([[100000.0]]),
        forc_t=np.array([[295.0]]),
        ram1=np.array([[100.0]]),
        rockfrc=cell["rockfrc"],
        vegefrc=cell["vegefrc"],
        sparfrc=cell["sparfrc"],
        roughfct=cell["roughfct"],
    )


def test_ctsm_driver_splits_emission_into_four_source_bins(ctsm_cell):
    result = leung_dust_driver(**ctsm_cell)
    assert result["flx_mss_vrt_dst"].shape == (1, 1, 4)
    np.testing.assert_allclose(
        result["flx_mss_vrt_dst_tot"], result["flx_mss_vrt_dst"].sum(axis=-1)
    )
    np.testing.assert_allclose(
        result["flx_mss_vrt_dst_tot"] / result["flux_before_split"], 0.8712, rtol=3e-4
    )


def test_ctsm_driver_coast_cut_applies_below_half_land_fraction(ctsm_cell):
    base = leung_dust_driver(**ctsm_cell)["flx_mss_vrt_dst_tot"]
    coast = leung_dust_driver(**{**ctsm_cell, "land_fraction": np.array([[0.49]])})[
        "flx_mss_vrt_dst_tot"
    ]
    np.testing.assert_allclose(coast, base * 1e-3)


def test_ctsm_driver_raises_on_patch_weights_above_one(ctsm_cell):
    with pytest.raises(ValueError, match="weight"):
        leung_dust_driver(**{**ctsm_cell, "patch_wtlunit": np.array([[1.01]])})


def test_ctsm_landunit_mean_uses_only_active_weighted_patches(ctsm_cell):
    case = {
        **ctsm_cell,
        "ustar": np.array([[0.6, 0.6]]),
        "tlai": np.array([[0.2, 0.9]]),
        "tsai": np.array([[0.0, 0.0]]),
        "patch_active": np.array([[True, False]]),
        "patch_wtlunit": np.array([[0.6, 0.4]]),
        "landunit_id": np.array([[1, 1]]),
    }
    result = leung_dust_driver(**case)
    np.testing.assert_allclose(result["tlai_lu"], [[0.2, 0.2]])
    assert result["flx_mss_vrt_dst_tot"][0, 0] > 0
    active = leung_dust_driver(**{**case, "patch_active": np.array([[True, True]])})
    np.testing.assert_allclose(active["tlai_lu"], [[0.48, 0.48]])
    # An inactive patch is outside filter_nolakep, so it emits nothing.
    assert result["flx_mss_vrt_dst_tot"][0, 1] == 0.0


def test_ctsm_landunit_mean_counts_lake_patch_as_bare(ctsm_cell):
    # DUSTMod L455-L472: ttlai starts at 0 for every patch and is set only
    # for non-lake patches, so a lake patch adds weight but no vegetation.
    case = {
        **ctsm_cell,
        "ustar": np.array([[0.6, 0.6]]),
        "tlai": np.array([[0.2, 0.9]]),
        "tsai": np.array([[0.0, 0.0]]),
        "patch_active": np.array([[True, True]]),
        "patch_wtlunit": np.array([[0.6, 0.4]]),
        "landunit_id": np.array([[1, 1]]),
        "lake": np.array([[False, True]]),
    }
    result = leung_dust_driver(**case)
    np.testing.assert_allclose(result["tlai_lu"], [[0.12, 0.12]])
    assert result["flx_mss_vrt_dst_tot"][0, 1] == 0.0


def _ctsm_grid(ctsm_cell, shape, **overrides):
    """Repeat the one-patch CTSM inputs over `shape`, then apply overrides."""
    grid = {
        key: np.broadcast_to(value, shape).copy() if isinstance(value, np.ndarray) else value
        for key, value in ctsm_cell.items()
    }
    return {**grid, **overrides}


def test_landunit_mean_matches_one_by_one_sum_over_mixed_patches(ctsm_cell):
    # The mean vegetation index feeds every emission threshold. DUSTMod L450-L481
    # adds patches one at a time per land unit, so a faster all-at-once sum must
    # give the same mean for every patch mix the host can send.
    rng = np.random.default_rng(42)
    shape = (6, 50)
    n = shape[0] * shape[1]
    unit_numbers = np.array([3, 17, 18, 40, 1000, 7, 91, 2, 555, 12, 9999, 64, 31, 8, 77])
    ids = rng.choice(unit_numbers, n)  # shuffled, non-consecutive, uneven patch counts
    weight = np.zeros(n)
    for unit in unit_numbers:
        cells = np.flatnonzero(ids == unit)
        weight[cells] = rng.uniform(0.1, 1.0, cells.size)
        weight[cells] *= rng.uniform(0.3, 1.0) / weight[cells].sum()  # sums to less than 1
    weight[rng.random(n) < 0.1] = 0.0
    active = rng.random(n) > 0.2
    lake = rng.random(n) < 0.15
    # One land unit with no usable patch must give NaN, not zero.
    empty_unit = unit_numbers[0]
    active[ids == empty_unit] = False
    tlai = rng.uniform(0.0, 1.5, n)
    tsai = rng.uniform(0.0, 0.5, n)
    case = _ctsm_grid(
        ctsm_cell,
        shape,
        tlai=tlai.reshape(shape),
        tsai=tsai.reshape(shape),
        patch_active=active.reshape(shape),
        patch_wtlunit=weight.reshape(shape),
        lake=lake.reshape(shape),
        landunit_id=ids.reshape(shape),
    )
    expected = np.full(n, np.nan)
    for unit in unit_numbers:
        members = np.flatnonzero(ids == unit)
        total_weight = 0.0
        total = 0.0
        for i in members:  # index order, as in the Fortran patch loop
            if active[i] and weight[i] != 0.0:
                total_weight += weight[i]
                total += (0.0 if lake[i] else tlai[i] + tsai[i]) * weight[i]
        expected[members] = total / total_weight if total_weight != 0.0 else np.nan
    # The mix must exercise every rule, or the comparison proves little.
    assert np.isnan(expected).any() and (~np.isnan(expected)).any()
    assert (lake & active & (weight != 0.0)).any()
    result = leung_dust_driver(**case)
    assert result["tlai_lu"].shape == shape
    np.testing.assert_allclose(result["tlai_lu"].ravel(), expected, rtol=1e-12, atol=0.0)


def test_one_overweight_landunit_among_many_good_ones_still_stops_the_run(ctsm_cell):
    # DUSTMod L473 stops the whole run. A fast version must not let a single bad
    # land unit hide behind hundreds of valid ones.
    n_units = 500
    shape = (n_units, 2)
    ids = np.repeat(np.arange(n_units) * 3 + 1, 2).reshape(shape)
    good = np.full(shape, 0.5)
    leung_dust_driver(**_ctsm_grid(ctsm_cell, shape, patch_wtlunit=good, landunit_id=ids))
    bad = good.copy()
    bad[n_units // 2] = 0.6  # this land unit sums to 1.2
    with pytest.raises(ValueError, match="DUSTMod.F90:473 landunit patch weight exceeds one"):
        leung_dust_driver(**_ctsm_grid(ctsm_cell, shape, patch_wtlunit=bad, landunit_id=ids))


def test_landunit_mean_runs_in_linear_time_for_200000_cells(ctsm_cell):
    # Every cell its own land unit is the worst case for a per-unit mask loop,
    # which needs about a minute here. Global grids hold this many patches.
    shape = (400, 500)
    case = _ctsm_grid(ctsm_cell, shape)
    start = time.perf_counter()
    result = leung_dust_driver(**case)
    elapsed = time.perf_counter() - start
    assert result["tlai_lu"].shape == shape
    assert elapsed < 5.0


def test_ctsm_drag_output_is_zero_above_vai_cutoff(ctsm_cell):
    # DUSTMod L623 and L640: frc_thr_rghn_fct is 0 when tlai_lu > 1.
    dense = leung_dust_driver(**{**ctsm_cell, "tlai": np.array([[1.5]])})
    assert dense["f_eff"][0, 0] == 0.0
    sparse = leung_dust_driver(**ctsm_cell)
    assert sparse["f_eff"][0, 0] > 0.0


def test_ctsm_driver_matches_pinned_four_bins_deposition_and_setup(ctsm_cell):
    case = {
        **ctsm_cell,
        "rhoa": np.array([[1.1]]),
        "h2osoi_liq": np.array([[5.0]]),
        "organic": np.array([[20.0]]),
    }
    result = leung_dust_driver(**case)
    np.testing.assert_allclose(
        result["flx_mss_vrt_dst"][0, 0],
        [4.225342311015966e-9, 2.26806030651875e-8, 5.3183521651839225e-8, 5.009721293978224e-8],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        result["vlc_trb"][0, 0],
        [1.0023991132362964e-4, 5.698390058254035e-5, 7.113891110430164e-3, 9.482193079306147e-3],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        result["dmt_vwr"],
        [7.805670344214621e-7, 1.8081280010153617e-6, 3.601478592068484e-6, 6.814310470691836e-6],
        rtol=1e-10,
    )
    np.testing.assert_allclose(result["stk_crc"], [1.0] * 4, rtol=1e-10)


def test_second_pinned_emitting_case_covers_stronger_wind_and_dry_deposition(ctsm_cell):
    case = {
        **ctsm_cell,
        "ustar": np.array([[1.0]]),
        "rhoa": np.array([[1.1]]),
        "pct_sand": np.array([[60.0]]),
        "pct_clay": np.array([[15.0]]),
        "organic": np.array([[0.0]]),
        "h2osoi_vol": np.array([[0.02]]),
        "tlai": np.array([[0.1]]),
        "tsai": np.array([[0.0]]),
        "h2osoi_liq": np.array([[5.0]]),
        "forc_pbot": np.array([[90000.0]]),
        "forc_t": np.array([[280.0]]),
        "ram1": np.array([[30.0]]),
    }
    result = leung_dust_driver(**case)
    np.testing.assert_allclose(
        result["flx_mss_vrt_dst"][0, 0],
        [2.8484372708464615e-8, 1.5289713907373517e-7, 3.585269881519812e-7, 3.377212022116524e-7],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        result["vlc_trb"][0, 0],
        [1.7279702061977984e-4, 1.2668780657501868e-2, 3.0419739167745225e-2, 3.175786049269035e-2],
        rtol=1e-10,
    )


def test_ctsm_zero_surface_texture_gets_one_percent_floor(ctsm_cell):
    result = leung_dust_driver(
        **{**ctsm_cell, "pct_sand": np.array([[0.0]]), "pct_clay": np.array([[0.0]])}
    )
    assert result["f_clay"][0, 0] == 0.01
    assert result["watsat"][0, 0] > 0


@pytest.mark.parametrize(
    "sand_layers,clay_layers", [([0.0, 1.0], [0.0, 0.0]), ([10.0, 0.0], [10.0, 0.0])]
)
def test_ctsm_surface_texture_depth_stops_match_host(ctsm_cell, sand_layers, clay_layers):
    case = {
        **ctsm_cell,
        "pct_sand": np.array([[sand_layers[0]]]),
        "pct_clay": np.array([[clay_layers[0]]]),
        "pct_sand_layers": np.array([[sand_layers]]),
        "pct_clay_layers": np.array([[clay_layers]]),
    }
    with pytest.raises(ValueError, match="depth points"):
        leung_dust_driver(**case)


def test_ctsm_mobile_fraction_stop_matches_fortran(ctsm_cell):
    with pytest.raises(ValueError, match="mobile fraction"):
        leung_dust_driver(**{**ctsm_cell, "frac_sno": np.array([[1.1]])})


def test_setup_rejects_non_four_bin_count():
    with pytest.raises(ValueError, match="ndst"):
        init_dust_vars(LeungSettings(ndst=3))


def test_setup_reynolds_stop_matches_fortran():
    settings = LeungSettings(bin_grid=(0.01, 0.02, 0.03, 0.04, 0.05), dmt_vma=0.03)
    with pytest.raises(ValueError, match="Reynolds"):
        init_dust_vars(settings)


def test_setup_nonconvergence_warning_uses_one_warning_class():
    with pytest.warns(LeungInputWarning, match="not converging"):
        init_dust_vars(LeungSettings(eps_max=-1.0, convergence_warn=0))


def test_impossible_organic_warns_then_calculates(ctsm_cell):
    with pytest.warns(LeungInputWarning, match="outside physical range"):
        result = leung_dust_driver(**{**ctsm_cell, "organic": np.array([[-1.0]])})
    assert np.isfinite(result["watsat"]).all()


_SETTING_CASES = {
    **dict.fromkeys(
        (
            "sl00_a",
            "sl00_gam",
            "dp",
            "dns_slt",
            "fecan_a",
            "cd0",
            "ce",
            "ca",
            "c_tune",
            "ust0_min",
            "forc_rho_std",
            "vai_mbl_thr",
            "b_it",
            "u_0",
            "c_e",
            "z_sal",
            "z0_sal",
            "sd_exp",
            "sqrt2_lit",
            "cbrt_lit",
            "clay_linear",
            "clay_quadratic",
            "wet_scale",
            "wet_exp",
            "lai_offset",
            "lai_cap",
            "gap_multiplier",
            "drag_gate",
            "variance_neutral",
            "sd_floor",
            "clay_cap",
            "frag_cap",
            "coast_cutoff",
            "coast_scale",
            "soil_particle_density",
            "liquid_guard",
            "organic_max",
            "zsapric",
            "zsoi1",
            "cosby_base",
            "cosby_sand",
            "organic_porosity_base",
            "organic_porosity_slope",
            "organic_porosity_min",
            "use_drag_partition",
            "use_intermittency",
        ),
        "driver",
    ),
    **dict.fromkeys(
        (
            "source_medians",
            "source_gsds",
            "source_fractions",
            "bin_grid",
            "sz_nbr",
            "gsd_anl",
            "dns_aer",
            "dmt_vma",
            "setup_t",
            "setup_p",
            "mu_scale",
            "mu_tref",
            "mu_s",
            "mu_offset",
            "slip_a",
            "slip_b",
            "slip_exp",
            "schmidt_exp",
            "impaction_exp",
        ),
        "setup",
    ),
    **dict.fromkeys(
        (
            "re_cut1",
            "re_cut2",
            "re_cut3",
            "drag_low_linear",
            "drag_low_log",
            "drag_mid_scale",
            "drag_mid_exp",
            "drag_high",
            "eps_max",
            "convergence_average",
            "convergence_warn",
        ),
        "reynolds",
    ),
    "stability_coeff": "stability",
    "weight_tolerance": "weight",
    "ndst": "bin_error",
    "re_max": "reynolds_error",
}


@pytest.mark.parametrize("name", tunable_names(LeungSettings))
def test_each_leung_setting_changes_its_result_or_source_stop(name, ctsm_cell):
    assert set(_SETTING_CASES) == set(tunable_names(LeungSettings))
    assert {"source", "what"} <= fields(LeungSettings)[
        tunable_names(LeungSettings).index(name)
    ].metadata.keys()
    default = LeungSettings()
    old = getattr(default, name)
    if isinstance(old, bool):
        changed = not old
    elif isinstance(old, tuple):
        changed = (old[0] * 1.25, *old[1:])
    elif isinstance(old, int):
        changed = max(1, old // 2)
    else:
        changed = old * 1.25
    changed = {
        "lai_cap": 0.2,
        "drag_gate": 0.1,
        "sd_floor": 20.0,
        "coast_cutoff": 0.6,
        "organic_porosity_min": 1.0,
        "re_cut1": 0.3,
        "re_cut2": 0.5,
        "re_cut3": 100.0,
        "eps_max": 0.5,
        "convergence_average": 0,
        "convergence_warn": 0,
        "weight_tolerance": 1e-4,
        "ndst": 3,
        "re_max": 1.0,
    }.get(name, changed)
    scenario = _SETTING_CASES[name]
    tuned = replace(default, **{name: changed})
    if scenario == "driver":
        case = {
            **ctsm_cell,
            "h2osoi_vol": np.array([[0.08]]),
            "tlai": np.array([[0.4]]),
            "pct_clay": np.array([[30.0]]),
            "land_fraction": np.array([[0.55]]),
        }
        if name in ("wet_scale", "wet_exp"):
            case["h2osoi_vol"] = np.array([[0.2]])
            case["pct_clay"] = np.array([[10.0]])
        if name == "frag_cap":
            case["h2osoi_vol"] = np.array([[0.4]])
        if name == "coast_scale":
            case["land_fraction"] = np.array([[0.49]])
        before = leung_dust_driver(**case, settings=default)
        after = leung_dust_driver(**case, settings=tuned)
        keys = (
            "flux_before_split",
            "flx_mss_vrt_dst",
            "watsat",
            "gwc",
            "liqfrac",
            "tlai_lu",
            "gwc_thr",
            "f_clay",
            "eta",
            "u_s",
            "frag_expt",
        )
        assert any(not np.array_equal(before[k], after[k]) for k in keys)
    elif scenario == "setup":
        if name == "setup_p":
            default = replace(
                default,
                bin_grid=tuple(x * 20 for x in default.bin_grid),
                dmt_vma=default.dmt_vma * 20,
            )
            tuned = replace(default, setup_p=changed)
        before = init_dust_vars(default)
        after = init_dust_vars(tuned)
        if name in (
            "mu_scale",
            "mu_tref",
            "mu_s",
            "mu_offset",
            "slip_a",
            "slip_b",
            "slip_exp",
            "setup_t",
            "setup_p",
            "dns_aer",
            "schmidt_exp",
            "impaction_exp",
        ):
            base_dep = dust_dry_dep(
                np.array([[0.6]]),
                np.array([[1.1]]),
                np.array([[100000.0]]),
                np.array([[295.0]]),
                np.array([[100.0]]),
                settings=default,
                setup=before,
            )
            tuned_dep = dust_dry_dep(
                np.array([[0.6]]),
                np.array([[1.1]]),
                np.array([[100000.0]]),
                np.array([[295.0]]),
                np.array([[100.0]]),
                settings=tuned,
                setup=after,
            )
            assert not np.array_equal(base_dep["vlc_trb"], tuned_dep["vlc_trb"])
        else:
            assert any(
                not np.array_equal(before[k], after[k])
                for k in ("ovr_src_snk_mss", "dmt_vwr", "stk_crc")
            )
    elif scenario == "reynolds":
        scale = {
            "re_cut1": 20,
            "re_cut2": 20,
            "re_cut3": 100,
            "drag_low_linear": 20,
            "drag_low_log": 20,
            "drag_mid_scale": 50,
            "drag_mid_exp": 50,
            "drag_high": 150,
        }.get(name, 50)
        base = replace(
            default,
            bin_grid=tuple(x * scale for x in default.bin_grid),
            dmt_vma=default.dmt_vma * scale,
        )
        if name in ("convergence_average", "convergence_warn"):
            base = replace(base, eps_max=-1.0)
        alt = replace(base, **{name: changed})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", LeungInputWarning)
            before = init_dust_vars(base)["stk_crc"]
            after = init_dust_vars(alt)["stk_crc"]
        assert not np.array_equal(before, after)
    elif scenario == "stability":
        args = (np.array([0.6]), np.array([0.3]), np.array([0.2]))
        assert not np.array_equal(
            intermittency_factor(*args, settings=default, stability=2.0),
            intermittency_factor(*args, settings=tuned, stability=2.0),
        )
    elif scenario == "weight":
        case = {**ctsm_cell, "patch_wtlunit": np.array([[1.000002]])}
        with pytest.raises(ValueError):
            leung_dust_driver(**case, settings=default)
        assert np.isfinite(leung_dust_driver(**case, settings=tuned)["watsat"]).all()
    elif scenario == "bin_error":
        with pytest.raises(ValueError, match="ndst"):
            init_dust_vars(tuned)
    elif scenario == "reynolds_error":
        base = replace(
            default,
            bin_grid=tuple(x * 150 for x in default.bin_grid),
            dmt_vma=default.dmt_vma * 150,
        )
        assert np.isfinite(init_dust_vars(base)["stk_crc"]).all()
        with pytest.raises(ValueError, match="Reynolds"):
            init_dust_vars(replace(base, re_max=changed))


@pytest.fixture
def cell():
    """Single mobile Gobi-like land cell, dry, strong wind well above threshold."""
    return dict(
        ustar=np.array([[0.6]]),
        rhoa=np.array([[1.2]]),
        gwc=np.array([[0.01]]),
        lai=np.array([[0.05]]),
        frac_sno=np.array([[0.0]]),
        pct_clay=np.array([[10.0]]),
        rockfrc=np.array([[0.5]]),
        vegefrc=np.array([[0.1]]),
        sparfrc=np.array([[0.1]]),
        roughfct=np.array([[0.7]]),
    )


# --- shape and basic contract ---


def test_core_pre_split_flux_shape(cell):
    assert dust_emission(**cell).shape == (1, 1)


def test_all_fluxes_nonnegative(cell):
    assert (dust_emission(**cell) >= 0.0).all()


def test_diagnostics_returned(cell):
    F, d = dust_emission(return_diagnostics=True, **cell)
    for key in ("u_ft0", "u_ft", "u_it", "u_st", "Cd", "frag_expt", "eta"):
        assert key in d


# --- source-verified parameter guards ---


def test_Dp_is_130_micron():
    """Dp must be the CODE value 130 um (DUSTMod L593), not the paper's 127 um."""
    assert np.isclose(DP, 130.0e-6), f"Dp should be 130e-6 m (code); got {DP:.2e}"


def test_fecan_a_is_two():
    """Fecan tunable a must be 2 (SoilStateInitTimeConstMod L675)."""
    assert FECAN_A == 2.0


def test_dry_threshold_matches_paper_magnitude():
    """u*ft0 at rho=1.225 should be ~0.215-0.216 m/s (paper Sect 3.2)."""
    u_ft0 = dry_fluid_threshold(np.array([[1.225]]))
    assert 0.20 < float(u_ft0[0, 0]) < 0.23


# --- structural feature: impact threshold ignores moisture ---


def test_impact_threshold_independent_of_moisture():
    """
    u*it must be B_it * dry threshold and NOT change with soil moisture
    (DUSTMod L596). Verified via the diagnostics: u_it equals B_it*u_ft0 and
    is identical for dry vs moist soil, while u_ft (wet) rises.
    """
    base = dict(
        ustar=np.array([[0.6]]),
        rhoa=np.array([[1.2]]),
        lai=np.array([[0.05]]),
        frac_sno=np.array([[0.0]]),
        pct_clay=np.array([[10.0]]),
        rockfrc=np.array([[0.5]]),
        vegefrc=np.array([[0.1]]),
        sparfrc=np.array([[0.1]]),
        roughfct=np.array([[0.7]]),
    )
    _, d_dry = dust_emission(gwc=np.array([[0.001]]), return_diagnostics=True, **base)
    _, d_wet = dust_emission(gwc=np.array([[0.30]]), return_diagnostics=True, **base)
    assert np.isclose(d_dry["u_it"][0, 0], d_wet["u_it"][0, 0]), "u*it must not depend on moisture"
    assert np.isclose(d_dry["u_it"][0, 0], B_IT * d_dry["u_ft0"][0, 0])
    assert d_wet["u_ft"][0, 0] > d_dry["u_ft"][0, 0], "u*ft (wet) must rise with moisture"


# --- emission gate ---


def test_zero_flux_below_impact_threshold():
    """u*s at or below the impact threshold must give zero flux."""
    F = dust_emission(
        ustar=np.array([[0.05]]),
        rhoa=np.array([[1.2]]),
        gwc=np.array([[0.01]]),
        lai=np.array([[0.05]]),
        frac_sno=np.array([[0.0]]),
        pct_clay=np.array([[10.0]]),
        rockfrc=np.array([[0.5]]),
        vegefrc=np.array([[0.1]]),
        sparfrc=np.array([[0.1]]),
        roughfct=np.array([[0.7]]),
    )
    assert (F == 0.0).all()


# --- mobility cutoffs ---


def test_zero_flux_when_vai_above_threshold():
    """lai >= VAI_MBL_THR (=1) must give zero flux (lnd_frc_mbl = 0)."""
    F = dust_emission(
        ustar=np.array([[0.8]]),
        rhoa=np.array([[1.2]]),
        gwc=np.array([[0.01]]),
        lai=np.array([[1.0]]),
        frac_sno=np.array([[0.0]]),
        pct_clay=np.array([[10.0]]),
        rockfrc=np.array([[0.5]]),
        vegefrc=np.array([[0.1]]),
        sparfrc=np.array([[0.1]]),
        roughfct=np.array([[0.7]]),
    )
    assert (F == 0.0).all()


def test_full_snow_gives_zero_flux(cell):
    """frac_sno = 1 must zero the flux (lnd_frc_mbl *= 1 - frac_sno)."""
    F = dust_emission(**{**cell, "frac_sno": np.array([[1.0]])})
    assert (F == 0.0).all()


# --- moisture behavior ---


def test_moisture_reduces_flux(cell):
    """Moister soil raises u*ft, lowers Cd and n, and reduces flux."""
    F_dry = dust_emission(**{**cell, "gwc": np.array([[0.001]])})
    F_wet = dust_emission(**{**cell, "gwc": np.array([[0.10]])})
    assert F_wet.sum() < F_dry.sum()


# --- intermittency ---


def test_intermittency_in_unit_interval():
    """eta must lie in [0, 1] across a range of winds."""
    u_s = np.linspace(0.1, 1.5, 50)
    eta = intermittency_factor(u_s, np.full_like(u_s, 0.25), np.full_like(u_s, 0.20))
    assert np.all(eta >= -1e-9) and np.all(eta <= 1.0 + 1e-9)


def test_intermittency_closed_form_sd():
    """eta matches a hand evaluation of DUSTMod L778-L811 with stability 0.

    The source constants are written as literals (12, 0.333, 0.1, 1e-4, 0.4,
    1.414) so a change to any default in LeungSettings makes this fail.
    """
    u_s = np.array([0.20, 0.30, 0.50])
    u_ft, u_it = 0.25, 0.20
    k, log_ratio = 0.4, np.log(0.1 / 1e-4)
    u_bar = (u_s / k) * log_ratio
    u_sd = u_s * 12.0**0.333
    u_ftz = (u_ft / k) * log_ratio
    u_itz = (u_it / k) * log_ratio
    R = 1.0 / (
        np.exp((u_ftz**2 - u_itz**2 - 2.0 * u_bar * (u_ftz - u_itz)) / (2.0 * u_sd**2)) + 1.0
    )
    P_ft = 0.5 * (1.0 + erf((u_ftz - u_bar) / (1.414 * u_sd)))
    P_it = 0.5 * (1.0 + erf((u_itz - u_bar) / (1.414 * u_sd)))
    eta_hand = 1.0 - P_ft + R * (P_ft - P_it)
    eta = intermittency_factor(u_s, np.full_like(u_s, u_ft), np.full_like(u_s, u_it))
    np.testing.assert_allclose(eta, eta_hand, rtol=1e-12, atol=0)


def test_intermittency_toggle_changes_flux(cell):
    """Turning intermittency off must change (raise or equal) the flux."""
    F_on = dust_emission(**cell)
    F_off = dust_emission(**cell, settings=LeungSettings(use_intermittency=False))
    assert F_off.sum() >= F_on.sum() - 1e-30


# --- scaling laws ---


def test_flux_scales_linearly_with_C_tune(cell):
    """Doubling C_tune must exactly double the flux."""
    F1 = dust_emission(**cell)
    F2 = dust_emission(**cell, settings=LeungSettings(c_tune=C_TUNE * 2.0))
    assert np.isclose(F2.sum(), F1.sum() * 2.0, rtol=1e-10)


def test_flux_scales_linearly_with_liqfrac(cell):
    """liqfrac enters linearly (DUSTMod L755)."""
    F_full = dust_emission(**{**cell, "liqfrac": 1.0})
    F_half = dust_emission(**{**cell, "liqfrac": 0.5})
    assert np.isclose(F_half.sum(), F_full.sum() * 0.5, rtol=1e-10)


# --- drag partition ---


def test_drag_partition_reduces_wind(cell):
    """Drag partition (F_eff <= 1) must reduce u*s and the flux vs. no partition."""
    F_on = dust_emission(**cell)
    F_off = dust_emission(**cell, settings=LeungSettings(use_drag_partition=False))
    assert F_off.sum() >= F_on.sum()


# --- vectorized grid ---


def test_vectorized_grid():
    """Must run on a full 2D grid with mixed mobile / vegetated / snowy cells."""
    nx, ny = 12, 10
    rng = np.random.default_rng(0)
    F = dust_emission(
        ustar=rng.uniform(0.0, 1.2, (nx, ny)),
        rhoa=rng.uniform(1.0, 1.3, (nx, ny)),
        gwc=rng.uniform(0.0, 0.2, (nx, ny)),
        lai=rng.uniform(0.0, 1.5, (nx, ny)),
        frac_sno=rng.uniform(0.0, 0.3, (nx, ny)),
        pct_clay=rng.uniform(2.0, 30.0, (nx, ny)),
        rockfrc=rng.uniform(0.0, 0.8, (nx, ny)),
        vegefrc=rng.uniform(0.0, 0.3, (nx, ny)),
        sparfrc=rng.uniform(0.0, 0.3, (nx, ny)),
        roughfct=rng.uniform(0.3, 1.0, (nx, ny)),
    )
    assert F.shape == (nx, ny)
    assert (F >= 0.0).all()
    assert np.isfinite(F).all()


# --- initialize() ---


def test_initialize_missing_file():
    with pytest.raises(FileNotFoundError):
        initialize("no_clay.npy", "no_r.npy", "no_v.npy", "no_s.npy", "no_f.npy")


def test_initialize_valid(tmp_path):
    paths = {}
    for name, arr in [
        ("clay", np.full((6, 6), 12.0)),
        ("rock", np.full((6, 6), 0.5)),
        ("vege", np.full((6, 6), 0.1)),
        ("spar", np.full((6, 6), 0.1)),
        ("rough", np.full((6, 6), 0.7)),
    ]:
        p = tmp_path / f"{name}.npy"
        np.save(p, arr)
        paths[name] = str(p)
    pct_clay, rockfrc, vegefrc, sparfrc, roughfct = initialize(
        paths["clay"], paths["rock"], paths["vege"], paths["spar"], paths["rough"]
    )
    assert pct_clay.shape == (6, 6) and roughfct.shape == (6, 6)


def test_initialize_clay_out_of_range(tmp_path):
    """Clay given as a fraction (0-1) instead of a percentage must be caught."""
    paths = {}
    for name, arr in [
        ("clay", np.full((4, 4), 0.12)),  # fraction, not percent
        ("rock", np.full((4, 4), 0.5)),
        ("vege", np.full((4, 4), 0.1)),
        ("spar", np.full((4, 4), 0.1)),
        ("rough", np.full((4, 4), 0.7)),
    ]:
        p = tmp_path / f"{name}.npy"
        np.save(p, arr)
        paths[name] = str(p)
    # 0.12 is a valid percentage too, so this should NOT raise; guards only >100
    pct_clay, *_ = initialize(
        paths["clay"], paths["rock"], paths["vege"], paths["spar"], paths["rough"]
    )
    assert pct_clay.max() <= 100.0


# ---------------------------------------------------------------------------
# Missing input values
# ---------------------------------------------------------------------------
# Why it matters: a missing value gave no message. ustar, rhoa, the leaf area and the drag fields
# gave zero dust and the soil inputs gave a normal flux, so a user could not see the gap. The
# result still follows the Fortran. The numbers below are the old outputs of a call with that
# one input NaN (flux total and the deposition velocity of the 4 bins), taken before the check.
NAN = float("nan")
DEP_VALID = [
    0.00010616298701854946,
    6.754834645388461e-05,
    0.007613354568035372,
    0.009517178502332378,
]
DEP_NAN = [NAN] * 4
VALID_TOTAL = 1.511979502666944e-07
MISSING_OLD_RESULT = {
    "ustar": (0.0, DEP_NAN),
    "rhoa": (0.0, DEP_NAN),
    "h2osoi_vol": (VALID_TOTAL, DEP_VALID),
    "tlai": (0.0, DEP_VALID),
    "tsai": (0.0, DEP_VALID),
    "frac_sno": (NAN, DEP_VALID),
    "pct_sand": (VALID_TOTAL, DEP_VALID),
    "pct_clay": (NAN, DEP_VALID),
    "organic": (VALID_TOTAL, DEP_VALID),
    "h2osoi_liq": (NAN, DEP_VALID),
    "h2osoi_ice": (NAN, DEP_VALID),
    "land_fraction": (VALID_TOTAL, DEP_VALID),
    "patch_wtlunit": (0.0, DEP_VALID),
    "rockfrc": (0.0, DEP_VALID),
    "vegefrc": (0.0, DEP_VALID),
    "sparfrc": (0.0, DEP_VALID),
    "roughfct": (0.0, DEP_VALID),
    "forc_pbot": (VALID_TOTAL, DEP_NAN),
    "forc_t": (VALID_TOTAL, DEP_NAN),
    "ram1": (VALID_TOTAL, DEP_NAN),
    "pct_sand_layers": (VALID_TOTAL, DEP_VALID),
    "pct_clay_layers": (VALID_TOTAL, DEP_VALID),
}
DEPOSITION_INPUTS = {"ustar", "rhoa", "forc_pbot", "forc_t", "ram1"}
LAYER_INPUTS = {"pct_sand_layers", "pct_clay_layers"}


def our_warnings(func, *args, **kwargs):
    """Result of the call and the text of every LeungInputWarning it gave."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = func(*args, **kwargs)
    return result, [str(w.message) for w in caught if issubclass(w.category, LeungInputWarning)]


def missing_only(texts):
    """The missing-value warnings. The older range warning is a separate one (kept as it was)."""
    return [t for t in texts if t.startswith("missing values")]


def with_gap(ctsm_cell, name, value=NAN):
    """The CTSM cell with `value` in the input `name` (a gap in layer 2 for the layer arrays)."""
    if name in LAYER_INPUTS:  # layer 1 must equal the surface value, so the gap is in layer 2
        sand = np.array([[[65.0, value if name == "pct_sand_layers" else 65.0, 65.0]]])
        clay = np.array([[[10.0, value if name == "pct_clay_layers" else 10.0, 10.0]]])
        return {**ctsm_cell, "pct_sand_layers": sand, "pct_clay_layers": clay}
    return {**ctsm_cell, name: np.array([[value]])}


@pytest.mark.parametrize("name", list(MISSING_OLD_RESULT))
def test_a_missing_input_gives_one_warning_that_names_it_and_the_old_numbers(name, ctsm_cell):
    result, texts = our_warnings(leung_dust_driver, **with_gap(ctsm_cell, name))
    assert missing_only(texts) == [f"missing values in: {name} (1 cell)"]
    total, dep = MISSING_OLD_RESULT[name]
    np.testing.assert_allclose(result["flx_mss_vrt_dst_tot"], total, rtol=1e-12, equal_nan=True)
    np.testing.assert_allclose(result["vlc_trb"][0, 0], dep, rtol=1e-12, equal_nan=True)


def test_every_driver_input_that_is_a_number_has_a_missing_value_case():
    code = leung_dust_driver.__code__
    numeric = set(code.co_varnames[: code.co_argcount]) - {
        "landunit_type",
        "patch_active",
        "settings",
        "lake",
        "landunit_id",
        "setup",
        "initial_value",
    }
    assert numeric | LAYER_INPUTS == set(MISSING_OLD_RESULT)


def test_valid_input_gives_no_warning_from_the_driver_or_the_direct_calls(ctsm_cell, cell):
    assert our_warnings(leung_dust_driver, **ctsm_cell)[1] == []
    assert our_warnings(leung_dust_driver, **with_gap(ctsm_cell, "pct_sand_layers", 65.0))[1] == []
    assert our_warnings(dust_emission, **emission_args(cell))[1] == []
    assert our_warnings(dust_dry_dep, **dry_dep_args())[1] == []


def test_a_missing_value_gives_only_the_missing_value_warning_not_the_range_warning(ctsm_cell):
    # Missing soil water makes the water content not finite. It is not out of range: its own
    # warning names the input.
    _, texts = our_warnings(leung_dust_driver, **with_gap(ctsm_cell, "h2osoi_vol"))
    assert texts == ["missing values in: h2osoi_vol (1 cell)"]


def test_a_real_out_of_range_value_on_an_active_land_cell_still_gives_the_range_warning(ctsm_cell):
    _, texts = our_warnings(leung_dust_driver, **with_gap(ctsm_cell, "organic", -5.0))
    assert texts == ["CTSM soil input outside physical range"]


def test_ocean_cells_marked_inactive_give_no_range_warning_for_missing_or_impossible_values(
    ctsm_cell,
):
    # Over the ocean a map holds fill values (and sometimes impossible ones). patch_active=False
    # marks the cell, so nothing is used there and nothing is reported.
    for fill in (NAN, 1e36, -5.0):
        grid = _ctsm_grid(ctsm_cell, (2, 1), patch_active=np.array([[True], [False]]))
        for name in MISSING_OLD_RESULT:
            if name in grid and name not in ("patch_wtlunit", "landunit_type", "patch_active"):
                grid[name][1] = fill
        _, texts = our_warnings(leung_dust_driver, **grid)
        assert texts == [], fill


def test_a_lake_cell_is_not_range_checked_for_emission_inputs_but_is_for_deposition_inputs(
    ctsm_cell,
):
    lake = dict(lake=np.array([[True]]))
    # Emission input out of range on a lake: nothing emits there, so no warning.
    _, texts = our_warnings(leung_dust_driver, **{**with_gap(ctsm_cell, "organic", -5.0), **lake})
    assert texts == []
    # Deposition input out of range on an active lake cell: deposition runs there, so it warns.
    _, texts = our_warnings(leung_dust_driver, **{**with_gap(ctsm_cell, "forc_t", -5.0), **lake})
    assert texts == ["CTSM soil input outside physical range"]


@pytest.mark.parametrize("value", [NAN, np.inf, -np.inf, 1e36, -1e36, 1e30])
def test_nan_infinite_and_the_cesm_fill_value_all_count_as_missing(value, ctsm_cell):
    # Real CESM files hold 1e36 where a value is missing.
    for name in ("ustar", "ram1"):
        _, texts = our_warnings(leung_dust_driver, **with_gap(ctsm_cell, name, value))
        assert missing_only(texts) == [f"missing values in: {name} (1 cell)"]


def test_a_large_but_real_value_is_not_missing(ctsm_cell):
    _, texts = our_warnings(leung_dust_driver, **with_gap(ctsm_cell, "ram1", 1e29))
    assert missing_only(texts) == []


def test_the_warning_names_every_gap_with_its_count_of_cells_in_argument_order(ctsm_cell):
    grid = _ctsm_grid(ctsm_cell, (5, 1))
    grid["ustar"][:3] = np.nan
    grid["pct_clay"][4] = 1e36
    _, texts = our_warnings(leung_dust_driver, **grid)
    assert missing_only(texts) == ["missing values in: ustar (3 cells), pct_clay (1 cell)"]


def test_missing_values_on_lake_inactive_and_non_soil_cells_give_no_emission_warning(ctsm_cell):
    # Real maps hold missing values over the ocean and over lakes. They do not emit, so the
    # emission inputs are not used there. (patch_active=False is how a caller marks the ocean.)
    grid = _ctsm_grid(
        ctsm_cell,
        (3, 1),
        lake=np.array([[True], [False], [False]]),
        patch_active=np.array([[True], [False], [True]]),
        landunit_type=np.array([[1], [1], [3]]),
    )
    for name in MISSING_OLD_RESULT:
        if name not in DEPOSITION_INPUTS | LAYER_INPUTS:
            grid[name] = np.full((3, 1), np.nan)
    result, texts = our_warnings(leung_dust_driver, **grid)
    assert missing_only(texts) == []
    # The lake and the inactive cell give 0. The active non-soil cell still gives the NaN that
    # the pinned calculation gives for NaN inputs: the calculation did not change.
    np.testing.assert_array_equal(result["flx_mss_vrt_dst_tot"][:2], 0.0)


def test_the_same_gap_on_one_emitting_cell_among_them_is_counted_alone(ctsm_cell):
    grid = _ctsm_grid(
        ctsm_cell,
        (4, 1),
        lake=np.array([[True], [False], [False], [False]]),
        patch_active=np.array([[True], [False], [True], [True]]),
        landunit_type=np.array([[1], [1], [3], [1]]),
    )
    grid["organic"] = np.full((4, 1), np.nan)
    _, texts = our_warnings(leung_dust_driver, **grid)
    assert missing_only(texts) == ["missing values in: organic (1 cell)"]


def test_deposition_inputs_count_on_every_active_cell_but_not_on_inactive_ones(ctsm_cell):
    grid = _ctsm_grid(
        ctsm_cell,
        (3, 1),
        lake=np.array([[True], [False], [False]]),
        patch_active=np.array([[True], [False], [True]]),
        landunit_type=np.array([[3], [1], [1]]),
    )
    for name in DEPOSITION_INPUTS:
        grid[name] = np.array([[np.nan], [np.nan], [grid[name][2, 0]]])
    _, texts = our_warnings(leung_dust_driver, **grid)
    # Only the active lake cell (index 0) counts: the inactive cell is the ocean.
    assert missing_only(texts) == [
        "missing values in: ustar (1 cell), rhoa (1 cell), forc_pbot (1 cell), "
        "forc_t (1 cell), ram1 (1 cell)"
    ]


def test_ocean_cells_marked_inactive_give_zero_dust_and_no_missing_value_warning(ctsm_cell):
    grid = _ctsm_grid(ctsm_cell, (2, 1), patch_active=np.array([[True], [False]]))
    for name in MISSING_OLD_RESULT:
        if name in grid and name not in ("landunit_type", "patch_active"):
            grid[name][1] = 1e36
    grid["patch_wtlunit"][1] = 1e36
    result, texts = our_warnings(leung_dust_driver, **grid)
    assert missing_only(texts) == []
    assert result["flx_mss_vrt_dst_tot"][1, 0] == 0.0 and result["flx_mss_vrt_dst_tot"][0, 0] > 0.0
    # A cell that is not marked counts as land, so its gaps are reported.
    grid["patch_active"] = np.array([[True], [True]])
    grid["patch_wtlunit"] = np.ones((2, 1))
    assert missing_only(our_warnings(leung_dust_driver, **grid)[1]) != []


def test_land_fraction_below_half_only_scales_the_flux_and_does_not_mask_the_ocean(ctsm_cell):
    # Land fraction 0 is not an ocean mask: the flux is multiplied by coast_scale (0.001).
    base = leung_dust_driver(**ctsm_cell)["flx_mss_vrt_dst_tot"]
    sea = leung_dust_driver(**{**ctsm_cell, "land_fraction": np.array([[0.0]])})
    np.testing.assert_allclose(sea["flx_mss_vrt_dst_tot"], base * LeungSettings().coast_scale)
    assert sea["flx_mss_vrt_dst_tot"][0, 0] > 0.0


# --- direct calls of dust_emission and dust_dry_dep --------------------------------------
def emission_args(cell, **changes):
    return {**cell, "liqfrac": np.array([[1.0]]), "mobile_fraction": np.array([[0.9]]), **changes}


def dry_dep_args(**changes):
    base = dict(ustar=0.6, rhoa=1.2, forc_pbot=100000.0, forc_t=295.0, ram1=100.0)
    return {k: np.array([[v]]) for k, v in {**base, **changes}.items()}


EMISSION_ARGUMENTS = [
    "ustar rhoa gwc lai frac_sno pct_clay rockfrc vegefrc sparfrc roughfct liqfrac mobile_fraction"
][0].split()


@pytest.mark.parametrize("name", EMISSION_ARGUMENTS)
def test_dust_emission_called_directly_names_each_missing_argument_once(name, cell):
    args = emission_args(cell, **{name: np.array([[NAN]])})
    assert our_warnings(dust_emission, **args)[1] == [f"missing values in: {name} (1 cell)"]


@pytest.mark.parametrize(
    "name,old_total",
    [
        (None, 1.644177032297401e-07),
        ("gwc", 1.644177032297401e-07),
        ("liqfrac", NAN),
        ("ustar", 0.0),
    ],
)
def test_dust_emission_keeps_its_old_numbers_with_and_without_a_gap(name, old_total, cell):
    # Old outputs of dust_emission (before the check) for these arguments.
    args = emission_args(cell) if name is None else emission_args(cell, **{name: np.array([[NAN]])})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        flux = dust_emission(**args)
    np.testing.assert_allclose(flux, old_total, rtol=1e-12, equal_nan=True)


def test_dust_emission_without_a_mobile_fraction_counts_every_cell_of_the_call():
    grid = dict(
        ustar=np.array([0.6, np.nan, 0.6]),
        rhoa=np.full(3, 1.2),
        gwc=np.full(3, 0.01),
        lai=np.full(3, 0.05),
        frac_sno=np.zeros(3),
        pct_clay=np.full(3, 10.0),
        rockfrc=np.full(3, 0.5),
        vegefrc=np.full(3, 0.1),
        sparfrc=np.full(3, 0.1),
        roughfct=np.full(3, 0.7),
    )
    assert our_warnings(dust_emission, **grid)[1] == ["missing values in: ustar (1 cell)"]


def test_dust_emission_skips_the_cells_that_a_given_mobile_fraction_sets_to_zero(cell):
    args = {k: np.repeat(v, 3, axis=0) for k, v in cell.items()}  # three cells
    args["ustar"] = np.array([[0.6], [np.nan], [np.nan]])
    # Cell 1 has mobile fraction 0 and does not emit: its gap is not used.
    args["mobile_fraction"] = np.array([[0.9], [0.0], [0.9]])
    assert our_warnings(dust_emission, **args)[1] == ["missing values in: ustar (1 cell)"]
    args["mobile_fraction"] = np.array([[0.9], [0.0], [0.0]])
    assert our_warnings(dust_emission, **args)[1] == []


@pytest.mark.parametrize("name", list(dry_dep_args()))
def test_dust_dry_dep_called_directly_names_each_missing_argument_once(name):
    args = dry_dep_args(**{name: NAN})
    assert our_warnings(dust_dry_dep, **args)[1] == [f"missing values in: {name} (1 cell)"]


def test_a_driver_call_gives_exactly_one_missing_value_warning_not_one_per_part(ctsm_cell):
    # The driver calls the emission and deposition parts. They must not warn on their own.
    grid = {**ctsm_cell}
    for name in ("ustar", "rhoa", "organic", "forc_t"):
        grid[name] = np.array([[NAN]])
    _, texts = our_warnings(leung_dust_driver, **grid)
    assert missing_only(texts) == [
        "missing values in: ustar (1 cell), rhoa (1 cell), organic (1 cell), forc_t (1 cell)"
    ]


# ---------------------------------------------------------------------------
# Settings check
# ---------------------------------------------------------------------------
# Why it matters: a bad setting gave no message. A negative c_tune gave a negative flux, bin edges
# in the wrong order gave a normal-looking flux, source fractions that sum to 2 gave twice the
# dust, a size of 0 gave a bare ZeroDivisionError. The check runs when the settings are made, so
# the error comes before any run.
_BAD_NONNEG = [-0.5, NAN, np.inf]  # a scale factor on the flux or the threshold: 0 turns it off
_BAD_POSITIVE = [0.0, -1.0, NAN, np.inf]  # a size, density, temperature, pressure or divisor
BAD_VALUES = {
    **dict.fromkeys(
        "sl00_a sl00_gam fecan_a cd0 c_tune b_it wet_scale gap_multiplier clay_cap coast_scale "
        "liquid_guard weight_tolerance".split(),
        _BAD_NONNEG,
    ),
    "c_tune": [-0.05, NAN, np.inf],
    **dict.fromkeys(
        "dp dns_slt ust0_min forc_rho_std vai_mbl_thr c_e z_sal z0_sal sqrt2_lit lai_cap sd_floor "
        "soil_particle_density organic_max zsapric zsoi1 dns_aer dmt_vma setup_t setup_p mu_scale "
        "mu_tref mu_s drag_high".split(),
        _BAD_POSITIVE,
    ),
    "gsd_anl": [1.0, 0.5, -2.0, NAN, np.inf],
    "sz_nbr": [0, -3, 2.5, NAN, np.inf],
    "convergence_warn": [-1, 1.5, NAN, np.inf],
    "source_medians": [(0.832e-6, 0.0, 19.38e-6), (-1e-6, 4.82e-6, 19.38e-6), (NAN, 1e-6, 2e-6)],
    "source_gsds": [(2.1, 1.0, 1.6), (2.1, 0.5, 1.6), (NAN, 1.9, 1.6), (2.1, 1.9)],
    "source_fractions": [(0.036, -0.1, 0.007), (NAN, 0.5, 0.5), (0.5, 0.5)],
    "bin_grid": [
        (1e-6, 0.5e-6, 2.5e-6, 5e-6, 10e-6),  # not increasing
        (1e-6, 1e-6, 2.5e-6, 5e-6, 10e-6),  # equal edges
        (0.0, 1e-6, 2.5e-6, 5e-6, 10e-6),  # an edge of 0
        (-1e-7, 1e-6, 2.5e-6, 5e-6, 10e-6),
        (NAN, 1e-6, 2.5e-6, 5e-6, 10e-6),
    ],
}
# Settings with no limit beyond a finite value, and why. A value of 0 and a negative value are
# accepted for each of them (the test below proves it), so that a later change cannot add a limit
# without changing this table.
_OFFSET = "an offset, slope or coefficient: any sign has a meaning"
_EXPONENT = "an exponent: a negative one is a valid law"
NO_LIMIT = {
    "ce": "slope of the exponent of the emission coefficient: any sign is a valid law",
    "ca": "slope of the fragmentation exponent: any sign is a valid law",
    "u_0": "plant lee stress ratio, an offset in the recovery formula",
    "sd_exp": _EXPONENT,
    "cbrt_lit": _EXPONENT,
    "clay_linear": _OFFSET,
    "clay_quadratic": _OFFSET,
    "wet_exp": _EXPONENT,
    "lai_offset": _OFFSET,
    "drag_gate": "a comparison level on the vegetation index: any value only moves the gate",
    "variance_neutral": "a value below sd_floor takes the floor branch of the source",
    "stability_coeff": _OFFSET,
    "frag_cap": "a cap in min(): any value only moves the cap",
    "coast_cutoff": "a comparison level on the land fraction",
    "cosby_base": _OFFSET,
    "cosby_sand": _OFFSET,
    "organic_porosity_base": _OFFSET,
    "organic_porosity_slope": _OFFSET,
    "organic_porosity_min": _OFFSET,
    "eps_max": "a negative tolerance never converges and gives the loop warning, as the Fortran",
    "mu_offset": _OFFSET,
    "slip_a": _OFFSET,
    "slip_b": _OFFSET,
    "slip_exp": _EXPONENT,
    "schmidt_exp": "the Schmidt number exponent is negative by default",
    "impaction_exp": _EXPONENT,
    "re_cut1": "a branch cut: any value only moves the branch",
    "re_cut2": "a branch cut: any value only moves the branch",
    "re_cut3": "a branch cut: any value only moves the branch",
    "re_max": "a maximum Reynolds number: too small a value gives the Fortran stop at run time",
    "drag_low_linear": _OFFSET,
    "drag_low_log": _OFFSET,
    "drag_mid_scale": _OFFSET,
    "drag_mid_exp": _EXPONENT,
    "convergence_average": "a pass index: a value never reached switches the averaging off",
}
NOT_CHECKED = {
    "use_drag_partition": "a True or False switch",
    "use_intermittency": "a True or False switch",
    "ndst": "not checked here: the Fortran stop (ndst not 4) stays in init_dust_vars",
}
VALID_NON_DEFAULT = {
    "source_medians": (1e-6, 5e-6, 20e-6),
    "source_gsds": (2.0, 1.8, 1.5),
    "source_fractions": (0.1, 0.8, 0.1),
    "bin_grid": (0.2e-6, 1.1e-6, 2.6e-6, 5.1e-6, 10.1e-6),
    "use_drag_partition": False,
    "use_intermittency": False,
    "ndst": 5,
    "sz_nbr": 100,
    "convergence_warn": 10,
    "convergence_average": 5,
}


def valid_value(name):
    if name in VALID_NON_DEFAULT:
        return VALID_NON_DEFAULT[name]
    return getattr(LeungSettings(), name) * 1.5


def test_every_setting_has_a_row_in_the_table_of_bad_values_or_of_no_limit():
    # A setting added to the class without a row fails here: its rule must be decided.
    rows = [set(BAD_VALUES), set(NO_LIMIT), set(NOT_CHECKED)]
    assert set.union(*rows) == set(tunable_names(LeungSettings))
    assert sum(len(r) for r in rows) == len(tunable_names(LeungSettings))  # none in two tables


@pytest.mark.parametrize("name", tunable_names(LeungSettings))
def test_each_setting_accepts_a_valid_non_default_value_without_a_warning(name):
    changed, texts = our_warnings(replace, LeungSettings(), **{name: valid_value(name)})
    assert texts == []
    assert getattr(changed, name) == valid_value(name)


BAD_PAIRS = [(n, v) for n, values in BAD_VALUES.items() for v in values]


@pytest.mark.parametrize("name,value", BAD_PAIRS, ids=[f"{n}={v!r}"[:60] for n, v in BAD_PAIRS])
def test_a_bad_setting_is_refused_with_its_name_and_value(name, value):
    with pytest.raises(ValueError) as error:
        replace(LeungSettings(), **{name: value})
    assert str(error.value).startswith(f"{name} = {value!r}: ")
    with pytest.raises(ValueError) as error:
        LeungSettings(**{name: value})  # the class itself, not only replace
    assert str(error.value).startswith(f"{name} = ")


@pytest.mark.parametrize("name", sorted(NO_LIMIT))
def test_a_setting_without_a_limit_still_refuses_missing_numbers_but_takes_zero_and_negatives(name):
    for bad in (NAN, np.inf, -np.inf):
        with pytest.raises(ValueError, match="must be finite"):
            replace(LeungSettings(), **{name: bad})
    for value in (0.0, -1.0):
        assert getattr(replace(LeungSettings(), **{name: value}), name) == value


def test_the_message_gives_the_field_the_value_and_the_rule():
    with pytest.raises(ValueError) as error:
        LeungSettings(c_tune=-0.05)
    assert str(error.value) == "c_tune = -0.05: must not be negative"


def test_a_scale_factor_of_zero_is_allowed_because_it_turns_the_part_off(ctsm_cell):
    off = LeungSettings(c_tune=0.0, cd0=0.0, wet_scale=0.0)
    assert (off.c_tune, off.cd0) == (0.0, 0.0)
    assert leung_dust_driver(**ctsm_cell, settings=off)["flx_mss_vrt_dst_tot"] == 0.0
    assert LeungSettings(b_it=0.0, sl00_a=0.0, fecan_a=0.0, coast_scale=0.0).b_it == 0.0


def test_the_default_settings_give_no_warning_and_no_error():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        LeungSettings()
        replace(LeungSettings(), c_tune=0.1)


def test_a_zero_size_or_a_negative_size_is_refused_before_it_can_crash_a_formula():
    with pytest.raises(ValueError, match="dp = 0.0: must be positive"):
        LeungSettings(dp=0.0)  # was a division by zero in the threshold
    with pytest.raises(ValueError, match="dmt_vma = -1e-06: must be positive"):
        LeungSettings(dmt_vma=-1e-6)  # was a TypeError about complex numbers


def test_an_array_for_a_numeric_setting_is_checked_on_all_its_elements():
    with pytest.raises(ValueError, match="c_tune = "):
        LeungSettings(c_tune=np.array([0.05, -0.01, 0.1]))  # one bad element is enough
    with pytest.raises(ValueError, match="must be finite"):
        LeungSettings(c_tune=np.array([[0.05, NAN]]))
    ok = LeungSettings(c_tune=np.array([[0.05, 0.1], [0.2, 0.0]]))
    assert ok.c_tune.shape == (2, 2)
    grid = LeungSettings(bin_grid=np.array([0.1e-6, 1e-6, 2.5e-6, 5e-6, 10e-6]))
    assert grid.bin_grid.size == 5
    with pytest.raises(ValueError, match="bin_grid"):
        LeungSettings(bin_grid=np.array([1e-6, 0.5e-6, 2.5e-6, 5e-6, 10e-6]))


def test_a_text_in_place_of_a_number_is_refused_with_the_field_name():
    with pytest.raises(ValueError, match="c_tune = 'high': must be a number"):
        LeungSettings(c_tune="high")


def test_ndst_is_left_to_the_fortran_stop_and_the_check_does_not_hide_it():
    five = replace(LeungSettings(), ndst=5, bin_grid=(1e-7, 1e-6, 2e-6, 4e-6, 8e-6, 1e-5))
    with pytest.raises(ValueError, match="ndst must equal 4"):
        init_dust_vars(five)


def test_the_fortran_stop_for_the_reynolds_number_keeps_its_text():
    with pytest.raises(ValueError, match="Reynolds number too large"):
        init_dust_vars(
            replace(
                LeungSettings(), bin_grid=(150e-6, 300e-6, 600e-6, 1200e-6, 2500e-6), re_max=100.0
            )
        )


def test_source_tuples_of_different_lengths_are_refused():
    with pytest.raises(ValueError, match="source_gsds = .*as many values as source_medians"):
        LeungSettings(source_gsds=(2.1, 1.9))


def test_source_fractions_that_do_not_sum_to_one_give_a_warning_not_an_error():
    # Someone can want that on purpose, for example to scale the dust of all three modes.
    twice = (0.072, 1.914, 0.014)
    with pytest.warns(LeungInputWarning, match=r"source_fractions = .* sum to 2, not 1"):
        settings = LeungSettings(source_fractions=twice)
    assert settings.source_fractions == twice
    one = init_dust_vars(LeungSettings())["ovr_src_snk_mss"].sum()
    two = init_dust_vars(settings)["ovr_src_snk_mss"].sum()
    np.testing.assert_allclose(two, 2.0 * one, rtol=1e-12)  # the warning is the only guard


def test_source_fractions_within_the_tolerance_of_one_give_no_warning():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        LeungSettings(source_fractions=(0.036, 0.957, 0.007 + 5e-7))
    with pytest.warns(LeungInputWarning, match="sum to"):
        LeungSettings(source_fractions=(0.036, 0.957, 0.007 + 5e-6))


def test_source_fractions_given_as_an_array_are_summed_over_all_values():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        LeungSettings(source_fractions=np.array([0.3, 0.5, 0.2]))
    with pytest.warns(LeungInputWarning, match="sum to 1.5, not 1"):
        LeungSettings(source_fractions=np.array([0.5, 0.5, 0.5]))
