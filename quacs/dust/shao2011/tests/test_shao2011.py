"""Tests for quacs.dust.shao2011."""

import warnings
from dataclasses import replace

import numpy as np
import pytest

import quacs.dust.shao2011.shao2011 as shao
from quacs.dust.shao2011.shao2011 import (
    C_WHITE,
    CC2ISL,
    CYS_DEFAULT,
    DBIN,
    F_SHAO,
    GAMMA_SHAO,
    GRAV,
    IMAX,
    N_BINS,
    N_SOIL,
    NOAH_DRYSMC,
    PHL,
    RHOP_DEFAULT,
    RHOS,
    RUC_DRYSMC,
    SOIL_CLASS_NAMES,
    SOIL_PSD_F,
    SOIL_PSD_M,
    WR_THR,
    Shao2011Settings,
    ShaoDustWarning,
    _flux_and_diagnostics,
    dust_emission_shao2011,
    initialize,
    moisture_correction_fecan,
    psd_create,
    roughness_correction_raupach,
    saltation_flux_white,
    threshold_velocity_shao_lu,
    tunable_names,
    uoc_dust_driver,
)

# ===========================================================================
# Pytest test suite
# Run with: pytest dust_shao2011.py -v
# ===========================================================================


@pytest.fixture(scope="module")
def psd():
    return initialize()


@pytest.fixture()
def single_cell():
    """Single active sandy cell, dry soil, strong wind, sparse cover."""
    soil = np.zeros((1, 1, N_SOIL))
    soil[0, 0, 0] = 1.0  # 100% sand
    return dict(
        ustar=np.array([[0.8]]),
        gwet=np.array([[0.02]]),
        cf=np.array([[5.0]]),
        erod=np.array([[[0.5, 0.0, 0.0]]]),
        soil_frac=soil,
        rhoa=np.array([[1.225]]),
    )


def test_explicit_default_settings_equal_implicit_defaults(single_cell, psd):
    np.testing.assert_array_equal(
        dust_emission_shao2011(**single_cell, psd=psd),
        dust_emission_shao2011(**single_cell, psd=psd, settings=Shao2011Settings()),
    )


def _scale(value):
    return value * 1.2


def _scale_first(value):
    return (value[0] * 1.2, *value[1:])


def _scale_first_texture(value):
    changed = list(value)
    first = list(changed[0])
    first[0] = (first[0][0] * 1.2, *first[0][1:])
    changed[0] = tuple(first)
    return tuple(changed)


# One entry per setting. A setting without an entry fails the test below.
SHAO_SETTING_CHANGES = {
    "c_y": _scale,
    "rhos": _scale,
    "phl": _scale,
    "rhop": _scale,
    "f_shao": _scale,
    "gamma_shao": _scale,
    "c_white": _scale,
    "c_lambda": _scale,
    "raup_sig": _scale,
    "raup_m": _scale,
    "raup_beta": _scale,
    "cover_cap": lambda value: 0.9,
    "imax": lambda value: value + 10,
    "jmax": lambda value: value - 1,
    "dref": _scale,
    "phi_up": _scale,
    "phi_lo": _scale,
    "dcut": _scale,
    "dbin": lambda value: (3.0, *value[1:]),
    "wr_thr": _scale_first,
    "noah_drysmc": _scale_first,
    "ruc_drysmc": _scale_first,
    "fecan_a": _scale_first,
    "fecan_b": _scale_first,
    "soil_psd_m": _scale_first_texture,
    "soil_psd_f": _scale_first_texture,
    "ghl_power": _scale,
    "sigma_scale": _scale,
    "sigma_slope": _scale,
    "impact_angle": _scale,
    "impact_wind": _scale,
    "impact_cubic": _scale,
}


def _shao_case(single_cell):
    return {**single_cell, "ustar": np.array([[1.5]]), "gwet": np.array([[0.08]])}


def _shao_outputs(settings, single_cell):
    case = _shao_case(single_cell)
    psd_value = initialize(settings=settings)
    result = [
        psd_value["dm"].ravel(),
        psd_value["dpsd_m"].ravel(),
        psd_value["dpsd_f"].ravel(),
        psd_value["bin_hi"].ravel(),
        np.array([psd_value["idst"]]),
        roughness_correction_raupach(np.array([[0.97]]), settings).ravel(),
    ]
    for sf in (2, 3, 0):
        for imod in (1, 2, 3):
            result.append(
                dust_emission_shao2011(
                    **case, psd=psd_value, sf_surface_physics=sf, imod=imod, settings=settings
                ).ravel()
            )
    return np.concatenate(result)


@pytest.mark.parametrize("name", tunable_names(Shao2011Settings))
def test_each_setting_reaches_an_output_so_tuning_it_is_never_silently_ignored(name, single_cell):
    base = Shao2011Settings()
    changed = SHAO_SETTING_CHANGES[name](getattr(base, name))
    assert not np.array_equal(
        _shao_outputs(replace(base, **{name: changed}), single_cell),
        _shao_outputs(base, single_cell),
        equal_nan=True,
    ), name


def test_every_setting_case_names_a_real_setting():
    assert set(SHAO_SETTING_CHANGES) <= set(tunable_names(Shao2011Settings))


def test_particle_density_enters_the_imod_1_impact_mass_not_only_the_threshold(single_cell):
    """rhop feeds the dry threshold and the imod 1 impact mass; the mass use must read the setting."""
    case = _shao_case(single_cell)
    base, k = Shao2011Settings(), 1.5
    # Scaling f_shao by 1/k and gamma_shao by k keeps the dry threshold fixed,
    # so any change in the flux comes from the impact mass alone.
    tuned = replace(
        base, rhop=base.rhop * k, f_shao=base.f_shao / k, gamma_shao=base.gamma_shao * k
    )
    same = dust_emission_shao2011(**case, psd=initialize(), imod=3)
    other = dust_emission_shao2011(**case, psd=initialize(settings=tuned), imod=3, settings=tuned)
    np.testing.assert_allclose(other, same, rtol=1e-12)
    flux = dust_emission_shao2011(**case, psd=initialize(), imod=1)
    tuned_flux = dust_emission_shao2011(
        **case, psd=initialize(settings=tuned), imod=1, settings=tuned
    )
    assert (np.abs(tuned_flux - flux) / flux > 0.05).all()


def test_default_numbers_are_pinned_so_a_default_drift_fails(single_cell):
    """Defaults are the WRF values; a 1e-6 drift in any of them must show here."""
    case = _shao_case(single_cell)
    psd_value = initialize()
    pinned = {
        (2, 1): [
            4.234159230439125e-42,
            3.352466798610835e-29,
            1.8703373691383983e-21,
            6.486076524558259e-13,
            8.690375871877219e-09,
        ],
        (2, 2): [
            7.126368070190844e-42,
            5.642421800825247e-29,
            3.1479006297385527e-21,
            1.0916492774560268e-12,
            1.4626473347078134e-08,
        ],
        (2, 3): [
            8.440700452201393e-31,
            8.3896846270819615e-22,
            2.0257825992349548e-16,
            1.6121605750476955e-10,
            1.0828906547166185e-07,
        ],
        (3, 1): [
            4.185461638344465e-42,
            3.313909660868826e-29,
            1.8488263863612456e-21,
            6.411479351495657e-13,
            8.590426777777124e-09,
        ],
        (3, 2): [
            7.044406824401188e-42,
            5.577527605702098e-29,
            3.11169623295548e-21,
            1.0790940833004048e-12,
            1.445825245738676e-08,
        ],
        (3, 3): [
            8.34359794178124e-31,
            8.2931690068989745e-22,
            2.00247783003184e-16,
            1.5936141475415867e-10,
            1.0704329917917265e-07,
        ],
    }
    for (sf, imod), expected in pinned.items():
        flux = dust_emission_shao2011(
            **case, psd=psd_value, sf_surface_physics=sf, imod=imod
        ).ravel()
        assert flux.min() > 0
        np.testing.assert_allclose(flux, expected, rtol=1e-9, atol=0, err_msg=str((sf, imod)))


# --- source-pinned constants ---


def test_constants_pinned_to_source():
    assert CYS_DEFAULT == 1.0e-5
    assert RHOS == 1000.0
    assert PHL == 30000.0
    assert RHOP_DEFAULT == 2650.0
    assert F_SHAO == 0.0123
    assert GAMMA_SHAO == 1.65e-4
    assert C_WHITE == 2.3


def test_bin_cut_diameters():
    assert np.allclose(DBIN, [2.0, 3.6, 6.0, 12.0, 20.0])


def test_soil_tables_complete():
    assert len(SOIL_PSD_M) == N_SOIL
    assert len(SOIL_PSD_F) == N_SOIL
    for name in SOIL_CLASS_NAMES:
        assert name in SOIL_PSD_M and name in SOIL_PSD_F


# --- PSD construction ---


def test_psd_normalized():
    """psd_create must return a normalized cumulative PSD (P(dmax) = 1)."""
    _, _, _, dpsd, ppsd = psd_create(SOIL_PSD_M["sand"])
    assert np.isclose(ppsd[-1], 1.0, rtol=1e-10)
    assert np.isclose(dpsd.sum(), 1.0, rtol=1e-10)
    assert (dpsd >= -1e-12).all()


def test_psd_uses_source_pi_not_numpy_pi(monkeypatch):
    """S7: psd_create's Fortran 3.14159 is independent of NumPy's pi."""
    original = psd_create(SOIL_PSD_M["sand"])
    monkeypatch.setattr(np, "pi", 3.0)
    changed = psd_create(SOIL_PSD_M["sand"])
    assert all(np.array_equal(a, b) for a, b in zip(original, changed))


def test_size_grid_monotonic():
    d, dm, _, _, _ = psd_create(SOIL_PSD_M["clay"])
    assert (np.diff(d) > 0).all()
    assert (np.diff(dm) > 0).all()
    assert dm[0] < dm[-1]


def test_initialize_shapes(psd):
    assert psd["dm"].shape == (IMAX,)
    assert psd["d"].shape == (IMAX + 1,)
    assert psd["dpsd_m"].shape == (N_SOIL, IMAX)
    assert psd["dpsd_f"].shape == (N_SOIL, IMAX)
    assert 0 < psd["idst"] <= IMAX
    assert psd["bin_hi"].shape == (N_BINS,)


def test_ibin_search_stops_when_dust_class_is_missing(monkeypatch):
    """Q:210-216: missing upper bin boundaries are an error, not a clamp."""
    monkeypatch.setattr(shao, "DBIN", np.array([2.0, 3.6, 6.0, 12.0, 1.0e9]))
    with pytest.raises(ValueError, match="wrong dust classes"):
        initialize()


# --- threshold velocity (Shao & Lu 2000) ---


def test_threshold_has_interior_minimum():
    """
    Shao-Lu u*t0(d) is U-shaped: cohesion dominates fine particles, gravity
    dominates coarse ones, with a minimum at an intermediate (sand) size.
    """
    d = np.logspace(0, 3, 400)  # 1 .. 1000 micron
    sigma = RHOP_DEFAULT / 1.225
    u = threshold_velocity_shao_lu(d, sigma, 1.225)
    imin = u.argmin()
    assert 0 < imin < len(d) - 1, "threshold minimum should be interior"
    d_min = d[imin]
    assert 30.0 < d_min < 150.0, f"minimum at {d_min:.1f} um, expected sand range"


def test_threshold_increases_with_moisture():
    """Fecan correction can only raise the threshold (H >= 1)."""
    h_dry = moisture_correction_fecan(np.array([0.01]), 0.05, 0)
    h_wet = moisture_correction_fecan(np.array([0.20]), 0.05, 0)
    assert np.isclose(h_dry[0], 1.0)
    assert h_wet[0] > 1.0


# --- saltation flux (White 1979) ---


def test_saltation_zero_below_threshold():
    q = saltation_flux_white(np.array([0.6]), np.array([0.3]), np.array([1.225]))
    assert q[0] == 0.0


def test_saltation_increases_with_ustar():
    u_t = np.array([0.3])
    q_low = saltation_flux_white(u_t, np.array([0.4]), np.array([1.225]))
    q_high = saltation_flux_white(u_t, np.array([0.8]), np.array([1.225]))
    assert q_high[0] > q_low[0] > 0.0


# --- core emission contract ---


def test_output_shape(single_cell, psd):
    F = dust_emission_shao2011(psd=psd, **single_cell)
    assert F.shape == (1, 1, N_BINS)


def test_all_fluxes_nonnegative(single_cell, psd):
    F = dust_emission_shao2011(psd=psd, **single_cell)
    assert (F >= 0.0).all()


def test_active_cell_emits(single_cell, psd):
    F = dust_emission_shao2011(psd=psd, **single_cell)
    assert F.sum() > 0.0


def test_zero_emission_where_erodibility_zero(single_cell, psd):
    """Erodibility is a location gate: erod=0 -> no emission, regardless of wind."""
    c = dict(single_cell)
    c["erod"] = np.zeros((1, 1, 3))
    F = dust_emission_shao2011(psd=psd, **c)
    assert (F == 0.0).all()


def test_erodibility_magnitude_does_not_scale_flux(single_cell, psd):
    """
    Unlike Ginoux, the erodibility VALUE must not scale the flux. Two active
    cells with erod=0.1 and erod=0.9 (all else equal) must emit identically.
    """
    c_lo = dict(single_cell)
    c_lo["erod"] = np.array([[[0.1, 0.0, 0.0]]])
    c_hi = dict(single_cell)
    c_hi["erod"] = np.array([[[0.9, 0.0, 0.0]]])
    F_lo = dust_emission_shao2011(psd=psd, **c_lo)
    F_hi = dust_emission_shao2011(psd=psd, **c_hi)
    assert np.allclose(F_lo, F_hi)


def test_zero_emission_below_threshold(single_cell, psd):
    """Very low u* (below all sand thresholds) gives zero emission."""
    c = dict(single_cell)
    c["ustar"] = np.array([[0.05]])
    F = dust_emission_shao2011(psd=psd, **c)
    assert (F == 0.0).all()


def test_wet_soil_suppresses_emission(single_cell, psd):
    """Higher soil moisture raises the threshold and reduces emission."""
    c_dry = dict(single_cell)
    c_dry["gwet"] = np.array([[0.02]])
    c_wet = dict(single_cell)
    c_wet["gwet"] = np.array([[0.30]])
    F_dry = dust_emission_shao2011(psd=psd, **c_dry)
    F_wet = dust_emission_shao2011(psd=psd, **c_wet)
    assert F_wet.sum() < F_dry.sum()


def test_emission_increases_with_ustar(single_cell, psd):
    c_lo = dict(single_cell)
    c_lo["ustar"] = np.array([[0.5]])
    c_hi = dict(single_cell)
    c_hi["ustar"] = np.array([[1.0]])
    F_lo = dust_emission_shao2011(psd=psd, **c_lo)
    F_hi = dust_emission_shao2011(psd=psd, **c_hi)
    assert F_hi.sum() > F_lo.sum()


def test_soil_fraction_weighting(single_cell, psd):
    """
    A 50/50 sand+clay cell must emit a soil-area-weighted average of the two
    pure-soil emissions (linear in the soil fractions for fixed forcing).
    """
    base = dict(single_cell)
    pure_sand = np.zeros((1, 1, N_SOIL))
    pure_sand[0, 0, 0] = 1.0
    pure_clay = np.zeros((1, 1, N_SOIL))
    pure_clay[0, 0, 11] = 1.0
    mix = np.zeros((1, 1, N_SOIL))
    mix[0, 0, 0] = 0.5
    mix[0, 0, 11] = 0.5

    F_sand = dust_emission_shao2011(psd=psd, **{**base, "soil_frac": pure_sand})
    F_clay = dust_emission_shao2011(psd=psd, **{**base, "soil_frac": pure_clay})
    F_mix = dust_emission_shao2011(psd=psd, **{**base, "soil_frac": mix})
    assert np.allclose(F_mix, 0.5 * F_sand + 0.5 * F_clay, rtol=1e-10)


def test_full_cover_suppresses_emission(single_cell, psd):
    """Dense vegetation (cf -> high) should strongly suppress emission."""
    c = dict(single_cell)
    c["cf"] = np.array([[90.0]])
    F = dust_emission_shao2011(psd=psd, **c)
    F_open = dust_emission_shao2011(psd=psd, **single_cell)
    assert F.sum() < F_open.sum()


def test_grid_vectorization(psd):
    """A 2x2 grid with mixed activity must emit only in the active cell."""
    soil = np.zeros((2, 2, N_SOIL))
    soil[..., 0] = 1.0
    F = dust_emission_shao2011(
        ustar=np.array([[0.8, 0.8], [0.05, 0.8]]),
        gwet=np.full((2, 2), 0.02),
        cf=np.full((2, 2), 5.0),
        erod=np.array([[[0.5, 0.0, 0.0], [0.0, 0.0, 0.0]], [[0.5, 0.0, 0.0], [0.5, 0.0, 0.0]]]),
        soil_frac=soil,
        rhoa=np.full((2, 2), 1.225),
        psd=psd,
    )
    assert F[0, 0].sum() > 0.0  # active, windy
    assert F[0, 1].sum() == 0.0  # erodibility gate off
    assert F[1, 0].sum() == 0.0  # below threshold
    assert F[1, 1].sum() > 0.0  # active, windy


def test_wrf_gravity_and_dry_tables_are_selected(single_cell, psd):
    """S1/S2: gravity and host DRYSMC change the moisture threshold."""
    assert GRAV == 9.81
    assert np.array_equal(
        WR_THR, [0.001, 0.003, 0.037, 0.061, 0.072, 0.049, 0.084, 0.110, 0.095, 0.126, 0.141, 0.156]
    )
    assert np.array_equal(
        NOAH_DRYSMC,
        [0.010, 0.028, 0.047, 0.084, 0.061, 0.066, 0.069, 0.120, 0.103, 0.100, 0.126, 0.138],
    )
    assert np.array_equal(
        RUC_DRYSMC,
        [0.002, 0.035, 0.041, 0.034, 0.034, 0.050, 0.068, 0.060, 0.050, 0.070, 0.070, 0.068],
    )
    c = {**single_cell, "gwet": np.array([[0.02]]), "ustar": np.array([[1.0]])}
    noah = dust_emission_shao2011(psd=psd, **c)
    fallback = dust_emission_shao2011(psd=psd, sf_surface_physics=0, **c)
    assert not np.array_equal(noah, fallback)
    assert np.array_equal(noah, dust_emission_shao2011(psd=psd, sf_surface_physics=4, **c))
    assert not np.array_equal(noah, dust_emission_shao2011(psd=psd, sf_surface_physics=3, **c))


def test_moisture_above_one_clamps_and_negative_active_errors(single_cell, psd):
    """S3: WRF caps active wet cells and h_c stops on negative moisture."""
    wet = {**single_cell, "gwet": np.array([[1.5]])}
    with pytest.warns(ShaoDustWarning, match="moisture"):
        capped = dust_emission_shao2011(psd=psd, **wet)
    assert np.array_equal(
        capped, dust_emission_shao2011(psd=psd, **{**wet, "gwet": np.array([[1.0]])})
    )
    with pytest.raises(ValueError, match="h_c"):
        dust_emission_shao2011(psd=psd, **{**wet, "gwet": np.array([[-0.1]])})
    dust_emission_shao2011(
        psd=psd, **{**wet, "gwet": np.array([[-0.1]]), "erod": np.zeros((1, 1, 3))}
    )


def test_negative_soil_fraction_enters_wrf_weight(single_cell, psd):
    """S4: negative nonzero fractions remain in WRF's normalized sum."""
    soil = np.zeros((1, 1, 12))
    soil[0, 0, :2] = [1.25, -0.25]
    with pytest.warns(ShaoDustWarning, match="fraction"):
        mixed = dust_emission_shao2011(psd=psd, **{**single_cell, "soil_frac": soil})
    sand = dust_emission_shao2011(psd=psd, **single_cell)
    other = soil.copy()
    other[0, 0, :2] = [0.0, 1.0]
    loamysand = dust_emission_shao2011(psd=psd, **{**single_cell, "soil_frac": other})
    assert np.allclose(mixed, 1.25 * sand - 0.25 * loamysand, rtol=1e-12, atol=0)


def test_mixed_sign_soil_sum_uses_wrf_class_order(single_cell, psd):
    """U:209-212: ordered addition preserves a near-zero mixed-sign total."""
    soil = np.zeros((1, 1, 12))
    soil[0, 0, :4] = [0.58, 0.4, -0.33, -0.65]
    assert soil.sum(axis=-1)[0, 0] == 0.0
    with pytest.warns(ShaoDustWarning):
        rate = dust_emission_shao2011(psd=psd, **{**single_cell, "soil_frac": soil})
    assert np.isfinite(rate).all() and np.any(rate != 0.0)


def test_nonfinite_threshold_takes_wrf_emission_branch(single_cell, psd):
    """Q:188: a NaN threshold does not satisfy Fortran's <= no-erosion test."""
    for imod in (1, 2, 3):
        with pytest.warns(ShaoDustWarning):
            rate = dust_emission_shao2011(
                psd=psd, imod=imod, **{**single_cell, "cf": np.array([[np.nan]])}
            )
        assert np.isnan(rate).any()


def test_negative_moisture_with_no_soil_class_does_not_call_h_c(single_cell, psd):
    """Q:116,168: h_c is skipped when every class fraction is zero."""
    soil = np.zeros((1, 1, 12))
    with pytest.warns(ShaoDustWarning, match="fractions are zero"):
        rate = dust_emission_shao2011(
            psd=psd, **{**single_cell, "gwet": np.array([[-0.1]]), "soil_frac": soil}
        )
    assert np.array_equal(rate, np.zeros((1, 1, 5)))


def test_cover_percent_and_three_erod_parts(single_cell, psd):
    """S10/S11: cover uses percent while erod uses only the three-part sum."""
    baseline = dust_emission_shao2011(psd=psd, **single_cell)
    changed = {**single_cell, "erod": np.array([[[0.0, -0.1, 0.6]]])}
    with pytest.warns(ShaoDustWarning, match="erod"):
        assert np.array_equal(baseline, dust_emission_shao2011(psd=psd, **changed))
    with pytest.warns(ShaoDustWarning, match="cover"):
        over = dust_emission_shao2011(psd=psd, **{**single_cell, "cf": np.array([[110.0]])})
    at_cap = dust_emission_shao2011(psd=psd, **{**single_cell, "cf": np.array([[95.0]])})
    assert np.array_equal(over, at_cap)
    with pytest.raises(ValueError, match="erod"):
        dust_emission_shao2011(psd=psd, **{**single_cell, "erod": np.array([[0.5]])})


def test_all_three_imod_branches_and_validation(single_cell, psd):
    """Q:223-339: all three schemes must produce finite distinct bin rates."""
    rates = [dust_emission_shao2011(psd=psd, imod=i, **single_cell) for i in (1, 2, 3)]
    assert all(np.isfinite(rate).all() and rate.sum() > 0 for rate in rates)
    assert not np.array_equal(rates[0], rates[1])
    assert not np.array_equal(rates[1], rates[2])
    with pytest.raises(ValueError, match="imod"):
        dust_emission_shao2011(psd=psd, imod=4, **single_cell)


def test_driver_updates_tracers_totals_moisture_and_diagnostics(single_cell, psd):
    """U:183-266: driver applies mass, conversion, clamp and diagnostics."""
    soil = np.moveaxis(single_cell["soil_frac"], -1, 1)
    start = np.full((1, 1, 1, 5), 3.0)
    totals = np.full((1, 1, 5), 2.0)
    result = uoc_dust_driver(
        start,
        np.array([[[1.2]]]),
        np.array([[[10.0]]]),
        np.array([[[1.5]]]),
        single_cell["ustar"],
        np.array([[1]]),
        single_cell["cf"],
        60.0,
        totals,
        soil,
        single_cell["erod"],
        psd=psd,
    )
    rate = dust_emission_shao2011(psd=psd, **{**single_cell, "gwet": np.array([[1.0]])})
    assert np.array_equal(result["smois"][:, 0, :], [[1.0]])
    assert np.allclose(result["dust"][0, 0, 0], 3.0 + rate[0, 0] * 60.0 / 10.0 / 1.2 * 1e9)
    assert np.allclose(result["emis_dust"], totals + rate * 60.0)
    assert np.isfinite(result["ust_t_min"]).all()
    assert np.isfinite(result["rough_cor"]).all()
    assert np.isfinite(result["smois_cor"]).all()


def test_driver_resets_inactive_totals_and_marks_undefined_diagnostics(single_cell, psd):
    """U:252-266: inactive totals reset; undefined carryover becomes NaN."""
    soil = np.moveaxis(single_cell["soil_frac"], -1, 1)
    dust = np.ones((1, 1, 1, 5))
    totals = np.ones((1, 1, 5))
    kwargs = dict(
        dust=dust,
        rho_phy=np.ones((1, 1, 1)),
        dz8w=np.ones((1, 1, 1)),
        smois=np.full((1, 1, 1), 0.02),
        ust=single_cell["ustar"],
        isltyp=np.array([[2]]),
        vegfra=single_cell["cf"],
        dt=1.0,
        emis_dust=totals,
        soil_top_cat=soil,
        erod=single_cell["erod"],
        psd=psd,
    )
    with pytest.warns(ShaoDustWarning, match="smois_cor"):
        missing = uoc_dust_driver(**kwargs)
    assert np.isnan(missing["smois_cor"][0, 0])
    inactive = uoc_dust_driver(**{**kwargs, "erod": np.zeros((1, 1, 3))})
    assert np.array_equal(inactive["dust"], dust)
    assert np.array_equal(inactive["emis_dust"], np.zeros_like(totals))
    assert inactive["ust_t_min"][0, 0] == -9999.0
    assert inactive["rough_cor"][0, 0] == inactive["smois_cor"][0, 0] == 1.0
    with pytest.warns(ShaoDustWarning, match="all 12"):
        blank = uoc_dust_driver(**{**kwargs, "soil_top_cat": np.zeros_like(soil)})
    assert np.isnan(blank["ust_t_min"][0, 0])
    assert np.isnan(blank["rough_cor"][0, 0])
    assert np.isnan(blank["smois_cor"][0, 0])


def test_default_coefficient_and_all_surface_options(single_cell, psd):
    """S2/S5: source cys is default; host branches share their stated tables."""
    base = dust_emission_shao2011(psd=psd, **single_cell)
    assert np.array_equal(
        base, dust_emission_shao2011(psd=psd, settings=Shao2011Settings(c_y=1.0e-5), **single_cell)
    )
    for sf in (-1, 2, 4):
        assert np.array_equal(
            base, dust_emission_shao2011(psd=psd, sf_surface_physics=sf, **single_cell)
        )
    fallback = dust_emission_shao2011(psd=psd, sf_surface_physics=0, **single_cell)
    for sf in (1, 5, 7, 8):
        assert np.array_equal(
            fallback, dust_emission_shao2011(psd=psd, sf_surface_physics=sf, **single_cell)
        )
    with pytest.warns(ShaoDustWarning, match="unknown sf_surface_physics"):
        unknown = dust_emission_shao2011(psd=psd, sf_surface_physics=99, **single_cell)
    assert np.array_equal(unknown, base)


def test_zero_or_negative_soil_sum_keeps_wrf_arithmetic(single_cell, psd):
    """S4: active zero and negative totals warn without a positive-sum gate."""
    zero = np.zeros((1, 1, 12))
    zero[0, 0, :2] = [0.5, -0.5]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ShaoDustWarning)
        with np.errstate(all="ignore"):
            result = dust_emission_shao2011(psd=psd, **{**single_cell, "soil_frac": zero})
    assert any("sum is not positive" in str(item.message) for item in caught)
    assert np.isnan(result).any() or np.isinf(result).any()
    negative = np.zeros((1, 1, 12))
    negative[0, 0, 0] = -1.0
    with pytest.warns(ShaoDustWarning, match="sum is not positive"):
        dust_emission_shao2011(psd=psd, **{**single_cell, "soil_frac": negative})


def test_zero_soil_sum_below_wind_threshold_still_divides_by_zero(single_cell, psd):
    """Q:188-195,349: a nonzero class with zero total still adds 0/0."""
    zero = np.zeros((1, 1, 12))
    zero[0, 0, :2] = [0.5, -0.5]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ShaoDustWarning)
        with np.errstate(all="ignore"):
            result = dust_emission_shao2011(
                psd=psd, **{**single_cell, "soil_frac": zero, "ustar": np.array([[0.01]])}
            )
    assert np.isnan(result).all()


def test_threshold_minimum_starts_at_999(single_cell, psd):
    """S13: the reported last-class threshold respects Q:173's 999 sentinel."""
    reference = threshold_velocity_shao_lu(psd["dm"], RHOP_DEFAULT, 1.0).min()
    rho = (reference / 1000.5) ** 2
    flux, _, threshold, _, _ = _flux_and_diagnostics(
        np.array([[1000.51]]),
        np.zeros((1, 1)),
        np.zeros((1, 1)),
        single_cell["erod"],
        single_cell["soil_frac"],
        np.array([[rho]]),
        psd,
        2,
        3,
    )
    assert threshold[0, 0] == 999.0
    assert flux.sum() > 0.0


def test_diagnostics_use_last_class_and_selected_isltyp(single_cell, psd):
    """Q:173-185: threshold follows last nonzero class; moisture follows isltyp."""
    soil = np.zeros((1, 1, 12))
    soil[0, 0, :2] = [0.5, 0.5]
    args = (
        single_cell["ustar"],
        single_cell["gwet"],
        single_cell["cf"],
        single_cell["erod"],
        soil,
        single_cell["rhoa"],
        psd,
        2,
        3,
    )
    _, _, threshold, rough, moist = _flux_and_diagnostics(*args, isltyp=np.array([[1]]))
    last = soil.copy()
    last[0, 0, :2] = [0.0, 1.0]
    _, _, last_threshold, _, _ = _flux_and_diagnostics(
        *args[:4], last, *args[5:], isltyp=np.array([[2]])
    )
    assert np.array_equal(threshold, last_threshold)
    assert rough[0, 0] > 1.0
    assert (
        moist[0, 0]
        == moisture_correction_fecan(single_cell["gwet"], NOAH_DRYSMC[0], CC2ISL[0])[0, 0]
    )


def test_inactive_invalid_values_do_not_warn_or_change_moisture(single_cell, psd):
    """Warnings and the input moisture clamp apply only where WRF runs."""
    data = {
        **single_cell,
        "gwet": np.array([[2.0]]),
        "cf": np.array([[200.0]]),
        "erod": np.zeros((1, 1, 3)),
        "soil_frac": -single_cell["soil_frac"],
    }
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ShaoDustWarning)
        _, moisture, *_ = _flux_and_diagnostics(
            data["ustar"],
            data["gwet"],
            data["cf"],
            data["erod"],
            data["soil_frac"],
            data["rhoa"],
            psd,
            99,
            3,
        )
    assert moisture[0, 0] == 2.0
    assert not any(isinstance(item.message, ShaoDustWarning) for item in caught)


def test_active_nonfinite_cover_uses_one_controllable_warning_class(single_cell, psd):
    """An impossible active cover must be filterable as ShaoDustWarning."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        dust_emission_shao2011(psd=psd, **{**single_cell, "cf": np.array([[np.nan]])})
    assert caught and all(isinstance(item.message, ShaoDustWarning) for item in caught)


def test_driver_accepts_twelve_and_sixteen_soil_slots(single_cell, psd):
    """U:209-212: the driver ignores slots 13-16 when present."""
    soil12 = np.moveaxis(single_cell["soil_frac"], -1, 1)
    soil16 = np.concatenate([soil12, np.ones((1, 4, 1))], axis=1)
    inputs = dict(
        dust=np.zeros((1, 1, 1, 5)),
        rho_phy=np.ones((1, 1, 1)),
        dz8w=np.ones((1, 1, 1)),
        smois=np.array([[[0.02]]]),
        ust=single_cell["ustar"],
        isltyp=np.array([[1]]),
        vegfra=single_cell["cf"],
        dt=1.0,
        emis_dust=np.zeros((1, 1, 5)),
        erod=single_cell["erod"],
        psd=psd,
    )
    a = uoc_dust_driver(**inputs, soil_top_cat=soil12)
    b = uoc_dust_driver(**inputs, soil_top_cat=soil16)
    assert all(np.array_equal(a[key], b[key]) for key in a)


def test_driver_rejects_wrong_array_shape_with_value_error(single_cell, psd):
    """Malformed WRF arrays fail at the driver boundary with a clear error."""
    with pytest.raises(ValueError, match="shapes"):
        uoc_dust_driver(
            np.array(0.0),
            np.ones((1, 1, 1)),
            np.ones((1, 1, 1)),
            np.ones((1, 1, 1)),
            single_cell["ustar"],
            np.array([[1]]),
            single_cell["cf"],
            1.0,
            np.zeros((1, 1, 5)),
            np.zeros((1, 12, 1)),
            single_cell["erod"],
            psd=psd,
        )


# ===========================================================================
# Missing-value warning, settings check and size-table (psd) check
# ===========================================================================

FILLS = (np.nan, np.inf, -np.inf, 1.0e30, 1.0e36, -1.0e36)


def _two_cells():
    """Two sandy, dry, windy cells that can both emit: a missing value on cell 0 counts 1 cell."""
    soil = np.zeros((1, 2, N_SOIL))
    soil[..., 0] = 1.0
    return dict(
        ustar=np.full((1, 2), 0.8),
        gwet=np.full((1, 2), 0.02),
        cf=np.full((1, 2), 5.0),
        erod=np.full((1, 2, 3), 0.5),
        soil_frac=soil,
        rhoa=np.full((1, 2), 1.225),
    )


def _driver_cells():
    """Driver arguments for two emitting cells, with 2 levels, 2 soil layers and 16 classes."""
    soil = np.zeros((1, 16, 2))
    soil[0, 0, :] = 1.0
    soil[0, 12:, :] = 0.3  # classes 13-16 are not read
    return dict(
        dust=np.full((1, 2, 2, 5), 3.0),
        rho_phy=np.full((1, 2, 2), 1.2),
        dz8w=np.full((1, 2, 2), 10.0),
        smois=np.full((1, 2, 2), 0.02),
        ust=np.full((1, 2), 0.8),
        isltyp=np.full((1, 2), 1),
        vegfra=np.full((1, 2), 5.0),
        dt=60.0,
        emis_dust=np.full((1, 2, 5), 2.0),
        soil_top_cat=soil,
        erod=np.full((1, 2, 3), 0.5),
    )


def _call(function, **kwargs):
    """Run `function`; return (result, the ShaoDustWarning messages)."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with np.errstate(all="ignore"):
            result = function(**kwargs)
    return result, [str(w.message) for w in caught if issubclass(w.category, ShaoDustWarning)]


def _missing_messages(messages):
    return [m for m in messages if m.startswith("missing values in")]


def _at(array, index, value):
    changed = np.array(array, dtype=float, copy=True)
    changed[index] = value
    return changed


FLUX_INPUTS = {  # input -> index of the value to blank on cell 0
    "ustar": (0, 0),
    "gwet": (0, 0),
    "cf": (0, 0),
    "rhoa": (0, 0),
    "erod": (0, 0, 1),
    "soil_frac": (0, 0, 0),
}


@pytest.mark.parametrize("name", list(FLUX_INPUTS))
def test_flux_function_names_a_missing_input_once_so_a_bad_map_is_not_silent(name, psd):
    """The direct call of the flux function warns, one warning naming the input and the count."""
    case = _two_cells()
    baseline, quiet = _call(dust_emission_shao2011, psd=psd, **case)
    assert quiet == []
    result, messages = _call(
        dust_emission_shao2011,
        psd=psd,
        **{**case, name: _at(case[name], FLUX_INPUTS[name], np.nan)},
    )
    assert len(messages) == 1
    assert messages[0] == f"missing values in: {name} (1 cell)"
    np.testing.assert_array_equal(result[0, 1], baseline[0, 1])  # the other cell is untouched
    if name == "erod":
        assert (result[0, 0] == 0.0).all()  # a missing erod stays "not a source", now said aloud
    else:
        assert np.isnan(result[0, 0]).all()


@pytest.mark.parametrize(
    ("name", "fill"),
    [(n, f) for n in FLUX_INPUTS for f in FILLS if not (n == "gwet" and f < 0)],
)
def test_nan_infinity_and_fill_values_all_count_as_missing_with_one_warning(name, fill, psd):
    """NaN, infinite and 1e30 or more are missing; an older warning must not repeat the value."""
    case = _two_cells()
    _, messages = _call(
        dust_emission_shao2011,
        psd=psd,
        **{**case, name: _at(case[name], FLUX_INPUTS[name], fill)},
    )
    assert messages == [f"missing values in: {name} (1 cell)"]


@pytest.mark.parametrize("fill", [-np.inf, -1.0e36])
def test_negative_missing_moisture_on_an_emitting_cell_still_stops_in_h_c(fill, psd):
    """The Fortran stop on w < 0 keeps its place and text; the missing check does not replace it."""
    case = _two_cells()
    with pytest.raises(ValueError, match="h_c"):
        dust_emission_shao2011(psd=psd, **{**case, "gwet": _at(case["gwet"], (0, 0), fill)})


def test_fill_value_1e36_is_missing_and_the_flux_follows_the_old_rule(psd):
    """1e36 is the CESM and WRF fill. Moisture still caps at 1 and erod, soil_frac only gate."""
    case = _two_cells()
    baseline, _ = _call(dust_emission_shao2011, psd=psd, **case)
    for name in ("erod", "soil_frac"):
        result, messages = _call(
            dust_emission_shao2011,
            psd=psd,
            **{**case, name: _at(case[name], FLUX_INPUTS[name], 1e36)},
        )
        assert messages == [f"missing values in: {name} (1 cell)"]
        np.testing.assert_array_equal(result, baseline)  # erod size and soil weights are normalised
    result, messages = _call(
        dust_emission_shao2011, psd=psd, **{**case, "gwet": _at(case["gwet"], (0, 0), 1e36)}
    )
    wet, _ = _call(
        dust_emission_shao2011, psd=psd, **{**case, "gwet": _at(case["gwet"], (0, 0), 1.0)}
    )
    assert messages == ["missing values in: gwet (1 cell)"]
    np.testing.assert_array_equal(result, wet)


def test_a_value_just_below_the_fill_limit_is_data_not_missing(psd):
    case = _two_cells()
    _, messages = _call(
        dust_emission_shao2011, psd=psd, **{**case, "rhoa": _at(case["rhoa"], (0, 0), 1.0e29)}
    )
    assert _missing_messages(messages) == []


def test_several_missing_inputs_share_one_warning_with_their_counts(psd):
    case = _two_cells()
    case["ustar"] = np.full((1, 2), np.nan)
    case["cf"] = _at(case["cf"], (0, 1), np.nan)
    _, messages = _call(dust_emission_shao2011, psd=psd, **case)
    assert messages == ["missing values in: ustar (2 cells), cf (1 cell)"]


def test_missing_values_on_water_cells_do_not_warn_so_a_land_mask_needs_no_fill_handling(psd):
    """A cell with erod 0 is skipped as a whole: every other input may hold fill values there."""
    baseline, _ = _call(dust_emission_shao2011, psd=psd, **_two_cells())
    water = {"ustar": np.nan, "gwet": 1e36, "cf": np.nan, "rhoa": np.inf, "soil_frac": np.nan}
    for name, fill in water.items():
        case = _two_cells()
        case["erod"][0, 0, :] = 0.0  # cell 0 is water
        case[name] = _at(case[name], (0, 0), fill) if name != "soil_frac" else case[name]
        if name == "soil_frac":
            case[name] = _at(case[name], (0, 0, slice(None)), fill)
        result, messages = _call(dust_emission_shao2011, psd=psd, **case)
        assert messages == [], (name, messages)
        assert (result[0, 0] == 0.0).all()
        np.testing.assert_array_equal(result[0, 1], baseline[0, 1])


def test_cells_without_any_soil_class_never_emit_so_their_inputs_are_not_counted(psd):
    """erod above 0 but all soil fractions 0: nothing can emit, only the old soil warning fires."""
    case = _two_cells()
    case["soil_frac"][0, 0, :] = 0.0
    case["ustar"] = _at(case["ustar"], (0, 0), np.nan)
    case["gwet"] = _at(case["gwet"], (0, 0), np.nan)
    _, messages = _call(dust_emission_shao2011, psd=psd, **case)
    assert _missing_messages(messages) == []
    assert any("all 12 soil fractions are zero" in m for m in messages)


def test_missing_erod_counts_on_every_cell_because_it_decides_whether_a_cell_can_emit(psd):
    case = _two_cells()
    case["erod"] = _at(case["erod"], (0, 0, 0), np.nan)
    case["erod"][0, 0, 1:] = 0.0
    _, messages = _call(dust_emission_shao2011, psd=psd, **case)
    assert messages == ["missing values in: erod (1 cell)"]


@pytest.mark.parametrize("imod", [1, 2, 3])
def test_missing_size_table_values_warn_only_where_the_class_and_imod_read_them(imod, psd):
    """psd rows count on the cells that have the class. psd_m and psd_f are read by imod 1 and 2."""
    case = _two_cells()
    rows_used = ["dpsd_m", "dpsd_f", *(["psd_m", "psd_f"] if imod != 3 else [])]
    for key in ("dpsd_m", "dpsd_f", "psd_m", "psd_f"):
        for class_index, present in ((0, True), (5, False)):
            table = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in psd.items()}
            table[key][class_index, 10] = np.nan
            _, messages = _call(dust_emission_shao2011, psd=table, imod=imod, **case)
            expected = (
                [f"missing values in: psd['{key}'] (2 cells)"]
                if present and key in rows_used
                else []
            )
            assert messages == expected, (imod, key, class_index)
    table = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in psd.items()}
    table["dm"][3] = np.nan
    _, messages = _call(dust_emission_shao2011, psd=table, imod=imod, **case)
    assert messages == ["missing values in: psd['dm'] (2 cells)"]


@pytest.mark.parametrize("switch", ["sf_surface_physics", "imod"])
@pytest.mark.parametrize("fill", [np.nan, np.inf, 1.0e36])
def test_a_missing_switch_is_an_error_because_it_selects_a_formula_or_a_table(switch, fill, psd):
    with pytest.raises(ValueError, match=switch if switch == "imod" else "sf_surface_physics"):
        dust_emission_shao2011(psd=psd, **{switch: fill}, **_two_cells())


DRIVER_INPUTS = {  # input -> index of the value to blank on cell 0 (first level, layer, class)
    "ust": (0, 0),
    "smois": (0, 0, 0),
    "vegfra": (0, 0),
    "isltyp": (0, 0),
    "rho_phy": (0, 0, 0),
    "dz8w": (0, 0, 0),
    "dust": (0, 0, 0, 2),
    "emis_dust": (0, 0, 3),
    "soil_top_cat": (0, 0, 0),
    "erod": (0, 0, 2),
}


@pytest.mark.parametrize("fill", [np.nan, 1.0e36])
@pytest.mark.parametrize("name", list(DRIVER_INPUTS))
def test_driver_names_a_missing_input_in_one_warning_not_two(name, fill, psd):
    case = _driver_cells()
    case[name] = _at(case[name], DRIVER_INPUTS[name], fill)
    _, messages = _call(uoc_dust_driver, psd=psd, **case)
    assert messages == [f"missing values in: {name} (1 cell)"]


def test_driver_missing_time_step_counts_the_cells_that_use_it(psd):
    case = {**_driver_cells(), "dt": np.nan}
    _, messages = _call(uoc_dust_driver, psd=psd, **case)
    assert messages == ["missing values in: dt (2 cells)"]


def test_driver_missing_values_in_unread_levels_layers_and_classes_do_not_warn(psd):
    """The driver reads level 1, soil layer 1 and soil classes 1 to 12 only."""
    case = _driver_cells()
    for name, index in (
        ("dust", (0, 1, slice(None), slice(None))),
        ("rho_phy", (0, 1, slice(None))),
        ("dz8w", (0, 1, slice(None))),
        ("smois", (0, 1, slice(None))),
        ("soil_top_cat", (0, slice(12, 16), slice(None))),
    ):
        changed = _at(case[name], index, np.nan)
        _, messages = _call(uoc_dust_driver, psd=psd, **{**case, name: changed})
        assert messages == [], name


def test_driver_missing_values_on_water_cells_do_not_warn_and_leave_the_cell_at_zero(psd):
    case = _driver_cells()
    case["erod"][0, 0, :] = 0.0  # cell 0 is water
    for name, index in (
        ("ust", (0, 0)),
        ("smois", (0, 0, 0)),
        ("vegfra", (0, 0)),
        ("rho_phy", (0, 0, 0)),
        ("dz8w", (0, 0, 0)),
        ("dust", (0, 0, 0, slice(None))),
        ("emis_dust", (0, 0, slice(None))),
        ("soil_top_cat", (0, slice(None), 0)),
        ("isltyp", (0, 0)),
    ):
        changed = _at(case[name], index, np.nan)
        result, messages = _call(uoc_dust_driver, psd=psd, **{**case, name: changed})
        assert messages == [], name
        assert (result["emis_dust"][0, 0] == 0.0).all()


def test_driver_missing_input_leaves_other_cells_and_the_number_unchanged(psd):
    case = _driver_cells()
    baseline, _ = _call(uoc_dust_driver, psd=psd, **case)
    result, _ = _call(uoc_dust_driver, psd=psd, **{**case, "ust": _at(case["ust"], (0, 0), np.nan)})
    np.testing.assert_array_equal(result["dust"][:, :, 1], baseline["dust"][:, :, 1])
    for key in ("emis_dust", "smois_cor", "rough_cor", "ust_t_min"):
        np.testing.assert_array_equal(result[key][0, 1], baseline[key][0, 1])
    assert np.isnan(result["emis_dust"][0, 0]).all()


@pytest.mark.parametrize("switch", ["sf_surface_physics", "imod"])
def test_driver_missing_switch_is_an_error(switch, psd):
    with pytest.raises(ValueError):
        uoc_dust_driver(psd=psd, **{switch: np.nan}, **_driver_cells())


def test_existing_value_warnings_keep_their_class_and_text(psd):
    case = _two_cells()
    _, messages = _call(
        dust_emission_shao2011, psd=psd, **{**case, "gwet": _at(case["gwet"], (0, 0), 1.5)}
    )
    assert messages == ["[dust_shao2011] active moisture > 1 reset to 1"]
    _, messages = _call(
        dust_emission_shao2011, psd=psd, **{**case, "cf": _at(case["cf"], (0, 0), 120.0)}
    )
    assert messages == ["[dust_shao2011] active cover outside 0..100 percent or nonfinite"]
    _, messages = _call(
        dust_emission_shao2011, psd=psd, **{**case, "ustar": _at(case["ustar"], (0, 0), -0.5)}
    )
    assert messages == ["[dust_shao2011] active density or friction velocity is impossible"]


# --- settings check ---------------------------------------------------------


def _table_set(value, index, new):
    array = np.array(value, dtype=float, copy=True)
    array[index] = new
    return array


def _psd_table(which, index, new):
    return _table_set(getattr(Shao2011Settings(), which), index, new)


_D = Shao2011Settings()
# field -> (bad values that must raise ValueError naming the field, one good non-default value)
SETTING_CHECKS = {
    "c_y": ((-1e-5, np.nan, np.inf), 2e-5),
    "rhos": ((0.0, -1000.0, np.nan), 1200.0),
    "phl": ((0.0, -30000.0, np.nan), 40000.0),
    "rhop": ((0.0, -2650.0, np.nan), 2700.0),
    "f_shao": ((-0.0123, np.nan), 0.02),
    "gamma_shao": ((-1.65e-4, np.nan), 2e-4),
    "c_white": ((-2.3, np.nan), 2.5),
    "c_lambda": ((-0.35, np.nan), 0.4),
    "raup_sig": ((0.0, -1.0, np.nan), 1.1),
    "raup_m": ((0.0, -0.5, np.nan), 0.6),
    "raup_beta": ((-200.0, np.nan), 150.0),
    "cover_cap": ((-0.1, 1.0, 1.5, np.nan), 0.9),
    "imax": ((0, -100, 110.0, np.nan), 120),
    "jmax": ((0, -1, 5, 3.0, np.nan), 3),
    "dref": ((0.0, -1000.0, np.nan), 900.0),
    "phi_up": ((np.nan, -1.0, -2.0), 9.0),
    "phi_lo": ((np.nan, 10.0, 11.0), -0.5),
    "dcut": ((0.0, -20.0, np.nan), 25.0),
    "dbin": (
        (
            (2.0, 3.6, 6.0, 12.0),
            (20.0, 12.0, 6.0, 3.6, 2.0),
            (2.0, 2.0, 6.0, 12.0, 20.0),
            (-2.0, 3.6, 6.0, 12.0, 20.0),
            (0.0, 3.6, 6.0, 12.0, 20.0),
            (np.nan, 3.6, 6.0, 12.0, 20.0),
        ),
        (3.0, 5.0, 8.0, 12.0, 20.0),
    ),
    "wr_thr": (
        (_table_set(_D.wr_thr, 0, -0.001), _table_set(_D.wr_thr, 3, np.nan), _D.wr_thr[:11]),
        _table_set(_D.wr_thr, 0, 0.002),
    ),
    "noah_drysmc": (
        (
            _table_set(_D.noah_drysmc, 2, np.nan),
            _table_set(_D.noah_drysmc, 2, np.inf),
            _D.noah_drysmc[:11],
        ),
        _table_set(_D.noah_drysmc, 0, 0.02),
    ),
    "ruc_drysmc": (
        (
            _table_set(_D.ruc_drysmc, 2, np.nan),
            _table_set(_D.ruc_drysmc, 2, np.inf),
            _D.ruc_drysmc[:11],
        ),
        _table_set(_D.ruc_drysmc, 0, 0.004),
    ),
    "fecan_a": (
        (_table_set(_D.fecan_a, 0, -1.0), _table_set(_D.fecan_a, 3, np.nan), _D.fecan_a[:11]),
        _table_set(_D.fecan_a, 0, 22.0),
    ),
    "fecan_b": (
        (_table_set(_D.fecan_b, 0, -0.68), _table_set(_D.fecan_b, 3, np.nan), (*_D.fecan_b, 0.5)),
        _table_set(_D.fecan_b, 0, 0.7),
    ),
    "soil_psd_m": (
        (
            _psd_table("soil_psd_m", (0, 0, 0), -0.1),  # negative weight
            _psd_table("soil_psd_m", (0, 0, 2), -0.1),  # negative sigma
            _psd_table("soil_psd_m", (0, 0, 1), np.nan),
            np.array(_D.soil_psd_m)[:11],  # 11 classes
            np.array(_D.soil_psd_m)[:, :, :2],  # 2 numbers per mode
            _psd_table("soil_psd_m", (0, slice(None), 0), 0.0),  # class 1 has no mode left
        ),
        _psd_table("soil_psd_m", (0, 0, 1), 3.7),
    ),
    "soil_psd_f": (
        (
            _psd_table("soil_psd_f", (0, 0, 0), -0.1),
            _psd_table("soil_psd_f", (0, 0, 2), -0.1),
            _psd_table("soil_psd_f", (0, 0, 1), np.inf),
            np.array(_D.soil_psd_f)[:11],
            np.array(_D.soil_psd_f)[:, :, :2],
            _psd_table("soil_psd_f", (3, slice(None), 2), 0.0),
        ),
        _psd_table("soil_psd_f", (0, 0, 1), 3.7),
    ),
    "ghl_power": ((np.nan, np.inf), 2.0),
    "sigma_scale": ((-12.0, np.nan), 13.0),
    "sigma_slope": ((np.nan, np.inf), 15.0),
    "impact_angle": ((np.nan, np.inf), 15.0),
    "impact_wind": ((-10.0, np.nan), 11.0),
    "impact_cubic": ((-7.5, np.nan), 8.0),
}
# Settings whose only impossible values are NaN and infinity, with the formula reason.
NO_LIMIT = {
    "ghl_power": "exponent of u* - u*t_min, which is above 0 where it is used; any real works",
    "sigma_slope": "slope inside 1 + slope * zeta; the formula calculates with any slope",
    "impact_angle": "argument of sin(2a) - 4 sin(a)^2; any finite angle gives a number",
}
# Settings where 0 is a valid way to switch a part off.
ZERO_SWITCHES_OFF = {
    "c_y": "no dust",
    "c_lambda": "no roughness correction",
    "raup_beta": "no roughness drag term",
    "cover_cap": "cover ignored (cf capped at 0)",
    "sigma_scale": "no bombardment",
    "impact_wind": "no impact term",
    "impact_cubic": "no cubic impact term",
    "f_shao": "threshold 0",
    "c_white": "no saltation",
}


def test_every_setting_has_a_check_entry_so_a_new_field_cannot_skip_the_check():
    assert set(SETTING_CHECKS) == set(tunable_names(Shao2011Settings))
    assert set(NO_LIMIT) <= set(SETTING_CHECKS)
    assert set(shao._RULES) == set(tunable_names(Shao2011Settings))


@pytest.mark.parametrize("name", tunable_names(Shao2011Settings))
def test_impossible_setting_values_raise_with_the_name_so_a_bad_run_stops_at_the_start(name):
    for bad in SETTING_CHECKS[name][0]:
        with pytest.raises(ValueError, match=name):
            replace(Shao2011Settings(), **{name: bad})
        with pytest.raises(ValueError, match=name):
            Shao2011Settings(**{name: bad})


@pytest.mark.parametrize("name", tunable_names(Shao2011Settings))
def test_a_good_non_default_setting_gives_no_warning_and_a_finite_flux(name, single_cell):
    good = SETTING_CHECKS[name][1]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        settings = replace(Shao2011Settings(), **{name: good})
        table = initialize(settings=settings)
        flux = dust_emission_shao2011(**_shao_case(single_cell), psd=table, settings=settings)
    assert np.isfinite(flux).all()


def test_default_settings_give_no_warning_and_no_error():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Shao2011Settings()
        initialize()


def test_settings_without_a_limit_accept_negative_values_for_the_stated_reason():
    for name in NO_LIMIT:
        assert NO_LIMIT[name]
        replace(Shao2011Settings(), **{name: -1.0})


def test_zero_is_allowed_where_it_switches_a_part_off():
    for name in ZERO_SWITCHES_OFF:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            settings = replace(Shao2011Settings(), **{name: 0.0})
            if name == "cover_cap":
                assert initialize(settings=settings) is not None


def test_array_settings_work_and_each_element_is_checked():
    """Sensitivity runs give arrays; every rule must read all elements."""
    arrays = {
        "c_y": np.array([1e-5, 2e-5]),
        "rhop": np.array([2600.0, 2700.0]),
        "wr_thr": np.array(WR_THR) * 1.1,
        "fecan_b": np.array(Shao2011Settings().fecan_b) * 1.1,
        "dbin": np.array([3.0, 5.0, 8.0, 12.0, 20.0]),
        "soil_psd_m": np.array(Shao2011Settings().soil_psd_m),
    }
    for name, value in arrays.items():
        settings = replace(Shao2011Settings(), **{name: value})
        initialize(settings=settings)
    with pytest.raises(ValueError, match="c_y"):
        replace(Shao2011Settings(), c_y=np.array([1e-5, -2e-5]))
    with pytest.raises(ValueError, match="rhop"):
        replace(Shao2011Settings(), rhop=np.array([2600.0, 0.0]))


def test_array_and_tuple_forms_of_a_setting_give_the_same_flux(single_cell):
    base = Shao2011Settings()
    as_array = replace(
        base,
        dbin=np.array([3.0, 5.0, 8.0, 12.0, 20.0]),
        soil_psd_m=np.array(base.soil_psd_m),
        fecan_b=np.array(base.fecan_b),
    )
    as_tuple = replace(base, dbin=(3.0, 5.0, 8.0, 12.0, 20.0))
    case = _shao_case(single_cell)
    a = dust_emission_shao2011(**case, psd=initialize(settings=as_array), settings=as_array)
    b = dust_emission_shao2011(**case, psd=initialize(settings=as_tuple), settings=as_tuple)
    np.testing.assert_array_equal(a, b)


def test_negative_noah_or_ruc_residual_moisture_warns_and_calculates_like_the_fortran():
    """WRF reads these two tables from SOILPARM.TBL at run time, so a bad number only warns."""
    for name in ("noah_drysmc", "ruc_drysmc"):
        with pytest.warns(ShaoDustWarning, match="SOILPARM.TBL"):
            settings = replace(
                Shao2011Settings(), **{name: _table_set(getattr(_D, name), 0, -0.01)}
            )
        assert settings.__dict__[name][0] == -0.01


def test_soil_weights_that_miss_the_source_sum_warn_but_the_flux_is_unchanged(single_cell):
    """psd_create divides by the total, so doubling a class changes the sum and not the flux."""
    doubled = np.array(Shao2011Settings().soil_psd_m)
    doubled[2, :, 0] *= 2.0  # sandy loam, the class of this cell
    with pytest.warns(ShaoDustWarning, match=r"soil_psd_m: .*class 3 \(sandy_loam\) sums to"):
        settings = Shao2011Settings(soil_psd_m=doubled)
    soil = np.zeros((1, 1, N_SOIL))
    soil[0, 0, 2] = 1.0
    case = {**_shao_case(single_cell), "soil_frac": soil}
    tuned = dust_emission_shao2011(**case, psd=initialize(settings=settings), settings=settings)
    stock = dust_emission_shao2011(**case, psd=initialize())
    np.testing.assert_allclose(tuned, stock, rtol=1e-12, atol=0)


def test_default_soil_weight_sums_that_are_not_one_stay_silent():
    """silty_clay_loam and sandy_clay sum to 2.5 and 2.3 in the source; the default must not warn."""
    sums = {name: sum(mode[0] for mode in SOIL_PSD_M[name]) for name in SOIL_CLASS_NAMES}
    assert sums["silty_clay_loam"] > 2.0 and sums["sandy_clay"] > 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Shao2011Settings()


def test_jmax_must_not_exceed_the_modes_of_the_table_so_no_mode_is_silently_dropped():
    with pytest.raises(ValueError, match="jmax"):
        replace(Shao2011Settings(), jmax=5)


def test_dcut_below_the_smallest_size_interval_stops_in_initialize():
    with pytest.raises(ValueError, match="dcut"):
        initialize(settings=replace(Shao2011Settings(), dcut=0.5))


# --- size table (psd) and settings must agree --------------------------------

SETUP_CHANGES = {
    "imax": lambda s: 110,
    "jmax": lambda s: 3,
    "dref": lambda s: 900.0,
    "phi_up": lambda s: 9.0,
    "phi_lo": lambda s: -0.5,
    "dcut": lambda s: 25.0,
    "dbin": lambda s: (3.0, 3.6, 6.0, 12.0, 20.0),
    "soil_psd_m": lambda s: _psd_table("soil_psd_m", (0, 0, 1), 3.7),
    "soil_psd_f": lambda s: _psd_table("soil_psd_f", (0, 0, 1), 3.7),
}


def test_setup_settings_are_the_ones_initialize_reads():
    assert set(shao.SETUP_SETTINGS) == set(SETUP_CHANGES)
    assert set(initialize()["settings"]) == set(shao.SETUP_SETTINGS)


@pytest.mark.parametrize("name", list(SETUP_CHANGES))
def test_psd_from_other_settings_raises_and_names_the_setting_so_it_is_never_ignored(
    name, single_cell, psd
):
    """The size table is built once; a changed setting that it uses would otherwise do nothing."""
    changed = replace(Shao2011Settings(), **{name: SETUP_CHANGES[name](None)})
    case = _shao_case(single_cell)
    with pytest.raises(ValueError, match=rf"other settings \({name}\)"):
        dust_emission_shao2011(**case, psd=psd, settings=changed)
    with pytest.raises(ValueError, match=rf"other settings \({name}\)"):
        uoc_dust_driver(**_driver_cells(), psd=psd, settings=changed)
    fresh = initialize(settings=changed)  # a new table with the same settings is accepted
    dust_emission_shao2011(**case, psd=fresh, settings=changed)


def test_changed_dbin_with_the_old_psd_raises(single_cell, psd):
    changed = replace(Shao2011Settings(), dbin=(3.0, 5.0, 8.0, 12.0, 20.0))
    with pytest.raises(ValueError, match="dbin"):
        dust_emission_shao2011(**_shao_case(single_cell), psd=psd, settings=changed)


def test_psd_error_names_every_differing_setting_and_tells_how_to_fix_it(single_cell, psd):
    changed = replace(Shao2011Settings(), dbin=(3.0, 5.0, 8.0, 12.0, 20.0), dcut=25.0)
    with pytest.raises(
        ValueError, match=r"\(dcut, dbin\): call initialize\(settings=\.\.\.\) again"
    ):
        dust_emission_shao2011(**_shao_case(single_cell), psd=psd, settings=changed)


def test_psd_without_the_settings_record_is_used_as_given(single_cell, psd):
    bare = {key: value for key, value in psd.items() if key != "settings"}
    changed = replace(Shao2011Settings(), dbin=(3.0, 5.0, 8.0, 12.0, 20.0))
    case = _shao_case(single_cell)
    np.testing.assert_array_equal(
        dust_emission_shao2011(**case, psd=bare, settings=changed),
        dust_emission_shao2011(**case, psd=psd),
    )


def test_array_form_of_an_equal_setting_is_not_a_change(single_cell, psd):
    same = replace(
        Shao2011Settings(),
        dbin=np.array(DBIN),
        soil_psd_m=np.array(Shao2011Settings().soil_psd_m),
        soil_psd_f=np.array(Shao2011Settings().soil_psd_f),
    )
    case = _shao_case(single_cell)
    np.testing.assert_array_equal(
        dust_emission_shao2011(**case, psd=psd, settings=same),
        dust_emission_shao2011(**case, psd=psd),
    )
    table = initialize(settings=same)  # and the other way round: array-made table, default settings
    dust_emission_shao2011(**case, psd=table)


def test_driver_builds_its_own_psd_from_the_settings_when_none_is_given():
    changed = replace(Shao2011Settings(), dbin=(3.0, 5.0, 8.0, 12.0, 20.0))
    own, _ = _call(uoc_dust_driver, settings=changed, **_driver_cells())
    given, _ = _call(
        uoc_dust_driver, settings=changed, psd=initialize(settings=changed), **_driver_cells()
    )
    np.testing.assert_array_equal(own["emis_dust"], given["emis_dust"])


def _reference_bins(table, settings, case, cuts):
    """Bin fluxes from the size table alone, for one sandy cell and imod 3 (Zeng 2020 Eq. 4).

    An interval belongs to the dust sum below a cut when its lower edge is below the cut and its
    midpoint is at or below dcut. The per-interval flux is proportional to dpsd_m, so the bins
    follow from cumulative sums; `bin_hi` is not used.
    """
    rho, ustar, wet, cover = (
        case["rhoa"][0, 0],
        case["ustar"][0, 0],
        case["gwet"][0, 0],
        case["cf"][0, 0] / 100.0,
    )
    dm, d, dm_in = table["dm"], table["d"], table["dpsd_m"][0]
    u_t = (
        roughness_correction_raupach(np.array(cover), settings)
        * moisture_correction_fecan(np.array(wet), NOAH_DRYSMC[0], CC2ISL[0], settings)
        * threshold_velocity_shao_lu(dm, settings.rhop / rho, rho, settings)
    )
    ghl = np.exp(-((ustar - u_t.min()) ** settings.ghl_power))
    dpsds = ghl * dm_in + (1.0 - ghl) * table["dpsd_f"][0]
    q = (1.0 - cover) * saltation_flux_white(u_t, ustar, rho, settings)
    zeta = ustar * np.sqrt(settings.rhos / settings.phl)
    sigma_m = settings.sigma_scale * zeta**2 * (1.0 + settings.sigma_slope * zeta)
    scale = (1.0 - cover) * settings.c_y * (1.0 + sigma_m) * (q * dpsds).sum() * GRAV / ustar**2
    per_interval = scale * dm_in
    below_dcut = dm <= settings.dcut
    cumulative = [per_interval[(d[:-1] < cut) & below_dcut].sum() for cut in cuts]
    return np.diff([0.0, *cumulative])


@pytest.mark.parametrize(
    "dbin",
    [(3.0, 5.0, 8.0, 12.0, 20.0), (2.0, 3.6, 6.0, 8.0, 10.0), (1.5, 2.5, 4.0, 7.0, 15.0)],
)
def test_changed_dbin_with_a_new_psd_moves_the_split_and_the_bins_follow_the_size_table(
    dbin, single_cell
):
    """The bin edges set which size intervals go to which bin; the sum below the top edge is
    the sum of the intervals below it, taken here from the size table without `bin_hi`."""
    case = _shao_case(single_cell)
    default = Shao2011Settings()
    base = dust_emission_shao2011(**case, psd=initialize())
    settings = replace(default, dbin=dbin)
    table = initialize(settings=settings)
    split = dust_emission_shao2011(**case, psd=table, settings=settings)
    assert not np.allclose(split, base, rtol=1e-3, atol=0.0)  # the split between bins moved
    expected = _reference_bins(table, settings, case, dbin)
    np.testing.assert_allclose(split.ravel(), expected, rtol=1e-12)
    np.testing.assert_allclose(split.sum(), expected.sum(), rtol=1e-12)
    if dbin[-1] == default.dbin[-1]:
        np.testing.assert_allclose(split.sum(), base.sum(), rtol=1e-12)  # same total, new split


def test_readme_usage_example_runs_and_gives_five_positive_bins():
    """The README example is part of the contract: it must run as written."""
    from pathlib import Path

    text = (Path(shao.__file__).parent / "README.md").read_text()
    code = text.split("```python\n", 1)[1].split("```", 1)[0]
    namespace = {}
    exec(compile(code, "README.md", "exec"), namespace)  # noqa: S102
    assert namespace["F_p"].shape == (1, 1, 5)
    assert (namespace["F_p"] > 0).all()


def test_a_negative_fill_part_of_an_active_erod_gives_only_the_missing_warning(psd):
    """erod [2e36, -1e36, 0] sums above 0: the cell is active, and its fill part is not 'negative'."""
    case = _two_cells()
    case["erod"][0, 0] = [2.0e36, -1.0e36, 0.0]
    _, messages = _call(dust_emission_shao2011, psd=psd, **case)
    assert messages == ["missing values in: erod (1 cell)"]
