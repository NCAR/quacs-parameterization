"""Tests for quacs.dust.ginoux."""

import warnings
from dataclasses import replace

import numpy as np
import pytest

import quacs.dust.ginoux.ginoux as ginoux_module
from quacs.dust.ginoux.ginoux import (
    CH_DUST,
    DEN_DUST,
    FRAC_S,
    GRAV,
    IPOINT,
    LAND,
    LAND_MAX,
    NDCLS,
    POROSITY,
    REFF_DUST,
    GinouxInputWarning,
    GinouxSettings,
    compute_gwet,
    dust_emission,
    ginoux_dust_driver,
    initialize,
    threshold_velocity,
    tunable_names,
)


def _dust_emission_scalar(w10m, u_t, gwet, oro, erod, ch_dust, month):
    """Slow scalar transcription of source_du for the vectorized test."""
    nx, ny = w10m.shape
    n_bins = u_t.shape[-1]
    F = np.zeros((nx, ny, n_bins))
    for n in range(n_bins):
        m = IPOINT[n]
        for i in range(nx):
            for j in range(ny):
                if not (oro[i, j] < LAND_MAX):
                    continue
                if gwet[i, j] < 0.5:
                    u_ts = max(0.0, u_t[i, j, n] * (1.2 + 0.2 * np.log10(max(1.0e-3, gwet[i, j]))))
                else:
                    u_ts = 100.0  # wet surface, no erosion
                srce = FRAC_S[n] * erod[i, j, m]
                dsrc = ch_dust[n, month - 1] * srce * w10m[i, j] ** 2 * (w10m[i, j] - u_ts)
                if dsrc < 0.0:
                    dsrc = 0.0
                F[i, j, n] = dsrc
    return F


@pytest.fixture
def cell():
    """Single land cell, wind above threshold, dry enough to erode."""
    rhoa = np.array([[1.2]])
    return dict(
        w10m=np.array([[12.0]]),
        u_t=threshold_velocity(REFF_DUST, DEN_DUST, rhoa),
        gwet=np.array([[0.1]]),
        oro=np.array([[LAND]]),
        erod=np.full((1, 1, NDCLS), 0.5),
        settings=GinouxSettings(ch_dust=CH_DUST.copy()),
        month=1,
    )


def test_explicit_default_settings_equal_implicit_defaults(cell):
    case = {key: value for key, value in cell.items() if key != "settings"}
    np.testing.assert_array_equal(
        dust_emission(**case), dust_emission(**case, settings=GinouxSettings())
    )


def _scale(value):
    return value * 1.2


def _scale_first(value):
    return (value[0] * 1.2, *value[1:])


def _scale_one_ch_dust(value):
    table = np.asarray(value).copy()
    table[0, 0] *= 1.2
    return tuple(map(tuple, table))


# One entry per setting. A setting without an entry fails the test below.
GINOUX_SETTING_CHANGES = {
    "reff_dust": _scale_first,
    "den_dust": _scale_first,
    "frac_s": _scale_first,
    "ipoint": lambda value: (1, *value[1:]),
    "porosity": lambda value: (*value[:2], value[2] * 1.2, *value[3:]),
    "ch_dust": _scale_one_ch_dust,
    "layer_cutoff": lambda value: 18.0,
    "wet_cutoff": lambda value: 0.3,
    "wet_threshold": _scale,
    "moisture_base": _scale,
    "moisture_log": _scale,
    "moisture_floor": _scale,
    "threshold_scale": _scale,
    "threshold_cohesion": _scale,
    "threshold_drag": _scale,
    "threshold_size": _scale,
    "threshold_offset": _scale,
    "threshold_size_power": _scale,
    "threshold_drag_power": _scale,
    "threshold_diameter_power": _scale,
}


def _ginoux_driver(settings, wind=20.0, dz=15.0, smois=0.02):
    return ginoux_dust_driver(
        dust=np.zeros((1, 1, 1, 5)),
        rho_phy=np.array([[[1.2]]]),
        dz8w=np.array([[[dz]]]),
        dt=1.0,
        u10=np.full((1, 1), wind),
        v10=np.zeros((1, 1)),
        u_phy=np.array([[[20.0]]]),
        v_phy=np.zeros((1, 1, 1)),
        smois=np.array([[[smois]]]),
        isltyp=np.array([[3]]),
        oro=np.ones((1, 1)),
        erod=np.array([[[0.2, 0.7, 0.4]]]),
        emis_dust=np.zeros((1, 1, 5)),
        dustin=np.zeros((1, 1, 5)),
        settings=settings,
    )


def _ginoux_outputs(settings):
    erod = np.array([[[0.2, 0.7, 0.4]]])
    ut = threshold_velocity(settings.reff_dust, settings.den_dust, np.array([[1.2]]), settings)
    pieces = [ut.ravel()]
    pieces.append(compute_gwet(np.array([[0.02]]), np.array([[3]]), settings).ravel())
    for wet, wind in ((0.1, 20.0), (0.0001, 20.0), (0.4, 101.0), (0.6, 101.0)):
        pieces.append(
            dust_emission(
                np.array([[wind]]), ut, np.array([[wet]]), np.ones((1, 1)), erod, settings=settings
            ).ravel()
        )
    pieces.append(_ginoux_driver(settings)["flux"].ravel())
    pieces.append(_ginoux_driver(settings, wind=5.0)["flux"].ravel())
    return np.concatenate(pieces)


@pytest.mark.parametrize("name", tunable_names(GinouxSettings))
def test_each_setting_reaches_an_output_so_tuning_it_is_never_silently_ignored(name):
    base = GinouxSettings()
    changed = GINOUX_SETTING_CHANGES[name](getattr(base, name))
    assert not np.array_equal(
        _ginoux_outputs(replace(base, **{name: changed})), _ginoux_outputs(base)
    ), name


def test_every_setting_case_names_a_real_setting():
    assert set(GINOUX_SETTING_CHANGES) <= set(tunable_names(GinouxSettings))


def test_driver_applies_tuned_porosity_and_cutoff_like_the_standalone_functions():
    """The driver must read porosity and the thin-layer cutoff from settings, as the pieces do."""
    base = GinouxSettings()
    tuned = replace(
        base,
        porosity=(*base.porosity[:2], base.porosity[2] * 0.5, *base.porosity[3:]),
        layer_cutoff=18.0,
    )
    erod = np.array([[[0.2, 0.7, 0.4]]])
    for dz, wind in ((15.0, 20.0), (10.0, 20.0)):
        thin = dz < tuned.layer_cutoff
        gwet = compute_gwet(np.array([[0.02]]), np.array([[3]]), tuned)
        ut = threshold_velocity(tuned.reff_dust, tuned.den_dust, np.array([[1.2]]), tuned)
        expected = dust_emission(
            np.array([[20.0 if thin else wind]]), ut, gwet, np.ones((1, 1)), erod, settings=tuned
        )
        np.testing.assert_array_equal(_ginoux_driver(tuned, wind=wind, dz=dz)["flux"], expected)
    assert tuned.layer_cutoff != base.layer_cutoff


def test_default_numbers_are_pinned_so_a_default_drift_fails(cell):
    """Defaults are the WRF values; a 1e-6 drift in any of them must show here."""
    rhoa = np.array([[1.2]])
    np.testing.assert_allclose(
        threshold_velocity(REFF_DUST, DEN_DUST, rhoa).ravel(),
        [
            2.503409201494799,
            1.5354480450676777,
            1.0242925179416447,
            0.6393881267105276,
            0.4185922464702874,
        ],
        rtol=1e-9,
        atol=0,
    )
    flux = dust_emission(**{k: v for k, v in cell.items() if k != "settings"})
    assert flux.min() > 0
    np.testing.assert_allclose(
        flux.ravel(),
        [
            5.4700362999389964e-08,
            1.5068954815102543e-07,
            1.5805018774164032e-07,
            1.6359281097536842e-07,
            1.6677227165082786e-07,
        ],
        rtol=1e-9,
        atol=0,
    )
    driver = _ginoux_driver(None)["flux"].ravel()
    assert driver.min() > 0
    np.testing.assert_allclose(
        driver,
        [
            2.2611264098860778e-07,
            1.0398010136107253e-06,
            1.0664995107005286e-06,
            1.0866037025243267e-06,
            1.0981362358790548e-06,
        ],
        rtol=1e-9,
        atol=0,
    )


# --- shape / contract ---------------------------------------------------
def test_output_shape(cell):
    assert dust_emission(**cell).shape == (1, 1, 5)


def test_all_fluxes_nonnegative(cell):
    assert (dust_emission(**cell) >= 0.0).all()


def test_signature_has_no_frlake():
    import inspect

    params = inspect.signature(dust_emission).parameters
    assert "frlake" not in params, "dust_opt=1 has no lake-fraction term"


# --- the core fix: per-bin threshold -----------------------------------
def test_per_bin_threshold_is_used(cell):
    """
    Flux ratio between bins must follow frac_s_i*(w-u_t_i) / frac_s_j*(w-u_t_j),
    i.e. the per-bin threshold must enter the flux (not a single bin mean).
    """
    c = cell
    F = dust_emission(**c)[0, 0, :]
    w = c["w10m"][0, 0]
    ut = c["u_t"][0, 0, :] * (1.2 + 0.2 * np.log10(c["gwet"][0, 0]))
    ut = np.maximum(ut, 0.0)
    expect = FRAC_S * (w - ut)  # erod equal across bins here
    expect = expect / expect[0]
    got = F / F[0]
    assert np.allclose(got, expect, rtol=1e-12)


def test_bin_mean_would_differ(cell):
    """Guard: a single bin-mean threshold gives a different size split."""
    c = cell
    F_binwise = dust_emission(**c)[0, 0, :]
    c_mean = dict(c)
    c_mean["u_t"] = np.full_like(c["u_t"], c["u_t"].mean())
    F_mean = dust_emission(**c_mean)[0, 0, :]
    split_bw = F_binwise / F_binwise.sum()
    split_mn = F_mean / F_mean.sum()
    assert not np.allclose(split_bw, split_mn, atol=1e-4)


# --- vectorized vs scalar transcription of source_du -------------------
def test_vectorized_matches_scalar():
    rng = np.random.default_rng(0)
    nx, ny = 9, 7
    rhoa = rng.uniform(0.9, 1.3, (nx, ny))
    kw = dict(
        w10m=rng.uniform(0.0, 25.0, (nx, ny)),
        u_t=threshold_velocity(REFF_DUST, DEN_DUST, rhoa),
        gwet=rng.uniform(0.0, 0.7, (nx, ny)),
        oro=rng.choice([LAND, 2.0], (nx, ny)),
        erod=rng.uniform(0.0, 1.0, (nx, ny, NDCLS)),
        settings=GinouxSettings(),
        month=1,
    )
    F_vec = dust_emission(**kw)
    F_scl = _dust_emission_scalar(
        **{key: value for key, value in {**kw, "ch_dust": CH_DUST}.items() if key != "settings"}
    )
    assert np.allclose(F_vec, F_scl, rtol=0.0, atol=1e-300) or np.max(
        np.abs(F_vec - F_scl)
    ) < 1e-13 * max(1.0, np.max(np.abs(F_scl)))


# --- threshold formula vs WRF CGS expression ---------------------------
def test_threshold_matches_wrf_cgs():
    def u_ts0_wrf(reff_m, den_kgm3, rhoa_kgm3, g=GRAV):
        g0 = g * 1.0e2
        den = den_kgm3 * 1.0e-3
        diam = 2.0 * reff_m * 1.0e2
        rhoa = rhoa_kgm3 * 1.0e-3
        return (
            0.13
            * 1.0e-2
            * np.sqrt(den * g0 * diam / rhoa)
            * np.sqrt(1.0 + 0.006 / den / g0 / diam**2.5)
            / np.sqrt(1.928 * (1331.0 * diam**1.56 + 0.38) ** 0.092 - 1.0)
        )

    rhoa = 1.2
    wrf = np.array([u_ts0_wrf(r, d, rhoa) for r, d in zip(REFF_DUST, DEN_DUST)])
    py = threshold_velocity(REFF_DUST, DEN_DUST, np.array([[rhoa]]))[0, 0, :]
    assert np.max(np.abs(wrf - py)) < 1e-13


def test_threshold_decreases_with_size():
    u_t = threshold_velocity(REFF_DUST, DEN_DUST, np.full((1, 1), 1.2))
    assert np.all(np.diff(u_t[0, 0, :]) < 0)


# --- cutoffs -----------------------------------------------------------
def test_zero_over_ocean(cell):
    c = dict(cell)
    c["oro"] = np.array([[2.0]])
    assert (dust_emission(**c) == 0.0).all()


def test_zero_wet_soil(cell):
    c = dict(cell)
    c["gwet"] = np.array([[0.5]])
    assert (dust_emission(**c) == 0.0).all()


def test_wet_wind_above_100_emits_because_wrf_uses_a_threshold(cell):
    c = {**cell, "gwet": np.array([[0.5]]), "w10m": np.array([[101.0]])}
    assert (dust_emission(**c) > 0).all()


def test_negative_coefficient_below_threshold_emits_after_product_clipping(cell):
    c = {**cell, "w10m": np.array([[0.2]]), "settings": replace(cell["settings"], ch_dust=-CH_DUST)}
    with pytest.warns(UserWarning, match="ch_dust"):
        assert (dust_emission(**c) > 0).all()


def test_ch_dust_selects_each_bin_at_start_month(cell):
    table = CH_DUST.copy()
    table[:, 1] = table[:, 0] * np.arange(1, 6)
    base = dust_emission(**cell)
    selected = dust_emission(
        **{**cell, "settings": replace(cell["settings"], ch_dust=table), "month": 2}
    )
    np.testing.assert_allclose(selected[0, 0], base[0, 0] * np.arange(1, 6))


def test_sea_skips_invalid_inputs_without_warning(cell):
    c = {
        **cell,
        "oro": np.array([[2.0]]),
        "gwet": np.array([[np.nan]]),
        "erod": np.full((1, 1, 3), np.nan),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert (dust_emission(**c) == 0).all()


def test_land_erod_warning_keeps_wrf_arithmetic(cell):
    c = {**cell, "erod": np.full((1, 1, 3), -0.2)}
    with pytest.warns(UserWarning, match="erod"):
        assert (dust_emission(**c) >= 0).all()


def test_land_gwet_warning_keeps_wrf_threshold(cell):
    """Saturation above one warns while source_du still uses its wet threshold."""
    c = {**cell, "gwet": np.array([[1.2]]), "w10m": np.array([[101.0]])}
    with pytest.warns(UserWarning, match="gwet"):
        assert (dust_emission(**c) > 0).all()


def test_wrong_ch_dust_shape_is_an_error(cell):
    """A missing monthly column cannot be interpreted as WRF ch_dust."""
    with pytest.raises(ValueError, match="ch_dust"):
        dust_emission(**{**cell, "settings": replace(cell["settings"], ch_dust=np.ones(5))})


def test_initialize_warns_on_invalid_land_erod(tmp_path):
    """Static land erodibility warnings retain the loaded WRF values."""
    e_f = tmp_path / "erod.npy"
    o_f = tmp_path / "oro.npy"
    np.save(e_f, np.full((1, 1, 3), -0.2))
    np.save(o_f, np.ones((1, 1)))
    with pytest.warns(UserWarning, match="erod"):
        erod, _ = initialize(e_f, o_f)
    assert erod[0, 0, 0] == -0.2


def test_driver_rejects_invalid_land_soil_type(cell):
    """The WRF porosity table has only soil types 1 through 19."""
    args = dict(
        dust=np.zeros((1, 2, 1, 5)),
        rho_phy=np.ones((1, 2, 1)),
        dz8w=np.ones((1, 2, 1)),
        dt=1.0,
        u10=np.ones((1, 1)),
        v10=np.zeros((1, 1)),
        u_phy=np.ones((1, 2, 1)),
        v_phy=np.zeros((1, 2, 1)),
        smois=np.ones((1, 1, 1)),
        isltyp=np.array([[20]]),
        oro=np.ones((1, 1)),
        erod=np.ones((1, 1, 3)),
        emis_dust=np.zeros((1, 1, 5)),
        dustin=np.zeros((1, 1, 5)),
    )
    with pytest.raises(ValueError, match="isltyp"):
        ginoux_dust_driver(**args)
    args["oro"][:] = 2.0
    assert (ginoux_dust_driver(**args)["flux"] == 0).all()


def test_driver_thin_layer_uses_model_wind_and_updates_accumulators(cell):
    args = dict(
        dust=np.ones((1, 2, 1, 5)),
        rho_phy=np.ones((1, 2, 1)),
        dz8w=np.full((1, 2, 1), 11.0),
        dt=2.0,
        u10=np.array([[0.0]]),
        v10=np.array([[0.0]]),
        u_phy=np.full((1, 2, 1), 20.0),
        v_phy=np.zeros((1, 2, 1)),
        smois=np.full((1, 1, 1), 0.01),
        isltyp=np.array([[3]]),
        oro=np.array([[1.0]]),
        erod=np.full((1, 1, 3), 0.5),
        emis_dust=np.ones((1, 1, 5)),
        dustin=np.ones((1, 1, 5)),
    )
    out = ginoux_dust_driver(**args)
    assert (out["flux"] > 0).all()
    np.testing.assert_allclose(out["emis_dust"], 1 + out["flux"] * 2)
    np.testing.assert_allclose(out["dust"][:, 0], 1 + out["flux"] * 2 / 11 * 1e9)
    args["dz8w"][:] = 12.0
    assert (ginoux_dust_driver(**args)["flux"] == 0).all()


def test_driver_chem_opt_uses_tiny_start_and_writes_dustin(cell):
    args = dict(
        dust=np.full((1, 2, 1, 5), 3.0),
        rho_phy=np.ones((1, 2, 1)),
        dz8w=np.full((1, 2, 1), 50.0),
        dt=1.0,
        u10=np.array([[20.0]]),
        v10=np.array([[0.0]]),
        u_phy=np.zeros((1, 2, 1)),
        v_phy=np.zeros((1, 2, 1)),
        smois=np.full((1, 1, 1), 0.01),
        isltyp=np.array([[3]]),
        oro=np.array([[1.0]]),
        erod=np.full((1, 1, 3), 0.5),
        emis_dust=np.zeros((1, 1, 5)),
        dustin=np.zeros((1, 1, 5)),
    )
    for chem_opt in (2, 11):
        out = ginoux_dust_driver(**args, chem_opt=chem_opt)
        np.testing.assert_array_equal(out["dust"], args["dust"])
        np.testing.assert_allclose(out["dustin"], 1e-16 + out["flux"] / 50 * 1e9)


def test_negative_air_density_gives_zero_threshold_like_gfortran(cell):
    """
    Negative air density makes sqrt(.../rhoa) NaN. gfortran MAX(0, NaN) is 0
    (F L193), so WRF treats the threshold as 0 and the land cell still
    emits a finite flux. np.maximum would return NaN and poison the tracers.
    A comparison with the compiled pinned Fortran covers the same cells.
    """
    args = dict(
        dust=np.zeros((1, 2, 1, 5)),
        rho_phy=np.full((1, 2, 1), -1.0),
        dz8w=np.full((1, 2, 1), 50.0),
        dt=2.0,
        u10=np.array([[12.0]]),
        v10=np.zeros((1, 1)),
        u_phy=np.zeros((1, 2, 1)),
        v_phy=np.zeros((1, 2, 1)),
        smois=np.full((1, 1, 1), 0.03),
        isltyp=np.array([[3]]),
        oro=np.ones((1, 1)),
        erod=np.full((1, 1, 3), 0.3),
        emis_dust=np.zeros((1, 1, 5)),
        dustin=np.zeros((1, 1, 5)),
    )
    with np.errstate(invalid="ignore"):
        out = ginoux_dust_driver(**args)
    expect = CH_DUST[:, 0] * FRAC_S * 0.3 * 12.0**3
    assert np.all(np.isfinite(out["flux"])) and np.all(np.isfinite(out["dust"]))
    np.testing.assert_allclose(out["flux"][0, 0], expect, rtol=1e-12)


def test_zero_below_threshold(cell):
    c = dict(cell)
    c["w10m"] = np.array([[0.2]])
    assert (dust_emission(**c) == 0.0).all()


def test_moisture_raises_threshold(cell):
    dry = dict(cell)
    dry["gwet"] = np.array([[0.01]])
    moist = dict(cell)
    moist["gwet"] = np.array([[0.40]])
    assert dust_emission(**moist).sum() < dust_emission(**dry).sum()


# --- scaling -----------------------------------------------------------
def test_scales_linearly_with_ch_dust(cell):
    F1 = dust_emission(**cell)
    F2 = dust_emission(
        **{**cell, "settings": replace(cell["settings"], ch_dust=cell["settings"].ch_dust * 2.0)}
    )
    assert np.isclose(F2.sum(), F1.sum() * 2.0, rtol=1e-12)


def test_scales_linearly_with_erod(cell):
    F1 = dust_emission(**cell)
    F2 = dust_emission(**{**cell, "erod": cell["erod"] * 2.0})
    assert np.isclose(F2.sum(), F1.sum() * 2.0, rtol=1e-12)


# --- source-verified parameters ----------------------------------------
def test_params_match_source():
    assert np.allclose(REFF_DUST, np.array([0.73, 1.4, 2.4, 4.5, 8.0]) * 1e-6)
    assert DEN_DUST[0] == 2500.0 and np.all(DEN_DUST[1:] == 2650.0)
    assert np.allclose(FRAC_S, [0.1, 0.25, 0.25, 0.25, 0.25])
    assert np.isclose(FRAC_S.sum(), 1.1)
    assert np.array_equal(IPOINT, np.array([3, 2, 2, 2, 2]) - 1)
    assert CH_DUST.shape == (5, 12) and np.all(CH_DUST == 0.8e-9)


def test_sand_class_unused():
    """ipoint never selects class 0 (Sand), per WRF ipoint=(3,2,2,2,2)."""
    assert 0 not in IPOINT


# --- vectorized grid ---------------------------------------------------
def test_vectorized_grid():
    nx, ny, nb = 12, 10, 5
    rng = np.random.default_rng(1)
    rhoa = rng.uniform(0.9, 1.3, (nx, ny))
    F = dust_emission(
        w10m=rng.uniform(0, 20, (nx, ny)),
        u_t=threshold_velocity(REFF_DUST, DEN_DUST, rhoa),
        gwet=rng.uniform(0, 0.45, (nx, ny)),
        oro=rng.choice([LAND, 2.0], (nx, ny)),
        erod=rng.uniform(0, 1, (nx, ny, NDCLS)),
    )
    assert F.shape == (nx, ny, nb)
    assert (F >= 0.0).all()


# --- initialize() ------------------------------------------------------
def test_initialize_missing_file():
    with pytest.raises(FileNotFoundError):
        initialize("no_erod.npy", "no_oro.npy")


def test_initialize_valid(tmp_path):
    e_f = tmp_path / "erod.npy"
    o_f = tmp_path / "oro.npy"
    np.save(e_f, np.full((6, 6, NDCLS), 0.4))
    np.save(o_f, np.ones((6, 6)))
    erod, oro = initialize(str(e_f), str(o_f))
    assert erod.shape == (6, 6, NDCLS) and oro.shape == (6, 6)


# ---------------------------------------------------------------------------
# Missing inputs: one warning per call, no change of any number
# ---------------------------------------------------------------------------
def _calls(function, **kwargs):
    """Result of `function` and the warnings of the scheme (UserWarning) that it gave."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = function(**kwargs)
    return result, [w for w in caught if issubclass(w.category, UserWarning)]


def _gap(value, fill=np.nan):
    return np.full_like(np.asarray(value, dtype=float), fill)


def _grid(cell, n):
    """`n` copies of the cell along x, so a test can break one cell and keep the others."""
    out = dict(cell)
    for name in ("w10m", "u_t", "gwet", "oro", "erod"):
        out[name] = np.repeat(np.asarray(cell[name]), n, axis=0).astype(float)
    return out


@pytest.mark.parametrize("name", ["w10m", "u_t", "gwet", "oro", "erod"])
def test_a_missing_flux_input_warns_once_by_name_and_leaves_the_flux_unchanged(cell, name):
    """A NaN input used to give a quiet wrong flux; the warning must name it, and only it."""
    inputs = {**cell, name: _gap(cell[name])}
    result, caught = _calls(dust_emission, **inputs)
    assert [str(w.message) for w in caught] == [f"missing values in: {name} (1 cell)"]
    assert caught[0].category is GinouxInputWarning
    np.testing.assert_array_equal(result, ginoux_module._dust_emission(**inputs))


@pytest.mark.parametrize("fill", [1.0e36, np.inf, -1.0e30])
def test_fill_values_count_as_missing_because_host_files_use_1e36(cell, fill):
    _, caught = _calls(dust_emission, **{**cell, "w10m": _gap(cell["w10m"], fill)})
    assert [str(w.message) for w in caught] == ["missing values in: w10m (1 cell)"]


def test_the_message_counts_cells_per_input_in_one_warning(cell):
    inputs = _grid(cell, 4)
    inputs["w10m"][:3] = np.nan
    inputs["gwet"][2] = np.nan
    _, caught = _calls(dust_emission, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: w10m (3 cells), gwet (1 cell)"]


def test_one_missing_value_gives_no_second_warning_from_the_old_range_checks(cell):
    """Erodibility, saturation and wind used to warn 'outside' for NaN: one cause, one message."""
    for name in ("erod", "gwet", "w10m"):
        _, caught = _calls(dust_emission, **{**cell, name: _gap(cell[name])})
        assert len(caught) == 1, name


def test_missing_values_on_water_cells_do_not_warn_because_nothing_is_calculated_there(cell):
    inputs = _grid(cell, 2)
    inputs["oro"][1] = 2.0
    for name in ("w10m", "u_t", "gwet", "erod"):
        inputs[name][1] = np.nan
    flux, caught = _calls(dust_emission, **inputs)
    assert caught == []
    assert flux[1].sum() == 0.0
    np.testing.assert_array_equal(flux[0], dust_emission(**cell)[0])


def test_a_missing_land_mask_counts_on_every_cell_because_it_decides_if_the_cell_is_land(cell):
    inputs = _grid(cell, 2)
    inputs["oro"][:] = np.nan
    _, caught = _calls(dust_emission, **inputs)
    assert [str(w.message) for w in caught] == ["missing values in: oro (2 cells)"]


def test_a_gap_in_the_unused_sand_class_does_not_warn_because_ipoint_never_selects_it(cell):
    erod = np.array(cell["erod"], dtype=float)
    erod[..., 0] = np.nan
    _, caught = _calls(dust_emission, **{**cell, "erod": erod})
    assert caught == []
    erod = np.array(cell["erod"], dtype=float)
    erod[..., 1] = np.nan
    _, caught = _calls(dust_emission, **{**cell, "erod": erod})
    assert len(caught) == 1


def test_a_gap_in_the_threshold_does_not_warn_on_wet_soil_because_the_wet_value_is_used(cell):
    """Wet cells take the fixed wet threshold, so the dry threshold is not read there."""
    wet = {**cell, "gwet": np.array([[0.6]]), "u_t": _gap(cell["u_t"])}
    _, caught = _calls(dust_emission, **wet)
    assert caught == []


# --- driver ---
def _driver_args(dz=15.0, **changes):
    """One land cell. dz above 12 m takes the 10-m wind, below it the model wind."""
    args = dict(
        dust=np.full((1, 2, 1, 5), 10.0),
        rho_phy=np.full((1, 2, 1), 1.2),
        dz8w=np.full((1, 2, 1), dz),
        dt=60.0,
        u10=np.full((1, 1), 12.0),
        v10=np.zeros((1, 1)),
        u_phy=np.full((1, 2, 1), 12.0),
        v_phy=np.zeros((1, 2, 1)),
        smois=np.full((1, 1, 1), 0.034),
        isltyp=np.array([[1]]),
        oro=np.ones((1, 1)),
        erod=np.full((1, 1, 3), 0.5),
        emis_dust=np.zeros((1, 1, 5)),
        dustin=np.zeros((1, 1, 5)),
    )
    args.update(changes)
    return args


def _gap_in(args, name):
    changed = dict(args)
    value = np.array(args[name], dtype=float) if np.ndim(args[name]) else float(args[name])
    if name in ("dust", "rho_phy", "dz8w", "u_phy", "v_phy"):
        value[:, 0] = np.nan  # level 1 is the one the driver reads
        changed[name] = value
    else:
        changed[name] = _gap(value)
    return changed


@pytest.mark.parametrize(
    "name,config",
    [
        ("dust", {}),
        ("rho_phy", {}),
        ("dz8w", {}),
        ("dt", {}),
        ("u10", {}),
        ("v10", {}),
        ("u_phy", dict(dz=10.0)),
        ("v_phy", dict(dz=10.0)),
        ("smois", {}),
        ("oro", {}),
        ("erod", {}),
        ("emis_dust", {}),
    ],
)
def test_driver_warns_once_by_name_for_each_missing_input_and_not_twice(name, config):
    """The driver calls the flux function inside; a user must not see two warnings."""
    args = _driver_args(**config)
    _, caught = _calls(ginoux_dust_driver, **_gap_in(args, name))
    assert [str(w.message) for w in caught] == [f"missing values in: {name} (1 cell)"]
    assert caught[0].category is GinouxInputWarning


@pytest.mark.parametrize(
    "name,config",
    [("u_phy", {}), ("v_phy", {}), ("u10", dict(dz=10.0)), ("v10", dict(dz=10.0))],
)
def test_driver_does_not_warn_for_the_wind_that_the_layer_thickness_does_not_select(name, config):
    """dz8w picks the wind: the other pair is never read, so a gap there changes nothing."""
    _, caught = _calls(ginoux_dust_driver, **_gap_in(_driver_args(**config), name))
    assert caught == []


def test_driver_counts_the_tracers_only_if_the_chemistry_option_reads_them():
    """chem_opt 2 and 11 start from 1e-16, so the incoming tracers are not read."""
    args = _driver_args(chem_opt=2)
    _, caught = _calls(ginoux_dust_driver, **_gap_in(args, "dust"))
    assert caught == []


def test_driver_dustin_is_only_handed_back_so_a_missing_value_in_it_does_not_warn():
    args = _driver_args()
    _, caught = _calls(ginoux_dust_driver, **_gap_in(args, "dustin"))
    assert caught == []


def test_driver_numbers_do_not_change_when_the_check_is_added():
    """The result with a NaN input is what the calculation gives, bit for bit."""
    args = _driver_args(dz=10.0)
    changed = _gap_in(args, "rho_phy")
    with np.errstate(all="ignore"):
        reference = ginoux_module._ginoux_dust_driver(**changed)
    result, _ = _calls(ginoux_dust_driver, **changed)
    for name in result:
        np.testing.assert_array_equal(result[name], reference[name])


def test_driver_missing_values_on_water_cells_do_not_warn():
    args = _driver_args()
    for name, value in list(args.items()):
        if np.ndim(value) and name != "dustin":
            args[name] = np.concatenate([value, value], axis=0).astype(float)
    args["oro"][1] = 2.0
    for name in ("rho_phy", "dz8w", "u10", "v10", "u_phy", "v_phy", "smois", "erod", "emis_dust"):
        args[name][1] = np.nan
    args["isltyp"] = np.array([[1], [999]])
    args["dust"][1] = np.nan
    args["dustin"] = np.concatenate([args["dustin"], args["dustin"]], axis=0)
    result, caught = _calls(ginoux_dust_driver, **args)
    assert caught == []
    assert (result["flux"][1] == 0).all()


def test_driver_missing_land_mask_warns_even_when_no_cell_is_land():
    """With oro missing, every cell looks like sea and the driver returns at once."""
    _, caught = _calls(ginoux_dust_driver, **_gap_in(_driver_args(), "oro"))
    assert [str(w.message) for w in caught] == ["missing values in: oro (1 cell)"]


def test_driver_missing_chem_opt_is_an_error_because_it_selects_the_output():
    with pytest.raises(ValueError, match="chem_opt"):
        ginoux_dust_driver(**_driver_args(), chem_opt=np.nan)


# ---------------------------------------------------------------------------
# Settings check
# ---------------------------------------------------------------------------
def _sum_to_two(value):
    return tuple(2.0 * np.asarray(value))


# Every field has an entry. `limits`: (kind, bad value) pairs, kind "error" or "warn".
# `good`: a value that is not the default and must give no warning. `why`: why a field has no
# limit besides "finite number".
GINOUX_SETTING_RULES = {
    "reff_dust": dict(
        limits=[("error", (-1e-6, *REFF_DUST[1:])), ("error", (1e-6,) * 3)],
        good=tuple(REFF_DUST * 1.1),
    ),
    "den_dust": dict(
        limits=[("error", (0.0, *DEN_DUST[1:])), ("error", (2650.0,) * 3)],
        good=tuple(DEN_DUST * 1.1),
    ),
    "frac_s": dict(
        limits=[
            ("error", (-0.1, *FRAC_S[1:])),
            ("warn", _sum_to_two(FRAC_S)),
            ("error", (0.55, 0.55)),
        ],
        good=(0.2, 0.2, 0.2, 0.25, 0.25),
    ),
    "ipoint": dict(
        limits=[
            ("error", (-1, 1, 1, 1, 1)),
            ("error", (0, 1, 1, 1, 3)),
            ("error", (2.0, 1.0, 1.0, 1.0, 1.0)),
            ("error", (1, 1, 1)),
        ],
        good=(2, 2, 1, 1, 1),
    ),
    "porosity": dict(
        limits=[
            ("error", (0.0, *POROSITY[1:])),
            ("error", (*POROSITY[:-1], 1.5)),
            ("error", (0.4,) * 5),
        ],
        good=tuple(POROSITY * 0.9),
    ),
    "ch_dust": dict(
        limits=[
            ("error", np.full((5, 12), np.nan)),
            ("error", np.ones(5)),
            ("error", np.ones((3, 4))),
        ],
        why="a negative coefficient is allowed: the call warns and WRF cuts the product at 0",
        good=0.5 * CH_DUST,
    ),
    "layer_cutoff": dict(limits=[("error", 0.0), ("error", -12.0)], good=18.0),
    "wet_cutoff": dict(limits=[("error", 0.0), ("error", -0.5)], good=0.4),
    "wet_threshold": dict(limits=[("error", 0.0), ("error", -100.0)], good=90.0),
    "moisture_base": dict(why="an offset of the moisture factor: any sign works", good=1.3),
    "moisture_log": dict(why="a slope of the moisture factor: any sign works", good=0.3),
    "moisture_floor": dict(limits=[("error", 0.0), ("error", -1e-3)], good=2.0e-3),
    "threshold_scale": dict(limits=[("error", -0.13)], good=0.14),
    "threshold_cohesion": dict(limits=[("error", -6.0e-7)], good=7.0e-7),
    "threshold_drag": dict(limits=[("error", 0.0), ("error", -1.9)], good=2.0),
    "threshold_size": dict(limits=[("error", -1331.0)], good=1400.0),
    "threshold_offset": dict(why="an offset: any sign works", good=0.4),
    "threshold_size_power": dict(why="an exponent: any sign works", good=1.5),
    "threshold_drag_power": dict(why="an exponent: any sign works", good=0.09),
    "threshold_diameter_power": dict(why="an exponent: any sign works", good=2.4),
}


def test_every_setting_has_an_entry_in_the_limit_table():
    """A new field without a rule must fail here, so no setting is left unchecked by accident."""
    assert set(tunable_names(GinouxSettings)) == set(GINOUX_SETTING_RULES)
    for name, rule in GINOUX_SETTING_RULES.items():
        assert rule.get("limits") or rule.get("why"), f"{name}: give a limit or say why none"


def test_default_settings_give_no_warning_and_no_error():
    """The source frac_s sum to 1.1, not 1; the defaults must stay silent."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        GinouxSettings()


@pytest.mark.parametrize("name", sorted(GINOUX_SETTING_RULES))
def test_a_good_value_that_is_not_the_default_gives_no_warning(name):
    good = GINOUX_SETTING_RULES[name]["good"]
    assert not np.array_equal(good, getattr(GinouxSettings(), name))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        made = GinouxSettings(**{name: good})
    assert np.array_equal(getattr(made, name), good)


def _limit_cases():
    for name, rule in GINOUX_SETTING_RULES.items():
        for index, (kind, value) in enumerate(rule.get("limits", [])):
            yield pytest.param(name, kind, value, id=f"{name}-{kind}-{index}")


@pytest.mark.parametrize("name,kind,value", list(_limit_cases()))
def test_an_impossible_setting_is_refused_and_a_fraction_sum_only_warns(name, kind, value):
    if kind == "error":
        with pytest.raises(ValueError, match=name):
            GinouxSettings(**{name: value})
    else:
        with pytest.warns(GinouxInputWarning, match=name):
            GinouxSettings(**{name: value})


@pytest.mark.parametrize(
    "name",
    [n for n in GINOUX_SETTING_RULES if np.ndim(getattr(GinouxSettings(), n)) == 0],
)
def test_nan_in_any_numeric_setting_raises_because_no_result_follows_from_it(name):
    with pytest.raises(ValueError, match=name):
        GinouxSettings(**{name: np.nan})


def test_frac_s_that_does_not_sum_to_its_source_total_warns_and_still_scales_the_flux(cell):
    """The flux is the sum over bins weighted by frac_s, so a sum of 2.2 doubles it."""
    with pytest.warns(GinouxInputWarning, match=r"sum to 2\.2, not 1\.1"):
        doubled = GinouxSettings(frac_s=_sum_to_two(FRAC_S), ch_dust=CH_DUST.copy())
    base = dust_emission(**{k: v for k, v in cell.items() if k != "settings"})
    flux = dust_emission(**{**cell, "settings": doubled})
    np.testing.assert_allclose(flux, 2.0 * base, rtol=1e-14)


def test_ipoint_zero_is_the_sand_class_because_the_table_is_zero_based():
    """The stored default is the Fortran (3,2,2,2,2) minus 1, so 0 is a valid class here."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        GinouxSettings(ipoint=(0, 1, 1, 1, 1))
    with pytest.raises(ValueError, match="ipoint"):
        GinouxSettings(ipoint=(-1, 1, 1, 1, 1))


def test_per_cell_ch_dust_works_and_sea_cell_values_are_not_checked(cell):
    grid = _grid(cell, 3)
    grid["oro"][2] = 2.0
    table = np.broadcast_to(CH_DUST, (3, 1, 5, 12)).copy()
    table[2] = np.nan
    table[1] = 2.0 * CH_DUST
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        settings = GinouxSettings(ch_dust=table)
        flux = dust_emission(**{**grid, "settings": settings})
    base = dust_emission(**{k: v for k, v in cell.items() if k != "settings"})
    np.testing.assert_array_equal(flux[0], base[0])
    np.testing.assert_allclose(flux[1], 2.0 * base[0], rtol=1e-14)
    assert (flux[2] == 0).all()


def test_per_cell_ch_dust_with_nan_on_a_land_cell_raises_at_the_call(cell):
    grid = _grid(cell, 2)
    table = np.broadcast_to(CH_DUST, (2, 1, 5, 12)).copy()
    table[1] = np.nan
    settings = GinouxSettings(ch_dust=table)
    with pytest.raises(ValueError, match="ch_dust"):
        dust_emission(**{**grid, "settings": settings})


def test_replace_checks_the_new_settings():
    """Sensitivity runs use dataclasses.replace; a bad value must not slip in that way."""
    with pytest.raises(ValueError, match="wet_threshold"):
        replace(GinouxSettings(), wet_threshold=0.0)
