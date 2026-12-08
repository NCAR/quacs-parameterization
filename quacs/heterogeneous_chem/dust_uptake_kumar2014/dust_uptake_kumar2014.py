"""Gas uptake on five GOCART dust bins, after Kumar et al. (2014) in WRF-Chem 3.4.1."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, fields

import numpy as np

GASES = (
    "o3", "hno3", "no2", "no3", "n2o5", "oh", "ho2", "h2o2", "so2", "ch3cooh", "ch3oh", "ch2o",
)  # fmt: skip

AGING = ("off", "nitrate", "sulfate", "both", "saturated")


def _setting(value, source, what):
    return field(default=value, metadata={"source": source, "what": what})


@dataclass(frozen=True)
class DustUptakeKumar2014Settings:
    # Source keys: HD=module_hetrxn_dust.F, UP=kpp_mechd_ibu_mozcart.inc,
    # NI=kpp_mechd_ib_mozcart.inc, EQN=mozcart.eqn, WK=module_wkppc_constants.F.
    # AG=kpp_mechd_ib_mozcart.inc and AU=kpp_mechd_ibu_mozcart.inc of the aging run
    # with both coats. "added" marks a setting that the source does not have.
    # Air and dust constants.
    avogadro: float = _setting(6.022e23, "HD:5", "molecules per mol")
    ventilation: float = _setting(1.0, "HD:6", "ventilation coefficient")
    boltzmann: float = _setting(1.380658e-16, "HD:7", "Boltzmann constant, erg/K")
    air_mw: float = _setting(28.97, "HD:8", "air molar mass, g/mol")
    air_molecule_mass: float = _setting(4.82069e-23, "HD:9", "mass of one air molecule, g")
    air_diameter: float = _setting(3.67e-8, "HD:10", "air molecule diameter, cm")
    gas_constant: float = _setting(8.31451e7, "HD:11", "gas constant, erg/K/mol")
    pi: float = _setting(3.1415926, "HD:12", "pi as the source writes it")
    radii_cm: tuple = _setting((0.73e-4, 1.4e-4, 2.4e-4, 4.5e-4, 8.0e-4), "HD:22", "dust radii, cm")
    densities: tuple = _setting((2.5, 2.65, 2.65, 2.65, 2.65), "HD:24", "dust densities, g/cm3")
    # Host steps.
    host_density_unit: float = _setting(1e-3, "WK:16", "kg/m3 to g/cm3")
    host_air_mw: float = _setting(28.97, "WK:9", "air molar mass in the number density, g/mol")
    host_avogadro: float = _setting(6.022e23, "WK:6", "molecules per mol in the number density")
    es_unit: float = _setting(1000.0, "UP:5", "kPa to Pa")
    es_scale: float = _setting(0.6112, "UP:5", "saturation vapour pressure at 273.15 K, kPa")
    es_slope: float = _setting(17.67, "UP:5", "saturation vapour pressure slope")
    es_t_ref: float = _setting(273.15, "UP:5", "saturation reference temperature, K")
    es_t_offset: float = _setting(29.65, "UP:5", "saturation temperature offset, K")
    qvs_factor: float = _setting(1.0, "UP:6; added", "0.622 gives the true saturation mixing ratio")
    rh_min: float = _setting(0.0, "UP:10", "lowest relative humidity")
    rh_max: float = _setting(1.0, "UP:10", "highest relative humidity")
    dust_floor: float = _setting(0.0, "UP:15-19", "lowest dust amount, ug/kg")
    # Numbers in the rate formula.
    mean_free_path: str = _setting("air", "HD:79; added", "'air' as the source, or 'gas'")
    dv_numerator: float = _setting(5.0, "HD:76", "diffusion numerator")
    dv_denominator: float = _setting(16.0, "HD:76", "diffusion denominator")
    dv_pi_factor: float = _setting(2.0, "HD:76", "factor of pi in the diffusion root")
    eta_numerator: float = _setting(5.0, "HD:77", "viscosity numerator")
    eta_denominator: float = _setting(16.0, "HD:77", "viscosity denominator")
    speed_factor: float = _setting(8.0, "HD:78", "mean molecular speed factor")
    mean_free_path_factor: float = _setting(2.0, "HD:79", "air mean free path factor")
    gas_mean_free_path_factor: float = _setting(3.0, "added", "factor in 3 Dv / c, 'gas' only")
    sphere_numerator: float = _setting(4.0, "HD:88", "sphere volume numerator")
    sphere_denominator: float = _setting(3.0, "HD:88", "sphere volume denominator")
    dust_unit: float = _setting(1e-9, "HD:90", "ug/kg to g/g")
    chi_numerator: float = _setting(4.0, "HD:94", "Knudsen factor numerator in chi")
    chi_denominator: float = _setting(3.0, "HD:94", "Knudsen factor denominator in chi")
    chi_offset: float = _setting(0.71, "HD:94", "offset in chi")
    chi_one: float = _setting(1.0, "HD:94", "one in the chi denominator")
    kmt_factor: float = _setting(4.0, "HD:95", "factor in 4 pi Dv")
    kmt_one: float = _setting(1.0, "HD:95", "one in the rate denominator")
    gamma_factor: float = _setting(4.0, "HD:95", "factor of (1 - gamma)")
    gamma_one: float = _setting(1.0, "HD:95", "one in (1 - gamma)")
    gamma_denominator: float = _setting(3.0, "HD:95", "factor of gamma in the denominator")
    layer_factor: float = _setting(4.0, "HD:100", "sphere area factor in the full gas layer")
    # Uptake values. A gas with RH edges uses the next value from each edge on.
    o3_rh_edges: tuple = _setting((0.01, 0.05, 0.14, 0.23, 0.32, 0.41), "UP:23-35", "O3 RH edges")
    o3_gammas: tuple = _setting(
        (2.7e-5, 1.51e-5, 5.25e-6, 3.24e-6, 1.46e-6, 1.13e-6, 6.48e-7), "UP:24-36", "O3 uptake"
    )
    hno3_rh_edges: tuple = _setting((0.2, 0.4, 0.6, 0.8), "UP:39-47", "HNO3 RH edges")
    hno3_gammas: tuple = _setting(
        (2.0e-3, 1.4e-2, 6.0e-2, 1.0e-1, 2.1e-1), "UP:40-48", "HNO3 uptake"
    )
    no2_rh_edges: tuple = _setting((), "UP:50", "NO2 RH edges, none")
    no2_gammas: tuple = _setting((2.1e-6,), "UP:50", "NO2 uptake")
    no3_rh_edges: tuple = _setting((), "UP:51", "NO3 RH edges, none")
    no3_gammas: tuple = _setting((0.1,), "UP:51", "NO3 uptake")
    n2o5_rh_edges: tuple = _setting((), "UP:52", "N2O5 RH edges, none")
    n2o5_gammas: tuple = _setting((0.03,), "UP:52", "N2O5 uptake")
    rh_percent: float = _setting(100.0, "UP:56,59", "RH to percent for OH and HO2")
    oh_numerator: float = _setting(0.18, "UP:56", "dry OH uptake")
    oh_offset: float = _setting(1.0, "UP:56", "offset in the OH denominator")
    oh_power: float = _setting(0.36, "UP:56", "RH power for OH")
    ho2_numerator: float = _setting(1.2, "UP:59", "HO2 numerator")
    ho2_offset: float = _setting(18.7, "UP:59", "offset in the HO2 denominator")
    ho2_power: float = _setting(1.1, "UP:59", "RH power for HO2")
    h2o2_rh_edges: tuple = _setting(
        (0.15, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.65), "UP:63-79", "H2O2 RH edges"
    )
    h2o2_gammas: tuple = _setting(
        (2.0e-3, 2.06e-3, 2.06e-3, 2.16e-3, 2.28e-3, 2.51e-3, 2.71e-3, 2.96e-3, 3.04e-3),
        "UP:64-80",
        "H2O2 uptake",
    )
    so2_rh_edges: tuple = _setting((0.33, 0.76, 0.84), "UP:83-89", "SO2 RH edges")
    so2_gammas: tuple = _setting((3.0e-5, 7.5e-5, 1.23e-4, 6.89e-4), "UP:84-90", "SO2 uptake")
    ch3cooh_rh_edges: tuple = _setting((), "UP:92", "CH3COOH RH edges, none")
    ch3cooh_gammas: tuple = _setting((1.0e-3,), "UP:92", "CH3COOH uptake")
    ch3oh_rh_edges: tuple = _setting((), "UP:93", "CH3OH RH edges, none")
    ch3oh_gammas: tuple = _setting((1.0e-5,), "UP:93", "CH3OH uptake")
    ch2o_rh_edges: tuple = _setting((), "UP:94", "CH2O RH edges, none")
    ch2o_gammas: tuple = _setting((1.0e-5,), "UP:94", "CH2O uptake")
    # Gas molar masses (g/mol) and diameters (cm). The source uses the air diameter for each gas.
    mw_o3: float = _setting(48.0, "UP:24", "O3 molar mass")
    mw_hno3: float = _setting(63.01, "UP:40", "HNO3 molar mass")
    mw_no2: float = _setting(46.0055, "UP:50", "NO2 molar mass")
    mw_no3: float = _setting(62.0049, "UP:51", "NO3 molar mass")
    mw_n2o5: float = _setting(108.01, "UP:52", "N2O5 molar mass")
    mw_oh: float = _setting(17.0074, "UP:57", "OH molar mass")
    mw_ho2: float = _setting(33.0074, "UP:60", "HO2 molar mass")
    mw_h2o2: float = _setting(34.0147, "UP:64", "H2O2 molar mass")
    mw_so2: float = _setting(64.066, "UP:84", "SO2 molar mass")
    mw_ch3cooh: float = _setting(60.05196, "UP:92", "CH3COOH molar mass")
    mw_ch3oh: float = _setting(32.04, "UP:93", "CH3OH molar mass")
    mw_ch2o: float = _setting(30.031, "UP:94", "CH2O molar mass")
    diameter_o3: float = _setting(3.67e-8, "HD:10,76", "O3 diameter")
    diameter_hno3: float = _setting(3.67e-8, "HD:10,76", "HNO3 diameter")
    diameter_no2: float = _setting(3.67e-8, "HD:10,76", "NO2 diameter")
    diameter_no3: float = _setting(3.67e-8, "HD:10,76", "NO3 diameter")
    diameter_n2o5: float = _setting(3.67e-8, "HD:10,76", "N2O5 diameter")
    diameter_oh: float = _setting(3.67e-8, "HD:10,76", "OH diameter")
    diameter_ho2: float = _setting(3.67e-8, "HD:10,76", "HO2 diameter")
    diameter_h2o2: float = _setting(3.67e-8, "HD:10,76", "H2O2 diameter")
    diameter_so2: float = _setting(3.67e-8, "HD:10,76", "SO2 diameter")
    diameter_ch3cooh: float = _setting(3.67e-8, "HD:10,76", "CH3COOH diameter")
    diameter_ch3oh: float = _setting(3.67e-8, "HD:10,76", "CH3OH diameter")
    diameter_ch2o: float = _setting(3.67e-8, "HD:10,76", "CH2O diameter")
    # Products.
    no2_per_hno3: float = _setting(0.5, "EQN:201", "NO2 released per HNO3 lost, day only")
    h2o2_per_oh: float = _setting(0.1, "EQN:206", "H2O2 made per OH lost")
    h2o2_per_ho2: float = _setting(0.05, "EQN:207", "H2O2 made per HO2 lost")
    night_j_no2: float = _setting(0.0, "NI:3", "NO2 photolysis rate that means night, 1/s")
    # Dust aging: one main setting, then its parts. With "off", the parts do nothing.
    aging: str = _setting("off", "added", "off, nitrate, sulfate, both or saturated")
    o3_nitrate_factor: float = _setting(
        None, "added", "O3 uptake on nitrate-coated dust / fresh dust; None uses the table"
    )
    o3_sulfate_factor: float = _setting(
        None, "added", "O3 uptake on sulfate-coated dust / fresh dust; None uses the table"
    )
    o3_nitrate_gammas: tuple = _setting(
        (8.1e-6, 4.53e-6, 1.575e-6, 9.72e-7, 4.38e-7, 3.39e-7, 1.94e-7),
        "AU:72-84",
        "O3 uptake on nitrate-coated dust, at o3_rh_edges",
    )
    o3_sulfate_gammas: tuple = _setting(
        (3.78e-5, 2.11e-5, 7.88e-6, 4.54e-6, 2.04e-6, 1.58e-6, 9.07e-7),
        "AU:88-100",
        "O3 uptake on sulfate-coated dust, at o3_rh_edges",
    )
    nitrate_coat_gases: tuple = _setting(
        ("hno3", "no2", "no3", "n2o5"), "AG:nsd", "gases that make a nitrate coat"
    )
    sulfate_coat_gases: tuple = _setting(("so2",), "AG:nsd", "gases that make a sulfate coat")
    saturated_gases: tuple = _setting(
        ("o3", "oh", "ho2", "h2o2", "ch3cooh", "ch3oh", "ch2o"),
        "AU of the saturated run",
        "gases that coated dust does not take up, 'saturated' only",
    )
    coat_layers: float = _setting(1.0, "HD:100; added", "gas layers that make a full coat")
    coat_molecule_diameter: float = _setting(3.67e-8, "HD:100", "diameter of a coat molecule, cm")
    day_hno3_coat_factor: float = _setting(
        1.0, "AG:3-9; added", "share of HNO3 that coats in daylight; see README"
    )
    gas_floor: float = _setting(0.0, "interface.f90 var lines", "lowest gas amount")
    ppmv_unit: float = _setting(1e-6, "interface.f90 conv line", "ppmv to mol/mol")


def tunable_names(settings_class=DustUptakeKumar2014Settings):
    return tuple(item.name for item in fields(settings_class))


class DustUptakeKumar2014InputWarning(UserWarning):
    """Input outside the physical domain of the calculation."""


def _warn_if(condition, text):
    if np.any(condition):
        warnings.warn(text, DustUptakeKumar2014InputWarning, stacklevel=3)


def relative_humidity(qv, temp, pressure, settings=None):
    """Relative humidity (0-1) as the host code computes it (UP:5-10).

    qv is in kg/kg. The source leaves out the factor 0.622 in the saturation
    mixing ratio, so qv / qvs is 62 % of its true value. Set qvs_factor=0.622 to
    correct this.
    """
    s = DustUptakeKumar2014Settings() if settings is None else settings
    temp = np.asarray(temp, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        es = s.es_unit * s.es_scale * np.exp(
            s.es_slope * (temp - s.es_t_ref) / (temp - s.es_t_offset)
        )  # fmt: skip
        qvs = s.qvs_factor * es / (np.asarray(pressure, dtype=float) - es)
        rh = np.asarray(qv, dtype=float) / qvs
    return np.minimum(np.maximum(rh, s.rh_min), s.rh_max)


def _step(gas, table, rh, s):
    """Value of a humidity table. A value starts at its edge: rh .ge. edge."""
    edges = np.asarray(getattr(s, f"{gas}_rh_edges"), dtype=float)
    gammas = np.asarray(getattr(s, table), dtype=float)
    if gammas.size != edges.size + 1:
        raise ValueError(f"{table} needs one value more than {gas}_rh_edges")
    if np.any(np.diff(edges) <= 0):
        raise ValueError(f"{gas}_rh_edges must increase")
    return np.where(np.isnan(rh), np.nan, gammas[np.searchsorted(edges, rh, side="right")])


def uptake_coefficient(gas, rh, settings=None):
    """Uptake coefficient of one gas at relative humidity rh (0-1) (UP:22-94)."""
    s = DustUptakeKumar2014Settings() if settings is None else settings
    rh = np.asarray(rh, dtype=float)
    if gas in ("oh", "ho2"):
        numerator, offset, power = (
            getattr(s, f"{gas}_{part}") for part in ("numerator", "offset", "power")
        )
        with np.errstate(invalid="ignore"):
            return numerator / (offset + (rh * s.rh_percent) ** power)
    return _step(gas, f"{gas}_gammas", rh, s)


def dust_hetcalc(
    dust_ugkg, gamma, gas_mw, temp, c_m, gas_conc=0.0, dt=0.0, gas_diameter=None, settings=None
):
    """Fortran dust_hetcalc (HD:27-117) for one gas.

    dust_ugkg has the five bins on the last axis. c_m and gas_conc are in
    molecule/cm3, dt is in s. Returns the loss rate (1/s) and, for each bin,
    the particle number (1/cm3), the mass of one particle (g) and the number of
    particles that get a full gas layer in dt (1/cm3).
    """
    s = DustUptakeKumar2014Settings() if settings is None else settings
    d = s.air_diameter if gas_diameter is None else gas_diameter
    dust = np.asarray(dust_ugkg, dtype=float)
    if dust.shape[-1:] != (5,):
        raise ValueError("dust_ugkg needs a trailing axis of five bins")
    if s.mean_free_path not in ("air", "gas"):
        raise ValueError("mean_free_path must be 'air' or 'gas'")
    if len(s.radii_cm) != 5 or len(s.densities) != 5:
        raise ValueError("radii_cm and densities need five values each")
    gamma, temp, c_m, gas_conc, dt = (
        np.asarray(x, dtype=float) for x in (gamma, temp, c_m, gas_conc, dt)
    )
    shape = np.broadcast_shapes(
        dust.shape[:-1], gamma.shape, temp.shape, c_m.shape, gas_conc.shape, dt.shape
    )
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        rho = (c_m / s.avogadro) * s.air_mw
        dv = (s.dv_numerator / (s.dv_denominator * s.avogadro * d * d * rho)) * np.sqrt(
            (s.gas_constant * temp * s.air_mw / (s.dv_pi_factor * s.pi))
            * ((s.air_mw + gas_mw) / gas_mw)
        )
        if s.mean_free_path == "air":
            eta = (
                s.eta_numerator / (s.eta_denominator * s.avogadro * s.air_diameter * s.air_diameter)
            ) * np.sqrt(s.gas_constant * temp * s.air_mw / s.pi)
            vavg = np.sqrt((s.speed_factor * s.boltzmann * temp) / (s.pi * s.air_molecule_mass))
            mean_free_path = s.mean_free_path_factor * eta / (rho * vavg)
        else:
            speed = np.sqrt(s.speed_factor * s.gas_constant * temp / (s.pi * gas_mw))
            mean_free_path = s.gas_mean_free_path_factor * dv / speed
        rate = np.zeros(shape)
        number, mass, coated = (np.zeros(shape + (5,)) for _ in range(3))
        for i, (radius, density) in enumerate(zip(s.radii_cm, s.densities)):
            mass[..., i] = density * (
                (s.sphere_numerator / s.sphere_denominator) * s.pi * (radius * radius * radius)
            )
            number[..., i] = (s.dust_unit * dust[..., i] * rho) / mass[..., i]
            kn = mean_free_path / radius
            chi = ((s.chi_numerator / s.chi_denominator) * kn + s.chi_offset) / (kn + s.chi_one)
            kmt = (s.kmt_factor * s.pi * dv * s.ventilation) / (
                s.kmt_one
                + kn
                * (chi + s.gamma_factor * (s.gamma_one - gamma) / (s.gamma_denominator * gamma))
            )
            rate = rate + kmt * number[..., i] * radius
            full_layer = (s.layer_factor * s.pi * (radius * radius)) / (
                s.pi * s.coat_molecule_diameter**2
            )
            full_layer = s.coat_layers * full_layer
            coated[..., i] = kmt * number[..., i] * radius * gas_conc * dt / full_layer
    return rate, number, mass, coated


def _five_bins(dust, name):
    dust = np.asarray(dust, dtype=float)
    if dust.shape[-1:] != (5,):
        raise ValueError(f"{name} needs a trailing axis of five bins")
    return dust


def _require(value, name, why):
    if value is None:
        raise ValueError(f"{why} needs {name}")
    return value


def age_dust(fresh_dust, rh, temp, c_m, gas_conc, dt, j_no2=None, settings=None):
    """Coat fresh dust for one time step (AG).

    fresh_dust: uncoated dust, ug/kg, five bins on the last axis.
    gas_conc: dict of the coating gases, molecule/cm3. dt: time step, s.
    Returns fresh_dust after the step, and new_nitrate_dust and
    new_sulfate_dust, the dust that got each coat in this step, all in ug/kg.
    """
    s = DustUptakeKumar2014Settings() if settings is None else settings
    if s.aging not in AGING[1:]:
        raise ValueError(f"age_dust needs the setting aging, one of {AGING[1:]}")
    dt = np.asarray(_require(dt, "dt", "dust aging"), dtype=float)
    if not np.all(np.isfinite(dt) & (dt >= 0)):
        raise ValueError("dt must be zero or more seconds")
    if not (s.coat_layers > 0 and s.coat_molecule_diameter > 0):
        raise ValueError("coat_layers and coat_molecule_diameter must be above zero")
    fresh = np.maximum(_five_bins(fresh_dust, "fresh_dust"), s.dust_floor)
    coat_gases = {
        "nitrate": s.nitrate_coat_gases if s.aging != "sulfate" else (),
        "sulfate": s.sulfate_coat_gases if s.aging != "nitrate" else (),
    }
    wrong = [g for group in coat_gases.values() for g in group if g not in GASES]
    if wrong:
        raise ValueError(f"unknown coating gases {wrong}; choose from {GASES}")
    missing = [g for group in coat_gases.values() for g in group if g not in gas_conc]
    if missing:
        raise ValueError(f"dust aging needs the amounts of {missing}")
    c_m = np.asarray(c_m, dtype=float)
    # A call with no uptake gives the particle number and mass, also with no coating gas.
    _, number, mass, zero = dust_hetcalc(fresh, 1.0, s.air_mw, temp, c_m, settings=s)
    coated = {}
    for coat, group in coat_gases.items():
        coated[coat] = zero
        for gas in group:
            part = dust_hetcalc(
                fresh,
                uptake_coefficient(gas, rh, s),
                getattr(s, f"mw_{gas}"),
                temp,
                c_m,
                np.maximum(np.asarray(gas_conc[gas], dtype=float), s.gas_floor),
                dt,
                getattr(s, f"diameter_{gas}"),
                s,
            )[3]
            if gas == "hno3" and s.day_hno3_coat_factor != 1.0:
                j_no2 = np.asarray(_require(j_no2, "j_no2", "day_hno3_coat_factor"))
                night = (j_no2 == s.night_j_no2)[..., None]
                part = np.where(night, part, s.day_hno3_coat_factor * part)
            coated[coat] = coated[coat] + part
    total = coated["nitrate"] + coated["sulfate"]
    limited = number < total  # more coat than fresh particles: all of them become coated
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = ((c_m / s.avogadro) * s.air_mw)[..., None]
        share = np.where(limited, number / total, 1.0)
        out = {"fresh_dust": np.where(limited, 0.0, (number - total) * mass / rho / s.dust_unit)}
        for coat in coated:
            out[f"new_{coat}_dust"] = share * coated[coat] * mass / rho / s.dust_unit
    return out


def dust_uptake_kumar2014(
    dust_ugkg,
    qv,
    temp,
    pressure,
    rho_air,
    j_no2=None,
    gases=GASES,
    settings=None,
    *,
    fresh_dust=None,
    nitrate_dust=None,
    sulfate_dust=None,
    gas_ppmv=None,
    dt=None,
):
    """Return the gas loss rates on dust from the host model state.

    dust_ugkg: all dust in ug per kg dry air, five bins on the last axis.
    qv: water vapour, kg/kg. temp: K. pressure: Pa. rho_air: kg/m3.
    j_no2: NO2 photolysis rate, 1/s. Zero means night. Only HNO3 needs it.
    gases: the gases to compute, from GASES.
    The other inputs are for dust aging. gas_ppmv is a dict of gas amounts.
    See dust_uptake_kumar2014_from_rh for them and for the output.
    """
    s = DustUptakeKumar2014Settings() if settings is None else settings
    _warn_if(np.asarray(qv) < 0, "negative water vapour")
    _warn_if(np.asarray(pressure) <= 0, "pressure at or below zero")
    # kpp interface: FIX(indf_M) = dens2con_a * rho_phy, with dens2con_a from WK:16-18.
    rho_air = np.asarray(rho_air, dtype=float)
    c_m = s.host_density_unit * (1.0 / s.host_air_mw) * s.host_avogadro * rho_air
    gas_conc = None
    if gas_ppmv is not None and s.aging != "off":
        gas_conc = {
            gas.lower(): s.ppmv_unit * c_m * np.asarray(x, dtype=float)
            for gas, x in gas_ppmv.items()
        }
    return dust_uptake_kumar2014_from_rh(
        dust_ugkg,
        relative_humidity(qv, temp, pressure, s),
        temp,
        c_m,
        j_no2,
        gases,
        s,
        fresh_dust=fresh_dust,
        nitrate_dust=nitrate_dust,
        sulfate_dust=sulfate_dust,
        gas_conc=gas_conc,
        dt=dt,
    )


def dust_uptake_kumar2014_from_rh(
    dust_ugkg,
    rh,
    temp,
    c_m,
    j_no2=None,
    gases=GASES,
    settings=None,
    *,
    fresh_dust=None,
    nitrate_dust=None,
    sulfate_dust=None,
    gas_conc=None,
    dt=None,
):
    """Return the gas loss rates for a known relative humidity (0-1).

    c_m is the air number density in molecule/cm3. This entry does not use the
    humidity formula of the source, so qvs_factor has no effect here.

    Dust aging (settings.aging not "off") also needs the uncoated dust
    (fresh_dust), the coated dust (nitrate_dust, sulfate_dust), all in ug/kg
    like dust_ugkg, the coating gases (gas_conc, a dict in molecule/cm3) and
    the time step dt in s. dust_ugkg stays the sum of all dust.

    Output, all rates in 1/s:
      k_<gas>: loss rate of each gas on all dust.
      k_hno3_to_no2, k_oh_to_h2o2, k_ho2_to_h2o2: product made per second and
        per molecule of the first gas. They do not remove the first gas.
      gamma_<gas>: uptake coefficient on fresh dust. rh: relative humidity.
      number: particles per cm3 in each bin. particle_mass: g per particle.
    Dust aging adds fresh_dust, new_nitrate_dust and new_sulfate_dust (see
    age_dust). The O3 parts k_o3_fresh, k_o3_nitrate and k_o3_sulfate add up to
    k_o3.
    """
    s = DustUptakeKumar2014Settings() if settings is None else settings
    gases = (gases,) if isinstance(gases, str) else tuple(gases)
    gases = tuple(gas.lower() for gas in gases)
    unknown = [gas for gas in gases if gas not in GASES]
    if unknown or not gases:
        raise ValueError(f"unknown gases {unknown}; choose from {GASES}")
    if s.aging not in AGING:
        raise ValueError(f"aging must be one of {AGING}")
    if set(s.saturated_gases) - set(GASES):
        raise ValueError(f"unknown gas in saturated_gases; choose from {GASES}")
    if "hno3" in gases:
        _require(j_no2, "j_no2 (the NO2 photolysis rate, 0 at night)", "HNO3")
    dust = np.asarray(dust_ugkg, dtype=float)
    if dust.shape[-1:] != (5,):
        raise ValueError("dust_ugkg needs a trailing axis of five bins")
    rh = np.asarray(rh, dtype=float)
    _warn_if(dust < 0, "negative dust set to the dust floor")
    _warn_if((rh < 0) | (rh > 1), "relative humidity outside 0-1 (give a fraction, not percent)")
    _warn_if(np.asarray(temp) <= 0, "temperature at or below zero")
    _warn_if(np.asarray(c_m) <= 0, "air density at or below zero")

    def loss(gas, gamma, amount):
        amount = np.maximum(np.asarray(amount, dtype=float), s.dust_floor)  # UP:15-19
        mw, diameter = getattr(s, f"mw_{gas}"), getattr(s, f"diameter_{gas}")
        return dust_hetcalc(amount, gamma, mw, temp, c_m, gas_diameter=diameter, settings=s)

    coats = {"nitrate": nitrate_dust, "sulfate": sulfate_dust}
    coats = {k: v for k, v in coats.items() if s.aging in (k, "both")}
    out = {"rh": rh}
    if s.aging != "off":
        why = f"aging={s.aging!r}"
        _require(fresh_dust, "fresh_dust", why)
        for coat, amount in coats.items():
            _five_bins(_require(amount, f"{coat}_dust", why), f"{coat}_dust")
        _require(gas_conc, "the gas amounts (gas_ppmv or gas_conc)", why)
        _require(dt, "dt", why)
        out.update(age_dust(fresh_dust, rh, temp, c_m, gas_conc, dt, j_no2, s))
    for gas in gases:
        gamma = out[f"gamma_{gas}"] = uptake_coefficient(gas, rh, s)
        fresh_only = (gas in s.saturated_gases) if s.aging == "saturated" else False
        if gas == "o3" and coats:
            out["k_o3_fresh"] = total = loss(gas, gamma, fresh_dust)[0]
            for coat, amount in coats.items():
                factor = getattr(s, f"o3_{coat}_factor")
                coat_gamma = (
                    factor * gamma
                    if factor is not None
                    else _step("o3", f"o3_{coat}_gammas", rh, s)
                )
                out[f"k_o3_{coat}"] = loss(gas, coat_gamma, amount)[0]
                total = total + out[f"k_o3_{coat}"]
            out["k_o3"] = total
        else:
            out[f"k_{gas}"] = loss(gas, gamma, fresh_dust if fresh_only else dust)[0]
    _, out["number"], out["particle_mass"], _ = loss(gases[0], 1.0, dust)
    if "hno3" in gases:  # NI:3-7, an exact test for night
        day = np.where(np.asarray(j_no2) == s.night_j_no2, 0.0, out["k_hno3"])
        out["k_hno3_to_no2"] = s.no2_per_hno3 * day
    if "oh" in gases:
        out["k_oh_to_h2o2"] = s.h2o2_per_oh * out["k_oh"]
    if "ho2" in gases:
        out["k_ho2_to_h2o2"] = s.h2o2_per_ho2 * out["k_ho2"]
    return out
