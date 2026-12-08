"""GEOS-Chem 14.8.0 fullchem uptake on the seven mineral dust bins."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, fields

import numpy as np


def _setting(value, source, what):
    return field(default=value, metadata={"source": source, "what": what})


@dataclass(frozen=True)
class DustUptakeGeoschemSettings:
    # Source keys are the keys in the README table. Extra keys: IM=GeosCore__input_mod.F90,
    # SDM=Headers__species_database_mod.F90, PC=Headers__physconstants.F90,
    # CFG=run__GCClassic__geoschem_config.yml.templates__geoschem_config.yml.fullchem.
    gamma_floor: float = _setting(1e-30, "UT:85", "minimum gamma")
    radius_floor: float = _setting(1e-30, "UT:85", "minimum radius")
    diffusion_prefactor: float = _setting(9.45e17, "UT:91", "gas diffusion scale")
    mass_term_offset: float = _setting(3.472e-2, "UT:92", "diffusion mass offset")
    kinetic_constant: float = _setting(2.749064e-4, "UT:95", "surface kinetic scale")
    educt_minimum: float = _setting(1.0, "UT:118", "minimum water concentration")
    het_min_life: float = _setting(1e-3, "UT:30", "minimum reactant lifetime")
    het_rate_numerator: float = _setting(1.0, "UT:31", "capped rate numerator")
    safe_exp_upper: int = _setting(1023, "UT:471,492", "division exponent ceiling")
    safe_exp_lower: int = _setting(-1020, "UT:473,492", "division exponent floor")
    division_numerator: float = _setting(1.0, "UT:130-131", "lifetime numerator")
    diffusion_numerator: float = _setting(1.0, "UT:92", "diffusion reciprocal numerator")
    gamma_rounding_places: int = _setting(2, "IM:2310", "HO2 gamma decimal places")
    mw_rounding_places: int = _setting(2, "SDM:822", "molar mass decimal places")
    density_rounding_places: int = _setting(2, "SDM:564", "dust density decimal places")
    clear_fraction_one: float = _setting(1.0, "HS:176", "clear fraction numerator")
    positive_rate_floor: float = _setting(0.0, "UT:127", "positive gas rate threshold")
    life_a_alt: float = _setting(0.0, "UT:130", "gas lifetime division alternate")
    life_b_alt: float = _setting(0.0, "UT:131", "educt lifetime division alternate")
    first_cap_alt: float = _setting(0.0, "UT:135", "first cap division alternate")
    second_cap_alt: float = _setting(0.0, "UT:137", "second cap division alternate")
    gamma_ho2: float = _setting(0.2, "CFG:62; IM:2310", "HO2 sticking")
    gamma_n2o5: float = _setting(0.02, "RL:2741", "N2O5 sticking")
    gamma_no2: float = _setting(1e-8, "RL:3085", "NO2 sticking")
    gamma_no3: float = _setting(0.01, "RL:3174", "NO3 sticking")
    mw_ho2: float = _setting(33.01, "SPDB:2023", "HO2 molar mass")
    mw_n2o5: float = _setting(108.02, "SPDB:3456", "N2O5 molar mass")
    mw_no2: float = _setting(46.01, "SPDB:3625", "NO2 molar mass")
    mw_no3: float = _setting(62.01, "SPDB:3632", "NO3 molar mass")
    um_to_cm: float = _setting(1e-4, "DM:1405", "radius conversion")
    area_factor: float = _setting(3.0, "DM:1407", "sphere area factor")
    cloud_floor: float = _setting(0.0, "HS:175", "cloud fraction floor")
    cloud_ceiling: float = _setting(1.0, "HS:175", "cloud fraction ceiling")
    radii_um: tuple = _setting(
        (0.151, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721),
        "DAT:4,45,86,127,168,209,250 column 10",
        "effective radii of DU1 through DU7",
    )
    densities: tuple = _setting(
        (2500.0, 2500.0, 2500.0, 2500.0, 2650.0, 2650.0, 2650.0),
        "SPDB:1294,1302,1310,1318,1326,1334,1342",
        "dust densities of DU1 through DU7",
    )
    air_mw: float = _setting(28.9644, "PC:26", "dry air molar mass in g/mol")
    dust_mw_g: tuple = _setting(
        (29.0, 29.0, 29.0, 29.0, 29.0, 29.0, 29.0),
        "SPDB:1296,1304,1312,1320,1328,1336,1344",
        "dust molar masses in g/mol",
    )


def tunable_names(settings_class=DustUptakeGeoschemSettings):
    return tuple(item.name for item in fields(settings_class))


class DustUptakeGeoschemInputWarning(UserWarning):
    """Input outside the physical domain of the pinned calculation."""


def _round2(value, places=2):
    """RoundOff_Dble: f8 arithmetic, wrapping 4-byte NINT, then truncation."""
    x = np.asarray(value, dtype=float)
    if places <= 0:
        return x
    shifted = x * (10.0 ** (places + 1)) + np.copysign(5.0, x)
    nearest = np.copysign(np.floor(np.abs(shifted) + 0.5), shifted)
    if np.any(np.isfinite(nearest) & ((nearest > 2**31 - 1) | (nearest < -(2**31)))):
        warnings.warn(
            "4-byte NINT overflow in rounding", DustUptakeGeoschemInputWarning, stacklevel=2
        )
    wrapped = np.remainder(nearest + 2**31, 2**32) - 2**31
    return np.trunc(wrapped / 10.0) / (10.0**places)


def _round_species(value, places):
    """Cast_and_RoundOff_Real2Dble: REAL(f4) input, DBLE, RoundOff_Dble."""
    return _round2(np.asarray(value, dtype=np.float32).astype(float), places)


def _fortran_exponent(value):
    """gfortran EXPONENT returns HUGE(default integer) for Inf and NaN."""
    x = np.asarray(value)
    exponent = np.frexp(x)[1]
    return np.where(np.isfinite(x), exponent, np.iinfo(np.int32).max)


def is_safe_div(num, denom, settings=None):
    """Fortran Is_SafeDiv, including EXPONENT(0)=0."""
    s = DustUptakeGeoschemSettings() if settings is None else settings
    exponent = _fortran_exponent(num) - _fortran_exponent(denom)
    return (
        (exponent >= s.safe_exp_lower) & (exponent <= s.safe_exp_upper) & (np.asarray(denom) != 0)
    )


def safe_div(num, denom, alt, settings=None):
    """Fortran SafeDiv: upper/zero returns alt, lower returns zero."""
    s = DustUptakeGeoschemSettings() if settings is None else settings
    exponent = _fortran_exponent(num) - _fortran_exponent(denom)
    upper = (exponent > s.safe_exp_upper) | (np.asarray(denom) == 0)
    lower = exponent < s.safe_exp_lower
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        quotient = np.asarray(num) / np.asarray(denom)
    return np.where(upper, alt, np.where(lower, 0.0, quotient))


def ars_l1k(area, radius, gamma, sr_mw, numden, sr_temp, settings=None):
    """Fortran Ars_L1k, rate in 1/s (rateLawUtilFuncs.F90:77-96)."""
    s = DustUptakeGeoschemSettings() if settings is None else settings
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        dfkg = (
            (s.diffusion_prefactor / numden)
            * sr_temp
            * np.sqrt(s.mass_term_offset + s.diffusion_numerator / (sr_mw * sr_mw))
        )
        rate = area / ((radius / dfkg) + s.kinetic_constant * sr_mw / (gamma * sr_temp))
    return np.where(
        (np.asarray(gamma) < s.gamma_floor) | (np.asarray(radius) < s.radius_floor), 0.0, rate
    )


def k_iir1_ltd(conc_gas, conc_educt, k_i_source, settings=None):
    """Fortran kIIR1Ltd, the capped second-order KPP rate."""
    s = DustUptakeGeoschemSettings() if settings is None else settings
    gas, educt, source = np.broadcast_arrays(conc_gas, conc_educt, k_i_source)
    with np.errstate(over="ignore", invalid="ignore"):
        product = gas * source
    safe = (educt >= s.educt_minimum) & is_safe_div(product, educt, s)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        k_educt = source * gas / educt
        rate = source / educt
    life_a = safe_div(s.division_numerator, source, s.life_a_alt, s)
    life_b = safe_div(s.division_numerator, k_educt, s.life_b_alt, s)
    cap = s.het_rate_numerator / s.het_min_life
    first = (source > s.positive_rate_floor) & (life_a < life_b) & (life_a < s.het_min_life)
    second = (source > s.positive_rate_floor) & ~first & (life_b < s.het_min_life)
    rate = np.where(first, safe_div(cap, educt, s.first_cap_alt, s), rate)
    rate = np.where(second, safe_div(cap, gas, s.second_cap_alt, s), rate)
    return np.where(safe, rate, 0.0)


def dust_uptake_geoschem(
    dust_molmol_dry,
    ad,
    airvol,
    numden,
    temp,
    cloud_fraction,
    c_n2o5,
    c_h2o,
    k_n2o5_other=0.0,
    settings=None,
    in_chem_grid=True,
):
    """Convert stored dust from mol/mol dry, then return its uptake rates.

    AD is dry air mass in kg per box. Each dust bin is mol species per mol
    dry air, matching the state before chemistry_mod.F90:213-221.
    in_chem_grid selects active cells; inactive cells return zero for all
    outputs (dust_mod.F90:1403; fullchem_mod.F90:887).
    """
    s = DustUptakeGeoschemSettings() if settings is None else settings
    dust = np.asarray(dust_molmol_dry, dtype=float)
    if dust.shape[-1:] != (7,):
        raise ValueError("dust_molmol_dry needs a trailing axis of seven bins")
    active = np.broadcast_to(
        np.asarray(in_chem_grid, dtype=bool),
        np.broadcast_shapes(dust.shape[:-1], np.shape(ad), np.shape(in_chem_grid)),
    )
    if np.any(active & (np.asarray(ad) <= 0)):
        warnings.warn("dry air mass at or below zero", DustUptakeGeoschemInputWarning, stacklevel=2)
    # unitconv_mod.F90:370-373 dispatches to ConvertSpc_VVDry_to_Kg.
    # unitconv_mod.F90:1616,1619-1620: const = AIRMW / MW_g, then
    # Species%Conc = Species%Conc * State_Met%AD / const, in that order.
    const = s.air_mw / _round_species(s.dust_mw_g, s.mw_rounding_places)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        kg_box = dust * np.asarray(ad)[..., None] / const
    return dust_uptake_geoschem_from_kg_box(
        kg_box,
        airvol,
        numden,
        temp,
        cloud_fraction,
        c_n2o5,
        c_h2o,
        k_n2o5_other=k_n2o5_other,
        settings=s,
        in_chem_grid=in_chem_grid,
    )


def dust_uptake_geoschem_from_kg_box(
    dust_kg_box,
    airvol,
    numden,
    temp,
    cloud_fraction,
    c_n2o5,
    c_h2o,
    k_n2o5_other=0.0,
    settings=None,
    in_chem_grid=True,
):
    """Return uptake rates, area and radius for dust already in kg per box.

    Dust input has a trailing DU1..DU7 axis; all other inputs broadcast over
    its preceding axes. Gas and water concentrations are molec/cm3.
    in_chem_grid=False returns zero for every output at that cell.
    KPP reactions (fullchem.eqn:1708-1713): HO2 = H2O; NO2 = 0.5 HNO3 +
    0.5 HNO2; NO3 = HNO3; N2O5 + H2O = 2 HNO3.
    The first three rates are 1/s. N2O5's KPP rate is cm3/molec/s.
    """
    s = DustUptakeGeoschemSettings() if settings is None else settings
    dust = np.asarray(dust_kg_box, dtype=float)
    if dust.shape[-1:] != (7,):
        raise ValueError("dust_kg_box needs a trailing axis of seven bins")
    shape = np.broadcast_shapes(
        dust.shape[:-1],
        np.shape(airvol),
        np.shape(numden),
        np.shape(temp),
        np.shape(cloud_fraction),
        np.shape(c_n2o5),
        np.shape(c_h2o),
        np.shape(k_n2o5_other),
        np.shape(in_chem_grid),
    )
    active = np.broadcast_to(np.asarray(in_chem_grid, dtype=bool), shape)
    if np.any(active[..., None] & np.broadcast_to(dust < 0, shape + (7,))):
        warnings.warn("negative dust mass", DustUptakeGeoschemInputWarning, stacklevel=2)
    if np.any(active & (np.asarray(temp) <= 0)):
        warnings.warn("temperature at or below zero", DustUptakeGeoschemInputWarning, stacklevel=2)
    if np.any(active & (np.asarray(airvol) <= 0)):
        warnings.warn("air volume at or below zero", DustUptakeGeoschemInputWarning, stacklevel=2)
    if np.any(active & (np.asarray(numden) <= 0)):
        warnings.warn(
            "air number density at or below zero", DustUptakeGeoschemInputWarning, stacklevel=2
        )
    if np.any(active & ((np.asarray(c_n2o5) < 0) | (np.asarray(c_h2o) < 0))):
        warnings.warn("negative gas concentration", DustUptakeGeoschemInputWarning, stacklevel=2)
    # After chemistry_mod.F90:213-221 converts to KG_SPECIES, the conversion
    # in aerosol_mod.F90:239-255 returns unchanged (unitconv_mod.F90:265-271).
    kg_box = dust
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        soil_dust = kg_box / np.asarray(airvol)[..., None]  # aerosol_mod.F90:628-634
        radius = np.asarray(s.radii_um) * s.um_to_cm  # dust_mod.F90:1405
        area = (
            s.area_factor
            / radius
            * soil_dust
            / _round_species(s.densities, s.density_rounding_places)
        )
    area = np.broadcast_to(area, shape + (7,))
    radius = np.broadcast_to(radius, shape + (7,))
    number = np.broadcast_to(numden, shape)
    with np.errstate(invalid="ignore"):
        sr_temp = np.sqrt(np.broadcast_to(temp, shape))  # fullchem_mod.F90:2941-2945
    clear_fraction = s.clear_fraction_one - np.fmin(
        np.fmax(cloud_fraction, s.cloud_floor), s.cloud_ceiling
    )  # HetStateFuncs.F90:175-176
    clear_fraction = np.broadcast_to(clear_fraction, shape)
    rates = {}
    for name, gamma, mw in (
        ("ho2", _round2(s.gamma_ho2, s.gamma_rounding_places), s.mw_ho2),
        ("n2o5", s.gamma_n2o5, s.mw_n2o5),
        ("no2", s.gamma_no2, s.mw_no2),
        ("no3", s.gamma_no3, s.mw_no3),
    ):
        sr_mw = np.sqrt(_round_species(mw, s.mw_rounding_places))  # fullchem_mod.F90:3726-3733
        total = np.zeros(shape)
        for bin_index in range(7):
            bin_area = area[..., bin_index]
            if name == "n2o5":
                bin_area = clear_fraction * bin_area
            total = total + ars_l1k(
                bin_area, radius[..., bin_index], gamma, sr_mw, number, sr_temp, s
            )
        rates["k_" + name] = total
    rates["k_n2o5_first_order"] = rates["k_n2o5"]
    rates["k_n2o5"] = k_iir1_ltd(c_n2o5, c_h2o, rates["k_n2o5"] + k_n2o5_other, s)
    rates["area"] = area
    rates["radius"] = radius
    # dust_mod.F90:1403 and fullchem_mod.F90:887 skip inactive chemistry cells.
    for name in rates:
        rates[name] = np.where(
            active[..., None] if name in {"area", "radius"} else active, rates[name], 0.0
        )
    return rates
