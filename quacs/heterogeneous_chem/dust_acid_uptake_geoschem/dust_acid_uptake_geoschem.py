"""GEOS-Chem 14.8.0 acid uptake on seven dust bins."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, fields

import numpy as np


def _setting(value, source, what):
    return field(default=value, metadata={"source": source, "what": what})


@dataclass(frozen=True)
class DustAcidUptakeGeoschemSettings:
    """Numbers in GET_DUST_ALK, CHEM_SO2 and DUST_CHEM (pinned 14.8.0)."""

    gamma_so2: float = _setting(2.5e-4, "DM:1625", "SO2 uptake coefficient")
    gamma_h2so4: float = _setting(1.0, "DM:1628", "H2SO4 uptake coefficient")
    gamma_hno3: float = _setting(5e-4, "DM:1633", "HNO3 uptake coefficient")
    dg: float = _setting(0.2, "DM:1635", "gas diffusion coefficient, cm2/s")
    v: float = _setting(3e4, "DM:1636", "molecular speed, cm/s")
    collision_numerator: float = _setting(
        4.0, "DM:1740,1772,1845,1905", "collision resistance numerator"
    )
    dust_mindat: float = _setting(1e-20, "DM:1620", "dust rate alkalinity threshold")
    mindat: float = _setting(1e-20, "SM:4956", "minimum equivalent threshold")
    gate_mindat: float = _setting(1e-20, "SM:2487", "CHEM_SO2 gate threshold")
    smallnum: float = _setting(1e-20, "SM:73,7872", "coated sulfate store floor")
    falk_one: float = _setting(1.0, "SM:5208-5209,5214", "unlimited alkalinity fraction")
    flux_floor: float = _setting(1e-32, "SM:5079,5114,5141", "minimum available gas flux")
    rh_floor: int = _setting(1, "DM:1800", "minimum integer humidity")
    rh_ceiling: int = _setting(99, "DM:1801", "maximum integer humidity")
    rh_percent: float = _setting(0.01, "SM:5065", "percent to fraction")
    so2_rh_limit: float = _setting(0.18, "SM:5072", "minimum RH fraction for SO2 flux")
    # Each row is threshold, intercept, slope, origin, denominator.
    so2_humidity_steps: tuple = _setting(
        (
            (90, 2.0, 0.0, 90, 1),
            (84, 0.5, 1.5, 84, 6),
            (76, 0.16, 0.34, 76, 8),
            (33, 0.03, 0.13, 33, 43),
            (20, 0.03, 0.0, 20, 1),
            (1, 0.0, 0.0, 1, 1),
        ),
        "DM:1815-1830",
        "piecewise SO2 humidity multiplier",
    )
    hno3_humidity_steps: tuple = _setting(
        (
            (80, 2.1, 0.0, 80, 1),
            (70, 1.3, 0.7, 70, 10),
            (60, 1.0, 0.3, 60, 10),
            (50, 0.7, 0.3, 50, 10),
            (30, 0.19, 0.255, 30, 10),
            (10, 0.03, 0.08, 10, 10),
            (1, 0.0, 0.0, 1, 1),
        ),
        "DM:1870-1890",
        "piecewise HNO3 humidity multiplier",
    )
    so2_valence: float = _setting(2.0, "SM:5021,5082,5253,5269", "SO2 equivalents per mole")
    h2so4_valence: float = _setting(2.0, "SM:5033,5117", "H2SO4 equivalents per mole")
    alk_valence: float = _setting(2.0, "SM:5184,5364", "alkalinity equivalents per mole")
    so2_kg_mol: float = _setting(0.064, "SM:5022,5268", "SO2 mass conversion")
    h2so4_mw: float = _setting(98.0, "SM:5034,5118", "H2SO4 molar mass")
    h2so4_kg_mol: float = _setting(0.098, "SM:5034,5312", "H2SO4 mass conversion")
    hno3_mw: float = _setting(63.0, "SM:5047,5144", "HNO3 equivalent molar mass")
    hno3_kg_mol: float = _setting(0.063, "SM:5047,5144", "HNO3 mass conversion")
    alk_mw: float = _setting(40.0, "SM:5185,5365", "alkalinity molar mass")
    alk_kg_mol: float = _setting(0.040, "SM:5185,5389", "alkalinity mass conversion")
    sulfate_kg_mol: float = _setting(0.096, "SM:5252,5296", "sulfate product mass conversion")
    air_mw: float = _setting(28.9644, "PC:26", "dry air molar mass")
    mw_so2: float = _setting(64.04, "SPDB:4783", "SO2 molar mass")
    mw_so4: float = _setting(96.06, "SPDB:4810", "SO4 molar mass")
    mw_nit: float = _setting(62.01, "SPDB:3542", "NIT molar mass")
    mw_hno3: float = _setting(63.01, "SPDB:2003", "HNO3 molar mass")
    avo: float = _setting(6.022140857e23, "PC:32", "Avogadro constant")
    kg_to_g: float = _setting(1000.0, "SM:2624", "kg to g")
    m3_to_cm3: float = _setting(1e-6, "SM:2624", "m3 to cm3")


def tunable_names(settings_class=DustAcidUptakeGeoschemSettings):
    return tuple(item.name for item in fields(settings_class))


class DustAcidUptakeGeoschemInputWarning(UserWarning):
    """An input lies outside the physical domain of the Fortran calculation."""


def _humidity_multiplier(irh, steps):
    value = np.zeros(np.shape(irh), dtype=float)
    for threshold, intercept, slope, origin, denominator in reversed(steps):
        value = np.where(irh >= threshold, intercept + slope * (irh - origin) / denominator, value)
    return value


def dust_acid_uptake_geoschem(
    dust,
    alkalinity,
    ad,
    airvol,
    dust_area,
    dust_radius,
    other_area,
    other_radius,
    so2,
    hno3,
    o3,
    rh,
    dt,
    so4d,
    nitd,
    sulfate_production=None,
    settings=None,
    so2_after_seasalt=None,
    pso4_so2=None,
):
    """Advance one chemistry step; amounts are mol/mol dry air.

    The gate uses so2 before sea-salt uptake; optional so2_after_seasalt is
    used by the dust step and defaults to so2. Areas are cm2/cm3 and radii are cm;
    other_area and other_radius contain sulfate, BC, OC, fine and coarse sea
    salt in that order. sulfate_production is SO2+OH sulfate production in
    molec/cm3/s. Without it, H2SO4_cd is zero; the source floors still give
    very small products. Bin inputs have a last axis of seven; others broadcast.
    Optional pso4_so2 is host sulfate production to correct by dust H2SO4
    uptake. Returns the new state, per-bin products and uptake rates.
    """
    s = DustAcidUptakeGeoschemSettings() if settings is None else settings
    bins = [
        np.asarray(x, dtype=float) for x in (dust, alkalinity, dust_area, dust_radius, so4d, nitd)
    ]
    others = [np.asarray(x, dtype=float) for x in (other_area, other_radius)]
    if any(x.shape[-1:] != (7,) for x in bins):
        raise ValueError("dust, alkalinity, dust geometry and coated species need seven bins")
    if any(x.shape[-1:] != (5,) for x in others):
        raise ValueError("other aerosol geometry needs five species")
    scalar_inputs = (
        ad,
        airvol,
        so2,
        hno3,
        o3,
        rh,
        dt,
        so2 if so2_after_seasalt is None else so2_after_seasalt,
        0.0 if pso4_so2 is None else pso4_so2,
    )
    shape = np.broadcast_shapes(
        *(x.shape[:-1] for x in bins + others),
        *(np.shape(x) for x in scalar_inputs),
        np.shape(0.0 if sulfate_production is None else sulfate_production),
    )
    dust, alk, area, radius, so4d, nitd = [np.broadcast_to(x, shape + (7,)) for x in bins]
    other_area, other_radius = [np.broadcast_to(x, shape + (5,)) for x in others]
    ad, airvol, so2, hno3, o3, rh, dt, so2_ss, host_pso4 = [
        np.broadcast_to(np.asarray(x, dtype=float), shape) for x in scalar_inputs
    ]
    production = np.broadcast_to(
        np.asarray(0.0 if sulfate_production is None else sulfate_production, dtype=float), shape
    )
    if (
        any(
            np.any(x < 0)
            for x in (
                dust,
                alk,
                area,
                radius,
                other_area,
                other_radius,
                so4d,
                nitd,
                so2,
                so2_ss,
                hno3,
                o3,
                production,
            )
        )
        or np.any(ad <= 0)
        or np.any(airvol <= 0)
        or np.any(dt < 0)
        or np.any(~np.isfinite(rh))
    ):
        warnings.warn(
            "input outside physical domain", DustAcidUptakeGeoschemInputWarning, stacklevel=2
        )
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        # GET_DUST_ALK's intermediate dust mass does not feed these rates.
        irh = np.clip(np.trunc(rh).astype(int), s.rh_floor, s.rh_ceiling)
        gs = s.gamma_so2 * _humidity_multiplier(irh, s.so2_humidity_steps)
        gn = s.gamma_hno3 * _humidity_multiplier(irh, s.hno3_humidity_steps)
        h_resistance = radius / s.dg + s.collision_numerator / (s.v * s.gamma_h2so4)
        other_resistance = other_radius / s.dg + s.collision_numerator / (s.v * s.gamma_h2so4)
        weighted = area / h_resistance
        other_weighted = other_area / other_resistance
        total_weighted = np.zeros(shape)
        for i in range(5):
            total_weighted = total_weighted + other_weighted[..., i]
        for i in range(7):
            total_weighted = total_weighted + weighted[..., i]
        kth = weighted / total_weighted[..., None]
        alk_total = sum(alk[..., i] for i in range(7))
        kts = np.where(
            (alk_total > s.dust_mindat)[..., None] & (gs > 0)[..., None],
            area / (s.collision_numerator / (s.v * gs[..., None]) + radius / s.dg),
            0.0,
        )
        ktn = np.where(
            (alk_total > s.dust_mindat)[..., None] & (gn > 0)[..., None],
            area / (s.collision_numerator / (s.v * gn[..., None]) + radius / s.dg),
            0.0,
        )
        # CM 549: AIRDEN is AD / AIRVOL.
        airden = ad / airvol
        molec_air = airden * (s.kg_to_g / s.air_mw * s.avo * s.m3_to_cm3)
        h2so4 = production / molec_air * dt
        gate = (alk_total > s.gate_mindat) & (so2 > s.gate_mindat) & (so2 < o3)
        zero = np.zeros(shape + (7,))
        ps = np.array(zero, copy=True)
        ph = np.array(zero, copy=True)
        pn = np.array(zero, copy=True)
        new_alk = np.array(alk, copy=True)
        new_so2, new_hno3, new_h2so4 = so2_ss.copy(), hno3.copy(), h2so4.copy()
        if np.any(gate):
            a = ad[..., None]
            fs = np.maximum(
                so2_ss[..., None]
                * (
                    1
                    - np.exp(
                        -np.where(rh[..., None] * s.rh_percent >= s.so2_rh_limit, kts, 0.0)
                        * dt[..., None]
                    )
                ),
                s.flux_floor,
            )
            sf = s.so2_valence * fs * a / (s.air_mw / s.mw_so2) / s.so2_kg_mol
            fh = np.maximum(h2so4[..., None] * kth, s.flux_floor)
            hf = s.h2so4_valence * fh * a / (s.air_mw / s.h2so4_mw) / s.h2so4_kg_mol
            fn = np.maximum(hno3[..., None] * (1 - np.exp(-ktn * dt[..., None])), s.flux_floor)
            nf = fn * a / (s.air_mw / s.hno3_mw) / s.hno3_kg_mol
            alk_eq = s.alk_valence * alk * a / (s.air_mw / s.alk_mw) / s.alk_kg_mol
            total = np.maximum(sf + nf, s.mindat)
            split = total > alk_eq
            as_eq = np.maximum(
                alk_eq * np.where(split, np.maximum(sf / total, s.mindat), s.falk_one), s.mindat
            )
            an_eq = np.maximum(
                alk_eq * np.where(split, np.maximum(nf / total, s.mindat), s.falk_one), s.mindat
            )
            sr = np.maximum(
                (s.so2_valence * so2_ss * ad) / ((s.air_mw / s.mw_so2) * s.so2_kg_mol), s.mindat
            )
            hr = np.maximum(
                s.h2so4_valence * h2so4 * ad / (s.air_mw / s.h2so4_mw) / s.h2so4_kg_mol, s.mindat
            )
            nr = hno3 * ad / (s.air_mw / s.hno3_mw) / s.hno3_kg_mol
            ts, th, tn = [], [], []
            for i in range(7):
                used = np.maximum(np.minimum(np.minimum(sf[..., i], as_eq[..., i]), sr), s.mindat)
                sr = np.maximum(sr - used, s.mindat)
                ts.append(used)
                ps[..., i] = used * s.sulfate_kg_mol * (s.air_mw / s.mw_so4) / ad / s.so2_valence
            for i in range(7):
                used = np.maximum(np.minimum(hf[..., i], hr), s.mindat)
                hr = np.maximum(hr - used, s.mindat)
                th.append(used)
                ph[..., i] = used * s.sulfate_kg_mol * (s.air_mw / s.mw_so4) / ad / s.h2so4_valence
            for i in range(7):
                used = np.maximum(np.minimum(np.minimum(nf[..., i], an_eq[..., i]), nr), s.mindat)
                nr = np.maximum(nr - used, s.mindat)
                tn.append(used)
                pn[..., i] = used * s.hno3_kg_mol * (s.air_mw / s.mw_nit) / ad
            alka_eq = np.maximum(
                alk_eq - (np.stack(ts, axis=-1) + np.stack(tn, axis=-1) + np.stack(th, axis=-1)),
                s.mindat,
            )
            calc_alk = np.maximum(
                alka_eq / a * (s.air_mw / s.alk_mw) * s.alk_kg_mol / s.alk_valence, s.mindat
            )
            calc_so2 = np.maximum(
                sr * s.so2_kg_mol * (s.air_mw / s.mw_so2) / ad / s.so2_valence, s.mindat
            )
            calc_h2so4 = np.maximum(
                hr * s.h2so4_kg_mol * (s.air_mw / s.h2so4_mw) / ad / s.h2so4_valence, s.mindat
            )
            calc_hno3 = np.maximum(nr * s.hno3_kg_mol * (s.air_mw / s.mw_hno3) / ad, s.mindat)
            ps = np.where(gate[..., None], ps, 0.0)
            ph = np.where(gate[..., None], ph, 0.0)
            pn = np.where(gate[..., None], pn, 0.0)
            new_alk = np.where(gate[..., None], calc_alk, alk)
            new_so2 = np.where(gate, calc_so2, so2_ss)
            new_h2so4 = np.where(gate, calc_h2so4, h2so4)
            new_hno3 = np.where(gate, calc_hno3, hno3)
    corrected_pso4 = host_pso4
    for i in range(7):
        corrected_pso4 = corrected_pso4 - ph[..., i]
    return {
        "so2": new_so2,
        "hno3": new_hno3,
        "h2so4": new_h2so4,
        "alkalinity": new_alk,
        "so4d": np.where(so4d + (ps + ph) < s.smallnum, 0.0, so4d + (ps + ph)),
        "nitd": nitd + pn,
        "pso4_so2": corrected_pso4,
        "so4_from_so2": ps,
        "so4_from_h2so4": ph,
        "nit_from_hno3": pn,
        "kts": kts,
        "ktn": ktn,
        "kth": kth,
    }
