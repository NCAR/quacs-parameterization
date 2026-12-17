"""Regression checks against the pinned acid uptake formulas."""

import importlib
import re
from dataclasses import fields, replace
from pathlib import Path

import numpy as np
import pytest

from quacs.heterogeneous_chem import dust_acid_uptake_geoschem as package

module = importlib.import_module(
    "quacs.heterogeneous_chem.dust_acid_uptake_geoschem.dust_acid_uptake_geoschem"
)
SOURCES = Path(__file__).resolve().parents[1] / "sources"
# These tests compare the scheme with the original files.
needs_sources = pytest.mark.skipif(
    not SOURCES.is_dir(), reason="the original GEOS-Chem files are not in this repository"
)


def inputs(**changes):
    case = dict(
        dust=np.full(7, 1e-12),
        alkalinity=np.full(7, 1e-10),
        ad=1e6,
        airvol=1e9,
        dust_area=np.full(7, 1e-8),
        dust_radius=np.full(7, 1e-5),
        other_area=np.full(5, 1e-8),
        other_radius=np.full(5, 1e-5),
        so2=1e-9,
        hno3=2e-9,
        o3=1e-8,
        rh=60.0,
        dt=60.0,
        so4d=np.zeros(7),
        nitd=np.zeros(7),
        sulfate_production=1e5,
    )
    case.update(changes)
    return case


def test_public_package_names_are_submodule_objects():
    for name in package.__all__:
        assert getattr(package, name) is getattr(module, name)


def test_one_bin_rate_flux_and_alkalinity_match_hand_calculation():
    case = inputs(
        dust_area=np.array([1e-8] + [0.0] * 6),
        alkalinity=np.array([1e-10] + [0.0] * 6),
        hno3=0.0,
        sulfate_production=0.0,
    )
    out = module.dust_acid_uptake_geoschem(**case)
    gamma = 2.5e-4 * (0.03 + 0.13 * (60 - 33) / 43)
    rate = 1e-8 / (4 / (3e4 * gamma) + 1e-5 / 0.2)
    available = 1e-9 * (1 - np.exp(-rate * 60))
    assert out["kts"][0] == pytest.approx(rate)
    assert out["so4_from_so2"][0] == pytest.approx(available * 0.096 / 0.064 * 64.04 / 96.06)
    assert out["alkalinity"][0] == pytest.approx(1e-10 - available, rel=1e-6)


@pytest.mark.parametrize(
    "change",
    [
        {"alkalinity": np.zeros(7)},
        {"so2": 0.0},
        {"so2": 1e-8},
        {"o3": 1e-9},
    ],
)
def test_gate_blocks_all_acids_and_products(change):
    case = inputs(**change)
    out = module.dust_acid_uptake_geoschem(**case)
    assert np.all(out["so4_from_so2"] == 0)
    assert np.all(out["so4_from_h2so4"] == 0)
    assert np.all(out["nit_from_hno3"] == 0)
    np.testing.assert_array_equal(out["alkalinity"], case["alkalinity"])
    assert out["hno3"] == case["hno3"]


def _pinned_multiplier(irh, first, last, symbol):
    source = (SOURCES / "GeosCore__dust_mod.F90").read_text().splitlines()
    block = "\n".join(source[first - 1 : last])
    pattern = (
        r"(?:IF|ELSE IF)\s*\(IRH\s*>=\s*(\d+)\s*\)\s*THEN(.*?)(?=\n\s*(?:ELSE IF|ELSE\b|ENDIF))"
    )
    for match in re.finditer(pattern, block, re.S):
        if irh < int(match.group(1)):
            continue
        expression = match.group(2).split(symbol, 1)[1]
        numbers = [
            float(value.replace("_fp", ""))
            for value in re.findall(r"\d+(?:\.\d*)?(?:e[+-]?\d+)?(?:_fp)?", expression, re.I)
        ]
        if len(numbers) == 1:
            return numbers[0]
        if len(numbers) == 4:
            base, slope, origin, denominator = numbers
        else:
            base, slope, origin, upper, lower = numbers
            denominator = upper - lower
        return base + slope * (irh - origin) / denominator
    return 0.0


@needs_sources
@pytest.mark.parametrize(
    "rh",
    [
        1,
        9,
        10,
        19,
        20,
        29,
        30,
        32,
        33,
        49,
        50,
        59,
        60,
        69,
        70,
        75,
        76,
        79,
        80,
        83,
        84,
        89,
        90,
        99,
        110,
    ],
)
def test_humidity_step_edges_use_integer_cut_and_pinned_expressions(rh):
    s = module.DustAcidUptakeGeoschemSettings()
    out = module.dust_acid_uptake_geoschem(**inputs(rh=float(rh) + 0.9))
    irh = min(99, max(1, rh))
    for key, gamma, first, last, symbol in (
        ("kts", s.gamma_so2, 1815, 1830, "GAMMA_SO2"),
        ("ktn", s.gamma_hno3, 1870, 1890, "GAMMA_HNO3"),
    ):
        value = gamma * _pinned_multiplier(irh, first, last, symbol)
        expected = 0 if value == 0 else 1e-8 / (1e-5 / s.dg + 4 / (s.v * value))
        assert out[key][0] == pytest.approx(expected)


def test_so2_eighteen_percent_limit_is_inclusive():
    s = module.DustAcidUptakeGeoschemSettings()
    steps = s.so2_humidity_steps[:-1] + ((1, 0.03, 0.0, 1, 1),)
    s = replace(s, so2_humidity_steps=steps)
    low = module.dust_acid_uptake_geoschem(**inputs(rh=17.999), settings=s)
    edge = module.dust_acid_uptake_geoschem(**inputs(rh=18.0), settings=s)
    assert low["so4_from_so2"][0] < edge["so4_from_so2"][0]


def test_alkalinity_runs_out_in_early_bin_and_remaining_gas_reaches_next_bin():
    case = inputs(
        alkalinity=np.array([1e-20, 1e-10] + [0.0] * 5),
        dust_area=np.array([1e-8, 1e-8] + [0.0] * 5),
    )
    out = module.dust_acid_uptake_geoschem(**case)
    assert out["so4_from_so2"][1] > out["so4_from_so2"][0]
    assert out["so2"] < case["so2"]


def test_no_saved_so2_oh_production_follows_fortran_floors():
    absent = module.dust_acid_uptake_geoschem(**inputs(sulfate_production=None))
    zero = module.dust_acid_uptake_geoschem(**inputs(sulfate_production=0.0))
    for name in absent:
        np.testing.assert_array_equal(absent[name], zero[name])
    s = module.DustAcidUptakeGeoschemSettings()
    expected = s.mindat * s.sulfate_kg_mol * (s.air_mw / s.mw_so4) / 1e6 / s.h2so4_valence
    np.testing.assert_array_equal(absent["so4_from_h2so4"], np.full(7, expected))
    assert absent["h2so4"] == s.mindat


def test_coated_sulfate_store_applies_smallnum_floor():
    out = module.dust_acid_uptake_geoschem(**inputs(so2=0.0, so4d=np.full(7, 1e-21)))
    np.testing.assert_array_equal(out["so4d"], np.zeros(7))


def test_gate_uses_pre_seasalt_so2_but_uptake_uses_remaining_so2():
    blocked = module.dust_acid_uptake_geoschem(**inputs(so2=0.0, so2_after_seasalt=1e-9))
    assert blocked["so2"] == 1e-9
    assert np.all(blocked["so4_from_so2"] == 0)
    active = module.dust_acid_uptake_geoschem(**inputs(so2=1e-9, so2_after_seasalt=4e-10))
    assert active["so2"] < 4e-10
    assert active["so4_from_so2"][0] > 0


def test_gate_compares_pre_seasalt_so2_with_o3():
    out = module.dust_acid_uptake_geoschem(**inputs(so2=1e-9, so2_after_seasalt=1e-11, o3=5e-10))
    np.testing.assert_array_equal(out["so4_from_so2"], np.zeros(7))


def test_rates_use_total_alkalinity_even_for_an_empty_bin():
    out = module.dust_acid_uptake_geoschem(**inputs(alkalinity=np.array([0.0, 1e-9] + [0.0] * 5)))
    assert out["kts"][0] > 0
    assert out["ktn"][0] > 0


def test_nitrate_store_adds_to_existing_coating():
    start = np.full(7, 4e-11)
    out = module.dust_acid_uptake_geoschem(**inputs(nitd=start))
    np.testing.assert_array_equal(out["nitd"], start + out["nit_from_hno3"])


def test_mixed_array_gate_keeps_post_seasalt_so2_in_blocked_cell():
    out = module.dust_acid_uptake_geoschem(
        **inputs(
            so2=np.array([1e-9, 1e-9]),
            so2_after_seasalt=np.array([4e-10, 3e-10]),
            o3=np.array([1e-8, 5e-10]),
        )
    )
    assert out["so2"][0] < 4e-10
    assert out["so2"][1] == 3e-10
    np.testing.assert_array_equal(out["so4_from_so2"][1], np.zeros(7))


def test_gate_has_its_own_pinned_mindat_setting():
    case = inputs()
    normal = module.dust_acid_uptake_geoschem(**case)
    blocked = module.dust_acid_uptake_geoschem(
        **case, settings=replace(module.DustAcidUptakeGeoschemSettings(), gate_mindat=2e-9)
    )
    assert normal["so4_from_so2"][0] > 0
    np.testing.assert_array_equal(blocked["so4_from_so2"], np.zeros(7))


def test_host_sulfate_production_subtracts_each_dust_h2so4_product():
    case = inputs(pso4_so2=2e-9)
    out = module.dust_acid_uptake_geoschem(**case)
    assert out["pso4_so2"] == pytest.approx(2e-9 - sum(out["so4_from_h2so4"]))
    no_host = module.dust_acid_uptake_geoschem(**inputs())
    assert no_host["pso4_so2"] == pytest.approx(-sum(no_host["so4_from_h2so4"]))


def test_host_sulfate_near_cancellation_uses_bin_order_subtraction():
    case = inputs(dust_area=np.array([1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3, 7e-3]))
    products = module.dust_acid_uptake_geoschem(**case)["so4_from_h2so4"]
    host = sum(products)
    remaining = host
    for product in products:
        remaining = remaining - product
    assert remaining != 0.0
    out = module.dust_acid_uptake_geoschem(**(case | {"pso4_so2": host}))
    assert out["pso4_so2"] == remaining


def test_two_bin_hand_calculation_covers_hno3_h2so4_split_and_kth():
    case = inputs(
        dust_area=np.array([1e-3, 2e-3] + [0.0] * 5),
        alkalinity=np.array([1e-11, 1e-8] + [0.0] * 5),
        other_area=np.full(5, 1e-3),
    )
    out = module.dust_acid_uptake_geoschem(**case)
    air_molecules = (1e6 / 1e9) * (1000 / 28.9644 * 6.022140857e23 * 1e-6)
    acid = 1e5 / air_molecules * 60
    h_resistance = 1e-5 / 0.2 + 4 / (3e4 * 1.0)
    kth = np.array([1 / 8, 2 / 8])
    gs = 2.5e-4 * (0.03 + 0.13 * (60 - 33) / 43)
    gn = 5e-4 * (1.0 + 0.3 * (60 - 60) / 10)
    s_factor = 2 * 1e6 / (28.9644 / 64.04) / 0.064
    h_factor = 2 * 1e6 / (28.9644 / 98) / 0.098
    n_factor = 1e6 / (28.9644 / 63) / 0.063
    a_factor = 2 * 1e6 / (28.9644 / 40) / 0.040
    sr, hr, nr = 1e-9 * s_factor, acid * h_factor, 2e-9 * n_factor
    for i, area in enumerate((1e-3, 2e-3)):
        sf = 1e-9 * (1 - np.exp(-area / (1e-5 / 0.2 + 4 / (3e4 * gs)) * 60)) * s_factor
        nf = 2e-9 * (1 - np.exp(-area / (1e-5 / 0.2 + 4 / (3e4 * gn)) * 60)) * n_factor
        hf = acid * kth[i] * h_factor
        available = (1e-11 if i == 0 else 1e-8) * a_factor
        s_cap = available * sf / (sf + nf) if sf + nf > available else available
        n_cap = available * nf / (sf + nf) if sf + nf > available else available
        used_s = min(sf, s_cap, sr)
        used_h = min(hf, hr)
        used_n = min(nf, n_cap, nr)
        sr -= used_s
        hr -= used_h
        nr -= used_n
        assert out["kth"][i] == pytest.approx(kth[i])
        np.testing.assert_allclose(
            out["so4_from_h2so4"][i],
            used_h * 0.096 * (28.9644 / 96.06) / 1e6 / 2,
            rtol=1e-10,
            atol=0,
        )
        np.testing.assert_allclose(
            out["nit_from_hno3"][i], used_n * 0.063 * (28.9644 / 62.01) / 1e6, rtol=1e-10, atol=0
        )
        np.testing.assert_allclose(
            out["so4_from_so2"][i], used_s * 0.096 * (28.9644 / 96.06) / 1e6 / 2, rtol=1e-10, atol=0
        )
    assert acid > 0 and h_resistance > 0


@needs_sources
def test_molar_masses_match_the_pinned_species_table():
    s = module.DustAcidUptakeGeoschemSettings()
    source = (SOURCES / "run__shared__species_database.yml").read_text()
    for species, value in (
        ("SO2", s.mw_so2),
        ("SO4", s.mw_so4),
        ("NIT", s.mw_nit),
        ("HNO3", s.mw_hno3),
    ):
        block = source.split("\n" + species + ":\n", 1)[1].split("\n\n", 1)[0]
        assert (
            float(
                next(
                    line.split(":")[1]
                    for line in block.splitlines()
                    if line.strip().startswith("MW_g:")
                )
            )
            == value
        )


def test_defaults_and_their_source_notes():
    s = module.DustAcidUptakeGeoschemSettings()
    assert s.gamma_so2 == 2.5e-4
    assert s.gamma_hno3 == 5e-4
    assert s.gamma_h2so4 == 1
    assert s.dg == 0.2 and s.v == 3e4 and s.mindat == s.gate_mindat == 1e-20
    assert all({"source", "what"} <= item.metadata.keys() for item in fields(s))


def test_arrays_broadcast_with_last_bin_axis_and_warn_once():
    case = inputs(so2=np.array([[1e-9], [2e-9]]), rh=np.array([[30, 60, 90]]))
    out = module.dust_acid_uptake_geoschem(**case)
    assert out["so4d"].shape == (2, 3, 7)
    with pytest.warns(module.DustAcidUptakeGeoschemInputWarning) as records:
        module.dust_acid_uptake_geoschem(**inputs(ad=-1, so2=-1))
    assert len(records) == 1


@pytest.mark.parametrize("name", module.tunable_names())
def test_every_tunable_changes_a_fed_output(name):
    original = module.DustAcidUptakeGeoschemSettings()
    targets = {
        "gamma_so2": "kts",
        "gamma_h2so4": "kth",
        "gamma_hno3": "ktn",
        "dg": "kth",
        "v": "kts",
        "collision_numerator": "kts",
        "dust_mindat": "kts",
        "mindat": "so4_from_h2so4",
        "gate_mindat": "so4_from_so2",
        "smallnum": "so4d",
        "falk_one": "so4_from_so2",
        "flux_floor": "so4_from_h2so4",
        "rh_floor": "ktn",
        "rh_ceiling": "kts",
        "rh_percent": "so4_from_so2",
        "so2_rh_limit": "so4_from_so2",
        "so2_humidity_steps": "kts",
        "hno3_humidity_steps": "ktn",
        "so2_valence": "alkalinity",
        "h2so4_valence": "alkalinity",
        "alk_valence": "alkalinity",
        "so2_kg_mol": "alkalinity",
        "h2so4_mw": "alkalinity",
        "h2so4_kg_mol": "alkalinity",
        "hno3_mw": "alkalinity",
        "hno3_kg_mol": "alkalinity",
        "alk_mw": "alkalinity",
        "alk_kg_mol": "alkalinity",
        "sulfate_kg_mol": "so4_from_so2",
        "air_mw": "alkalinity",
        "mw_so2": "alkalinity",
        "mw_so4": "so4_from_so2",
        "mw_nit": "nit_from_hno3",
        "mw_hno3": "hno3",
        "avo": "so4_from_h2so4",
        "kg_to_g": "so4_from_h2so4",
        "m3_to_cm3": "so4_from_h2so4",
    }
    assert set(targets) == set(module.tunable_names())
    changes = {
        "rh_floor": (dict(rh=-5.0), 40),
        "rh_ceiling": (dict(rh=110.0), 70),
        "rh_percent": (dict(rh=20.0), 0.005),
        "so2_rh_limit": (dict(rh=20.0), 0.21),
        "so2_humidity_steps": (
            {},
            tuple((row[0], row[1] * 1.1, *row[2:]) for row in original.so2_humidity_steps),
        ),
        "hno3_humidity_steps": (
            {},
            tuple((row[0], row[1] * 1.1, *row[2:]) for row in original.hno3_humidity_steps),
        ),
        "mindat": ({}, 1.0),
        "dust_mindat": (dict(alkalinity=np.array([2e-20] + [0.0] * 6)), 3e-20),
        "gate_mindat": ({}, 1e-8),
        "smallnum": (dict(so2=0.0, so4d=np.full(7, 1e-21)), 1e-22),
        "falk_one": ({}, 1e-8),
        "mw_hno3": (dict(hno3=1e-6), original.mw_hno3 * 1.1),
        "flux_floor": (dict(dust_area=np.zeros(7)), 1e-12),
    }
    case_change, new_value = changes.get(name, ({}, None))
    case = inputs(**(dict(alkalinity=np.full(7, 1e-9), dust_area=np.full(7, 1e-3)) | case_change))
    old = module.dust_acid_uptake_geoschem(**case)
    value = new_value if new_value is not None else getattr(original, name) * 1.1
    new = module.dust_acid_uptake_geoschem(**case, settings=replace(original, **{name: value}))
    key = targets[name]
    assert np.any(np.asarray(new[key]) != np.asarray(old[key])), name
