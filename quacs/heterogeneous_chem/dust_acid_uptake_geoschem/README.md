# GEOS-Chem 14.8.0 acid uptake on dust

| | |
|---|---|
| **Status** | implemented |
| **Target class** | Heterogeneous chemistry |
| **Contributors** | Chayan Roychoudhury |
| **Original source** | GEOS-Chem 14.8.0, [geoschem/geos-chem](https://github.com/geoschem/geos-chem), commit `a4551f9`, option `acid_uptake_on_dust`. MIT License, see [LICENSE](LICENSE) |

This calculation moves SO2, HNO3, and H2SO4 gas onto seven mineral dust bins.
It makes sulfate and nitrate on the dust and uses up the dust alkalinity.
GEOS-Chem turns this option off by default.
The run directory option `aciduptake` turns it on.

## Target parameterization template

| Field | Value |
|---|---|
| Research area | Atmospheric chemistry and aerosols |
| Scheme specifics | Seven dust bins take up three acid gases until their alkalinity is gone. |
| External datasets | None. The alkalinity comes from the dust emission scheme. |
| Information from MPAS-A | Air mass and volume, SO2, HNO3, O3, relative humidity, time step, and coated dust amounts. |
| Other inputs | Dust alkalinity, dust and other aerosol area and radius, sulfate production, and SO2 after sea salt. |
| Information to MPAS-A | New SO2, HNO3, alkalinity, coated sulfate, and coated nitrate. |
| Considerations | A gate can stop all uptake. The alkalinity needs a source (see the alkalinity section). |

## Classification

| Dimension | Value |
|---|---|
| Complexity | moderate |
| Solving strategy | discrete state update, one step between chemistry solves |
| Aerosol representation | seven dust bins, plus five other aerosol types for H2SO4 sharing |
| Grid | scalar or NumPy array |
| Interdependence | needs dust emission (alkalinity), sea-salt uptake (SO2), and gas chemistry (sulfate production) |

## Formulas and sources

The source keys below identify the original GEOS-Chem files. Each link goes to the exact version that this port follows.
Line numbers refer to those files.

| Key | Original file |
|---|---|
| DM | [`GeosCore/dust_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/dust_mod.F90) |
| SM | [`GeosCore/sulfate_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/sulfate_mod.F90) |
| CH | [`GeosCore/chemistry_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/chemistry_mod.F90) |
| CM | [`GeosCore/calc_met_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/calc_met_mod.F90) |
| IM | [`GeosCore/input_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/input_mod.F90) |
| PC | [`Headers/physconstants.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/physconstants.F90) |
| SPDB | [`run/shared/species_database.yml`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/shared/species_database.yml) |
| CRT | [`run/GCClassic/createRunDir.sh`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/createRunDir.sh) |
| HEMCO | [`src/Extensions/hcox_dustl23m_mod.F90`](https://github.com/geoschem/HEMCO/blob/870e8802284d9e180b1a2b017ae6f5616cbbaedd/src/Extensions/hcox_dustl23m_mod.F90) |

### Order in the time step

KPP gas chemistry runs first. The full sulfate step runs next and holds the acid uptake (CH:426-432, 545-554, SM:2947).
The uptake cannot change the KPP solve that already ran.
It does change the SO2 that later sulfate chemistry sees.

### The gate

The code takes up gas only when all three tests pass (SM:2969-2971).
Total dust alkalinity must exceed 1e-20.
SO2 must exceed 1e-20.
SO2 must be below O3.
When one test fails, SO2, HNO3, and H2SO4 all get no uptake.
The dust product arrays stay zero (SM:2990-3010).
Dust alkalinity of zero therefore stops all acid uptake, also for HNO3.

### Two SO2 inputs

The gate uses the SO2 from before sea-salt uptake (`so2`, SM:2969-2971).
The uptake uses the SO2 that remains after sea-salt uptake (`so2_after_seasalt`, SM:2978, 2983-2985).
If you give no `so2_after_seasalt`, it equals `so2`.
For a full host, run the sea-salt uptake first and pass its remaining SO2.

### Uptake rates

The area and radius of each dust bin come from the dust scheme.
The humidity cut is an integer. The code truncates the humidity in percent, then clamps it to 1 to 99 (DM:1798-1804).
The SO2 and HNO3 uptake coefficients are the base value times a stepwise humidity factor (DM:1815-1830, 1870-1890).
For each bin, the rate is `A / (4/(v × gamma) + r/dg)` (DM:1845-1848, 1905).
`A` is the bin area and `r` is the bin radius.
The rate is zero when total dust alkalinity is at or below its threshold (DM:1795-1796).
The code uses total alkalinity, not the alkalinity of one bin.
The HNO3 steps for humidity 30 to 49 and 10 to 29 divide by 10, as the source does.
The H2SO4 share of each bin is its weighted area divided by the sum over seven dust bins and five other aerosols (DM:1736-1741, 1772, 1933-1935).
The five other aerosols are sulfate, black carbon, organic carbon, fine sea salt, and coarse sea salt, in that order.

### Gas taken up

For SO2 and HNO3, the gas taken up in one bin is `gas × (1 - exp(-rate × dt))` (SM:5065-5084, 5136-5145).
For H2SO4, it is `H2SO4 × share`, with no exponential (SM:5102-5119).
Each amount has a floor of 1e-32.
The SO2 rate is zero when the humidity is below 18% (SM:5072).
The code converts all amounts to equivalents per box with the air mass (SM:5016-5055, 5081-5084, 5116-5119, 5143-5145).

### Alkalinity use

Bin alkalinity in equivalents is `2 × alkalinity × AD / (AIRMW/40) / 0.040` (SM:5175-5185).
When SO2 plus HNO3 demand exceeds the alkalinity, the code splits the alkalinity by demand (SM:5187-5224).
H2SO4 does not take part in this split.
The code then loops over the bins in order (SM:5234-5249, 5276-5293, 5320-5335).
Each bin takes the smallest of the demand, its alkalinity share, and the gas that remains.
The remaining gas goes to the next bin.
New sulfate is `PSO4d` from SO2 and `PH2SO4d` from H2SO4. New nitrate is `PNITd` (SM:5251-5253, 5295-5297, 5337-5339).
Remaining alkalinity is the old amount minus all uses, floored at 1e-20 (SM:5361-5404).
The sulfate and nitrate go to the coated dust stores (SM:4210-4219, 7791-7795, 8303-8313).

## Inputs

All amounts are mol/mol dry air.
Bin inputs have seven bins on the last axis.
The other inputs are scalars or NumPy arrays that broadcast.
The source column says where the host gets each input.

| Name | Description | Units | Shape | Source |
|---|---|---|---|---|
| `dust` | Dust mixing ratio | mol/mol dry air | `(..., 7)` | MPAS-A |
| `alkalinity` | Dust alkalinity | mol/mol dry air | `(..., 7)` | other parameterization (dust emission, see below) |
| `ad` | Dry air mass | kg/box | grid or scalar | MPAS-A |
| `airvol` | Air volume | m³/box | grid or scalar | MPAS-A |
| `dust_area` | Dry dust area | cm²/cm³ | `(..., 7)` | other parameterization (aerosol scheme) |
| `dust_radius` | Dust radius | cm | `(..., 7)` | other parameterization (aerosol scheme) |
| `other_area` | Area of sulfate, BC, OC, fine and coarse sea salt | cm²/cm³ | `(..., 5)` | other parameterization (aerosol scheme) |
| `other_radius` | Radius of the same five aerosols | cm | `(..., 5)` | other parameterization (aerosol scheme) |
| `so2` | SO2 before sea-salt uptake, used for the gate | mol/mol dry air | grid or scalar | MPAS-A |
| `so2_after_seasalt` | SO2 after sea-salt uptake, used for the uptake. Optional | mol/mol dry air | grid or scalar | other parameterization (sea-salt uptake) |
| `hno3` | HNO3 gas | mol/mol dry air | grid or scalar | MPAS-A |
| `o3` | O3 gas, used in the gate | mol/mol dry air | grid or scalar | MPAS-A |
| `rh` | Relative humidity | percent | grid or scalar | MPAS-A |
| `dt` | Chemistry time step | s | grid or scalar | MPAS-A |
| `so4d` | Sulfate already on dust | mol/mol dry air | `(..., 7)` | MPAS-A |
| `nitd` | Nitrate already on dust | mol/mol dry air | `(..., 7)` | MPAS-A |
| `sulfate_production` | Sulfate production from SO2 + OH. Optional | molecule/cm³/s | grid or scalar | other parameterization (gas chemistry) |
| `pso4_so2` | Host sulfate production to correct. Optional | mol/mol dry air | grid or scalar | other parameterization (gas chemistry) |
| `settings` | Tunable source values | see below | one object | constant |

The port does the GEOS-Chem unit changes. The host gives mol/mol, air mass, and air volume.
The air density is `ad / airvol` (CM:549).

### H2SO4 and sulfate production

GEOS-Chem finds the H2SO4 amount from the saved SO2 + OH sulfate production (SM:2859-2875).
It multiplies by the air density and the time step.
The port takes that production as `sulfate_production`.
If you give no `sulfate_production`, the H2SO4 input is zero.
The floors then still give tiny amounts. The coated sulfate store drops values below 1e-20.
GEOS-Chem has the same result when it has no saved output.

### The `pso4_so2` correction

The host sulfate production `PSO4_SO2` must not count the H2SO4 that the dust took (SM:4217-4219).
Give the host value as `pso4_so2`.
The output `pso4_so2` is that value minus the dust H2SO4 part of all seven bins.
Without the input, the output is the negative of the dust part.

### Dust mass input

The `dust` input does not change any result.
GEOS-Chem computes a dust mass in `GET_DUST_ALK`, but its rates use only the dust area (DM:1699-1720).
Changing `dust` leaves the outputs unchanged.
The input stays for the same call form as `dust_uptake_geoschem`.

### Dust alkalinity

The alkalinity is an input. This port has no alkalinity emission code.
The 4% rule is in HEMCO, another package.
GEOS-Chem emits dust alkalinity as 4% of the dust mass emission in each bin (HEMCO `hcox_dustl23m_mod.F90`, lines 340-345, HEMCO commit `870e8802`).
To copy this, set the alkalinity emission to 0.04 times the dust emission of the same bin.

Two GEOS-Chem warnings follow. Both were read in the code, not run.
They sit outside the ported code, so they do not change this port.

1. The HEMCO loop `DO N = 1, TNSPEC` has 8 slots, and slot 1 is total dust. It adds `FLUX_Alk(:,:,N)` with `HcoIDsAlk(N)`.
   The alkalinity list has 7 species. So the first bin can get 4% of the total dust.
   Each later bin can get 4% of the bin before it. At N = 8, the loop reads past the 7 species.
2. `createRunDir.sh` switches DustL23M off for the `aciduptake` option and uses offline dust (CRT:1166-1175).
   The offline dust block in the HEMCO config has no DSTAL entries.
   The dust then gets no alkalinity, and the gate stops all acid uptake.

## Outputs

The destination column says where the host uses each output.

| Name | Description | Units | Shape | Destination |
|---|---|---|---|---|
| `so2` | SO2 left after dust uptake | mol/mol dry air | grid or scalar | MPAS-A state |
| `hno3` | HNO3 left after dust uptake | mol/mol dry air | grid or scalar | MPAS-A state |
| `h2so4` | H2SO4 left after dust uptake | mol/mol dry air | grid or scalar | diagnostic |
| `alkalinity` | Dust alkalinity left | mol/mol dry air | `(..., 7)` | MPAS-A state |
| `so4d` | Sulfate on dust, old plus new | mol/mol dry air | `(..., 7)` | MPAS-A state |
| `nitd` | Nitrate on dust, old plus new | mol/mol dry air | `(..., 7)` | MPAS-A state |
| `pso4_so2` | Host sulfate production minus the dust H2SO4 part | mol/mol dry air | grid or scalar | diagnostic |
| `so4_from_so2` | New sulfate from SO2 in this step | mol/mol dry air | `(..., 7)` | diagnostic |
| `so4_from_h2so4` | New sulfate from H2SO4 in this step | mol/mol dry air | `(..., 7)` | diagnostic |
| `nit_from_hno3` | New nitrate from HNO3 in this step | mol/mol dry air | `(..., 7)` | diagnostic |
| `kts` | SO2 uptake rate per bin | s⁻¹ | `(..., 7)` | diagnostic |
| `ktn` | HNO3 uptake rate per bin | s⁻¹ | `(..., 7)` | diagnostic |
| `kth` | H2SO4 share per bin | 1 | `(..., 7)` | diagnostic |

The output is a Python step between MICM solves.
It gives no MICM rate parameter.
NCAR MIAM has no gamma uptake process yet, so the port does not use it.

## Settings

`DustAcidUptakeGeoschemSettings` is frozen.
Each field has a default and a pinned source location.
Call `tunable_names()` to list the fields.
Every number of the source formula is a setting.
Some settings have no effect with the defaults.

| Name | Default | Source file:line |
|---|---|---|
| `gamma_so2` | 2.5e-4 | DM:1625 |
| `gamma_h2so4` | 1 | DM:1628 |
| `gamma_hno3` | 5e-4 | DM:1633 |
| `dg` | 0.2 cm²/s | DM:1635 |
| `v` | 3e4 cm/s | DM:1636 |
| `collision_numerator` | 4 | DM:1740,1772,1845,1905 |
| `dust_mindat` | 1e-20 | DM:1620 |
| `mindat` | 1e-20 | SM:4956 |
| `gate_mindat` | 1e-20 | SM:2487 |
| `smallnum` | 1e-20 | SM:73,7872 |
| `falk_one` | 1 | SM:5208-5209,5214 |
| `flux_floor` | 1e-32 | SM:5079,5114,5141 |
| `rh_floor` | 1 | DM:1800 |
| `rh_ceiling` | 99 | DM:1801 |
| `rh_percent` | 0.01 | SM:5065 |
| `so2_rh_limit` | 0.18 | SM:5072 |
| `so2_humidity_steps` | six rows (threshold, intercept, slope, origin, denominator) | DM:1815-1830 |
| `hno3_humidity_steps` | seven rows, same columns | DM:1870-1890 |
| `so2_valence` | 2 | SM:5021,5082,5253,5269 |
| `h2so4_valence` | 2 | SM:5033,5117 |
| `alk_valence` | 2 | SM:5184,5364 |
| `so2_kg_mol` | 0.064 | SM:5022,5268 |
| `h2so4_mw` | 98 g/mol | SM:5034,5118 |
| `h2so4_kg_mol` | 0.098 | SM:5034,5312 |
| `hno3_mw` | 63 g/mol | SM:5047,5144 |
| `hno3_kg_mol` | 0.063 | SM:5047,5144 |
| `alk_mw` | 40 g/mol | SM:5185,5365 |
| `alk_kg_mol` | 0.040 | SM:5185,5389 |
| `sulfate_kg_mol` | 0.096 | SM:5252,5296 |
| `air_mw` | 28.9644 g/mol | PC:26 |
| `mw_so2` | 64.04 g/mol | SPDB:4783 |
| `mw_so4` | 96.06 g/mol | SPDB:4810 |
| `mw_nit` | 62.01 g/mol | SPDB:3542 |
| `mw_hno3` | 63.01 g/mol | SPDB:2003 |
| `avo` | 6.022140857e23 | PC:32 |
| `kg_to_g` | 1000 | SM:2624 |
| `m3_to_cm3` | 1e-6 | SM:2624 |

## Differences from the source and choices

- The input form follows `dust_uptake_geoschem`. Amounts are mol/mol dry air, with air mass and air volume per box. The port does the unit changes.
- The gate is a copy of the source (SM:2969-2971). See the gate section.
- The humidity cut is an integer, and the floors and humidity steps are copies. Each number is a setting.
- The areas and radii of the other aerosols are inputs with no default. GEOS-Chem calculates them at each step, so no fixed value exists.
- The alkalinity is an input. The 4% rule is in HEMCO and the port does not include it.
- The port includes the dust rates (`GET_DUST_ALK`), the alkalinity use and new sulfate and nitrate (`DUST_CHEM`), and the coated store additions.
- The port leaves out cloud SO2 chemistry, sea-salt chemistry, settling of coated dust, and the KPP solver.
- With no `sulfate_production`, the H2SO4 input is zero. GEOS-Chem does the same without saved output.
- The `dust` input does not change results, because GEOS-Chem uses only the dust area.
- The SO2 humidity limit of 0.18 has no effect with the default settings. The SO2 factor is already zero below 20% humidity.
- For humidity 1 to 39 percent, a limit of 0 gives no difference. A different `so2_humidity_steps` or `so2_rh_limit` can make it matter.
- The two SO2 inputs and the `pso4_so2` correction are choices of the port.
- The option does not change the inputs of the KPP `dust_uptake_geoschem` scheme. The two schemes read the same dust area and radius.
- The port warns when an input is outside the physical range. It does not stop.
- A bin plug between dust schemes with different bins is not in this port.

## Usage

Copy this code into a Python session or a Jupyter notebook.

```python
from dataclasses import replace

import numpy as np

from quacs.heterogeneous_chem.dust_acid_uptake_geoschem import (
    DustAcidUptakeGeoschemSettings,
    dust_acid_uptake_geoschem,
)

# Dust of about 100 ug/m3 in DU1..DU7, mol/mol dry air. The mass shares are those of fresh
# dust near its source (HEMCO hcox_dustl23m_mod.F90:332-338).
dust = 8.4e-8 * np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])

# One grid cell. Amounts are mol/mol dry air. Bins DU1..DU7 on the last axis.
state = dict(
    dust=dust,
    alkalinity=0.04 * dust,  # 4% of the dust mass, as HEMCO emits it
    ad=1.18e6,  # dry air mass, kg per box
    airvol=1e6,  # air volume, m3 per box (air density 1.18 kg/m3)
    # cm2/cm3, the area output of dust_uptake_geoschem for this dust
    dust_area=np.array([2.64e-9, 7.56e-9, 3.35e-8, 5.07e-8, 9.37e-8, 1.16e-7, 1.72e-7]),
    # cm, the GEOS-Chem effective radii of DU1..DU7
    dust_radius=1e-4 * np.array([0.151, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721]),
    other_area=np.full(5, 1e-8),  # sulfate, BC, OC, fine and coarse sea salt
    other_radius=np.full(5, 1e-5),
    so2=1e-9,  # before sea-salt uptake, for the gate
    hno3=2e-9,
    o3=1e-8,
    rh=60.0,  # percent
    dt=60.0,  # s
    so4d=np.zeros(7),
    nitd=np.zeros(7),
    sulfate_production=1e5,  # SO2 + OH sulfate production, molecule/cm3/s
)
out = dust_acid_uptake_geoschem(**state)
print(out["so2"], out["hno3"], out["h2so4"])
print(out["so4d"].sum(), out["nitd"].sum())

# SO2 after sea-salt uptake: the uptake uses it, the gate does not.
after = dust_acid_uptake_geoschem(**state, so2_after_seasalt=5e-10)
print(after["so2"] < out["so2"])

# Gate closed: SO2 above O3. SO2, HNO3 and H2SO4 get no uptake.
closed = dust_acid_uptake_geoschem(**{**state, "o3": 1e-10})
print(closed["nitd"].sum())  # 0.0

# A grid of cells: the bins stay on the last axis.
grid = {**state, "rh": np.linspace(30.0, 90.0, 4)}
print(dust_acid_uptake_geoschem(**grid)["nitd"].shape)  # (4, 7)

# Tune a setting: change the HNO3 uptake coefficient.
tuned = dust_acid_uptake_geoschem(
    **state, settings=replace(DustAcidUptakeGeoschemSettings(), gamma_hno3=1e-3)
)
print(tuned["nitd"].sum() / out["nitd"].sum())
```

The last line prints about 2.0. Doubling the coefficient doubles the nitrate here.

To run the tests and the two examples, run these commands from the repository root.

```bash
python -m pytest -q --tb=short -rfE quacs/heterogeneous_chem/dust_acid_uptake_geoschem
python -m quacs.heterogeneous_chem.dust_acid_uptake_geoschem.examples.numpy_box_model
python -m quacs.heterogeneous_chem.dust_acid_uptake_geoschem.examples.musica_box_model
```

The NumPy example advances one cell for five one-minute steps.
The MUSICA example runs a MICM gas step, then the dust acid uptake, in each minute.

## Tests

The tests check hand calculations, the gate, humidity step edges, and bin order.
They check the two SO2 inputs, the sulfate production correction, and the coated store floor.
Each setting must change an output.

## References

- GEOS-Chem 14.8.0, commit `a4551f9`.
- Fairlie, T. D., Jacob, D. J., Dibb, J. E., Alexander, B., Avery, M. A., van Donkelaar, A., and Zhang, L. (2010). Impact of mineral dust on nitrate, sulfate, and ozone in transpacific Asian pollution plumes. Atmospheric Chemistry and Physics, 10, 3999-4012. https://doi.org/10.5194/acp-10-3999-2010. This is the scheme paper that the code names.
