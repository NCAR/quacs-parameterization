# GEOS-Chem 14.8.0 dust uptake

| | |
|---|---|
| **Status** | implemented |
| **Target class** | Heterogeneous chemistry |
| **Contributors** | Chayan Roychoudhury |
| **Original source** | GEOS-Chem 14.8.0 fullchem, [geoschem/geos-chem](https://github.com/geoschem/geos-chem), commit `a4551f9`. MIT License, see [LICENSE](LICENSE) |

This calculation gives dust uptake rates for HO2, N2O5, NO2, and NO3 on seven mineral dust bins.
It uses the GEOS-Chem fullchem rate laws and the dry dust area.

## Target parameterization template

| Field | Value |
|---|---|
| Research area | Atmospheric chemistry and aerosols |
| Scheme specifics | Seven dust bins supply surface area and radius to four gas uptake reactions. |
| External datasets | Effective radii from `dust.dat` and dust densities from the species database. |
| Information from MPAS-A | Dust mixing ratios, dry air mass, air volume, air number density, temperature, cloud fraction, and gas concentrations. |
| Other inputs | The N2O5 uptake rate on other particles, from another uptake scheme. |
| Information to MPAS-A | HO2, NO2 and NO3 loss rates, and the N2O5 + H2O rate coefficient. The host passes them to MICM as rate parameters. |
| Considerations | The dust molar mass of 29 g/mol is a stand-in. The N2O5 cap is not linear, so give other surfaces as `k_n2o5_other`. |

## Classification

| Dimension | Value |
|---|---|
| Complexity | moderate |
| Solving strategy | supplies rates to the chemistry solver |
| Aerosol representation | seven dust bins |
| Grid | scalar or NumPy array |
| Interdependence | needs dust amounts (aerosol scheme), N2O5 and water concentrations (gas chemistry), and the N2O5 uptake rate on other particles (another uptake scheme) |

## Formulas and sources

The source keys below identify the original GEOS-Chem files. Each link goes to the exact version that this port follows.

| Key | Original file |
|---|---|
| UC | [`GeosUtil/unitconv_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosUtil/unitconv_mod.F90) |
| AE | [`GeosCore/aerosol_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/aerosol_mod.F90) |
| DM | [`GeosCore/dust_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/dust_mod.F90) |
| FC | [`GeosCore/fullchem_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/fullchem_mod.F90) |
| HS | [`KPP/fullchem/fullchem_HetStateFuncs.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem_HetStateFuncs.F90) |
| RL | [`KPP/fullchem/fullchem_RateLawFuncs.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem_RateLawFuncs.F90) |
| EQN | [`KPP/fullchem/fullchem.eqn`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem.eqn) |
| UT | [`KPP/fullchem/rateLawUtilFuncs.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/rateLawUtilFuncs.F90) |
| SPDB | [`run/shared/species_database.yml`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/shared/species_database.yml) |
| DAT | [`CHEM_INPUTS/Aerosol_Optics/v2025-03/dust.dat`](http://geoschemdata.wustl.edu/ExtData/CHEM_INPUTS/Aerosol_Optics/v2025-03/dust.dat) |
| IM | [`GeosCore/input_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/input_mod.F90) |
| SDM | [`Headers/species_database_mod.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/species_database_mod.F90) |
| PC | [`Headers/physconstants.F90`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/physconstants.F90) |
| CFG | [`run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem`](https://github.com/geoschem/geos-chem/blob/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem) |

For each bin, `kg_box = dust_molmol_dry × AD / (AIRMW / MW_g)` (UC:1616,1619-1620).
Then `SoilDust = kg_box / AIRVOL` (AE:628-634).
The bin radius is `r = r_eff × 1e-4` cm (DM:1405).
The dry surface area is `A = 3 × SoilDust / (r × density)` cm²/cm³ (DM:1407-1408).
The air inputs give `SR_TEMP = √TEMP` and `NUMDEN = AIRNUMDEN` (FC:2936,2941-2945).
The gas molar mass gives `srMw = √MW_g` (FC:3726-3733).

The diffusion term is `dfkg = (9.45e17 / NUMDEN) × SR_TEMP × √(3.472e-2 + 1/srMw²)` (UT:91-92).
Each dust term is `Ars_L1k = A / (r/dfkg + 2.749064e-4 × srMw/(gamma × SR_TEMP))` (UT:77-96).
The code adds the terms from DU1 through DU7 (RL:1617-1623,2742-2748,3086-3092,3175-3181).
HO2, N2O5, NO2, and NO3 use the gamma values listed below (RL:1614-1623,2741-2748,3085-3092,3174-3181).
Only N2O5 scales dust area by `ClearFr = 1 - clamp(cloud_fraction, 0, 1)` (HS:175-176, RL:2742-2748).

Its dust sum and `k_n2o5_other` enter `kIIR1Ltd` (RL:2785, UT:98-140).
That law divides by water concentration and caps lifetimes below 1e-3 seconds (UT:118-137).
`SafeDiv` uses base-two exponent limits of -1020 and 1023 (UT:459-495).

## Inputs

`dust_uptake_geoschem` takes dust in mol/mol dry air and converts it to kg per box.
`dust_uptake_geoschem_from_kg_box` starts with dust already in kg per box.
Air and chemistry inputs accept scalars or matching NumPy grids.
The dust axis is always the last axis and has seven bins.

| Name | Description | Units | Shape | Source |
|---|---|---|---|---|
| `dust_molmol_dry` | Stored dust mixing ratio | mol/mol dry air | `(..., 7)` | MPAS-A |
| `dust_kg_box` | Dust mass for the direct entry point | kg/box | `(..., 7)` | MPAS-A |
| `ad` | Dry air mass | kg/box | grid or scalar | MPAS-A |
| `airvol` | Air volume | m³/box | grid or scalar | MPAS-A |
| `numden` | Air number density | molecule/cm³ | grid or scalar | MPAS-A |
| `temp` | Air temperature | K | grid or scalar | MPAS-A |
| `cloud_fraction` | Cloud fraction | 1 | grid or scalar | MPAS-A |
| `c_n2o5` | N2O5 concentration | molecule/cm³ | grid or scalar | MPAS-A |
| `c_h2o` | Water concentration | molecule/cm³ | grid or scalar | MPAS-A |
| `k_n2o5_other` | N2O5 uptake on other particles | s⁻¹ | grid or scalar | other parameterization (another uptake scheme) |
| `in_chem_grid` | Chemistry-cell mask | boolean | grid or scalar | MPAS-A |
| `settings` | Tunable source values | see below | one object | constant |

## Outputs

| Name | Description | Units | Shape | Destination |
|---|---|---|---|---|
| `k_ho2` | HO2 → H2O loss rate | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_no2` | NO2 → 0.5 HNO3 + 0.5 HNO2 loss rate | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_no3` | NO3 → HNO3 loss rate | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_n2o5_first_order` | N2O5 dust loss before the water law | s⁻¹ | grid or scalar | diagnostic |
| `k_n2o5` | N2O5 + H2O → 2 HNO3 coefficient | cm³/(molecule s) | grid or scalar | MICM rate parameter |
| `area` | Dry area for DU1 through DU7 | cm²/cm³ | `(..., 7)` | diagnostic |
| `radius` | Radius for DU1 through DU7 | cm | `(..., 7)` | diagnostic |

The reactions follow the KPP equations (EQN:1708-1713).

## Settings

`DustUptakeGeoschemSettings` is frozen.
Each field has a default and a pinned source location.
Call `tunable_names()` to list the fields.

| Name | Default | Source file:line |
|---|---|---|
| `gamma_floor` | 1e-30 | UT:85 |
| `radius_floor` | 1e-30 cm | UT:85 |
| `diffusion_prefactor` | 9.45e17 | UT:91 |
| `mass_term_offset` | 3.472e-2 | UT:92 |
| `kinetic_constant` | 2.749064e-4 | UT:95 |
| `educt_minimum` | 1 molecule/cm³ | UT:118 |
| `het_min_life` | 1e-3 s | UT:30 |
| `het_rate_numerator` | 1 | UT:31 |
| `safe_exp_upper` | 1023 | UT:471,492 |
| `safe_exp_lower` | -1020 | UT:473,492 |
| `division_numerator` | 1 | UT:130-131 |
| `diffusion_numerator` | 1 | UT:92 |
| `gamma_rounding_places` | 2 | IM:2310 |
| `mw_rounding_places` | 2 | SDM:822 |
| `density_rounding_places` | 2 | SDM:564 |
| `clear_fraction_one` | 1 | HS:176 |
| `positive_rate_floor` | 0 | UT:127 |
| `life_a_alt` | 0 | UT:130 |
| `life_b_alt` | 0 | UT:131 |
| `first_cap_alt` | 0 | UT:135 |
| `second_cap_alt` | 0 | UT:137 |
| `gamma_ho2` | 0.2 | CFG:62, IM:2310 |
| `gamma_n2o5` | 0.02 | RL:2741 |
| `gamma_no2` | 1e-8 | RL:3085 |
| `gamma_no3` | 0.01 | RL:3174 |
| `mw_ho2` | 33.01 g/mol | SPDB:2023 |
| `mw_n2o5` | 108.02 g/mol | SPDB:3456 |
| `mw_no2` | 46.01 g/mol | SPDB:3625 |
| `mw_no3` | 62.01 g/mol | SPDB:3632 |
| `um_to_cm` | 1e-4 | DM:1405 |
| `area_factor` | 3 | DM:1407 |
| `cloud_floor` | 0 | HS:175 |
| `cloud_ceiling` | 1 | HS:175 |
| `radii_um` | (0.151, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721) µm | DAT:4,45,86,127,168,209,250 |
| `densities` | (2500, 2500, 2500, 2500, 2650, 2650, 2650) kg/m³ | SPDB:1294,1302,1310,1318,1326,1334,1342 |
| `air_mw` | 28.9644 g/mol | PC:26 |
| `dust_mw_g` | (29, 29, 29, 29, 29, 29, 29) g/mol | SPDB:1296,1304,1312,1320,1328,1336,1344 |

## Differences from the source and choices

- The input starts with stored dust in mol/mol dry air.
- The functions convert that dust to kg per box, then divide by air volume (UC:1616-1620, AE:628-634).
- Only seven dust bins contribute. Uptake on sulfate, carbon, sea salt, clouds, and stratospheric particles is outside this calculation.
- `k_n2o5_other` supplies the first-order N2O5 uptake on those other particles before the water-dependent law.
- GEOS-Chem applies the `kIIR1Ltd` cap one time, to the N2O5 rate summed over all surfaces (RL:2785).
- This scheme does the same. Give the rate of the other surfaces before the cap as `k_n2o5_other`.
- Do not add `k_n2o5` from this scheme to a capped rate from another scheme.
- The cap is not linear, so that sum differs from GEOS-Chem.
- Callers give N2O5 and water concentrations in molecule/cm³.
- GEOS-Chem fills water from humidity for its full chemistry. Here, that step belongs to the caller.
- There is no `LDUST` switch. Use zero dust or skip the call.
- The optional `in_chem_grid` mask gives zero outputs outside active chemistry cells.
- The clear-fraction one, the positive-rate zero, and the `SafeDiv` alternate zeros are settings.
- Gamma, molar mass, and density each have their own decimal-place setting, with default 2.
- The NO2 value 1e-8 and the NO3 value 0.01 round the IUPAC values 1.2e-8 and 1.2e-2 (Crowley et al., 2010).
- The N2O5 value 0.02 differs from the IUPAC value 1.3e-2. Holmes et al. (2019) cite IUPAC for 0.02 and give no reason for the difference.
- The port keeps 0.02, the source value.
- HO2 uses one gamma for all aerosol types. IUPAC gives "No recommendation" for HO2 on dust.
- The 5 and 10 in decimal rounding stay fixed.
- Sum starts, early returns, zero-denominator checks, and the rounding-loop increment stay fixed.

GEOS-Chem uses 29.0 g/mol as a stand-in molar mass for each dust bin (SPDB:1296).
Dust has no real molar mass.
Mixing ratios made with another molar mass change the calculated rates by that ratio.
Use `dust_uptake_geoschem_from_kg_box` when dust mass is already in kg per box.

## Usage

Copy this code into a Python session or a Jupyter notebook.

```python
from dataclasses import replace

import numpy as np

from quacs.heterogeneous_chem.dust_uptake_geoschem import (
    DustUptakeGeoschemSettings,
    dust_uptake_geoschem,
)

# Share of the emitted dust mass in DU1..DU7 (HEMCO hcox_dustl23m_mod.F90:332-338).
# This is fresh dust near its source. Far from the source, the small bins hold a larger share.
mass_share = np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])

# One grid cell. Dust for bins DU1..DU7.
dust = 8.4e-8 * mass_share  # mol/mol dry, about 100 ug/m3 in total
result = dust_uptake_geoschem(
    dust_molmol_dry=dust,
    ad=1.2e6,  # dry air mass, kg per box
    airvol=1e6,  # air volume, m3 per box (air density 1.2 kg/m3)
    numden=2.5e19,  # air number density, molecule/cm3
    temp=298.0,  # K
    cloud_fraction=0.2,
    c_n2o5=1e9,  # molecule/cm3
    c_h2o=1e17,  # molecule/cm3
)
print(result["k_ho2"], result["k_no2"], result["k_no3"])  # 1/s
print(result["k_n2o5"])  # N2O5 + H2O, cm3/(molecule s)

# A grid of cells: dust has the bins on the last axis.
grid_dust = np.tile(dust, (4, 3, 1))
grid = dust_uptake_geoschem(grid_dust, 1.2e6, 1e6, 2.5e19, np.full((4, 3), 280.0), 0.0, 1e9, 1e17)
print(grid["k_ho2"].shape)  # (4, 3)

# Tune a setting: change the HO2 uptake coefficient.
settings = replace(DustUptakeGeoschemSettings(), gamma_ho2=0.1)
tuned = dust_uptake_geoschem(dust, 1.2e6, 1e6, 2.5e19, 298.0, 0.2, 1e9, 1e17, settings=settings)
print(tuned["k_ho2"] / result["k_ho2"])
```

The last line prints about 0.74, not 0.5. Gas diffusion to the particle also limits the rate.

To run the tests and the two examples, run these commands from the repository root.

```bash
python -m pytest -q --tb=short -rfE quacs/heterogeneous_chem/dust_uptake_geoschem
python -m quacs.heterogeneous_chem.dust_uptake_geoschem.examples.numpy_box_model
python -m quacs.heterogeneous_chem.dust_uptake_geoschem.examples.musica_box_model
```

The NumPy example advances one cell for ten one-minute steps.
The MUSICA example supplies four user-defined rate parameters to MICM for ten steps.
It needs a MUSICA version that writes a product amount as `(species, amount)`, for example 0.19.0.

## Tests

The tests check source defaults, each setting, rounding, masks, warning behavior, rate-law branches, and bin-specific uptake.

## References

- GEOS-Chem 14.8.0 fullchem, commit `a4551f9`.
- Holmes, C. D., et al. (2019). The role of clouds in the tropospheric NOx cycle: A new modeling approach for cloud chemistry and its global implications. GRL, 46, 4980-4990. https://doi.org/10.1029/2019GL081990. Source of the dust gammas for NO2, NO3 and N2O5 (Table S1). GEOS-Chem commit `a73c9668` added them.
- Crowley, J. N., et al. (2010). Evaluated kinetic and photochemical data for atmospheric chemistry: Volume V - heterogeneous reactions on solid substrates. ACP, 10, 9059-9223. https://doi.org/10.5194/acp-10-9059-2010. IUPAC values that Table S1 cites.
- Mao, J., et al. (2013). Radical loss in the atmosphere from Cu-Fe redox coupling in aerosols. ACP, 13, 509-519. https://doi.org/10.5194/acp-13-509-2013. With Jacob (2000), the basis of gamma_HO2 = 0.2 (GEOS-Chem commit `8fac991c2`).
- Jacob et al. (2000), cited by GEOS-Chem commit `8fac991c2`.
