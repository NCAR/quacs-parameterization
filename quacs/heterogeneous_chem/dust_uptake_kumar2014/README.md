# Dust uptake of Kumar et al. (2014)

| | |
|---|---|
| **Status** | implemented |
| **Target class** | Heterogeneous chemistry |
| **Contributors** | Chayan Roychoudhury |
| **Original source** | Dust reactions that Kumar et al. (2014) added to the MOZCART chemistry of WRF-Chem 3.4.1 |

This calculation gives the loss rates of 12 gases on five GOCART dust bins.
The gases are O3, HNO3, NO2, NO3, N2O5, OH, HO2, H2O2, SO2, CH3COOH, CH3OH and CH2O.
For six of them, the uptake coefficient changes with relative humidity.

> **Warning:** Two parts of the original code differ from the standard formulas, and the defaults keep them.
> The relative humidity is too low, and the mean free path is that of air for each gas.
> To correct both, set `qvs_factor=0.622` and `mean_free_path="gas"`.
> In the example below, the O3 loss rate is then about 4 times smaller.
> See [Differences from the source and choices](#differences-from-the-source-and-choices).

## Target parameterization template

| Field | Value |
|---|---|
| Research area | Atmospheric chemistry and aerosols |
| Scheme specifics | Five dust bins take up 12 gases. O3, HNO3, OH, HO2, H2O2 and SO2 uptake depends on humidity. |
| External datasets | None. The uptake coefficients are settings. |
| Information from MPAS-A | Dust mixing ratios, water vapour, temperature, pressure, air density and the NO2 photolysis rate. |
| Other inputs | None. |
| Information to MPAS-A | One loss rate for each gas, and three product rates. The host passes them to MICM as rate parameters. |
| Considerations | Pick the gases with `gases`. Do not take the same gas from this scheme and from `dust_uptake_geoschem` or `dust_acid_uptake_geoschem`. |

## Classification

| Dimension | Value |
|---|---|
| Complexity | simple |
| Solving strategy | supplies rates to the chemistry solver |
| Aerosol representation | five dust bins |
| Grid | scalar or NumPy array |
| Interdependence | needs dust amounts (aerosol scheme), and the NO2 photolysis rate for HNO3 (photolysis scheme). Dust aging also needs gas amounts (gas chemistry) and a host that stores the coated dust |

## Formulas and sources

This folder does not include the source code of the authors.
The keys and line numbers below show where each value comes from in that code.

| Key | Source file |
|---|---|
| HD | `module_hetrxn_dust.F` |
| UP | `kpp_mechd_ibu_mozcart.inc` |
| NI | `kpp_mechd_ib_mozcart.inc` |
| EQN | `mozcart.eqn` |
| WK | `module_wkppc_constants.F` |
| AU, AG | `kpp_mechd_ibu_mozcart.inc` and `kpp_mechd_ib_mozcart.inc` of the dust aging run with both coats |

The air number density is `c_m = 1e-3 / 28.97 × 6.022e23 × rho_air` (WK:16-18).
The relative humidity is `rh = qv / qvs`, limited to 0-1, with `qvs = es / (p - es)` (UP:5-10).
The saturation pressure is `es = 611.2 × exp(17.67 × (T - 273.15) / (T - 29.65))` Pa (UP:5).

Each gas gets an uptake coefficient `gamma`:

- O3, HNO3, H2O2 and SO2 use a table of humidity steps (UP:22-48,62-90).
- OH uses `0.18 / (1 + RH^0.36)` and HO2 uses `1.2 / (18.7 + RH^1.1)`, with RH in % (UP:56,59).
- The other six gases use one value (UP:50-52,92-94).

The particle number in bin i is `N = 1e-9 × dust × rho / (density × 4/3 π r³)` (HD:88-90).
The gas diffusion `Dv` and the mean free path `λ` follow Jacobson (HD:76-79).
With `Kn = λ / r` and `chi = (4/3 Kn + 0.71) / (Kn + 1)`, the loss rate is (HD:93-96):

`k = Σ 4 π r Dv N / (1 + Kn × (chi + 4 (1 - gamma) / (3 gamma)))`

In daylight, HNO3 uptake returns 0.5 NO2 (EQN:201, NI:3-7).
OH uptake makes 0.1 H2O2, and HO2 uptake makes 0.05 H2O2 (EQN:206-207).

## Dust aging

Acid gases can coat dust as it travels. The setting `aging` turns this on. The default is `"off"`.

| `aging` | Run in the paper | What makes the coat | What the coat changes |
|---|---|---|---|
| `"nitrate"` | Dust_JH_NO3 | HNO3, NO2, NO3, N2O5 | O3 uptake 70 % lower |
| `"sulfate"` | Dust_JH_SO4 | SO2 | O3 uptake 40 % higher (50 % at 5-14 % humidity) |
| `"both"` | Dust_JH_NO3_SO4 | all five gases | both O3 changes |
| `"saturated"` | Dust_JH_Sat | all five gases | coated dust takes up no O3, OH, HO2, H2O2, CH3COOH, CH3OH or CH2O |

Parts to tune: `o3_nitrate_factor`, `o3_sulfate_factor`, `nitrate_coat_gases`, `sulfate_coat_gases`, `saturated_gases`, `coat_layers` and `day_hno3_coat_factor`.

Each option needs `fresh_dust`. `"nitrate"` and `"both"` also need `nitrate_dust`. `"sulfate"` and `"both"` also need `sulfate_dust`.
In each bin, `dust_ugkg` must equal the fresh dust plus all coated dust.

The scheme keeps no memory. Give it the fresh and coated dust at each time step, and add the new coated dust that it returns. The Usage section shows the loop.

## Inputs

`dust_uptake_kumar2014` starts from the host model state.
`dust_uptake_kumar2014_from_rh` starts from a known relative humidity and air number density.
The dust axis is always the last axis and has five bins.

| Name | Description | Units | Shape | Source |
|---|---|---|---|---|
| `dust_ugkg` | Dust mixing ratio | µg/kg dry air | `(..., 5)` | MPAS-A |
| `qv` | Water vapour mixing ratio | kg/kg | grid or scalar | MPAS-A |
| `temp` | Air temperature | K | grid or scalar | MPAS-A |
| `pressure` | Air pressure | Pa | grid or scalar | MPAS-A |
| `rho_air` | Air density | kg/m³ | grid or scalar | MPAS-A |
| `j_no2` | NO2 photolysis rate, 0 at night. Only HNO3 needs it. | s⁻¹ | grid or scalar | other parameterization (photolysis) |
| `rh` | Relative humidity, for `_from_rh` | 0-1 | grid or scalar | MPAS-A |
| `c_m` | Air number density, for `_from_rh` | molecule/cm³ | grid or scalar | MPAS-A |
| `gases` | Gases to compute. Default: all 12. | names | list | constant |
| `settings` | Tunable values | see below | one object | constant |
| `fresh_dust` | Uncoated dust, for dust aging | µg/kg dry air | `(..., 5)` | MPAS-A |
| `nitrate_dust`, `sulfate_dust` | Coated dust, for dust aging | µg/kg dry air | `(..., 5)` | MPAS-A |
| `gas_ppmv` | Amounts of the coating gases, for dust aging | ppmv | dict of grids or scalars | MPAS-A |
| `gas_conc` | Same as `gas_ppmv`, for `_from_rh` | molecule/cm³ | dict of grids or scalars | MPAS-A |
| `dt` | Time step, for dust aging | s | scalar | constant |

## Outputs

| Name | Description | Units | Shape | Destination |
|---|---|---|---|---|
| `k_<gas>` | Loss rate of each gas, for example `k_o3` | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_hno3_to_no2` | NO2 made per HNO3 molecule | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_oh_to_h2o2` | H2O2 made per OH molecule | s⁻¹ | grid or scalar | MICM rate parameter |
| `k_ho2_to_h2o2` | H2O2 made per HO2 molecule | s⁻¹ | grid or scalar | MICM rate parameter |
| `gamma_<gas>` | Uptake coefficient | 1 | grid or scalar | diagnostic |
| `rh` | Relative humidity that the scheme used | 0-1 | grid or scalar | diagnostic |
| `number` | Dust particles in each bin | cm⁻³ | `(..., 5)` | diagnostic |
| `particle_mass` | Mass of one particle in each bin | g | `(..., 5)` | diagnostic |
| `fresh_dust` | Uncoated dust after the step, with dust aging | µg/kg | `(..., 5)` | MPAS-A state |
| `new_nitrate_dust`, `new_sulfate_dust` | Dust that got a coat in this step, with dust aging | µg/kg | `(..., 5)` | MPAS-A state |
| `k_o3_fresh`, `k_o3_nitrate`, `k_o3_sulfate` | Parts of `k_o3`, with dust aging | s⁻¹ | grid or scalar | diagnostic |

The three product rates do not remove the first gas, because `k_<gas>` already does.
In MICM, write them as `HNO3 → HNO3 + NO2`, `OH → OH + H2O2` and `HO2 → HO2 + H2O2`.

## Settings

`DustUptakeKumar2014Settings` is frozen. Call `tunable_names()` to list the fields.
"added" marks a choice that the source does not have. Its default keeps the source result.

| Name | Default | What it is | Source |
|---|---|---|---|
| `avogadro` | `6.022e+23` | molecules per mol | HD:5 |
| `ventilation` | `1.0` | ventilation coefficient | HD:6 |
| `boltzmann` | `1.380658e-16` | Boltzmann constant, erg/K | HD:7 |
| `air_mw` | `28.97` | air molar mass, g/mol | HD:8 |
| `air_molecule_mass` | `4.82069e-23` | mass of one air molecule, g | HD:9 |
| `air_diameter` | `3.67e-08` | air molecule diameter, cm | HD:10 |
| `gas_constant` | `83145100.0` | gas constant, erg/K/mol | HD:11 |
| `pi` | `3.1415926` | pi as the source writes it | HD:12 |
| `radii_cm` | `(7.3e-05, 0.00014, 0.00024, 0.00045, 0.0008)` | dust radii, cm | HD:22 |
| `densities` | `(2.5, 2.65, 2.65, 2.65, 2.65)` | dust densities, g/cm3 | HD:24 |
| `host_density_unit` | `0.001` | kg/m3 to g/cm3 | WK:16 |
| `host_air_mw` | `28.97` | air molar mass in the number density, g/mol | WK:9 |
| `host_avogadro` | `6.022e+23` | molecules per mol in the number density | WK:6 |
| `es_unit` | `1000.0` | kPa to Pa | UP:5 |
| `es_scale` | `0.6112` | saturation vapour pressure at 273.15 K, kPa | UP:5 |
| `es_slope` | `17.67` | saturation vapour pressure slope | UP:5 |
| `es_t_ref` | `273.15` | saturation reference temperature, K | UP:5 |
| `es_t_offset` | `29.65` | saturation temperature offset, K | UP:5 |
| `qvs_factor` | `1.0` | 0.622 gives the true saturation mixing ratio | UP:6; added |
| `rh_min` | `0.0` | lowest relative humidity | UP:10 |
| `rh_max` | `1.0` | highest relative humidity | UP:10 |
| `dust_floor` | `0.0` | lowest dust amount, ug/kg | UP:15-19 |
| `mean_free_path` | `'air'` | 'air' as the source, or 'gas' | HD:79; added |
| `dv_numerator` | `5.0` | diffusion numerator | HD:76 |
| `dv_denominator` | `16.0` | diffusion denominator | HD:76 |
| `dv_pi_factor` | `2.0` | factor of pi in the diffusion root | HD:76 |
| `eta_numerator` | `5.0` | viscosity numerator | HD:77 |
| `eta_denominator` | `16.0` | viscosity denominator | HD:77 |
| `speed_factor` | `8.0` | mean molecular speed factor | HD:78 |
| `mean_free_path_factor` | `2.0` | air mean free path factor | HD:79 |
| `gas_mean_free_path_factor` | `3.0` | factor in 3 Dv / c, 'gas' only | added |
| `sphere_numerator` | `4.0` | sphere volume numerator | HD:88 |
| `sphere_denominator` | `3.0` | sphere volume denominator | HD:88 |
| `dust_unit` | `1e-09` | ug/kg to g/g | HD:90 |
| `chi_numerator` | `4.0` | Knudsen factor numerator in chi | HD:94 |
| `chi_denominator` | `3.0` | Knudsen factor denominator in chi | HD:94 |
| `chi_offset` | `0.71` | offset in chi | HD:94 |
| `chi_one` | `1.0` | one in the chi denominator | HD:94 |
| `kmt_factor` | `4.0` | factor in 4 pi Dv | HD:95 |
| `kmt_one` | `1.0` | one in the rate denominator | HD:95 |
| `gamma_factor` | `4.0` | factor of (1 - gamma) | HD:95 |
| `gamma_one` | `1.0` | one in (1 - gamma) | HD:95 |
| `gamma_denominator` | `3.0` | factor of gamma in the denominator | HD:95 |
| `layer_factor` | `4.0` | sphere area factor in the full gas layer | HD:100 |
| `o3_rh_edges` | `(0.01, 0.05, 0.14, 0.23, 0.32, 0.41)` | O3 RH edges | UP:23-35 |
| `o3_gammas` | `(2.7e-05, 1.51e-05, 5.25e-06, 3.24e-06, 1.46e-06, 1.13e-06, 6.48e-07)` | O3 uptake | UP:24-36 |
| `hno3_rh_edges` | `(0.2, 0.4, 0.6, 0.8)` | HNO3 RH edges | UP:39-47 |
| `hno3_gammas` | `(0.002, 0.014, 0.06, 0.1, 0.21)` | HNO3 uptake | UP:40-48 |
| `no2_rh_edges` | `()` | NO2 RH edges, none | UP:50 |
| `no2_gammas` | `(2.1e-06,)` | NO2 uptake | UP:50 |
| `no3_rh_edges` | `()` | NO3 RH edges, none | UP:51 |
| `no3_gammas` | `(0.1,)` | NO3 uptake | UP:51 |
| `n2o5_rh_edges` | `()` | N2O5 RH edges, none | UP:52 |
| `n2o5_gammas` | `(0.03,)` | N2O5 uptake | UP:52 |
| `rh_percent` | `100.0` | RH to percent for OH and HO2 | UP:56,59 |
| `oh_numerator` | `0.18` | dry OH uptake | UP:56 |
| `oh_offset` | `1.0` | offset in the OH denominator | UP:56 |
| `oh_power` | `0.36` | RH power for OH | UP:56 |
| `ho2_numerator` | `1.2` | HO2 numerator | UP:59 |
| `ho2_offset` | `18.7` | offset in the HO2 denominator | UP:59 |
| `ho2_power` | `1.1` | RH power for HO2 | UP:59 |
| `h2o2_rh_edges` | `(0.15, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.65)` | H2O2 RH edges | UP:63-79 |
| `h2o2_gammas` | `(0.002, 0.00206, 0.00206, 0.00216, 0.00228, 0.00251, 0.00271, 0.00296, 0.00304)` | H2O2 uptake | UP:64-80 |
| `so2_rh_edges` | `(0.33, 0.76, 0.84)` | SO2 RH edges | UP:83-89 |
| `so2_gammas` | `(3e-05, 7.5e-05, 0.000123, 0.000689)` | SO2 uptake | UP:84-90 |
| `ch3cooh_rh_edges` | `()` | CH3COOH RH edges, none | UP:92 |
| `ch3cooh_gammas` | `(0.001,)` | CH3COOH uptake | UP:92 |
| `ch3oh_rh_edges` | `()` | CH3OH RH edges, none | UP:93 |
| `ch3oh_gammas` | `(1e-05,)` | CH3OH uptake | UP:93 |
| `ch2o_rh_edges` | `()` | CH2O RH edges, none | UP:94 |
| `ch2o_gammas` | `(1e-05,)` | CH2O uptake | UP:94 |
| `mw_o3` | `48.0` | O3 molar mass | UP:24 |
| `mw_hno3` | `63.01` | HNO3 molar mass | UP:40 |
| `mw_no2` | `46.0055` | NO2 molar mass | UP:50 |
| `mw_no3` | `62.0049` | NO3 molar mass | UP:51 |
| `mw_n2o5` | `108.01` | N2O5 molar mass | UP:52 |
| `mw_oh` | `17.0074` | OH molar mass | UP:57 |
| `mw_ho2` | `33.0074` | HO2 molar mass | UP:60 |
| `mw_h2o2` | `34.0147` | H2O2 molar mass | UP:64 |
| `mw_so2` | `64.066` | SO2 molar mass | UP:84 |
| `mw_ch3cooh` | `60.05196` | CH3COOH molar mass | UP:92 |
| `mw_ch3oh` | `32.04` | CH3OH molar mass | UP:93 |
| `mw_ch2o` | `30.031` | CH2O molar mass | UP:94 |
| `diameter_o3` | `3.67e-08` | O3 diameter | HD:10,76 |
| `diameter_hno3` | `3.67e-08` | HNO3 diameter | HD:10,76 |
| `diameter_no2` | `3.67e-08` | NO2 diameter | HD:10,76 |
| `diameter_no3` | `3.67e-08` | NO3 diameter | HD:10,76 |
| `diameter_n2o5` | `3.67e-08` | N2O5 diameter | HD:10,76 |
| `diameter_oh` | `3.67e-08` | OH diameter | HD:10,76 |
| `diameter_ho2` | `3.67e-08` | HO2 diameter | HD:10,76 |
| `diameter_h2o2` | `3.67e-08` | H2O2 diameter | HD:10,76 |
| `diameter_so2` | `3.67e-08` | SO2 diameter | HD:10,76 |
| `diameter_ch3cooh` | `3.67e-08` | CH3COOH diameter | HD:10,76 |
| `diameter_ch3oh` | `3.67e-08` | CH3OH diameter | HD:10,76 |
| `diameter_ch2o` | `3.67e-08` | CH2O diameter | HD:10,76 |
| `no2_per_hno3` | `0.5` | NO2 released per HNO3 lost, day only | EQN:201 |
| `h2o2_per_oh` | `0.1` | H2O2 made per OH lost | EQN:206 |
| `h2o2_per_ho2` | `0.05` | H2O2 made per HO2 lost | EQN:207 |
| `night_j_no2` | `0.0` | NO2 photolysis rate that means night, 1/s | NI:3 |
| `aging` | `'off'` | off, nitrate, sulfate, both or saturated | added |
| `o3_nitrate_factor` | `None` | O3 uptake on nitrate-coated dust / fresh dust; None uses the table | added |
| `o3_sulfate_factor` | `None` | O3 uptake on sulfate-coated dust / fresh dust; None uses the table | added |
| `o3_nitrate_gammas` | `(8.1e-06, 4.53e-06, 1.575e-06, 9.72e-07, 4.38e-07, 3.39e-07, 1.94e-07)` | O3 uptake on nitrate-coated dust, at o3_rh_edges | AU:72-84 |
| `o3_sulfate_gammas` | `(3.78e-05, 2.11e-05, 7.88e-06, 4.54e-06, 2.04e-06, 1.58e-06, 9.07e-07)` | O3 uptake on sulfate-coated dust, at o3_rh_edges | AU:88-100 |
| `nitrate_coat_gases` | `('hno3', 'no2', 'no3', 'n2o5')` | gases that make a nitrate coat | AG:nsd |
| `sulfate_coat_gases` | `('so2',)` | gases that make a sulfate coat | AG:nsd |
| `saturated_gases` | `('o3', 'oh', 'ho2', 'h2o2', 'ch3cooh', 'ch3oh', 'ch2o')` | gases that coated dust does not take up, 'saturated' only | AU of the saturated run |
| `coat_layers` | `1.0` | gas layers that make a full coat | HD:100; added |
| `coat_molecule_diameter` | `3.67e-08` | diameter of a coat molecule, cm | HD:100 |
| `day_hno3_coat_factor` | `1.0` | share of HNO3 that coats in daylight; see README | AG:3-9; added |
| `gas_floor` | `0.0` | lowest gas amount | interface.f90 var lines |
| `ppmv_unit` | `1e-06` | ppmv to mol/mol | interface.f90 conv line |

## Differences from the source and choices

Two parts of the source differ from the standard formulas. The defaults keep the source, and a setting corrects each one.

- **Humidity.** The source leaves out the factor 0.622 between water mass and water pressure (UP:6). So `qv / qvs` is 62 % of its true value, and saturated air reads 62 %. Set `qvs_factor=0.622` to correct the saturation mixing ratio. The result is a ratio of mixing ratios. It is a few percent below the vapour pressure ratio in warm air that is not saturated.
- **Mean free path.** The source uses the mean free path of air for each gas (HD:79). For slow uptake, the loss is then 1.3 to 2.3 times the kinetic theory value (O3 1.7, H2O2 1.6). Set `mean_free_path="gas"` to use `3 Dv / c`, which agrees with kinetic theory.

Other points:

- The paper prints 0.05 H2O2 from OH and 0.1 from HO2. The source code has 0.1 and 0.05, and the laboratory studies agree with the code.
- The source uses the diameter of air for each gas. The paper describes a diameter for each gas. Change `diameter_<gas>` to use one.
- The source puts the product yields in the chemical mechanism. Here they are settings, and the scheme returns product rates.
- The uptake tables have steps. A humidity within rounding error of an edge can fall on either side of it, in WRF and here.
- The paper gives a 33 % higher O3 uptake for a sulfate coat. The source has 40 to 50 %. Set `o3_sulfate_factor=1.33` to use the paper value.
- A source comment says that half of the HNO3 coat returns to the air in daylight. A later line of the source overwrites this step. Set `day_hno3_coat_factor=0.5` to use it.
- The four aging runs of the source use 0.06e-3 for the H2O2 uptake at 15-25 % humidity. This scheme uses 2.06e-3, the value of the main run. Change `h2o2_gammas` to use the other value.

## Usage

Copy this code into a Python session or a Jupyter notebook.

```python
from dataclasses import replace

import numpy as np

from quacs.heterogeneous_chem.dust_uptake_kumar2014 import (
    DustUptakeKumar2014Settings,
    dust_uptake_kumar2014,
)

# Illustrative size split: GOCART soil source fractions, scaled to a sum of 1.
mass_share = np.array([0.1, 0.25, 0.25, 0.25, 0.25]) / 1.1
dust = 100.0 / 1.17 * mass_share  # ug/kg, 100 ug/m3 in total

# One grid cell, only O3 and H2O2.
air = dict(qv=0.006, temp=298.0, pressure=1e5, rho_air=1.17)
result = dust_uptake_kumar2014(dust, **air, gases=("o3", "h2o2"))
print(result["k_o3"], result["k_h2o2"])  # 1/s

# All 12 gases on a grid: dust has the bins on the last axis.
grid = dust_uptake_kumar2014(np.tile(dust, (4, 3, 1)), **air, j_no2=0.008)
print(grid["k_hno3"].shape)  # (4, 3)

# Tune settings: correct the humidity and the mean free path.
settings = replace(DustUptakeKumar2014Settings(), qvs_factor=0.622, mean_free_path="gas")
tuned = dust_uptake_kumar2014(dust, **air, gases=("o3", "h2o2"), settings=settings)
print(tuned["k_o3"] / result["k_o3"], tuned["k_h2o2"] / result["k_h2o2"])

# Dust aging: start with fresh dust and coat it for one hour.
settings = replace(DustUptakeKumar2014Settings(), aging="both")
gas = dict(hno3=1e-3, no2=2e-3, no3=1e-6, n2o5=1e-5, so2=2e-3)  # ppmv
fresh, nitrate, sulfate = dust, 0 * dust, 0 * dust
for step in range(20):
    out = dust_uptake_kumar2014(
        dust,
        **air,
        j_no2=0.008,
        settings=settings,
        gas_ppmv=gas,
        dt=180.0,
        fresh_dust=fresh,
        nitrate_dust=nitrate,
        sulfate_dust=sulfate,
    )
    fresh = out["fresh_dust"]
    nitrate = nitrate + out["new_nitrate_dust"]
    sulfate = sulfate + out["new_sulfate_dust"]
print(nitrate.sum() / dust.sum(), sulfate.sum() / dust.sum())  # coated share of the dust
```

To run the tests and the two examples, run these commands from the repository root.

```bash
python -m pytest -q --tb=short -rfE quacs/heterogeneous_chem/dust_uptake_kumar2014
python -m quacs.heterogeneous_chem.dust_uptake_kumar2014.examples.numpy_box_model
python -m quacs.heterogeneous_chem.dust_uptake_kumar2014.examples.musica_box_model
```

## Tests

The tests check the rate formula by hand, each humidity step, each setting, the gas pick, the two corrections, dust aging, grids and the input warnings.

## References

- Kumar, R., et al. (2014). Effects of dust aerosols on tropospheric chemistry during a typical pre-monsoon season dust storm in northern India. ACP, 14, 6813-6834. https://doi.org/10.5194/acp-14-6813-2014.
- This scheme is a Python version of the dust reactions and dust aging of Kumar et al. (2014). Please cite their paper when you use it.
