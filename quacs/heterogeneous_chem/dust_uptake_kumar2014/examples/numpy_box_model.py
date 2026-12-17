"""One-cell NumPy box: O3 and H2O2 loss on dust for ten one-minute steps."""

import numpy as np

from quacs.heterogeneous_chem.dust_uptake_kumar2014 import dust_uptake_kumar2014

# Illustrative size split: GOCART soil source fractions, scaled to a sum of 1
# (WRF module_data_gocart_dust.F, frac_s: 0.1, then 0.25 four times).
MASS_SHARE = np.array([0.1, 0.25, 0.25, 0.25, 0.25]) / 1.1
RHO_AIR = 1.17  # kg/m3
DUST = 100.0 / RHO_AIR * MASS_SHARE  # ug/kg, 100 ug/m3 in total
DT = 60.0
gas = {"o3": 1.2e12, "h2o2": 2.4e10}  # molecule/cm3, about 50 and 1 ppb

for step in range(10):
    rates = dust_uptake_kumar2014(DUST, 0.006, 298.0, 1e5, RHO_AIR, gases=("o3", "h2o2"))
    for name in gas:
        gas[name] *= np.exp(-float(rates[f"k_{name}"]) * DT)
    print(step + 1, *(f"{gas[name]:.6e}" for name in gas))
