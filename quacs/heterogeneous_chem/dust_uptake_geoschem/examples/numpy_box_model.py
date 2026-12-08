"""One-cell NumPy box with fixed dust and gas uptake for ten one-minute steps."""

import numpy as np

from quacs.heterogeneous_chem.dust_uptake_geoschem import dust_uptake_geoschem

# Share of the emitted dust mass in DU1..DU7 (HEMCO hcox_dustl23m_mod.F90:332-338).
# This is fresh dust near its source. Far from the source, the small bins hold a larger share.
MASS_SHARE = np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])
DUST = 8.4e-8 * MASS_SHARE  # mol/mol dry, about 100 ug/m3 in total
AD = 1.2e6  # kg dry air per box
AIRVOL = 1e6  # m3 per box, so the air density is 1.2 kg/m3
DT = 60.0
gas = {"HO2": 1e9, "N2O5": 1e9, "NO2": 1e10, "NO3": 1e8}
water = 1e17  # molec/cm3

for step in range(10):
    rates = dust_uptake_geoschem(DUST, AD, AIRVOL, 2.5e19, 298.0, 0.2, gas["N2O5"], water)
    gas["HO2"] *= np.exp(-float(rates["k_ho2"]) * DT)
    gas["NO2"] *= np.exp(-float(rates["k_no2"]) * DT)
    gas["NO3"] *= np.exp(-float(rates["k_no3"]) * DT)
    gas["N2O5"] *= np.exp(-float(rates["k_n2o5"]) * water * DT)
    print(step + 1, *(f"{gas[name]:.6e}" for name in ("HO2", "N2O5", "NO2", "NO3")))
