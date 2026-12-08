"""MUSICA one-cell box: all 12 dust loss rates and 3 product rates as MICM parameters."""

import musica
import musica.mechanism_configuration as mc
import numpy as np

from quacs.heterogeneous_chem.dust_uptake_kumar2014 import GASES, dust_uptake_kumar2014

MOLECULES_PER_CM3 = 6.02214076e17  # molecule/cm3 per mol/m3
species = {name: mc.Species(name=name.upper()) for name in (*GASES, "lost")}
gas_phase = mc.Phase(name="gas", species=list(species.values()))
# Loss: X -> LOST. Product: X -> X + P, because the loss reaction already removes X.
PRODUCTS = {
    "hno3_to_no2": ("hno3", "no2"),
    "oh_to_h2o2": ("oh", "h2o2"),
    "ho2_to_h2o2": ("ho2", "h2o2"),
}
reactions = [
    mc.UserDefined(
        name=gas, reactants=[species[gas]], products=[species["lost"]], gas_phase=gas_phase
    )
    for gas in GASES
] + [
    mc.UserDefined(
        name=name,
        reactants=[species[gas]],
        products=[species[gas], species[product]],
        gas_phase=gas_phase,
    )
    for name, (gas, product) in PRODUCTS.items()
]
mechanism = mc.Mechanism(
    name="dust_uptake_kumar2014",
    species=list(species.values()),
    phases=[gas_phase],
    reactions=reactions,
)
solver = musica.MICM(mechanism=mechanism, solver_type=musica.SolverType.rosenbrock_standard_order)
state = solver.create_state(number_of_grid_cells=1)
state.set_conditions([298.0], [1e5])
start = dict(
    o3=1.2e12, hno3=2.4e10, no2=2.4e10, no3=2.4e7, n2o5=2.4e8, oh=5e6, ho2=2.4e8, h2o2=2.4e10,
    so2=2.4e10, ch3cooh=1.2e10, ch3oh=7e10, ch2o=2.4e10, lost=0.0,
)  # fmt: skip
state.set_concentrations({k.upper(): [v / MOLECULES_PER_CM3] for k, v in start.items()})

# Illustrative size split: GOCART soil source fractions, scaled to a sum of 1
# (WRF module_data_gocart_dust.F, frac_s: 0.1, then 0.25 four times).
MASS_SHARE = np.array([0.1, 0.25, 0.25, 0.25, 0.25]) / 1.1
RHO_AIR = 1.17  # kg/m3
DUST = 100.0 / RHO_AIR * MASS_SHARE  # ug/kg, 100 ug/m3 in total
rates = dust_uptake_kumar2014(DUST, 0.006, 298.0, 1e5, RHO_AIR, j_no2=0.008)
state.set_user_defined_rate_parameters(
    {f"USER.{name}": [float(rates[f"k_{name}"])] for name in (*GASES, *PRODUCTS)}
)
for step in range(10):
    solver.solve(state, 60.0)
    now = state.get_concentrations()
    print(
        step + 1, {k: f"{now[k][0] * MOLECULES_PER_CM3:.4e}" for k in ("O3", "H2O2", "HNO3", "OH")}
    )
