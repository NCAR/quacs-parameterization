"""MUSICA one-cell box using all four dust uptake rates as MICM parameters."""

import musica
import musica.mechanism_configuration as mc
import numpy as np

from quacs.heterogeneous_chem.dust_uptake_geoschem import dust_uptake_geoschem

AVOGADRO_PER_CM3 = 6.02214076e17  # molec/cm3 per mol/m3
species = {
    name: mc.Species(name=name) for name in ("HO2", "N2O5", "NO2", "NO3", "H2O", "HNO3", "HNO2")
}
gas = mc.Phase(name="gas", species=list(species.values()))
reactions = [
    mc.UserDefined(
        name="dust_ho2", reactants=[species["HO2"]], products=[species["H2O"]], gas_phase=gas
    ),
    mc.UserDefined(
        name="dust_n2o5",
        reactants=[species["N2O5"], species["H2O"]],
        products=[(species["HNO3"], 2.0)],
        gas_phase=gas,
    ),
    mc.UserDefined(
        name="dust_no2",
        reactants=[species["NO2"]],
        products=[(species["HNO3"], 0.5), (species["HNO2"], 0.5)],
        gas_phase=gas,
    ),
    mc.UserDefined(
        name="dust_no3", reactants=[species["NO3"]], products=[species["HNO3"]], gas_phase=gas
    ),
]
mechanism = mc.Mechanism(
    name="quacs_dust_uptake", species=list(species.values()), phases=[gas], reactions=reactions
)
solver = musica.MICM(mechanism=mechanism, solver_type=musica.SolverType.rosenbrock_standard_order)
state = solver.create_state(number_of_grid_cells=1)
state.set_conditions([298.0], [101325.0])
concentrations = {
    "HO2": 1e9,
    "N2O5": 1e9,
    "NO2": 1e10,
    "NO3": 1e8,
    "H2O": 1e17,
    "HNO3": 0.0,
    "HNO2": 0.0,
}
state.set_concentrations(
    {name: [value / AVOGADRO_PER_CM3] for name, value in concentrations.items()}
)

# Share of the emitted dust mass in DU1..DU7 (HEMCO hcox_dustl23m_mod.F90:332-338).
# This is fresh dust near its source. Far from the source, the small bins hold a larger share.
MASS_SHARE = np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])
DUST = 8.4e-8 * MASS_SHARE  # mol/mol dry, about 100 ug/m3 in total

for step in range(10):
    n2o5 = state.get_concentrations()["N2O5"][0] * AVOGADRO_PER_CM3
    # 1.2e6 kg of dry air in 1e6 m3 gives an air density of 1.2 kg/m3.
    rates = dust_uptake_geoschem(DUST, 1.2e6, 1e6, 2.5e19, 298.0, 0.2, n2o5, 1e17)
    state.set_user_defined_rate_parameters(
        {
            "USER.dust_ho2": [float(rates["k_ho2"])],
            "USER.dust_n2o5": [float(rates["k_n2o5"]) * AVOGADRO_PER_CM3],
            "USER.dust_no2": [float(rates["k_no2"])],
            "USER.dust_no3": [float(rates["k_no3"])],
        }
    )
    solver.solve(state, 60.0)
    print(
        step + 1,
        {
            name: float(state.get_concentrations()[name][0])
            for name in ("HO2", "N2O5", "NO2", "NO3")
        },
    )
