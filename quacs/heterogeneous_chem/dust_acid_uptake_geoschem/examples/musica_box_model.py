"""MICM gas step followed by GEOS-Chem dust acid uptake in each minute."""

import musica
import musica.mechanism_configuration as mc
import numpy as np

from quacs.heterogeneous_chem.dust_acid_uptake_geoschem import dust_acid_uptake_geoschem

# MICM concentrations are mol/m3. Use the same dry-air density in both steps.
temperature = 298.0
pressure = 101325.0
air_mol_m3 = pressure / (8.314462618 * temperature)
avogadro = 6.02214076e23
time_step = 60.0  # s
air_mass = 1e6
air_volume = air_mass / (air_mol_m3 * 28.9644 / 1000)
species = {name: mc.Species(name=name) for name in ("SO2", "HNO3", "O3", "SO3")}
gas = mc.Phase(name="gas", species=list(species.values()))
mechanism = mc.Mechanism(
    name="acid_gas",
    species=list(species.values()),
    phases=[gas],
    reactions=[
        mc.UserDefined(
            name="so2_loss", reactants=[species["SO2"]], products=[species["SO3"]], gas_phase=gas
        ),
    ],
)
solver = musica.MICM(mechanism=mechanism, solver_type=musica.SolverType.rosenbrock_standard_order)
state = solver.create_state(number_of_grid_cells=1)
state.set_conditions([temperature], [pressure])
state.set_concentrations(
    {
        "SO2": [1e-9 * air_mol_m3],
        "HNO3": [2e-9 * air_mol_m3],
        "O3": [1e-8 * air_mol_m3],
        "SO3": [0.0],
    }
)
# Dust of about 100 ug/m3 in DU1..DU7, mol/mol dry air. The mass shares are those of fresh
# dust near its source (HEMCO hcox_dustl23m_mod.F90:332-338).
DUST = 8.4e-8 * np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])
dust_state = dict(
    dust=DUST,
    alkalinity=0.04 * DUST,  # 4% of the dust mass, as HEMCO emits it
    ad=air_mass,
    airvol=air_volume,
    # cm2/cm3, the area output of dust_uptake_geoschem for this dust
    dust_area=np.array([2.64e-9, 7.56e-9, 3.35e-8, 5.07e-8, 9.37e-8, 1.16e-7, 1.72e-7]),
    # cm, the GEOS-Chem effective radii of DU1..DU7
    dust_radius=1e-4 * np.array([0.151, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721]),
    other_area=np.full(5, 1e-8),
    other_radius=np.full(5, 1e-5),
    rh=60.0,
    dt=time_step,
    so4d=np.zeros(7),
    nitd=np.zeros(7),
)
so3_before = 0.0
for step in range(5):
    state.set_user_defined_rate_parameters({"USER.so2_loss": [1e-5]})
    solver.solve(state, time_step)
    concentrations = state.get_concentrations()
    # The SO3 made in this gas step is the sulfate production, in molecule/cm3/s.
    so3 = float(concentrations["SO3"][0])
    sulfate_production = (so3 - so3_before) / time_step * avogadro * 1e-6
    so3_before = so3
    gas_input = {
        name.lower(): float(concentrations[name][0]) / air_mol_m3 for name in ("SO2", "HNO3", "O3")
    }
    out = dust_acid_uptake_geoschem(
        **dust_state, **gas_input, sulfate_production=sulfate_production
    )
    for name in ("alkalinity", "so4d", "nitd"):
        dust_state[name] = out[name]
    state.set_concentrations(
        {
            name: [float(out[name.lower()]) * air_mol_m3]
            for name in ("SO2", "HNO3", "O3")
            if name.lower() in out
        }
    )
    print(
        step + 1,
        float(out["so2"]),
        float(out["hno3"]),
        float(np.sum(out["so4d"])),
        float(np.sum(out["nitd"])),
    )
