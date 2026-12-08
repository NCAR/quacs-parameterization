"""One-cell dust acid uptake for five one-minute steps."""

import numpy as np

from quacs.heterogeneous_chem.dust_acid_uptake_geoschem import dust_acid_uptake_geoschem

# Dust of about 100 ug/m3 in DU1..DU7, mol/mol dry air. The mass shares are those of fresh
# dust near its source (HEMCO hcox_dustl23m_mod.F90:332-338).
DUST = 8.4e-8 * np.array([3.344e-4, 1.593e-3, 1.194e-2, 3.430e-2, 1.248e-1, 2.573e-1, 5.698e-1])
state = dict(
    dust=DUST,
    alkalinity=0.04 * DUST,  # 4% of the dust mass, as HEMCO emits it
    ad=1.18e6,  # dry air mass, kg per box
    airvol=1e6,  # m3 per box, so the air density is 1.18 kg/m3
    # cm2/cm3, the area output of dust_uptake_geoschem for this dust
    dust_area=np.array([2.64e-9, 7.56e-9, 3.35e-8, 5.07e-8, 9.37e-8, 1.16e-7, 1.72e-7]),
    # cm, the GEOS-Chem effective radii of DU1..DU7
    dust_radius=1e-4 * np.array([0.151, 0.251, 0.424, 0.805, 1.497, 2.490, 3.721]),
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
for step in range(5):
    out = dust_acid_uptake_geoschem(**state)
    for name in ("so2", "hno3", "alkalinity", "so4d", "nitd"):
        state[name] = out[name]
    print(
        step + 1,
        float(state["so2"]),
        float(state["hno3"]),
        float(np.sum(state["so4d"])),
        float(np.sum(state["nitd"])),
    )
