"""Gas uptake on mineral dust, after Kumar et al. (2014). See README.md for inputs and outputs."""

from .dust_uptake_kumar2014 import (
    AGING,
    GASES,
    DustUptakeKumar2014InputWarning,
    DustUptakeKumar2014Settings,
    age_dust,
    dust_hetcalc,
    dust_uptake_kumar2014,
    dust_uptake_kumar2014_from_rh,
    relative_humidity,
    tunable_names,
    uptake_coefficient,
)

__all__ = [
    "AGING",
    "GASES",
    "DustUptakeKumar2014InputWarning",
    "DustUptakeKumar2014Settings",
    "age_dust",
    "dust_hetcalc",
    "dust_uptake_kumar2014",
    "dust_uptake_kumar2014_from_rh",
    "relative_humidity",
    "tunable_names",
    "uptake_coefficient",
]
