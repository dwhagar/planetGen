# planetgen/physics/nitrogen_ice.py

"""
Nitrogen ice from the disk model (GEN.1218a, GEN.1225)
=======================================================

The comet table has no N2, so no body held nitrogen ice and no Triton-like nitrogen sea could form. The research of GEN.1225 puts nitrogen ice in two steps.

1. **Where it forms.** N2 condenses at the temperature where its saturation pressure equals its partial pressure in the disk gas: the nitrogen over the hydrogen
   (`DISK_N2_PER_H2`, all of the Sun's nitrogen as N2: log eps 7.83 against 12 for hydrogen [R0169]) times the disk's total pressure (`DISK_PRESSURE_PA`, 1e-4 bar, the
   pressure of the condensation table `condensate_shares`). The vapor pressure is beta-N2 [R1445] (`saturation`). That is 28.7 K; a body whose ice formed in a zone warmer
   than that (the temperature of the disk at its formation distance, the one law of `comet_ice_budget.disk_temperature_k` through the star's snow line, GEN.1911) gets no N2 ice, and its nitrogen is the ammonia
   of its ice, as before.
2. **How much.** Once the ice formed in a cold enough zone, its N2 is what the comets give: N2 per CO is one registered number for the population (`comet_ice_formation.N2_PER_CO`,
   the geometric mean of the two comets that measured it, scaled by the host's nitrogen per carbon) over the body's own CO, with the spread of the comets (GEN.1912, `bulk_draw._with_nitrogen_ice`).
   The old trapping range of 67P and the Pluto model (a share of the solar N2 ceiling) is gone.

Limits. Retention is not modelled (a small body at 20 to 50 K loses N2; the sources give the regime and no radius cutoff), so every body that forms cold keeps its N2
(stand-in 6.69 GN2).
"""

from planetgen.physics import saturation

SOLAR_LOG_EPSILON_N = 7.83
"""float: log10 of the Sun's N atoms per 1e12 H atoms, with the hydrogen at 12 ([R0169], Asplund and others 2009)."""

DISK_N2_PER_H2 = 10.0 ** (SOLAR_LOG_EPSILON_N - 12.0)
"""float: N2 molecules per H2 molecule of the disk gas with all the nitrogen as N2: N2 / H2 = (N / 2) / (H / 2) = N / H, 6.76e-5."""

DISK_PRESSURE_PA = 10.0
"""float: The disk's total pressure, 1e-4 bar (the pressure of the equilibrium condensation of `condensate_shares`). Stand-in 6.69 GN2."""


def condensation_temperature_k():
    """The temperature (K) below which the disk's N2 is ice: the beta-N2 saturation curve at the nitrogen's partial pressure in the disk gas."""
    return saturation.condensation_temperature_k("N2", DISK_N2_PER_H2 * DISK_PRESSURE_PA)


def zone_is_cold(temperature_k):
    """Whether a disk zone at `temperature_k` is colder than N2 condenses at."""
    return temperature_k < condensation_temperature_k()
