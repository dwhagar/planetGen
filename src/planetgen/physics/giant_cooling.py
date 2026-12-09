# planetgen/physics/giant_cooling.py

"""
How much heat a giant planet of a given mass, heavy-element share and age still radiates of its own (GEN.1982)
=============================================================================================================

The intrinsic luminosity of a giant that has cooled since it formed, from the evolution models of [R0252] (Baraffe, Chabrier and
Barman 2008, A&A 482:315): their non-irradiated grid of 10 Earth masses to 10 Jupiter masses, four heavy-element mass fractions
`Z` of the whole planet (0.02, 0.10, 0.50, 0.90) and ages 0.01 to 7 Gy (`giant_cooling_tables`). It replaces a power law through
Jupiter's and Neptune's measured heat, which used the Solar System's two planets as a law; here they are checks only (the models'
luminosity of Neptune's mass at 4.5 Gy and Z 0.9 is log L = -11.13, the measured -11.07 for 0.43 W/m2; Jupiter's 318 Earth masses at
Z 0.1 gives -9.22 against the measured -9.07 and Saturn's 95 Earth masses at Z 0.2 -10.11 against -9.65, the heat the contraction
models leave out being the helium's rain, `giant_heat`).

The interpolation: linear in the logarithm of the luminosity against the logarithm of the mass and the logarithm of the age, and
linear in `Z`; a `Z` outside 0.02 to 0.9 takes the edge. Past the grid the last segment is continued: in mass (below 10 Earth masses
and, for the two heavier compositions, above 318), and in age past 7 Gy, where the luminosity keeps falling by the slope of the last
two isochrones; under 0.01 Gy the youngest isochrone is held. Above 10 Jupiter masses the grid ends and the brown dwarf track
(`rogue_surface`) takes over at the deuterium limit; between them `rogue_surface` joins the two in the logarithm of the mass.

Left out (the models' own limits): irradiation (the starlight is added where the heat is used, `giant_draw.effective_temperature_k`;
the irradiated grid holds a Sun at 0.045 AU only), the composition of the envelope apart from `Z`, and any layering of the interior
(`ice_giant_heat` takes a share of the law for a layered ice giant).

Use:

    log_l = log_luminosity_sol(mass_earth=17.1, heavy_fraction=0.9, age_gy=4.5)     # log10 of L / Lsun
    watts = luminosity_w(17.1, 0.9, 4.5)
"""

import bisect
import math

from planetgen.physics import constants, giant_cooling_tables as tables

LOG_AGES = tuple(math.log(a) for a in tables.AGES_GY)
TOP_MASS_EARTH = tables.MASSES_EARTH[tables.Z_GRID[0]][-1]
"""float: The heaviest mass the grid holds for every composition, Earth masses (10 Jupiter masses); `rogue_surface` joins the brown dwarf track from here."""


def _segment(nodes, value):
    """`(index, share)` of `value` in the ascending `nodes`, the end segments continued past the ends (the share goes below 0 or above 1)."""
    index = min(max(bisect.bisect_right(nodes, value) - 1, 0), len(nodes) - 2)
    return index, (value - nodes[index]) / (nodes[index + 1] - nodes[index])


def _at_age(rows, mass_index, mass_share, age_gy):
    """The log luminosity of one table at an age (held under the youngest isochrone), at a mass between two columns."""
    log_age = max(math.log(age_gy), LOG_AGES[0])
    i, share = _segment(LOG_AGES, log_age)
    values = [rows[j][mass_index] + mass_share * (rows[j][mass_index + 1] - rows[j][mass_index]) for j in (i, i + 1)]
    return values[0] + share * (values[1] - values[0])


def _log_l_of_table(z, mass_earth, age_gy):
    rows = tables.LOG_L[z]
    log_masses = [math.log(m) for m in tables.MASSES_EARTH[z]]
    index, share = _segment(log_masses, math.log(mass_earth))
    return _at_age(rows, index, share, age_gy)


def log_luminosity_sol(mass_earth, heavy_fraction, age_gy):
    """
    log10 of the intrinsic luminosity, in solar luminosities, of a giant of `mass_earth` (Earth masses), whose heavy elements are
    `heavy_fraction` of its mass, at `age_gy` (Gy). The grid ends at `TOP_MASS_EARTH`; the caller joins the brown dwarf track above it.
    """
    zs = tables.Z_GRID
    z = min(max(heavy_fraction, zs[0]), zs[-1])
    i = min(bisect.bisect_right(zs, z) - 1, len(zs) - 2)
    share = (z - zs[i]) / (zs[i + 1] - zs[i])
    low, high = (_log_l_of_table(zs[j], mass_earth, age_gy) for j in (i, i + 1))
    return low + share * (high - low)


def luminosity_w(mass_earth, heavy_fraction, age_gy):
    """The intrinsic luminosity in W (`log_luminosity_sol` times the solar luminosity)."""
    return 10.0 ** log_luminosity_sol(mass_earth, heavy_fraction, age_gy) * constants.SOLAR_LUMINOSITY
