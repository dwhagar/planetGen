# planetgen/physics/giant_disk.py

"""
Whether a giant formed a disk of its own, and so a regular satellite system (GEN.1977)
=====================================================================================

A giant's regular moons form from the disk of gas and dust that fed it (`moon_composition.draw_disk_system`). Before GEN.1977 every giant of a kind the
hosting gate has no rows for tossed a coin for the whole system (`Planet._draw_moons`: an even chance), a game rate with no physics behind it. A giant either had a disk
or it did not, and that is a matter of its mass against the disk it grew in:

**The condition.** Gas that falls into a planet's Hill sphere forms a rotationally supported disk only when the planet is *super-thermal*: its mass is well above the
thermal mass of the protoplanetary disk at its place, `M_th = (H/R)^3 M_star` ([R5392]: "planets need to be significantly super-thermal to host classical rotationally
supported circumplanetary disks"; a Hill radius under the disk's scale height leaves the planet in a quasi-spherical envelope; in the survey the 0.3 Jupiter mass planet with
`M / M_th` of 2.1 made no distinct disk and the Jupiter mass planet at 7.2 did; "most of the wide-orbit giant planet population will be embedded in quasi-spherical envelopes").
The disk's aspect ratio is the passive-disk law of Hayashi's nebula ([R1854]), `T = 280 K (a / AU)^(-1/2) L^(1/4)` with the luminosity the star's disk saw
(`formation_snow_line.formation_luminosity_sol`, GEN.1611) and the star's mass at formation, and `H/R = c_s / v_K` with a mean molecular weight of `MEAN_MOLECULAR_WEIGHT`.
The ratio `q = M / M_th` therefore falls with orbit (a hotter, thicker disk at the planet's place leaves it less super-thermal) and rises with the planet's mass: a 20 Earth mass
core at 1 AU of the Sun is 2 thermal masses, a Jupiter at 5 AU 7, a Jupiter at 100 AU 1.

**The chance.** The survey bounds the edge, not the curve (no disk at 2.1, a disk at 7.2: the viscosity and the cooling of the real disk were not varied), so the chance of a disk
rises with the logarithm of `q` between `NO_DISK_THERMAL_RATIO` and `FULL_DISK_THERMAL_RATIO` (`disk_chance`): the one draw `Planet._draw_moons` already made (the coin) is made against it. A
giant that formed at the same place from the same mass in the same disk has the same chance; what the unknown viscosity does to one is the draw.

**What the disk does not decide.** The moons the disk makes are then run through the history the generator already has: the room inside the stable part of the Hill sphere
(`planets.moon_orbit_bounds_km`: a hot giant's Hill sphere holds none), the tide (`moon_history`, a moon that falls becomes a ring), the evection resonance (`evection`, GEN.1750).
A captured moon of planet size (`planet_moons.draw_exchange_moon`, GEN.1157) is a different route that needs no disk, so a giant that formed none still draws it.

**What it leaves out (stated; stand-in rows 6.343 of the gap plan).** Migration: the generator holds no migration of a giant, so a giant that moved in from beyond about 5 AU
would have lost the moons within about 10 of its radii to the evection resonance ([R5290]) and keeps them here; scattering and ejection, which strip moons past about 0.1 of the Hill radius
([R5393]); an ice giant's debris disk from a giant impact (Uranus), which would give a gas-poor giant a system the thermal condition does not; the capture
of a massive moon that destroys a regular system (Triton); a disk made at an earlier, hotter time than the star's disk age.
"""

import math

from planetgen.physics import constants, formation_snow_line, planets
from planetgen.physics import unit_registry as units

_kg_to_msun = units.converter("kg", "Msun")

DISK_TEMPERATURE_K = 280.0
"""float: The temperature of the passive disk at 1 AU of a star of one solar luminosity, K (Hayashi's nebula, `T = 280 K (a/AU)^(-1/2) L^(1/4)`: a blackbody that is
a stand-in for the disk's own heating). [Stand-in 6.343 GCD1, tier T5, tweak L0.]"""
MEAN_MOLECULAR_WEIGHT = 2.34
"""float: The mean molecular weight of a solar gas of molecular hydrogen and helium, in atomic mass units. [Stand-in 6.343 GCD2, tier T2, tweak L0.]"""
NO_DISK_THERMAL_RATIO = 2.1
"""float: The planet mass over the thermal mass at or below which a planet makes no distinct circumplanetary disk ([R5392] Table 2: the 0.3 Jupiter mass planet at 2.1 made none). [Stand-in 6.343 GCD3, tier T3, tweak L0.]"""
FULL_DISK_THERMAL_RATIO = 7.2
"""float: The planet mass over the thermal mass at or above which a planet makes a disk ([R5392] Table 2: the Jupiter mass planet at 7.2 did). Between this and `NO_DISK_THERMAL_RATIO` the chance
rises with the logarithm of the ratio, a stand-in for a curve the survey did not map. [Stand-in 6.343 GCD4, tier T6, tweak L1.]"""


def aspect_ratio(distance_au, luminosity_sol, star_mass_kg):
    """`H/R` of the passive disk at `distance_au` of a star of this luminosity (in suns) and mass: the sound speed of `DISK_TEMPERATURE_K (L)^(1/4) (a)^(-1/2)` over the Kepler speed."""
    temperature = DISK_TEMPERATURE_K * luminosity_sol ** 0.25 / math.sqrt(distance_au)
    sound_speed = math.sqrt(constants.R * temperature / (MEAN_MOLECULAR_WEIGHT * 1.0e-3))
    kepler_speed = math.sqrt(constants.G * star_mass_kg / (distance_au * constants.AU_TO_M))
    return sound_speed / kepler_speed


def thermal_mass_kg(distance_au, luminosity_sol, star_mass_kg):
    """The thermal mass of the disk at `distance_au`: `(H/R)^3` of the star's mass."""
    return aspect_ratio(distance_au, luminosity_sol, star_mass_kg) ** 3 * star_mass_kg


def thermal_ratio(planet):
    """`planet`'s mass over the thermal mass of the disk where it formed (`planets.formation_distance_au`), round the star its disk was built round: its initial mass and the luminosity it had while the disk lasted."""
    star = planet.star
    initial_mass_sol = formation_snow_line.initial_mass_sol_of(star)
    luminosity = formation_snow_line.formation_luminosity_sol(initial_mass_sol, getattr(star, "metallicity_fe_h", None) or 0.0)
    distance = planets.formation_distance_au(planet)
    if not (distance > 0.0 and luminosity > 0.0 and initial_mass_sol > 0.0):
        return math.inf      # a body with no star or no place to have formed at is not held to a disk's thermal mass
    star_mass_kg = initial_mass_sol * constants.SOLAR_MASS_TO_KG
    return planet.mass / thermal_mass_kg(distance, luminosity, star_mass_kg)


def disk_chance(ratio):
    """The chance that a planet of this `M / M_th` formed a circumplanetary disk: 0 at `NO_DISK_THERMAL_RATIO` and below, 1 at `FULL_DISK_THERMAL_RATIO` and above, between them a rise with the logarithm of the ratio."""
    if not ratio > NO_DISK_THERMAL_RATIO:
        return 0.0
    if ratio >= FULL_DISK_THERMAL_RATIO:
        return 1.0
    return math.log(ratio / NO_DISK_THERMAL_RATIO) / math.log(FULL_DISK_THERMAL_RATIO / NO_DISK_THERMAL_RATIO)


def regular_system_chance(planet):
    """The chance that the giant `planet` has a regular satellite system: the chance of the disk its mass and place allow (`disk_chance` of `thermal_ratio`)."""
    return disk_chance(thermal_ratio(planet))
