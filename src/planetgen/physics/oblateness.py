"""
Oblateness (J2) of a body as one pure function of its radius, mass, spin and make (GEN.2185, gravity item G2, pure half).

A body that spins is flattened, and the flattening is a gravity term: the `J2` of a giant sets how fast its moons' orbits precess, where its Laplace plane turns from the planet's equator to the planet's orbit, and whether a Kozai swing of a moon is quenched. Three places
worked it out for themselves (`cassini_state`, `kozai_bodies`, `obliquity_variation`); this is the one function they and the engine call.

* **Figure.** `J2 = k q / 3` with `q = omega^2 R^3 / G M` the rotation parameter and `k` the fluid Love number of the make: an n = 1 polytrope for a giant (`cassini_state.GIANT_LOVE_NUMBER`, Jupiter 0.0155 against the 0.0147 measured) and the Darwin-Radau value of the moment factor
  for a body with a core (`obliquity_variation.fluid_love_number`: the Earth's 0.3307 gives 1.05e-3 against 1.083e-3). (derived: Hubbard's expansion to first order in `q`.)
* **Orbits.** `precession` is the node and periapsis rates of an orbit about the flattened body (`secular_rates.j2_rates`); `laplace_radius_m` is the distance where the planet's flattening and the star's pull on the orbit are equal
  (`r_L^5 = J2 R^2 a_p^3 (1 - e_p^2)^(3/2) M_p / M_star`): inside it an orbit keeps the planet's equator, outside it the planet's orbit plane.
* **Screens.** `quenches_kozai` is whether the precession of an orbit about the flattened body outruns the Kozai swing of the orbit (`secular_rates.kozai_time_s`), the quench that keeps a close moon's eccentricity down.

No output reads it yet: GEN.2188 reads it in generation.
"""

import math
from collections import namedtuple

from planetgen.physics import cassini_state, constants, obliquity_variation, secular_rates

Figure = namedtuple("Figure", ("j2", "rotation_parameter", "love_number", "flattening"))
"""`Figure`: the `J2` of a body, its rotation parameter `q`, the Love number used and its flattening `(R_eq - R_pol) / R_eq`."""

KOZAI_QUENCH_RATIO = 1.0
"""float: The precession of an orbit about a flattened body quenches its Kozai swing when it is faster than the swing's rate by this ratio (derived: the swing needs a whole period of the periapsis angle to run its course)."""


class OblatenessError(ValueError):
    """An input that is not a body."""


def rotation_parameter(radius_m, mass_kg, spin_rad_s):
    """`q = omega^2 R^3 / G M`: the spin's centrifugal pull at the equator over its gravity."""
    if not (radius_m > 0.0 and mass_kg > 0.0 and spin_rad_s >= 0.0):
        raise OblatenessError("the radius and the mass must be positive and the spin not negative")
    return spin_rad_s ** 2 * radius_m ** 3 / (constants.G * mass_kg)


def figure(radius_m, mass_kg, spin_rad_s, moment_factor=None, giant=False):
    """
    The `Figure` of a fluid body of `radius_m` and `mass_kg` spinning at `spin_rad_s`: an n = 1 polytrope for a `giant` (no moment factor needed), else the Darwin-Radau body of `moment_factor` (`C / M R^2`, 0.3307 for the Earth).
    The flattening is `f = (3/2) J2 + q / 2` (derived: the first-order figure of a fluid body).
    """
    q = rotation_parameter(radius_m, mass_kg, spin_rad_s)
    if giant:
        love = cassini_state.GIANT_LOVE_NUMBER
    elif moment_factor is None:
        raise OblatenessError("a body that is not a giant needs its moment factor")
    else:
        love = obliquity_variation.fluid_love_number(moment_factor)
    j2 = love * q / 3.0
    return Figure(j2, q, love, 1.5 * j2 + 0.5 * q)


def precession(a_m, e, inclination, mass_kg, radius_m, j2):
    """`{"node", "omega"}` rates, rad/s, of an orbit of semi-major axis `a_m` about a body of `mass_kg`, `radius_m` and `j2` (`secular_rates.j2_rates`)."""
    return secular_rates.j2_rates(a_m, e, inclination, constants.G * mass_kg, j2, radius_m)


def laplace_radius_m(j2, radius_m, planet_mass_kg, star_mass_kg, planet_a_m, planet_e=0.0):
    """The Laplace radius, m: `r_L^5 = J2 R^2 a_p^3 (1 - e_p^2)^(3/2) M_p / M_star`, where the flattening of the planet and the star's tide pull on a satellite orbit's plane equally."""
    if not (j2 > 0.0 and radius_m > 0.0 and planet_mass_kg > 0.0 and star_mass_kg > 0.0 and planet_a_m > 0.0 and 0.0 <= planet_e < 1.0):
        raise OblatenessError("J2, the radius, the masses and the distance must be positive and the eccentricity in [0, 1)")
    return (j2 * radius_m ** 2 * planet_a_m ** 3 * (1.0 - planet_e ** 2) ** 1.5 * planet_mass_kg / star_mass_kg) ** 0.2


def laplace_tilt_rad(a_m, laplace_radius, obliquity_rad):
    """
    The angle, rad, between the Laplace plane of a satellite orbit of semi-major axis `a_m` and the planet's equator, for a planet whose equator is tilted `obliquity_rad` to its own orbit: 0 well inside `laplace_radius`, `obliquity_rad` far outside it, the pole
    turning between them as `(a / r_L)^5` (stand-in, tier T6, tweak L3: the weight of the two poles is the ratio of the two torques; the exact tilt from the plane's equation replaces it with GEN.2188).
    """
    if not (a_m > 0.0 and laplace_radius > 0.0):
        raise OblatenessError("the distances must be positive")
    ratio = (a_m / laplace_radius) ** 5
    return math.atan2(ratio * math.sin(obliquity_rad), 1.0 + ratio * math.cos(obliquity_rad))


def quenches_kozai(a_m, e, inclination, planet_mass_kg, radius_m, j2, outer_mass_kg, outer_a_m, outer_e=0.0):
    """Whether the J2 precession of an orbit about the planet (a body of `planet_mass_kg`) is faster than its Kozai swing from a perturber of `outer_mass_kg` at `outer_a_m` (`KOZAI_QUENCH_RATIO`): the swing is then quenched."""
    mu = constants.G * planet_mass_kg
    swing = 1.0 / secular_rates.kozai_time_s(a_m, mu, planet_mass_kg, outer_mass_kg, outer_a_m, outer_e)
    return abs(precession(a_m, e, inclination, planet_mass_kg, radius_m, j2)["omega"]) > KOZAI_QUENCH_RATIO * swing
