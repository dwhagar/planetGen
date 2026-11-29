# planetgen/physics/galactic_edge.py

"""
The galaxy's reach into the edge of a system: the tide and the passing stars (GEN.1466)
=========================================================================================

A star's own gravity holds its planets, belts and comets only inside the radius where the galaxy's pull across the system stops it winning, and the stars that go by in the disk shake the orbits that reach
farther out than the closest of them. The two make the system's **outer edge**, which the rest of the generator takes from the star's Hill sphere against a spherical galaxy
(`validation.orbit_ceiling_au`, `stellar_object.calculate_system_perimeter`); this module works out the two reaches from the local field instead. Slice 0 (this file) is pure functions with no reader; slice 1 feeds them the tidal tensor
of the place (`galaxy.gravity_field`, `galaxy.potential`) and the place's stellar density and speed, and reads the lesser of their edges where the Hill ceiling is read now.

- **The tidal radius** (`tidal_radius_au`): the star's mass over the galactic tide's effective stretch, to the power 1/3 (the Jacobi radius of the rotating frame, which for a point-mass galaxy is the Hill sphere). The stretch is
  the largest eigenvalue of the galaxy's tidal tensor plus the square of the star's angular speed about the galactic center (the centrifugal term of the frame); a place where the tensor squeezes every way (a negative stretch
  and rotation together) has no tidal edge.
- **Passing stars** (`encounter_rate_per_gyr`, `nearest_encounter_pc`, `encounter_edge_au`): stars pass at a speed `v` through a density `n`, so those that come within a distance `b` arrive at `n v pi b^2` a Gyr, more by gravitational
  focusing, `1 + 2 G M / (b v^2)` for the pair's mass `M`. The closest of them over an age `T` is at the `b` where one is expected (`nearest_encounter_pc`). A pass at `b` gives an orbit of size `a` (smaller than `b`) the
  impulse approximation's kick on the difference of the pull on the body and on its star, `2 G m a / (b^2 v)` for a perturber of mass `m`; the kicks of all the passes add as a random walk, `4 pi n G^2 m^2 / v` of
  squared speed a unit of time (the passes from `a` outward, `n v 2 pi b db` each), and the orbit is out of the system when the sum reaches `tuning.ENCOUNTER_KICK_OVER_ORBIT_SPEED` squared of the squared circular speed `G M / a`
  in the age: `a = f^2 M v / (4 pi n G m^2 T)` (`encounter_edge_au`, independent of the orbit's size inside the integral, so it is a size, not a rate).

A wide pair of stars is the same two bodies with the pair's masses, so the functions serve the stability of very wide companions as they serve a comet cloud. Every function takes the numbers it reads (no place is fixed here), returns
a finite number (or `math.inf` for a tide that does not reach), and raises `ValueError` for a number that is not physical.
"""

import math

from planetgen import tuning
from planetgen.physics import constants

_SECONDS_PER_PARSEC_AT_ONE_KMS = constants.PARSEC_M / 1000.0
"""float: Seconds a speed of 1 km/s takes to cross a parsec (units conversion)."""


def _positive(name, value):
    if not (isinstance(value, (int, float)) and math.isfinite(value) and value > 0.0):
        raise ValueError(f"{name} must be a positive finite number, got {value!r}")
    return float(value)


def tidal_radius_au(star_mass_sol, tidal_stretch_per_s2, angular_speed_per_s=0.0):
    """
    The radius, AU, outside which the galaxy's tide wins over the star's own pull: `(G M / (stretch + omega^2))^(1/3)`.

    Args:
        star_mass_sol (float): The mass held, solar masses (a star's, or a wide pair's together).
        tidal_stretch_per_s2 (float): The largest eigenvalue of the galaxy's tidal tensor at the star, 1/s^2 (`galaxy.gravity_field.tidal_strength`): positive where the field stretches.
        angular_speed_per_s (float): The star's angular speed about the galactic center, 1/s (`omega`, from its galactic orbit); 0 for a frame that does not rotate.

    Returns:
        float: The tidal radius in AU, or `math.inf` where the stretch and the rotation together do not pull outward.

    Raises:
        ValueError: For a mass that is not positive and finite, or a stretch or angular speed that is not finite.
    """
    mass_kg = _positive("star mass", star_mass_sol) * constants.SOLAR_MASS_TO_KG
    if not (math.isfinite(tidal_stretch_per_s2) and math.isfinite(angular_speed_per_s)):
        raise ValueError(f"the tidal stretch and the angular speed must be finite, got {tidal_stretch_per_s2!r} and {angular_speed_per_s!r}")
    effective = tidal_stretch_per_s2 + angular_speed_per_s ** 2
    if effective <= 0.0:
        return math.inf
    return (constants.G * mass_kg / effective) ** (1.0 / 3.0) / constants.AU_M


def encounter_rate_per_gyr(number_density_per_pc3, speed_kms, closest_pc, total_mass_sol):
    """
    How many stars a Gyr pass within `closest_pc` of a star: `n v pi b^2 (1 + 2 G M / (b v^2))`, `M` the mass of the star and the stranger together (gravitational focusing).

    Args:
        number_density_per_pc3 (float): The stars a parsec cubed holds at the place.
        speed_kms (float): The speed of the strangers against the star, km/s.
        closest_pc (float): The distance, parsecs, inside which a pass is counted.
        total_mass_sol (float): The mass of the star and the stranger together, solar masses.

    Returns:
        float: The passes a Gyr.

    Raises:
        ValueError: For a number that is not positive and finite.
    """
    density = _positive("number density", number_density_per_pc3)
    speed = _positive("speed", speed_kms)
    closest = _positive("closest distance", closest_pc)
    mass = _positive("total mass", total_mass_sol)
    focusing = 1.0 + 2.0 * constants.G * mass * constants.SOLAR_MASS_TO_KG / (closest * constants.PARSEC_M * (speed * 1000.0) ** 2)
    return density * (speed * 1000.0 * constants.SECONDS_PER_GY / constants.PARSEC_M) * math.pi * closest ** 2 * focusing


def nearest_encounter_pc(number_density_per_pc3, speed_kms, total_mass_sol, age_gyr):
    """
    The distance, parsecs, of the closest star to pass in `age_gyr`: where one pass is expected, `encounter_rate_per_gyr(...) * age = 1`, solved for the distance (a quadratic in it).

    Args:
        number_density_per_pc3, speed_kms, total_mass_sol: As `encounter_rate_per_gyr`.
        age_gyr (float): The time the star has been where it is, Gyr.

    Returns:
        float: The distance of the closest pass, parsecs.

    Raises:
        ValueError: For a number that is not positive and finite.
    """
    density = _positive("number density", number_density_per_pc3)
    speed = _positive("speed", speed_kms)
    mass = _positive("total mass", total_mass_sol)
    age = _positive("age", age_gyr)
    pc_per_gyr = speed * 1000.0 * constants.SECONDS_PER_GY / constants.PARSEC_M
    quadratic = math.pi * density * pc_per_gyr * age
    focus_pc = 2.0 * constants.G * mass * constants.SOLAR_MASS_TO_KG / ((speed * 1000.0) ** 2 * constants.PARSEC_M)
    linear = quadratic * focus_pc
    return 2.0 / (linear + math.sqrt(linear * linear + 4.0 * quadratic))


def encounter_edge_au(star_mass_sol, perturber_mass_sol, number_density_per_pc3, speed_kms, age_gyr):
    """
    The orbit size, AU, the passing stars have shaken out of a system in `age_gyr`: the passes' kicks add as a random walk of the body's speed against its star (`4 pi n G^2 m^2 / v` of squared speed a unit of time from the
    impulse approximation), and the orbit is lost when the sum reaches `f^2` of the squared circular speed `G M / a` (`f` is `tuning.ENCOUNTER_KICK_OVER_ORBIT_SPEED`): `a = f^2 M v / (4 pi n G m^2 T)`. A caller with a mix of
    stranger masses gives the root mean square mass for `perturber_mass_sol`.

    Args:
        star_mass_sol (float): The mass the orbit is about, solar masses (a wide pair's together for its stability).
        perturber_mass_sol (float): The passing stars' root mean square mass, solar masses.
        number_density_per_pc3 (float): The stars a parsec cubed holds at the place.
        speed_kms (float): The passes' speed against the star, km/s.
        age_gyr (float): The time the star has spent at the place, Gyr.

    Returns:
        float: The edge in AU.

    Raises:
        ValueError: For a number that is not positive and finite.
    """
    mass = _positive("star mass", star_mass_sol) * constants.SOLAR_MASS_TO_KG
    perturber = _positive("perturber mass", perturber_mass_sol) * constants.SOLAR_MASS_TO_KG
    density = _positive("number density", number_density_per_pc3) / constants.PARSEC_M ** 3
    speed = _positive("speed", speed_kms) * 1000.0
    age = _positive("age", age_gyr) * constants.SECONDS_PER_GY
    kick = tuning.ENCOUNTER_KICK_OVER_ORBIT_SPEED
    return kick ** 2 * mass * speed / (4.0 * math.pi * density * constants.G * perturber ** 2 * age) / constants.AU_M
