# planetgen/physics/galactic_edge.py

"""
The galaxy's tide on the edge of a system (GEN.1466)
=====================================================

A star's own gravity holds its planets, belts and comets only inside the radius where the galactic tide stops it winning. The generator took that radius from the star's Hill sphere against a spherical galaxy
(`validation.orbit_ceiling_au`, `stellar_object.calculate_system_perimeter`); a wide pair's reach reads the tide here instead, from the place's own tidal tensor:

- **The tidal radius** (`tidal_radius_au`): the star's mass over the galactic tide's effective stretch, to the power 1/3 (the Jacobi radius of the rotating frame, which for a point-mass galaxy is the Hill sphere). The stretch is
  the largest eigenvalue of the galaxy's tidal tensor plus the square of the star's angular speed about the galactic center (the centrifugal term of the frame); a place where the tensor squeezes every way (a negative stretch
  and rotation together) has no tidal edge. `galaxy.galactic_tide.tide_at` reads the two numbers from the galaxy's potential.

The passing stars' part of the edge is `generation.place_terms.encounter_limit_au` (Bahcall, Hut and Tremaine, GEN.447): the size of orbit half of a star's age loses, `place_terms.cloud_limit_au` the edge of a comet cloud from it. The function
takes the numbers it reads (no place is fixed here), returns a finite number (or `math.inf` for a tide that does not reach), and raises `ValueError` for a number that is not physical.
"""

import math

from planetgen.physics import constants, unit_registry

_msun_to_kg = unit_registry.converter("Msun", "kg")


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
    mass_kg = _msun_to_kg(_positive("star mass", star_mass_sol))
    if not (math.isfinite(tidal_stretch_per_s2) and math.isfinite(angular_speed_per_s)):
        raise ValueError(f"the tidal stretch and the angular speed must be finite, got {tidal_stretch_per_s2!r} and {angular_speed_per_s!r}")
    effective = tidal_stretch_per_s2 + angular_speed_per_s ** 2
    if effective <= 0.0:
        return math.inf
    return (constants.G * mass_kg / effective) ** (1.0 / 3.0) / constants.AU_M
