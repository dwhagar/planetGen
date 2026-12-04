# planetgen/galaxy/galactic_tide.py

"""
The galaxy's tide at a place, for the edge of a system (GEN.1466)
===================================================================

`physics.galactic_edge.tidal_radius_au` takes two numbers of the place: the largest eigenvalue of the galaxy's tidal tensor and the angular speed of the star about the galactic center. This module reads
them from the galaxy's own potential (`galaxy.potential`: its disks, bulges, halo and central black hole), the field the gravity map draws, so a place's tide is the one the map shows there, not a density
written back into a radius:

- **the stretch** is `gravity_field.tidal_strength` of the smooth galaxy's tensor at the place (`gravity_field.smooth_fields`, a difference of the pull over `TENSOR_STEP_PC`), in 1/s^2;
- **the angular speed** is the circular speed of the potential at the place's distance from the galactic axis (`potential.circular_speed_kms`) over that distance, in 1/s: the speed of a star on a circular galactic orbit,
  the near-circular orbit the generator gives every star (`galaxy.galactic_orbit`).

A place nearer the galactic center than `constants.MIN_TIDAL_DISTANCE_LY` (the core ball) is taken at that distance along the same direction, as a star's Hill sphere is (`Star.calculate_system_perimeter`): at the center itself the black hole's softened well
squeezes every way and the rotation has no size.
"""

import math

import numpy as np

from planetgen.galaxy import gravity_field, potential
from planetgen.physics import constants
from planetgen.util import detmath

_MIN_RADIUS_PC = constants.MIN_TIDAL_DISTANCE_LY * constants.LY_TO_M / constants.PARSEC_M
"""float: The nearest to the galactic axis a place's rotation is worked out at, parsecs (`constants.MIN_TIDAL_DISTANCE_LY`)."""


def tide_at(position_pc, shape, galaxy_seed):
    """
    The tide of the galaxy of `shape` and `galaxy_seed` at `position_pc`, galaxy-frame parsecs.

    Args:
        position_pc (tuple): `(x, y, z)` in parsecs from the galactic center.
        shape (GalaxyShape): The galaxy's shape (`galaxy.potential.for_galaxy` builds its potential and keeps it).
        galaxy_seed (bytes or None): The galaxy's seed (`None` takes the median halo concentration).

    Returns:
        tuple: `(stretch_per_s2, angular_speed_per_s)`: the largest eigenvalue of the tidal tensor, 1/s^2 (positive where the field stretches), and the angular speed of a circular galactic orbit there, 1/s.
    """
    pot = potential.for_galaxy(shape, galaxy_seed)
    x, y, z = (float(v) for v in position_pc)
    distance_pc = math.sqrt(x * x + y * y + z * z)
    if distance_pc < _MIN_RADIUS_PC:                # the core ball: the nearest the tide is worked out at, along the same direction (the x axis at the center itself)
        x, y, z = (_MIN_RADIUS_PC, 0.0, 0.0) if distance_pc == 0.0 else (x * _MIN_RADIUS_PC / distance_pc, y * _MIN_RADIUS_PC / distance_pc, z * _MIN_RADIUS_PC / distance_pc)
    stretch = float(gravity_field.tidal_strength(gravity_field.smooth_fields(np.asarray([[x, y, z]], dtype=np.float64), pot))[0]) * gravity_field.TENSOR_TO_SI
    radius_pc = max(detmath.hypot(x, y), 1.0e-3 * _MIN_RADIUS_PC)
    angular_speed = potential.circular_speed_kms(pot, radius_pc) * 1000.0 / (radius_pc * constants.PARSEC_M)
    return stretch, angular_speed
