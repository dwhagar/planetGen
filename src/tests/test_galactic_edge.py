"""
The galaxy's tide on the edge of a system (GEN.1466, `physics/galactic_edge.py`): the tidal radius from the place's tensor and rotation.
"""

import math

import pytest

from planetgen.physics import constants, galactic_edge as edge, orbits

PC_PER_AU = 1.0 / (constants.PARSEC_M / constants.AU_M)


def _flat_rotation(speed_kms, radius_pc):
    """`(stretch, omega)` of the field of a flat rotation curve at `radius_pc`: the potential `v^2 ln R` has a radial tidal stretch of `v^2 / R^2` and the circular rate `v / R`."""
    radius_m = radius_pc * constants.PARSEC_M
    return (speed_kms * 1000.0) ** 2 / radius_m ** 2, speed_kms * 1000.0 / radius_m


def test_a_point_mass_galaxys_tidal_radius_is_the_hill_sphere():
    """The tidal stretch of a point mass is 2 G M / d^3 and the circular rate squared G M / d^3, so the Jacobi radius is the Hill sphere the system already uses."""
    galaxy_kg, star_kg, distance_m = 1.0e41, 2.0e30, 2.5e20
    stretch, omega_squared = 2.0 * constants.G * galaxy_kg / distance_m ** 3, constants.G * galaxy_kg / distance_m ** 3
    found = edge.tidal_radius_au(star_kg / constants.SOLAR_MASS_TO_KG, stretch, math.sqrt(omega_squared))
    assert found == pytest.approx(orbits.calculate_hill_sphere(distance_m, star_kg, galaxy_kg) / constants.AU_M, rel=1e-3)


def test_a_flat_rotation_galaxy_gives_a_tidal_radius_of_a_parsec_or_so():
    """A star of a solar mass 8 kpc out in a 230 km/s flat rotation: the stretch and the rotation together are 2 omega^2 and the radius is a parsec or two (Oort cloud scale)."""
    stretch, omega = _flat_rotation(230.0, 8000.0)
    radius_pc = edge.tidal_radius_au(1.0, stretch, omega) * PC_PER_AU
    assert radius_pc == pytest.approx((constants.G * constants.SOLAR_MASS_TO_KG / (2.0 * omega ** 2)) ** (1.0 / 3.0) / constants.PARSEC_M, rel=1e-9)
    assert 0.8 < radius_pc < 2.0


def test_the_tidal_radius_grows_with_the_cube_root_of_the_mass_and_falls_with_the_stretch():
    stretch, omega = _flat_rotation(230.0, 8000.0)
    base = edge.tidal_radius_au(1.0, stretch, omega)
    assert edge.tidal_radius_au(8.0, stretch, omega) == pytest.approx(2.0 * base, rel=1e-12)
    assert edge.tidal_radius_au(1.0, 15.0 * omega ** 2, omega) == pytest.approx(0.5 * base, rel=1e-12)
    assert edge.tidal_radius_au(1.0, stretch, omega) > edge.tidal_radius_au(1.0, 4.0 * stretch, omega)


def test_a_field_that_does_not_stretch_has_no_tidal_edge():
    assert edge.tidal_radius_au(1.0, -1.0e-30, 0.0) == math.inf
    assert edge.tidal_radius_au(1.0, 0.0, 0.0) == math.inf
    assert edge.tidal_radius_au(1.0, -4.0e-30, 1.0e-15) == math.inf


@pytest.mark.parametrize("call", [
    lambda: edge.tidal_radius_au(0.0, 1e-30),
    lambda: edge.tidal_radius_au(-1.0, 1e-30),
    lambda: edge.tidal_radius_au(1.0, math.nan),
    lambda: edge.tidal_radius_au(1.0, 1e-30, math.inf),
    lambda: edge.tidal_radius_au(math.inf, 1e-30),
])
def test_a_number_that_is_not_physical_is_refused(call):
    with pytest.raises(ValueError):
        call()
