"""
The galaxy's reach into the edge of a system (GEN.1466 slice 0, `physics/galactic_edge.py`): the tidal radius and the passing stars' rate, closest pass and edge.
"""

import math

import pytest

from planetgen import tuning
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
    lambda: edge.encounter_rate_per_gyr(0.0, 40.0, 1.0, 2.0),
    lambda: edge.encounter_rate_per_gyr(0.1, -40.0, 1.0, 2.0),
    lambda: edge.encounter_rate_per_gyr(0.1, 40.0, math.nan, 2.0),
    lambda: edge.nearest_encounter_pc(0.1, 40.0, 2.0, 0.0),
    lambda: edge.encounter_edge_au(1.0, 0.0, 0.1, 40.0, 4.5),
    lambda: edge.encounter_edge_au(1.0, 1.0, 0.1, 40.0, math.inf),
])
def test_a_number_that_is_not_physical_is_refused(call):
    with pytest.raises(ValueError):
        call()


def test_the_encounter_rate_is_n_v_pi_b_squared_with_focusing():
    density, speed, closest, mass = 0.1, 40.0, 1.0, 2.0
    pc_per_gyr = speed * 1000.0 * constants.SECONDS_PER_GY / constants.PARSEC_M
    bare = density * pc_per_gyr * math.pi * closest ** 2
    focusing = 1.0 + 2.0 * constants.G * mass * constants.SOLAR_MASS_TO_KG / (closest * constants.PARSEC_M * (speed * 1000.0) ** 2)
    assert edge.encounter_rate_per_gyr(density, speed, closest, mass) == pytest.approx(bare * focusing, rel=1e-12)
    assert 1.0 < focusing < 1.001                      # at a parsec the pull on the stranger is nothing against its speed


def test_focusing_matters_only_close_in_and_slow():
    near = edge.encounter_rate_per_gyr(0.1, 5.0, 1.0e-5, 2.0) / (0.1 * 5.0 * 1000.0 * constants.SECONDS_PER_GY / constants.PARSEC_M * math.pi * 1.0e-5 ** 2)
    far = edge.encounter_rate_per_gyr(0.1, 40.0, 1.0, 2.0) / (0.1 * 40.0 * 1000.0 * constants.SECONDS_PER_GY / constants.PARSEC_M * math.pi)
    assert near > 10.0 and far < 1.001


def test_the_rate_goes_as_the_distance_squared_without_focusing_and_as_the_density_and_the_speed():
    base = edge.encounter_rate_per_gyr(0.1, 40.0, 1.0, 2.0)
    assert edge.encounter_rate_per_gyr(0.1, 40.0, 2.0, 2.0) == pytest.approx(4.0 * base, rel=1e-3)
    assert edge.encounter_rate_per_gyr(0.2, 40.0, 1.0, 2.0) == pytest.approx(2.0 * base, rel=1e-12)
    assert edge.encounter_rate_per_gyr(0.1, 80.0, 1.0, 2.0) == pytest.approx(2.0 * base, rel=1e-3)


@pytest.mark.parametrize("density, speed, mass, age", [(0.1, 40.0, 2.0, 4.5), (0.05, 20.0, 1.0, 10.0), (3.0, 10.0, 2.0, 0.1), (0.001, 200.0, 3.0, 12.0)])
def test_the_closest_pass_is_where_one_is_expected(density, speed, mass, age):
    closest = edge.nearest_encounter_pc(density, speed, mass, age)
    assert edge.encounter_rate_per_gyr(density, speed, closest, mass) * age == pytest.approx(1.0, rel=1e-9)


def test_the_closest_pass_comes_nearer_with_age_and_density():
    base = edge.nearest_encounter_pc(0.1, 40.0, 2.0, 4.5)
    assert edge.nearest_encounter_pc(0.1, 40.0, 2.0, 9.0) < base
    assert edge.nearest_encounter_pc(0.4, 40.0, 2.0, 4.5) < base
    assert base < 0.05                                  # a Sun-like star has a pass within thousands of AU over its age


def test_the_edge_from_the_passes_follows_its_closed_form():
    mass, perturber, density, speed, age = 2.0, 1.0, 0.1, 40.0, 10.0
    kick = tuning.ENCOUNTER_KICK_OVER_ORBIT_SPEED
    expected = (kick ** 2 * mass * constants.SOLAR_MASS_TO_KG * speed * 1000.0
                / (4.0 * math.pi * (density / constants.PARSEC_M ** 3) * constants.G * (perturber * constants.SOLAR_MASS_TO_KG) ** 2 * age * constants.SECONDS_PER_GY) / constants.AU_M)
    assert edge.encounter_edge_au(mass, perturber, density, speed, age) == pytest.approx(expected, rel=1e-12)


def test_the_reference_environment_keeps_wide_pairs_inside_a_tenth_of_a_parsec():
    """The registry row TD1's tuning: a 2 solar mass pair among 1 solar mass stars at 0.1 a parsec cubed and 40 km/s keeps its separations inside 0.1 parsec in 10 Gyr (the falsifier of the row)."""
    found_pc = edge.encounter_edge_au(2.0, 1.0, 0.1, 40.0, 10.0) * PC_PER_AU
    assert found_pc == pytest.approx(0.1, rel=0.05)


def test_the_edge_scales_with_the_place_and_the_age():
    base = edge.encounter_edge_au(1.0, 1.0, 0.1, 40.0, 4.5)
    assert edge.encounter_edge_au(1.0, 1.0, 100.0, 40.0, 4.5) == pytest.approx(base / 1000.0, rel=1e-12)       # a dense cluster core: a thousandth
    assert edge.encounter_edge_au(1.0, 1.0, 0.1, 40.0, 9.0) == pytest.approx(base / 2.0, rel=1e-12)
    assert edge.encounter_edge_au(2.0, 1.0, 0.1, 40.0, 4.5) == pytest.approx(2.0 * base, rel=1e-12)
    assert edge.encounter_edge_au(1.0, 2.0, 0.1, 40.0, 4.5) == pytest.approx(base / 4.0, rel=1e-12)
    assert edge.encounter_edge_au(1.0, 1.0, 0.1, 20.0, 4.5) == pytest.approx(base / 2.0, rel=1e-12)             # slower passes shake more


def test_the_two_reaches_are_of_the_same_order_in_the_disk_so_the_lesser_of_them_is_the_edge():
    """For a Sun-like star in the disk the tide (a parsec, 2e5 AU) and the passes (2e4 AU) both leave a cloud of tens of thousands of AU; neither is a thousand times the other."""
    stretch, omega = _flat_rotation(230.0, 8000.0)
    tide = edge.tidal_radius_au(1.0, stretch, omega)
    passes = edge.encounter_edge_au(1.0, 1.0, 0.1, 40.0, 4.5)
    assert 1.0e3 < min(tide, passes) < 1.0e6
    assert 0.01 < passes / tide < 100.0
