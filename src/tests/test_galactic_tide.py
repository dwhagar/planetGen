"""
The galaxy's tide at a place (GEN.1466, `galaxy/galactic_tide.py`): the stretch of its tidal tensor and the angular speed of a circular orbit, read from the galaxy's potential.
"""

import math

import numpy as np
import pytest

from planetgen.galaxy import galactic_tide, gravity_field, potential
from planetgen.physics import constants, galactic_edge
from tests.toy_shape import toy_shape

SHAPE = toy_shape(disk_scale_length_pc=3000.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=500.0, bulge_amplitude=2.0, arm_count=2,
                  pitch_angle_rad=math.radians(15), arm_amplitude=0.4)


def test_the_stretch_is_the_gravity_maps_tidal_strength_at_the_place():
    pot = potential.for_galaxy(SHAPE, None)
    stretch, _omega = galactic_tide.tide_at((6000.0, 1000.0, 50.0), SHAPE, None)
    row = gravity_field.smooth_fields(np.asarray([[6000.0, 1000.0, 50.0]]), pot)
    assert stretch == pytest.approx(gravity_field.tidal_strength(row)[0] * gravity_field.TENSOR_TO_SI, rel=1e-12)


def test_the_angular_speed_is_the_circular_speed_over_the_distance_from_the_axis():
    pot = potential.for_galaxy(SHAPE, None)
    _stretch, omega = galactic_tide.tide_at((6000.0, 0.0, 700.0), SHAPE, None)
    assert omega == pytest.approx(potential.circular_speed_kms(pot, 6000.0) * 1000.0 / (6000.0 * constants.PARSEC_M), rel=1e-12)
    # the rotation depends on the distance from the axis, not on the height above the plane
    assert galactic_tide.tide_at((6000.0, 0.0, 0.0), SHAPE, None)[1] == pytest.approx(omega, rel=1e-12)


def test_the_tide_is_the_same_all_round_an_axisymmetric_galaxy():
    first = galactic_tide.tide_at((6000.0, 0.0, 0.0), SHAPE, None)
    turned = galactic_tide.tide_at((0.0, 6000.0, 0.0), SHAPE, None)
    assert turned[0] == pytest.approx(first[0], rel=1e-3)
    assert turned[1] == pytest.approx(first[1], rel=1e-9)


def test_a_solar_mass_star_in_the_disk_has_a_tidal_edge_of_tens_of_thousands_to_millions_of_au():
    stretch, omega = galactic_tide.tide_at((6000.0, 0.0, 0.0), SHAPE, None)
    assert 1.0e4 < galactic_edge.tidal_radius_au(1.0, stretch, omega) < 1.0e7


def test_the_edge_is_nearer_in_where_the_galaxy_is_denser():
    inner = galactic_edge.tidal_radius_au(1.0, *galactic_tide.tide_at((500.0, 0.0, 0.0), SHAPE, None))
    outer = galactic_edge.tidal_radius_au(1.0, *galactic_tide.tide_at((9000.0, 0.0, 0.0), SHAPE, None))
    assert inner < outer


@pytest.mark.parametrize("position", [(0.0, 0.0, 0.0), (0.1, 0.0, 0.0), (0.0, 0.0, 0.5), (0.5, 0.5, 0.5)])
def test_inside_the_core_ball_the_tide_is_that_of_the_ball_edge(position):
    """The black hole's well squeezes every way at the center; a place inside the ball is taken at its edge (as the Hill sphere is), so it has a finite edge, the same for every direction at the same height."""
    stretch, omega = galactic_tide.tide_at(position, SHAPE, None)
    assert math.isfinite(stretch) and omega > 0.0
    assert math.isfinite(galactic_edge.tidal_radius_au(1.0, stretch, omega))
    ball_pc = constants.MIN_TIDAL_DISTANCE_LY * constants.LY_TO_M / constants.PARSEC_M
    assert galactic_tide.tide_at((ball_pc, 0.0, 0.0), SHAPE, None)[0] == pytest.approx(
        galactic_tide.tide_at((0.0, 0.0, 0.0), SHAPE, None)[0], rel=1e-12)
