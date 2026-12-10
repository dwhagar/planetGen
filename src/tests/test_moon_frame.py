# tests/test_moon_frame.py

"""
GEN.1352, GEN.2045: a moon's orbit is drawn against the plane it holds and set in the system's frame by a turn onto that plane's pole (`planets.orient_moons`): a regular moon lies in its local Laplace plane (the
planet's equator close in, so the moons of a planet lying on its side go round in the tipped equator, and the planet's orbit plane far out [R5224]), a captured moon in the planet's equator.
"""

import math

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import cassini_state, planets, spin, vec3


def _angle_deg(a, b):
    return spin.obliquity_between(a, b)


def _axis(planet):
    return (planet.spin_axis_x, planet.spin_axis_y, planet.spin_axis_z)


def _frame_of(planet, moon):
    """The pole the moon's elements are measured against, as `orient_moons` should have set it: its Laplace plane's, or the planet's spin axis for a captured moon."""
    if moon.moon_origin == "captured":
        return vec3.unit(_axis(planet))
    return cassini_state.moon_laplace_pole(moon, planet, vec3.unit(_axis(planet)), vec3.unit(spin.orbit_normal_of(planet)))


def _orbit_normal(body):
    return spin.orbit_normal_from_state((body.position_x, body.position_y, body.position_z),
                                        (body.velocity_x_kms, body.velocity_y_kms, body.velocity_z_kms))


def _planets_with_moons(count, giants_only=False):
    found = []
    for _ in range(count * 40):
        cfg = SystemConfig()
        cfg.STAR_TYPE = "G2V"
        cfg.MOONS = True
        cfg.MAX_PLANETS = True
        for planet in StarSystem(system_config=cfg).primary.orbiters:
            if planet.body_type != "a" and planet.moons and (planet.body_type == "g" or not giants_only):
                found.append(planet)
        if len(found) >= count:
            return found
    pytest.fail("could not generate planets with moons")


@pytest.fixture(scope="module")
def giants():
    return _planets_with_moons(4, giants_only=True)


def test_a_turn_onto_an_axis_and_back_is_the_identity_and_an_upright_pole_leaves_a_vector_alone():
    vector = (0.3, -0.5, 0.8)
    assert spin.turn_to_axis(vector, (0.0, 0.0, 1.0)) == vector
    for axis in ((0.6, 0.0, 0.8), (0.0, 1.0, 0.0), (-0.48, 0.64, -0.6), (0.0, 0.0, -1.0)):
        there = spin.turn_to_axis(vector, axis)
        assert math.isclose(sum(c * c for c in there), sum(c * c for c in vector))
        assert spin.turn_from_axis(there, axis) == pytest.approx(vector)
    assert spin.turn_to_axis((0.0, 0.0, 1.0), (0.6, 0.0, 0.8)) == pytest.approx((0.6, 0.0, 0.8))


def test_every_moon_goes_round_in_its_laplace_plane_by_the_inclination_it_keeps(giants):
    """GEN.2045: a regular moon's elements are against its local Laplace plane, a captured moon's against the equator; the frame it was set in is that plane's pole."""
    for planet in giants:
        for moon in planet.moons:
            frame = moon.build.frame_axis
            assert frame == pytest.approx(_frame_of(planet, moon), abs=1.0e-9)
            assert _angle_deg(_orbit_normal(moon), frame) == pytest.approx(moon.orbital_inclination_deg, abs=1.0e-6)
            assert moon.spin_axis_x is not None


def test_the_moons_of_a_giant_lying_on_its_side_lie_in_its_tipped_equator(giants):
    planet = giants[0]
    before = {id(m): (m.orbital_inclination_deg, m.orbital_ascending_node_deg, m.distance) for m in planet.moons}
    spin.set_spin(planet, spin.orbit_normal(planet.orbital_inclination_deg, planet.orbital_ascending_node_deg), 98.0)
    assert planet.axial_tilt_deg == 98.0
    planets.orient_moons(planet)
    planet_normal = spin.orbit_normal(planet.orbital_inclination_deg, planet.orbital_ascending_node_deg)
    for moon in planet.moons:
        assert (moon.orbital_inclination_deg, moon.orbital_ascending_node_deg, moon.distance) == before[id(moon)]
        normal = _orbit_normal(moon)
        frame = moon.build.frame_axis
        assert _angle_deg(normal, frame) == pytest.approx(moon.orbital_inclination_deg, abs=1.0e-6)
        bulge, star = cassini_state.moon_pull_rates_of(moon, planet)
        if moon.moon_origin == "captured" or star < 0.02 * bulge:        # close in the bulge wins: the tipped equator
            assert _angle_deg(frame, _axis(planet)) < 1.0
            assert abs(_angle_deg(normal, planet_normal) - 98.0) <= moon.orbital_inclination_deg + 1.0
        side = planet_normal if sum(a * b for a, b in zip(_axis(planet), planet_normal)) >= 0.0 else tuple(-c for c in planet_normal)        # the orbit pole on the spin axis's side
        assert _angle_deg(frame, _axis(planet)) + _angle_deg(frame, side) == pytest.approx(_angle_deg(_axis(planet), side), abs=1.0e-6)      # between the equator and the orbit plane
        assert _angle_deg(_axis(moon), normal) == pytest.approx(moon.axial_tilt_deg, abs=1.0e-6)          # the moon's own tilt is against its own orbit
        assert math.sqrt(moon.position_x ** 2 + moon.position_y ** 2 + moon.position_z ** 2) == pytest.approx(
            moon.distance, rel=max(1.0e-9, (moon.eccentricity or 0.0) + 1.0e-9))


def test_orienting_the_moons_again_does_not_turn_them_twice(giants):
    planet = giants[-1]
    planets.orient_moons(planet)
    state = [(m.position_x, m.position_y, m.position_z, m.spin_axis_x) for m in planet.moons]
    planets.orient_moons(planet)
    for moon, kept in zip(planet.moons, state):
        assert (moon.position_x, moon.position_y, moon.position_z, moon.spin_axis_x) == pytest.approx(kept)


def test_the_moons_of_an_upright_planet_lie_in_the_plane_of_its_orbit_to_its_inclination():
    for planet in _planets_with_moons(3):
        planet_normal = spin.orbit_normal(planet.orbital_inclination_deg, planet.orbital_ascending_node_deg)
        for moon in planet.moons:
            fold = lambda angle: min(angle, 180.0 - angle)        # a plane has two poles
            assert fold(_angle_deg(_orbit_normal(moon), planet_normal)) <= fold(planet.axial_tilt_deg) + moon.orbital_inclination_deg + 1.0e-6


def test_moving_a_moon_or_making_its_ellipse_again_keeps_it_in_the_plane_it_was_set_in(giants):
    """`settle_orbit` makes a captured moon's position again after the moons are set (GEN.1352): the plane must not turn to the system's frame."""
    planet = next(p for p in giants if p.moons)
    moon = planet.moons[0]
    inclination = moon.orbital_inclination_deg
    planets.update_orbital_position(moon)
    frame = moon.build.frame_axis
    assert _angle_deg(_orbit_normal(moon), frame) == pytest.approx(inclination, abs=1.0e-6)
    planets.move_orbit(moon, moon.distance * 1.1, planet.mass)
    assert _angle_deg(_orbit_normal(moon), frame) == pytest.approx(inclination, abs=1.0e-6)
    assert moon.build.frame_axis is not None


def test_a_moons_orbit_settling_leaves_its_star_exposure_at_its_hosts_distance(giants, monkeypatch):
    """The light a moon gets is its host's, so `settle_orbit` on a moon (its eccentricity worn at the final age) never sets its exposure from the moon's own, tiny, distance from its planet
    (Train 64: a belt planet's moon, made whole, was given 0.000148 AU as its star distance and a surface temperature a sweep read as 3,133 K)."""
    planet = next(p for p in giants if p.moons)
    moon = planet.moons[0]
    moon.build.star_distance_au = 4.66
    moon.build.orbit_birth = moon.build.orbit_birth or object()
    moon.eccentricity = 0.3
    monkeypatch.setattr(planets.orbit_elements, "settled_eccentricity", lambda *args, **kwargs: 0.0)
    assert planets.settle_orbit(moon) is True
    assert moon.eccentricity == 0.0 and moon.build.star_distance_au == 4.66
