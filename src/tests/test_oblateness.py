"""GEN.2185: oblateness (J2) as one pure function (`physics/oblateness.py`)."""

import math

import pytest

from planetgen.physics import constants, oblateness

JUPITER = dict(radius_m=7.1492e7, mass_kg=1.8982e27, spin_rad_s=2.0 * math.pi / (9.925 * 3600.0))
EARTH = dict(radius_m=6.378137e6, mass_kg=5.9722e24, spin_rad_s=7.2921e-5)


def test_jupiter_oblateness_is_the_polytrope_figure_near_the_measured_one():
    figure = oblateness.figure(**JUPITER, giant=True)
    assert figure.j2 == pytest.approx(0.0147, rel=0.08)          # measured 0.01469
    assert figure.flattening == pytest.approx(0.0649, rel=0.08)  # measured 0.0649


def test_the_earth_is_the_darwin_radau_figure_of_its_moment_factor():
    figure = oblateness.figure(**EARTH, moment_factor=0.3307)
    assert figure.j2 == pytest.approx(1.0826e-3, rel=0.04)
    assert figure.flattening == pytest.approx(1.0 / 298.25, rel=0.04)


def test_a_body_that_does_not_spin_is_round_and_a_faster_one_is_flatter():
    assert oblateness.figure(**{**EARTH, "spin_rad_s": 0.0}, moment_factor=0.33).j2 == 0.0
    slow = oblateness.figure(**EARTH, moment_factor=0.33).j2
    fast = oblateness.figure(**{**EARTH, "spin_rad_s": 2.0 * EARTH["spin_rad_s"]}, moment_factor=0.33).j2
    assert fast == pytest.approx(4.0 * slow)


def test_a_body_that_is_not_a_giant_needs_a_moment_factor():
    with pytest.raises(oblateness.OblatenessError):
        oblateness.figure(**EARTH)
    with pytest.raises(oblateness.OblatenessError):
        oblateness.rotation_parameter(-1.0, 1.0, 1.0)


def test_the_precession_of_a_close_orbit_matches_the_closed_form_rates():
    j2 = oblateness.figure(**JUPITER, giant=True).j2
    a = 6.0 * JUPITER["radius_m"]
    rates = oblateness.precession(a, 0.0, 0.0, JUPITER["mass_kg"], JUPITER["radius_m"], j2)
    n = math.sqrt(constants.G * JUPITER["mass_kg"] / a ** 3)
    assert rates["node"] == pytest.approx(-1.5 * n * j2 * (JUPITER["radius_m"] / a) ** 2)
    assert rates["omega"] == pytest.approx(3.0 * n * j2 * (JUPITER["radius_m"] / a) ** 2)


def test_jupiters_laplace_radius_lies_between_its_galilean_and_its_irregular_moons():
    j2 = oblateness.figure(**JUPITER, giant=True).j2
    radius = oblateness.laplace_radius_m(j2, JUPITER["radius_m"], JUPITER["mass_kg"], 1.989e30, 5.2 * constants.AU_M, 0.048)
    in_radii = radius / JUPITER["radius_m"]
    assert 15.0 < in_radii < 35.0          # Callisto at 26 radii keeps the equator, Himalia at 160 follows the planet's orbit


def test_the_laplace_plane_follows_the_equator_inside_the_laplace_radius_and_the_orbit_outside_it():
    tilt = 0.4
    assert oblateness.laplace_tilt_rad(1.0, 100.0, tilt) < 1.0e-6
    assert oblateness.laplace_tilt_rad(100.0, 1.0, tilt) == pytest.approx(tilt, abs=1.0e-6)
    assert oblateness.laplace_tilt_rad(1.0, 1.0, tilt) == pytest.approx(0.5 * tilt, rel=0.1)


def test_a_close_moon_has_its_kozai_swing_quenched_and_a_far_one_does_not():
    j2 = oblateness.figure(**JUPITER, giant=True).j2
    args = (0.2, math.radians(40.0), JUPITER["mass_kg"], JUPITER["radius_m"], j2, 1.989e30, 5.2 * constants.AU_M)
    assert oblateness.quenches_kozai(6.0 * JUPITER["radius_m"], *args)
    assert not oblateness.quenches_kozai(3000.0 * JUPITER["radius_m"], *args)
