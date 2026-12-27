# tests/test_orbit_value.py

"""Item N1 of the 8.1 plan: the Orbit value type (`physics/orbit_value.py`)."""

import dataclasses
import math

import pytest

from planetgen.physics import constants, event_record
from planetgen.physics import orbit_value as ov

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
EARTH = 5.972e24


def _earth_like(**extra):
    return ov.Orbit.from_elements("sun", G * SUN, AU * 0.9833, 0.0167, 0.0, 0.0, math.radians(102.9), math.radians(30.0), mass_kg=EARTH, **extra)


def test_elements_are_derived_from_the_state_and_round_trip():
    orbit = _earth_like()
    e = orbit.elements()
    assert e["eccentricity"] == pytest.approx(0.0167, rel=1e-9) and e["periapsis_distance"] == pytest.approx(AU * 0.9833, rel=1e-9)
    assert e["inclination"] == pytest.approx(0.0, abs=1e-6)
    assert orbit.period_s == pytest.approx(365.25 * 86400.0, rel=2e-3)
    assert orbit.apoapsis_m == pytest.approx(AU * 1.0167, rel=1e-3)


def test_state_at_is_the_closed_form_in_both_directions_and_a_period_returns_to_the_start():
    orbit = _earth_like()
    later = orbit.state_at(orbit.epoch_s + orbit.period_s)
    assert later[0] == pytest.approx(orbit.position_m, rel=1e-9) and later[1] == pytest.approx(orbit.velocity_m_s, rel=1e-9)
    forward = orbit.at(1.0e6)
    assert forward.at(0.0).position_m == pytest.approx(orbit.position_m, rel=1e-9)


def test_the_closed_form_is_refused_past_its_validity_unless_asked():
    orbit = _earth_like(valid_until_s=1.0e7)
    orbit.state_at(5.0e6)
    with pytest.raises(ov.OrbitError):
        orbit.state_at(2.0e7)
    assert orbit.state_at(2.0e7, beyond=True)[0]


def test_an_unbound_orbit_has_no_period_and_an_infinite_apoapsis():
    orbit = ov.Orbit.from_elements("sun", G * SUN, AU, 1.5, 0.1, 0.0, 0.0, 0.5)
    assert orbit.period_s is None and math.isinf(orbit.apoapsis_m) and not orbit.bound and orbit.hill_extent_m == 0.0


def test_the_hill_extent_and_the_crossing_test_use_the_same_reach_as_the_screen():
    earth = _earth_like()
    mars = ov.Orbit.from_elements("sun", G * SUN, AU * 1.38, 0.0934, 0.0, 0.0, 0.0, 0.0, mass_kg=6.4e23)
    assert earth.hill_extent_m == pytest.approx(earth.elements()["semi_major_axis"] * (EARTH / (3.0 * SUN)) ** (1.0 / 3.0), rel=1e-3)
    assert not earth.crosses(mars)
    crossing = ov.Orbit.from_elements("sun", G * SUN, AU * 0.5, 0.9, 0.0, 0.0, 0.0, 0.0, mass_kg=1.0e20)
    assert earth.crosses(crossing)
    with pytest.raises(ov.OrbitError):
        earth.crosses(dataclasses.replace(mars, parent="other"))


def test_an_orbit_is_a_frozen_value_that_carries_a_forecast():
    forecast = event_record.Forecast("integrated", 1.0e6, "ias15", "epsilon 1e-9")
    orbit = _earth_like(forecast=forecast)
    assert orbit.forecast.integrator == "ias15"
    with pytest.raises(dataclasses.FrozenInstanceError):
        orbit.mu = 1.0


def test_the_regime_of_an_orbit_is_read_through_the_classifier():
    far_planet = ov.Orbit.from_elements("star", G * SUN, 0.4 * AU, 0.02, 0.0, 0.0, 0.0, 0.0)
    assert far_planet.regime(companion_axis_au=30.0, companion_e=0.3, companion_mass_fraction=0.4).label == "s_type"
    assert far_planet.regime().label == "free"


def test_bad_orbits_are_refused():
    with pytest.raises(ov.OrbitError):
        ov.Orbit("sun", "sky", G * SUN, 0.0, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    with pytest.raises(ov.OrbitError):
        ov.Orbit("sun", "host", -1.0, 0.0, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    with pytest.raises(ov.OrbitError):
        ov.Orbit("sun", "host", 1.0, 0.0, (1.0, 0.0), (0.0, 1.0, 0.0))
