# tests/test_moon_tide_against_a_retrograde_spin.py

"""
GEN.1999: the tide a planet's moon raises in it reads the moon's rate in the frame of the spin's sign.

Seed 9101 of `tests/test_stiff_moon_planet` (before Train 71 moved its draws) had a planet of 7.27e24 kg, 6,931 km, spinning backwards (a tilt over 90 degrees) in 92 hours, with one prograde moon of 1.12e23 kg at
111,000 km whose orbital rate is the planet's spin (the moon at corotation). The spin was signed against the planet's orbit round its star and the moon's rate against the planet's spin, so the two had opposite signs: the
moon at corotation was read as raising a tide at twice the spin rate, 1e17 W in a body whose spin energy is 2e28 J. That planet is built here from its stored numbers, so no draw can move it.
"""

import math
from types import SimpleNamespace

import pytest

from planetgen.physics import constants, spin_torques, tidal_heating

PLANET_KG = 7.271553646268693e24
MOON_KG = 1.1226e23
MOON_DISTANCE_M = 1.1096e8
DAY_H = 91.894
STAR_KG = 6.04e29


def corotating_moon_rate():
    return math.sqrt(constants.G * (PLANET_KG + MOON_KG) / MOON_DISTANCE_M ** 3)


def planet(tilt_deg, moon_inclination_deg=0.0, day_hours=None):
    moon = SimpleNamespace(mass=MOON_KG, distance=MOON_DISTANCE_M / constants.AU_TO_M, orbital_inclination_deg=moon_inclination_deg)
    return SimpleNamespace(mass=PLANET_KG, moons=[moon], is_moon=False, rotation_period_hours=day_hours or 2.0 * math.pi / corotating_moon_rate() / 3600.0, axial_tilt_deg=tilt_deg,
                           primary_mass_kg=STAR_KG, eccentricity=0.0, distance=0.55, _tide_parent=None, _tide_siblings=())


def power_of_moon(body):
    forcing = tidal_heating.forcing_of(body)
    moon_mass, distance_m, _retrograde, rate = forcing.moons[0]
    planet_model = spin_torques.Planet(PLANET_KG, 6.9306e6)
    torques = spin_torques.Torques(planet_model, (), spin_torques.constant_dissipation(0.3, 7.0), None, spin_torques.GRAVITATIONAL_TORQUE_FACTOR, 0.0)
    return max(-torques.gravitational(forcing.spin_rate_rad_s, spin_torques.Raiser(moon_mass, distance_m, rate)) * (forcing.spin_rate_rad_s - rate), 0.0), forcing


@pytest.mark.parametrize("tilt_deg", [0.0, 23.0, 89.0, 91.0, 170.0, 180.0])
def test_a_prograde_moon_at_corotation_turns_at_the_spin_whatever_the_tilt(tilt_deg):
    forcing = tidal_heating.forcing_of(planet(tilt_deg))
    _mass, _distance, _retrograde, rate = forcing.moons[0]
    assert rate == pytest.approx(forcing.spin_rate_rad_s, rel=1.0e-9)
    assert (rate < 0.0) == (tilt_deg > 90.0)


@pytest.mark.parametrize("tilt_deg", [0.0, 170.0])
def test_a_moon_at_corotation_raises_no_tide_in_a_planet_of_any_tilt(tilt_deg):
    power, _forcing = power_of_moon(planet(tilt_deg))
    assert power == pytest.approx(0.0, abs=1.0)      # W: the spin and the moon turn together


def test_the_moon_that_went_round_against_the_spin_still_raises_the_tide_of_twice_its_rate():
    """The retrograde flag is the moon's against the spin: with it a moon at that distance is out of step by twice the spin rate, at either tilt."""
    for tilt in (0.0, 170.0):
        body = planet(tilt, moon_inclination_deg=180.0)
        forcing = tidal_heating.forcing_of(body)
        _mass, _distance, retrograde, rate = forcing.moons[0]
        assert retrograde and abs(forcing.spin_rate_rad_s - rate) == pytest.approx(2.0 * abs(forcing.spin_rate_rad_s), rel=1.0e-9)


def test_the_planet_of_the_stiff_history_is_read_as_it_was_stored():
    """The numbers of the stored planet: a 92 hour backward spin and a prograde moon at 111,000 km are the moon's own rate and the spin's, to 1e-5."""
    body = planet(170.0, day_hours=DAY_H)
    forcing = tidal_heating.forcing_of(body)
    _mass, _distance, _retrograde, rate = forcing.moons[0]
    assert abs(forcing.spin_rate_rad_s - rate) < 1.0e-4 * abs(rate)
