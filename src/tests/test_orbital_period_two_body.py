"""
The orbital period of two bodies (GEN.1934): Kepler's third law with both masses.

`planets.calculate_orbital_period_years` took the primary's mass alone, so a moon that is a twelfth of its planet went round 4 percent late and a heavy giant of a
small star a percent late. The distance a body stores is the size of its orbit about its primary, and that orbit turns at the rate the two masses together give.
The reference bodies below are checks of the law (measured periods the law has to give back), never inputs to it.
"""

import math

import pytest

from planetgen.generation import validation
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, planets
from planetgen.util import draw

DAYS_PER_YEAR = 365.25
AU_KM = constants.AU_TO_M / 1000.0


def days(distance_km, primary_kg, body_kg=0.0):
    return planets.calculate_orbital_period_years(distance_km / AU_KM, primary_kg, body_kg) * DAYS_PER_YEAR


def test_a_body_of_no_mass_keeps_the_law_of_the_primary_alone():
    for distance_au, primary_kg in ((1.0, constants.SOLAR_MASS_TO_KG), (0.0026, 5.97e24), (30.0, 2.0e29)):
        alone = math.sqrt(distance_au ** 3 / (primary_kg / constants.SOLAR_MASS_TO_KG))
        assert planets.calculate_orbital_period_years(distance_au, primary_kg) == pytest.approx(alone, rel=1e-12)
        assert planets.calculate_orbital_period_years(distance_au, primary_kg, 0.0) == pytest.approx(alone, rel=1e-12)


def test_the_period_falls_as_the_root_of_the_two_masses_together():
    primary = 6.0e24
    for ratio in (1e-9, 1e-3, 0.012, 0.12, 1.0, 5.0):
        alone = planets.calculate_orbital_period_years(0.003, primary)
        both = planets.calculate_orbital_period_years(0.003, primary, ratio * primary)
        assert both == pytest.approx(alone / math.sqrt(1.0 + ratio), rel=1e-12)
    assert planets.calculate_orbital_period_years(0.003, primary, primary) == pytest.approx(planets.calculate_orbital_period_years(0.003, 2.0 * primary), rel=1e-12)


def test_a_double_planet_goes_round_in_its_measured_time_only_with_both_masses():
    """Pluto and Charon (a check): 19,596 km apart, 1.303e22 kg and 1.586e21 kg, go round each other in 6.387 days. With the primary alone the law gives 6.77 days."""
    assert days(19596.0, 1.303e22, 1.586e21) == pytest.approx(6.387, rel=2e-3)
    assert days(19596.0, 1.303e22) == pytest.approx(6.77, rel=2e-3)


def test_a_heavy_moon_goes_round_sooner_than_dust_at_its_distance():
    """The Earth and the Moon (a check): 384,399 km, 5.9722e24 kg and 7.342e22 kg. The two masses give 27.28 days, within the 0.2 percent by which the Sun's pull lengthens the
    measured 27.32; the Earth's mass alone gives 27.45, half a percent long."""
    both, alone = days(384399.0, 5.9722e24, 7.342e22), days(384399.0, 5.9722e24)
    assert both == pytest.approx(27.3217, rel=2e-3)
    assert alone == pytest.approx(27.45, rel=1e-3) and abs(alone / 27.3217 - 1.0) > 4e-3


@pytest.mark.parametrize("bad", [-1.0, -5.0e24, math.nan, math.inf])
def test_a_body_mass_that_is_not_a_mass_is_refused(bad):
    with pytest.raises(ValueError):
        planets.calculate_orbital_period_years(1.0, constants.SOLAR_MASS_TO_KG, bad)


def test_a_body_as_heavy_as_any_keeps_the_period_finite_and_positive():
    for body_kg in (0.0, 1e-300, 1.0, 1e40):
        period = planets.calculate_orbital_period_years(1.0, constants.SOLAR_MASS_TO_KG, body_kg)
        assert math.isfinite(period) and period > 0.0


@pytest.fixture
def red_dwarf():
    config = SystemConfig()
    config.STAR_TYPE = "M5V"
    return Star(config)


def test_a_generated_planet_stores_the_period_of_the_two_masses(red_dwarf):
    """A giant of 3 Jupiter masses round a red dwarf: the stored period is the two-body one, a percent or more under the star's alone, and the gravitational parameter its
    state vector is made with is the one of that period."""
    draw.set_run_seed(1934)
    mass_kg = 3.0 * constants.JUPITER_MASS_TO_KG
    planet = Planet(red_dwarf.system_config, red_dwarf, red_dwarf.habitable_zone, red_dwarf.habitable_zone[1] * 4.0, mass=mass_kg, moon_count=0, defer_climate=True)
    both = planets.calculate_orbital_period_years(planet.distance, red_dwarf.mass, planet.mass)
    alone = planets.calculate_orbital_period_years(planet.distance, red_dwarf.mass)
    assert planet.period == pytest.approx(both, rel=1e-12)
    assert planet.period < alone * (1.0 - 0.5 * planet.mass / (red_dwarf.mass + planet.mass) * 0.99)
    total_solar = (red_dwarf.mass + planet.mass) / constants.SOLAR_MASS_TO_KG
    assert planet.orbit_mu_au3_per_year2() == pytest.approx(4.0 * math.pi ** 2 * total_solar, rel=1e-9)


def test_a_moved_planet_and_a_moved_orbit_keep_the_two_body_period(red_dwarf):
    draw.set_run_seed(1935)
    mass_kg = 2.0 * constants.JUPITER_MASS_TO_KG
    planet = Planet(red_dwarf.system_config, red_dwarf, red_dwarf.habitable_zone, red_dwarf.habitable_zone[1] * 4.0, mass=mass_kg, moon_count=0, defer_climate=True)
    planet.distance *= 1.3
    validation.reconcile_moved_planet(planet)
    assert planet.period == pytest.approx(planets.calculate_orbital_period_years(planet.distance, red_dwarf.mass, planet.mass), rel=1e-12)
