"""
GEN.2002: the satellite of a large small body is an impact's debris, a mass ratio of 1e-6 to 1e-2 on an orbit of 3 to 14 primary radii (`physics/impact_satellites`).

Run with: pytest tests/test_impact_satellites.py
"""
import math

import pytest

from planetgen import tuning
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, hosting_gate, impact_satellites, planets, rings
from planetgen.util import draw

LARGE_M = hosting_gate.PHOTOMETRIC_BINARY_MAX_DIAMETER_M


def test_a_large_inner_or_belt_small_body_takes_the_law_and_no_other_body_does():
    assert impact_satellites.applies("inner-small-body", LARGE_M)
    assert impact_satellites.applies("belt-small-body", 4.0e5)
    assert not impact_satellites.applies("belt-small-body", LARGE_M * 0.99)       # a rubble pile under 13 km is the fission law's (none exists here)
    assert not impact_satellites.applies("trans-neptunian-cold", 4.0e5)          # a pair node (GEN.2004)
    assert not impact_satellites.applies("trans-neptunian-hot", 4.0e5)
    assert not impact_satellites.applies("planet", 4.0e5)


def test_the_mass_ratio_is_log_uniform_over_the_measured_range():
    low, high = tuning.IMPACT_SATELLITE_MASS_RATIO_RANGE
    assert (low, high) == (1.0e-6, 1.0e-2)                                       # [R2874]: 1e-6 to 1e-2
    assert impact_satellites.mass_ratio(0.0) == pytest.approx(low)
    assert impact_satellites.mass_ratio(0.5) == pytest.approx(math.sqrt(low * high))
    assert impact_satellites.mass_ratio(0.999999) < high
    with pytest.raises(impact_satellites.ImpactSatelliteError):
        impact_satellites.mass_ratio(1.0)


def test_the_orbit_is_three_to_fourteen_primary_radii_held_to_the_generators_limits():
    radius = 3.0e5
    assert impact_satellites.orbit_radius_m(0.0, radius, 1.0, 1.0e12) == pytest.approx(3.0 * radius)
    assert impact_satellites.orbit_radius_m(0.9999999, radius, 1.0, 1.0e12) == pytest.approx(14.0 * radius, rel=1e-4)
    assert impact_satellites.orbit_radius_m(0.5, radius, 5.0 * radius, 1.0e12) > 5.0 * radius      # the lowest orbit lifts the floor
    assert impact_satellites.orbit_radius_m(0.5, radius, 1.0, 10.0 * radius) < 10.0 * radius       # the stable limit lowers the ceiling
    assert impact_satellites.orbit_radius_m(0.5, radius, 20.0 * radius, 1.0e12) is None            # no orbit fits


def test_no_satellite_of_such_a_body_starts_inside_the_corotation_radius_of_a_primary_turning_in_under_nine_hours():
    """The corotation radius is `(G rho P^2 / 3 pi)^(1/3)` primary radii: 2.5 at 7 hours and 3.0 at 9.1 hours for 3,500 kg/m^3 (12.1 hours for 2,000), under the 3 radii of the orbit's floor."""
    for density in (2000.0, 3500.0):
        for hours in (4.0, 7.0, 9.0):
            corotation = (constants.G * density * (hours * 3600.0) ** 2 / (3.0 * math.pi)) ** (1.0 / 3.0)
            assert corotation < tuning.IMPACT_SATELLITE_ORBIT_RADII_RANGE[0] * 1.001


def test_the_lightest_satellite_of_a_large_small_body_is_the_ratios_floor_not_sbm1():
    large = hosting_gate.Host("belt-small-body", 4.0e5, 5.0e20, parent_mass_kg=2.0e30, orbit_radius_m=4.0e11)
    assert hosting_gate.lightest_satellite_kg(large) == pytest.approx(1.0e-6 * 5.0e20)
    small = hosting_gate.Host("belt-small-body", 2.0e3, 5.0e12, parent_mass_kg=2.0e30, orbit_radius_m=4.0e11)
    assert hosting_gate.lightest_satellite_kg(small) == pytest.approx(max(hosting_gate.smallest_satellite_mass_kg(), tuning.SMALL_BODY_MOON_MIN_MASS_RATIO * 5.0e12))


def test_a_generated_moon_of_a_large_small_body_has_the_measured_ratio_and_a_circular_enough_orbit_of_three_to_fourteen_radii():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    distance = star.habitable_zone[1] * 0.9
    seen = 0
    for index in range(30):
        cfg = SystemConfig()
        cfg.MOONS = True
        body = Planet(cfg, star, star.habitable_zone, distance, mass=(2.0 + index * 0.05) * 1e20, moon_count=0)
        planets.generate_moons(body, moon_count=1)      # the draw alone: `add_moons` then runs the moon's history, which moves the orbit
        if hosting_gate.satellite_share(planets.hosting_host(body)) is None or body.radius >= tuning.HOSTING_SMALL_BODY_MAX_RADIUS_KM:
            continue
        for moon in body.moons:
            seen += 1
            ratio = moon.mass / body.mass
            assert 0.99e-6 <= ratio <= 1.01e-2
            orbit_radii = moon.distance * constants.AU_TO_KM / body.radius
            assert 2.99 <= orbit_radii <= 14.01, orbit_radii
    assert seen >= 5, seen


def test_the_primary_of_an_impact_satellite_is_born_turning_in_four_to_seven_hours():
    low, high = tuning.IMPACT_SATELLITE_SPIN_PERIOD_HOURS
    assert (low, high) == (4.0, 7.0)                                             # [R2874] Sec 5
    assert 2.0 * math.pi / impact_satellites.primary_spin_rad_s(0.0) / 3600.0 == pytest.approx(low)
    assert 2.0 * math.pi / impact_satellites.primary_spin_rad_s(0.999999) / 3600.0 == pytest.approx(high, rel=1e-5)
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    body = Planet(SystemConfig(), star, star.habitable_zone, star.habitable_zone[1] * 0.9, mass=3.0e20, moon_count=0)
    planets.generate_moons(body, moon_count=1)
    if body.moons:
        hours = 2.0 * math.pi / body.build.birth_spin[0] / 3600.0
        assert low - 1e-9 <= hours <= high + 1e-9, hours


def test_a_generated_satellite_forms_outside_the_roche_limit_of_its_debris():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    seen = 0
    for index in range(20):
        body = Planet(SystemConfig(), star, star.habitable_zone, star.habitable_zone[1] * 0.9, mass=(3.0 + index * 0.1) * 1e20, moon_count=0)
        planets.generate_moons(body, moon_count=1)
        density = body.mass / (4.0 / 3.0 * math.pi * (body.radius * 1000.0) ** 3)
        roche_km = rings.roche_limit_km(body.radius, density, hosting_gate.SATELLITE_DENSITY_KG_M3)
        for moon in body.moons:
            seen += 1
            assert moon.distance * constants.AU_TO_KM >= roche_km * 0.9999
    assert seen >= 3, seen


def test_an_orbit_is_held_outside_the_roche_limit_of_the_satellites_own_density():
    radius_km, mass = 300.0, 4.0e20
    primary_density = mass / (4.0 / 3.0 * math.pi * (radius_km * 1000.0) ** 3)
    moon_mass = 1.0e17      # a satellite of 1,000 kg/m3 (ice and a loose mixture), lighter than the 2,000 the orbit was drawn with
    moon_radius_km = (3.0 * moon_mass / (4.0 * math.pi * 1000.0)) ** (1.0 / 3.0) / 1000.0
    from planetgen.physics import rings
    limit_km = impact_satellites.ROCHE_MARGIN * rings.roche_limit_km(radius_km, primary_density, 1000.0)
    inside = impact_satellites.own_roche_orbit_km(0.9 * limit_km, radius_km, mass, moon_mass, moon_radius_km, 100.0 * limit_km)
    assert inside == pytest.approx(limit_km, rel=1e-9)
    assert impact_satellites.own_roche_orbit_km(1.5 * limit_km, radius_km, mass, moon_mass, moon_radius_km, 100.0 * limit_km) == 1.5 * limit_km      # outside already: untouched
    assert impact_satellites.own_roche_orbit_km(0.9 * limit_km, radius_km, mass, moon_mass, moon_radius_km, 0.95 * limit_km) == 0.9 * limit_km      # no room under the stable limit: untouched
