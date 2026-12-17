"""
GEN.2049: a large trans-Neptunian body holds a moon at the measured rate of the large trans-Neptunian objects, not at the giant-impact chance of a terrestrial planet.

Run with: pytest tests/test_large_tno_moons.py
"""
from types import SimpleNamespace

import pytest

from planetgen import tuning
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, hosting_gate, planets

SNOW = 3.0
"""float: A star's snow line for the hand cases, AU."""
OUTSIDE = tuning.HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES * SNOW * 1.01
ROCKY = (tuning.ROCKY_IMPACT_MOON_CHANCE, tuning.ROCKY_IMPACT_MOON_CHANCE)
LARGE = (tuning.LARGE_TNO_MOON_CHANCE, tuning.LARGE_TNO_FURTHER_MOON_CHANCE)


def test_the_large_trans_neptunian_chances_are_the_measured_ones_and_only_in_their_range():
    assert hosting_gate.impact_moon_chances(600.0, OUTSIDE, SNOW) == LARGE
    assert hosting_gate.impact_moon_chances(tuning.HOSTING_SMALL_BODY_MAX_RADIUS_KM, OUTSIDE, SNOW) == LARGE      # the gate's own radius cut is in
    assert hosting_gate.impact_moon_chances(tuning.LARGE_TNO_MAX_RADIUS_KM, OUTSIDE, SNOW) == ROCKY               # a body of Mercury's size is a rocky planet again
    assert hosting_gate.impact_moon_chances(600.0, OUTSIDE * 0.5, SNOW) == ROCKY                                  # inside the trans-Neptunian reach
    assert hosting_gate.impact_moon_chances(600.0, OUTSIDE, None) == ROCKY                                         # a rogue planet has no snow line
    assert hosting_gate.impact_moon_chances(3000.0, OUTSIDE, SNOW) == ROCKY


def test_the_measured_chance_is_the_count_of_the_large_objects_and_the_second_moon_less_likely():
    assert 0.65 <= tuning.LARGE_TNO_MOON_CHANCE <= 1.0 and tuning.LARGE_TNO_MOON_CHANCE > 5.0 * tuning.ROCKY_IMPACT_MOON_CHANCE
    assert abs(tuning.LARGE_TNO_FURTHER_MOON_CHANCE - 2.0 / 6.0) < 1e-12      # Pluto and Haumea of the six


def test_a_planet_reads_the_chances_from_its_radius_distance_and_the_snow_line_of_its_star():
    far = SimpleNamespace(radius=700.0, distance=OUTSIDE, star=SimpleNamespace(snow_line_au=SNOW))
    near = SimpleNamespace(radius=700.0, distance=1.0, star=SimpleNamespace(snow_line_au=SNOW))
    assert planets.impact_moon_chances(far) == LARGE
    assert planets.impact_moon_chances(near) == ROCKY


def test_a_dwarf_planet_past_the_snow_lines_holds_a_moon_far_more_often_than_a_terrestrial_planet():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    distance = tuning.HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES * star.snow_line_au * 1.2
    mass = 4.0e21      # about 500 km radius at 2 g/cc... Eris's is 1.7e22; heavy enough to hold the gate's lightest moon
    hosts = [Planet(SystemConfig(), star, star.habitable_zone, distance, mass=4.0e21 * (1.0 + 0.5 * i / 29.0)) for i in range(30)]
    assert all(host.radius >= tuning.HOSTING_SMALL_BODY_MAX_RADIUS_KM for host in hosts), [host.radius for host in hosts][:3]
    with_moons = sum(1 for host in hosts if host.moons)
    assert with_moons >= 12, with_moons      # the measured rate (0.85) less the bodies too light to hold the lightest moon; the terrestrial chance (1 in 12) gives 2 or 3
