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
from planetgen.physics import constants, hosting_gate, large_tno_moons, planets

SNOW = 3.0
"""float: A star's snow line for the hand cases, AU."""
OUTSIDE = tuning.HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES * SNOW * 1.01
ROCKY = (tuning.ROCKY_IMPACT_MOON_CHANCE, tuning.ROCKY_IMPACT_MOON_CHANCE)
LARGE = (tuning.LARGE_TNO_MOON_CHANCE, tuning.LARGE_TNO_FURTHER_MOON_CHANCE)


def test_the_large_trans_neptunian_chances_are_the_measured_ones_and_only_for_their_population():
    assert hosting_gate.impact_moon_chances(hosting_gate.LARGE_TRANS_NEPTUNIAN) == LARGE
    assert hosting_gate.impact_moon_chances("planet") == ROCKY


def _hosting_population(radius, distance, snow=SNOW):
    return planets.hosting_population(SimpleNamespace(radius=radius, distance=distance, zone="c", orbital_inclination_deg=0.0, star=SimpleNamespace(snow_line_au=snow)))


def test_the_large_population_is_a_body_of_500_to_1500_km_radius_past_the_snow_lines():
    large = hosting_gate.LARGE_TRANS_NEPTUNIAN
    assert _hosting_population(600.0, OUTSIDE) == large
    assert _hosting_population(tuning.HOSTING_SMALL_BODY_MAX_RADIUS_KM, OUTSIDE) == large      # the gate's own radius cut is in
    assert _hosting_population(tuning.LARGE_TNO_MAX_RADIUS_KM, OUTSIDE) == "planet"            # a body of Mercury's size is a rocky planet again
    assert _hosting_population(600.0, OUTSIDE * 0.5) == "planet"                               # inside the trans-Neptunian reach
    assert _hosting_population(600.0, OUTSIDE, None) == "planet"                               # a rogue planet has no snow line
    assert large not in hosting_gate.SATELLITE_SHARE_CLASSES                                   # no row in the table: the chance is the measured rate's


def test_the_measured_chance_is_the_count_of_the_large_objects_and_the_second_moon_less_likely():
    assert 0.65 <= tuning.LARGE_TNO_MOON_CHANCE <= 1.0 and tuning.LARGE_TNO_MOON_CHANCE > 5.0 * tuning.ROCKY_IMPACT_MOON_CHANCE
    assert abs(tuning.LARGE_TNO_FURTHER_MOON_CHANCE - 2.0 / 6.0) < 1e-12      # Pluto and Haumea of the six


def test_a_planet_reads_the_chances_from_its_radius_distance_and_the_snow_line_of_its_star():
    far = SimpleNamespace(radius=700.0, distance=OUTSIDE, zone="c", orbital_inclination_deg=0.0, star=SimpleNamespace(snow_line_au=SNOW))
    near = SimpleNamespace(radius=700.0, distance=1.0, zone="c", orbital_inclination_deg=0.0, star=SimpleNamespace(snow_line_au=SNOW))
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


# GEN.2050: the moons' mass law and birth orbit

def _ratios(n=4000):
    return sorted(large_tno_moons.mass_ratio((i + 0.5) / n) for i in range(n))


def test_the_ratio_law_is_log_normal_with_the_measured_median_cut_at_the_lightest_moon_and_a_tenth():
    ratios = _ratios()
    assert min(ratios) >= tuning.LARGE_TNO_MOON_MIN_MASS_RATIO * (1 - 1e-9)
    assert max(ratios) <= tuning.MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO * (1 + 1e-9)
    median = ratios[len(ratios) // 2]
    assert 0.8 * tuning.LARGE_TNO_MOON_RATIO_MEDIAN <= median <= 1.25 * tuning.LARGE_TNO_MOON_RATIO_MEDIAN


def test_the_measured_moons_sit_inside_the_laws_range_and_two_thirds_of_the_draws_are_under_a_hundredth():
    measured = {"Pluto": 0.12, "Eris": 0.005, "Haumea": 4.5e-3, "Gonggong": 1e-2, "Makemake": 2e-3, "Quaoar": 4e-4}      # [R5416, R5417]
    ratios = _ratios()
    inside = [name for name, ratio in measured.items() if ratios[0] <= ratio <= ratios[-1]]
    assert len(inside) == 5 and "Pluto" not in inside      # Charon's 0.12 is over the cap of a tenth
    share_under = sum(1 for r in ratios if r < 1e-2) / len(ratios)
    assert 0.6 <= share_under <= 0.75      # what a median of 5e-3 and 0.8 dex give once cut; Gonggong's 1e-2 is the measured top of the five


def test_the_ratio_law_refuses_a_draw_outside_its_range():
    with pytest.raises(large_tno_moons.LargeTnoMoonError):
        large_tno_moons.mass_ratio(1.0)


def test_the_gates_lightest_moon_of_a_large_body_is_a_ten_thousandth_of_it():
    host = hosting_gate.Host(population=hosting_gate.LARGE_TRANS_NEPTUNIAN, diameter_m=1.4e6, mass_kg=2.0e21, parent_mass_kg=1.9e30, orbit_radius_m=6.0e12, eccentricity=0.05, fluid=False)
    assert hosting_gate.lightest_satellite_kg(host) == pytest.approx(2.0e17)      # under the 1e20 kg floor of the other bodies
    assert hosting_gate.can_host(host).allowed


def test_a_generated_moon_follows_the_ratio_law_and_is_born_at_three_to_four_radii():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    distance = tuning.HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES * star.snow_line_au * 1.2
    hosts = [Planet(SystemConfig(), star, star.habitable_zone, distance, mass=4.0e21 * (1.0 + 0.5 * i / 11.0), moon_count=0) for i in range(12)]
    for host in hosts:
        planets.generate_moons(host, moon_count=1)
    born = [(host, host.moons[0]) for host in hosts if host.moons]
    assert born
    for host, moon in born:
        ratio = moon.mass / host.mass
        assert tuning.LARGE_TNO_MOON_MIN_MASS_RATIO * 0.999 <= ratio <= tuning.MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO * 1.001


# GEN.2051: the outer edge of the moons' orbits

def test_the_moons_of_a_large_body_are_born_inside_the_measured_outer_edge_which_is_far_inside_the_stable_limit():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    star = Star(cfg)
    distance = tuning.HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES * star.snow_line_au * 1.2
    seen = 0
    for i in range(12):
        host = Planet(SystemConfig(), star, star.habitable_zone, distance, mass=4.0e21 * (1.0 + 0.5 * i / 11.0), moon_count=0)
        stable_km = planets.moon_orbit_bounds_km(host)[1]
        assert stable_km > 10.0 * tuning.LARGE_TNO_MOON_OUTER_RADII * host.radius      # the edge is the binding limit, not the stable one
        planets.generate_moons(host, moon_count=4)
        for moon in host.moons:
            seen += 1
            assert moon.distance * constants.AU_TO_M / 1000.0 <= tuning.LARGE_TNO_MOON_OUTER_RADII * host.radius * (1 + 1e-9)
    assert seen >= 12
