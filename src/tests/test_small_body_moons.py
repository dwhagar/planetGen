# tests/test_small_body_moons.py

"""GEN.1996: one rule decides the lightest satellite of a host (`hosting_gate.lightest_satellite_kg`): the hosting gate and `planets.generate_moons` both read it, so a small body that the
table's draw says is a binary gets its satellite (before, a fixed 1e20 kg floor left every body under about 1e21 kg with no moon: 0 of 322 in a census, against 18 expected)."""

import math

import pytest

from planetgen import tuning
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import hosting_gate as hg, planet_kind, planets as planetPhysics
from planetgen.physics import impact_satellites
from planetgen.util import draw

SUN = 1.989e30
AU = 1.495978707e11


def host(mass_kg, population="belt-small-body", density=2000.0):
    diameter = (6.0 * mass_kg / (math.pi * density)) ** (1.0 / 3.0)
    return hg.Host(population, diameter, mass_kg, parent_mass_kg=SUN, orbit_radius_m=2.8 * AU)


@pytest.fixture(scope="module")
def sun_like():
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    return Star(config)


def small_body(star, distance_au, mass_kg):
    return Planet(SystemConfig(), star, star.habitable_zone, distance_au, mass=mass_kg, moon_count=0)


@pytest.mark.parametrize("population", hg.SATELLITE_SHARE_CLASSES)
def test_a_small_bodys_lightest_satellite_is_a_share_of_its_own_mass(population):
    mass = 3.0e20
    body = host(mass, population)
    ratio = impact_satellites.lightest_ratio() if impact_satellites.applies(population, body.diameter_m) else tuning.SMALL_BODY_MOON_MIN_MASS_RATIO      # GEN.2002: a large inner or belt body's satellite is an impact's debris
    assert hg.lightest_satellite_kg(body) == pytest.approx(ratio * mass)


def test_the_lightest_satellite_of_a_small_body_never_goes_under_the_floor_sized_one():
    assert hg.lightest_satellite_kg(host(1.0e9)) == hg.smallest_satellite_mass_kg()


@pytest.mark.parametrize("population", ["planet", "planet-like", "moon"])
def test_any_other_host_keeps_the_fixed_lightest_moon(population):
    assert hg.lightest_satellite_kg(host(4.0e22, population)) == tuning.MOON_MIN_MASS_KG


def test_the_gate_fits_a_satellite_by_the_same_floor_the_moon_draw_uses():
    """A body of 3e20 kg: a tenth of it is under the old fixed floor (1e20) and over the small body's (3e17)."""
    body = host(3.0e20)
    assert hg.satellite_fits(body) and hg.can_host(body).allowed
    assert not hg.satellite_fits(host(3.0e20, "planet-like"))          # the same mass as a planet cannot hold a moon of 1e20 kg under a tenth of its mass


def test_the_moon_draw_takes_its_lightest_mass_from_the_gate_not_the_fixed_floor():
    with draw.bound("moon-masses-small"):
        masses = [planet_kind.draw_moon_mass_kg(3.0e20, False, 3.0e19, None, 3.0e17) for _ in range(200)]
        assert all(3.0e17 <= mass <= 3.0e19 for mass in masses) and min(masses) < tuning.MOON_MIN_MASS_KG
        assert planet_kind.draw_moon_mass_kg(3.0e20, False, 3.0e19) is None       # the fixed floor still ends it where no lightest moon is given


def test_an_impact_floor_still_raises_the_lightest_moon():
    with draw.bound("moon-masses-impact"):
        assert all(mass >= 1.0e22 for mass in (planet_kind.draw_moon_mass_kg(6.0e24, False, None, 1.0e22, 1.0e20) for _ in range(50)))


@pytest.mark.parametrize("distance_au", [2.8, 45.0])
@pytest.mark.parametrize("mass_kg", [3.0e19, 3.0e20, 1.0e21])
def test_a_small_body_the_gate_lets_host_gets_one_satellite_of_the_mass_the_gate_allows(sun_like, distance_au, mass_kg):
    for seed in range(8):
        draw.set_run_seed(seed)
        body = small_body(sun_like, distance_au, mass_kg)
        verdict = hg.can_host(planetPhysics.hosting_host(body))
        planetPhysics.generate_moons(body)
        if not verdict.allowed:
            assert not body.moons
            continue
        if planetPhysics.hosting_population(body) != hg.LARGE_TRANS_NEPTUNIAN:      # GEN.2050: a dwarf planet of the belt has no row in the table, and a further moon at the measured rate
            assert len(body.moons) <= 1                   # the table's share is of binaries
        if mass_kg < 1.0e21:
            assert len(body.moons) == 1                   # a moon drawn denser or lighter than the parent can hold is given up (`moon.too_large`), which only a body this heavy meets
        if not body.moons:
            continue
        lightest = hg.lightest_satellite_kg(planetPhysics.hosting_host(body))
        assert lightest <= body.moons[0].mass <= body.mass / 10.0 * 1.001


def test_a_small_body_in_a_census_of_draws_has_a_moon_at_about_its_tables_share(sun_like):
    """Cold trans-neptunian bodies of 3e20 kg at 45 AU: the table says 22 percent (`satellite-share`); before GEN.1996 none had one."""
    with_moon = 0
    runs = 150
    for seed in range(runs):
        draw.set_run_seed(1000 + seed)
        body = small_body(sun_like, 45.0, 3.0e20)
        body.orbital_inclination_deg = 2.0
        if body._draw_moons():
            planetPhysics.generate_moons(body)
            with_moon += bool(body.moons)
    share = hg.satellite_share(planetPhysics.hosting_host(body))
    assert share == pytest.approx(0.22)
    assert 0.5 * share * runs < with_moon < 1.6 * share * runs


def test_a_planet_of_the_planet_population_keeps_the_fixed_floor_and_its_impact_rule(sun_like):
    body = small_body(sun_like, 45.0, 3.0e23)      # past the radius of a large trans-Neptunian body (GEN.2050), a rocky planet again
    assert body.radius >= tuning.LARGE_TNO_MAX_RADIUS_KM
    assert planetPhysics.hosting_population(body) == "planet"
    assert hg.lightest_satellite_kg(planetPhysics.hosting_host(body)) == tuning.MOON_MIN_MASS_KG


def test_a_dwarf_planet_of_the_belt_holds_the_lightest_moon_of_its_own_ratio(sun_like):
    body = small_body(sun_like, 45.0, 3.0e22)      # GEN.2050: the large trans-Neptunian population, a ten-thousandth of its mass
    assert planetPhysics.hosting_population(body) == hg.LARGE_TRANS_NEPTUNIAN
    assert hg.lightest_satellite_kg(planetPhysics.hosting_host(body)) == pytest.approx(tuning.LARGE_TNO_MOON_MIN_MASS_RATIO * 3.0e22)
