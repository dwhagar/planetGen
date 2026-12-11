"""
Moon-generation regression tests.

Generates moons across a spread of host planets (terrestrial and gas giant, of the masses a caller gives, since
planetPhysics.generate_moons doesn't restrict what *type* of planet can host moons) and checks the result against the invariants
generate_moons is meant to guarantee: each moon's mass is drawn from the moon size law (GEN.646) between the lightest moon and
its parent's ceiling, and the moon is small enough for its host to hold.

Run with: pytest tests/test_moons.py
"""
import math

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen import tuning as prog_c
from planetgen.physics import constants, giant_disk, hosting_gate, planet_kind, planet_moons, planets
from planetgen.util import draw

EARTH = constants.EARTH_MASS_TO_KG

# A spread of hosts: light and heavy terrestrial bodies and ice and gas giants, each in a zone: (mass in Earth masses, zone).
HOSTS_AND_ZONES = [
    (1.0, "e"), (0.2, "h"), (0.05, "c"), (300.0, "c"), (25.0, "c"), (3.0, "h"),
]


@pytest.fixture(scope="module")
def host_star():
    """A G2V star drawn on a fixed stream: an unseeded star put the disk chance of the 100 Earth mass giant outside 0.1 to 0.9 for about 8 percent of stars (12 of 150 on the Train 74 head), so the disk-chance test failed about 1 run in 12 (TEST.961)."""
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    with draw.bound(draw.Stream("test-moons-host-star")):
        return Star(cfg)


def distance_for_zone(star, zone):
    inner, outer = star.habitable_zone
    if zone == 'h':
        return inner * 0.5
    if zone == 'c':
        return outer * 2.0
    return (inner + outer) / 2.0


def make_host_planet(host_star, mass_earth, zone, moon_count=None):
    cfg = SystemConfig()
    distance = distance_for_zone(host_star, zone)
    return Planet(
        cfg, host_star, host_star.habitable_zone, distance,
        mass=mass_earth * EARTH, moon_count=moon_count,
    )


def assert_moons_are_valid(host):
    for i, moon in enumerate(host.moons):
        assert moon.is_moon
        if moon.planet_class is None:      # GEN.1160: an Asteroid, which has no class letter
            assert moon.roundness_ratio < 1.0 and moon.body_type == "t"
        else:
            assert moon.planet_class in prog_c.PLANET_CLASSES
            shown = prog_c.PLANET_CLASSES[moon.planet_class]
            assert moon.body_type in (shown["type"], shown.get("also_type"))  # GEN.1142: a rocky moon with a hydrogen air is class T
        assert moon.zone == host.zone
        assert math.isfinite(moon.mass) and moon.mass > 0
        ceiling = planet_kind.moon_mass_ceiling_kg(host.mass, host.body_type == "g")
        if moon.moon_origin == "exchange":     # GEN.1157: a giant's captured moon of planet size has its own ceiling
            ceiling = host.mass      # GEN.1700: the bound of the encounter never passes its partner, which is lighter than the parent (and the one-tenth limit below still holds)
        lightest = hosting_gate.lightest_satellite_kg(planets.hosting_host(host))      # GEN.1996: a small body's lightest moon is a share of its own mass, the gate's one rule
        assert lightest * 0.999 <= moon.mass <= ceiling * 1.001
        assert moon.mass <= host.mass / 10 * 1.001
        assert moon.radius <= host.radius / (10 ** (1 / 3)) * 1.001
        if i > 0:
            prev = host.moons[i - 1]
            assert moon.distance >= prev.distance, "moons must be generated in increasing orbital distance"


@pytest.mark.parametrize("mass_earth,zone", HOSTS_AND_ZONES, ids=[f"{m}-{z}" for m, z in HOSTS_AND_ZONES])
@pytest.mark.parametrize("moon_count", [None, 0, 1, 3, 50])
def test_moon_generation_never_errors_and_respects_requested_count(host_star, mass_earth, zone, moon_count):
    for _ in range(3):
        host = make_host_planet(host_star, mass_earth, zone, moon_count=moon_count)
        if moon_count is not None:
            assert len(host.moons) <= moon_count, "generate_moons must never exceed the requested count"
        if moon_count == 0:
            assert host.moons == []
        assert_moons_are_valid(host)


@pytest.mark.parametrize("moons_flag", [True, False])
def test_system_config_moons_flag(host_star, moons_flag):
    cfg = SystemConfig()
    cfg.MOONS = moons_flag
    distance = distance_for_zone(host_star, "c")
    saw_moons = False
    for _ in range(20):
        planet = Planet(
            cfg, host_star, host_star.habitable_zone, distance,
            mass=300 * EARTH,
        )
        if moons_flag is False:
            assert planet.moons == []
        elif planet.moons:
            saw_moons = True
        assert_moons_are_valid(planet)

    if moons_flag is True:
        assert saw_moons


def test_a_giant_left_to_chance_has_moons_as_often_as_its_disk_allows(host_star):
    """
    GEN.1977: with `MOONS` unset a giant has a regular system when it formed a disk of its own (`giant_disk.regular_system_chance`), not by a fixed half. A cold giant of 100 Earth masses
    has a middling chance (about 0.37 at three times the outer edge of the habitable zone), so the planets of a run show both outcomes; a cold giant of 300 Earth masses has a disk
    surely (chance 1), so no planet of it is left without a regular system.
    """
    cfg = SystemConfig()
    inner, outer = host_star.habitable_zone
    middling = Planet(cfg, host_star, host_star.habitable_zone, outer * 3.0, mass=100 * EARTH, moon_count=0)
    chance = giant_disk.regular_system_chance(middling)
    assert 0.1 < chance < 0.9
    outcomes = {bool(Planet(cfg, host_star, host_star.habitable_zone, outer * 3.0, mass=100 * EARTH).moons) for _ in range(40)}
    assert outcomes == {True, False}

    heavy = Planet(cfg, host_star, host_star.habitable_zone, outer * 2.0, mass=300 * EARTH, moon_count=0)
    assert giant_disk.regular_system_chance(heavy) == pytest.approx(1.0)
    for _ in range(20):
        planet = Planet(cfg, host_star, host_star.habitable_zone, outer * 2.0, mass=300 * EARTH)
        assert planet.moons
        assert_moons_are_valid(planet)


def test_tiny_host_planet_gets_no_room_for_moons_without_error(host_star):
    """
    A host planet small/light enough that its min_orbit_distance leaves no
    orbital room should simply end up with zero moons, not raise.
    """
    cfg = SystemConfig()
    distance = distance_for_zone(host_star, "h")
    for _ in range(10):
        planet = Planet(
            cfg, host_star, host_star.habitable_zone, distance,
            mass=prog_c.PLANET_MIN_MASS_KG, moon_count=5,
        )
        assert_moons_are_valid(planet)


def test_moons_cannot_themselves_have_moons(host_star):
    host = make_host_planet(host_star, 300.0, "c", moon_count=3)
    for moon in host.moons:
        assert moon.moons == []


def test_a_moons_hill_sphere_is_about_its_planet_not_the_star(host_star):
    """GEN.138: the Moon's Hill sphere about the Earth is about 61,500 km, not the 888 km the Sun's mass gave."""
    from planetgen.physics.planets import update_hill_sphere

    host = make_host_planet(host_star, 300.0, "c", moon_count=3)
    assert host.moons
    for moon in host.moons:
        assert moon.primary_mass_kg == host.mass
        expected_km = moon.distance * constants.AU_TO_M * (moon.mass / (3 * (host.mass + moon.mass))) ** (1 / 3) / 1000
        assert moon.hill_radius == pytest.approx(expected_km, rel=1e-9)
        assert moon.min_orbit_distance == pytest.approx(5 * moon.hill_radius / constants.AU_TO_KM, rel=1e-9)

    # The Earth-Moon pair, by hand: 384,400 km out, 7.342e22 kg about 5.972e24 kg.
    moon = host.moons[0]
    moon.distance, moon.mass, moon.primary_mass_kg = 384_400e3 / constants.AU_TO_M, 7.342e22, 5.972e24
    update_hill_sphere(moon)
    assert moon.hill_radius == pytest.approx(61_500, rel=0.01)


def test_a_massive_moon_of_a_rocky_planet_comes_from_an_impact_at_the_rate_of_elser(host_star):
    """GEN.962: rocky planets held 1.5 to 2.0 moons of 1e20 kg and over each (the Solar System has 1 for 4 rocky planets). A rocky planet now gets a moon
    in about 1 planet in 12 (`tuning.ROCKY_IMPACT_MOON_CHANCE`, [R5127]), of at least `ROCKY_MASSIVE_MOON_MASS_RATIO` of its mass."""
    planets = [make_host_planet(host_star, 0.5, "e") for _ in range(60)]
    with_moons = [p for p in planets if p.moons]
    assert len(with_moons) <= 18, len(with_moons)                    # 5 expected; the old even chance gave about 30
    for host in with_moons:
        assert_moons_are_valid(host)
        assert max(m.mass for m in host.moons) >= prog_c.ROCKY_MASSIVE_MOON_MASS_RATIO * host.mass * 0.999


def test_an_impact_chance_of_zero_leaves_a_rocky_planet_one_moon_and_no_more(host_star, monkeypatch):
    monkeypatch.setattr(prog_c, "ROCKY_IMPACT_MOON_CHANCE", 0.0)
    cfg = SystemConfig()
    cfg.MOONS = True
    distance = distance_for_zone(host_star, "e")
    for _ in range(8):
        host = Planet(cfg, host_star, host_star.habitable_zone, distance, mass=EARTH)
        assert len(host.moons) <= 1
        for moon in host.moons:
            assert moon.mass >= prog_c.ROCKY_MASSIVE_MOON_MASS_RATIO * EARTH * 0.999


def test_a_moon_mass_floor_replaces_the_lightest_moon_and_a_ceiling_under_it_gives_none():
    from planetgen.util import draw

    parent = EARTH
    ceiling = planet_kind.moon_mass_ceiling_kg(parent, False)
    floor = prog_c.ROCKY_MASSIVE_MOON_MASS_RATIO * parent
    with draw.bound(draw.Stream("gen962-floor")):
        masses = [planet_kind.draw_moon_mass_kg(parent, False, None, floor) for _ in range(200)]
    assert all(floor * 0.999 <= m <= ceiling * 1.001 for m in masses)
    assert planet_kind.draw_moon_mass_kg(parent, False, floor * 0.5, floor) is None


def test_the_disk_full_rejections_stop_at_the_limit_of_the_call(host_star, monkeypatch):
    """GEN.1599: both kinds of rejection count against the one limit `generate_moons` works out (the disk can only exist round a giant, which has no impact moons, so it is `MOON_REJECTION_LIMIT`)."""
    from planetgen.physics import moon_composition, moon_disk_zone, planets as planet_physics
    from planetgen.util import draw
    host = make_host_planet(host_star, 300.0, "c", moon_count=0)
    host.moons.clear()
    monkeypatch.setattr(planet_physics, "MOON_REJECTION_LIMIT", 2)
    monkeypatch.setattr(moon_composition, "draw_origin", lambda parent_kind, mass: "disk")
    monkeypatch.setattr(moon_disk_zone, "zone_km", lambda *args, **kwargs: (1.0, 1.0))      # no room in the disk
    draw.set_run_seed(1599)
    with draw.counting() as tally:
        planet_physics.generate_moons(host)
    assert tally["moon.disk_full"] == 2 and host.moons == []
