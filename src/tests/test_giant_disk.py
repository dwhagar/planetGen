# tests/test_giant_disk.py

"""GEN.1977: a giant has a regular satellite system when it formed a circumplanetary disk, which its mass against the protoplanetary disk's thermal mass allows (physics/giant_disk.py)."""

import math

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, giant_disk, moon_composition, planets as planetPhysics
from planetgen.util import draw

EARTH = constants.EARTH_MASS_TO_KG
SUN = constants.SOLAR_MASS_TO_KG


@pytest.fixture(scope="module")
def sun_like():
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    return Star(config)


def giant_at(star, distance_au, mass_earth, **config_values):
    """A giant of this mass and orbit built without moons (`moon_count=0`), so `_draw_moons` and `add_moons` can be called on it."""
    config = SystemConfig()
    for name, value in config_values.items():
        setattr(config, name, value)
    return Planet(config, star, star.habitable_zone, distance_au, mass=mass_earth * EARTH, moon_count=0)


def test_the_aspect_ratio_of_the_disk_at_jupiters_place_is_the_survey_s_five_percent():
    """[R5392] takes `H/R` 0.05 at 5.2 AU; the passive disk of a solar-luminosity star gives it to 3 percent."""
    assert giant_disk.aspect_ratio(5.2, 1.0, SUN) == pytest.approx(0.05, rel=0.03)


def test_the_disk_thickens_outward_and_with_the_light():
    near, far = (giant_disk.aspect_ratio(a, 1.0, SUN) for a in (1.0, 30.0))
    assert far > 2.0 * near
    assert giant_disk.aspect_ratio(5.0, 4.0, SUN) > giant_disk.aspect_ratio(5.0, 1.0, SUN)


def test_the_thermal_mass_at_jupiters_place_is_about_a_seventh_of_a_jupiter():
    """`(H/R)^3` of a solar mass at 0.05 is 1.25e-4: 0.13 Jupiter masses, 43 Earth masses (the survey's Jupiter is at 7.2 thermal masses)."""
    thermal = giant_disk.thermal_mass_kg(5.2, 1.0, SUN) / EARTH
    assert thermal == pytest.approx(43.0, rel=0.1)
    assert 317.8 / thermal == pytest.approx(giant_disk.FULL_DISK_THERMAL_RATIO, rel=0.1)


def test_the_chance_of_a_disk_is_none_at_the_survey_s_failure_certain_at_its_success_and_rises_between():
    assert giant_disk.disk_chance(giant_disk.NO_DISK_THERMAL_RATIO) == 0.0
    assert giant_disk.disk_chance(0.1) == 0.0
    assert giant_disk.disk_chance(giant_disk.FULL_DISK_THERMAL_RATIO) == 1.0
    assert giant_disk.disk_chance(100.0) == 1.0
    middle = math.sqrt(giant_disk.NO_DISK_THERMAL_RATIO * giant_disk.FULL_DISK_THERMAL_RATIO)
    assert giant_disk.disk_chance(middle) == pytest.approx(0.5)
    rising = [giant_disk.disk_chance(r) for r in (2.2, 3.0, 4.0, 5.0, 6.0, 7.0)]
    assert rising == sorted(rising) and 0.0 < rising[0] and rising[-1] < 1.0


@pytest.mark.parametrize("distance_au, mass_earth, expected", [
    (5.2, 318.0, 1.0),       # Jupiter where Jupiter is: 7 thermal masses
    (1.0, 318.0, 1.0),       # a hot Jupiter: 25
    (100.0, 318.0, 0.0),     # the same planet 100 AU out sits in a quasi-spherical envelope
    (19.0, 15.0, 0.0),       # an ice giant of the outer disk: 0.1
])
def test_a_giant_s_chance_follows_its_mass_against_the_thermal_mass_where_it_formed(sun_like, distance_au, mass_earth, expected):
    assert giant_disk.regular_system_chance(giant_at(sun_like, distance_au, mass_earth)) == expected


def test_a_heavier_giant_or_a_nearer_one_has_the_better_chance(sun_like):
    chances = [giant_disk.regular_system_chance(giant_at(sun_like, 20.0, mass)) for mass in (60.0, 120.0, 200.0, 400.0)]
    assert chances == sorted(chances) and chances[0] < chances[-1]
    nearer = [giant_disk.regular_system_chance(giant_at(sun_like, a, 120.0)) for a in (30.0, 15.0, 5.0, 1.0)]
    assert nearer == sorted(nearer) and nearer[0] < nearer[-1]


def test_the_chance_reads_the_place_the_giant_formed_not_the_one_it_is_at(sun_like):
    """A giant that formed far out and now sits near its star has the chance of its disk, not of the place it has moved to."""
    moved = giant_at(sun_like, 1.0, 318.0)
    moved.formation_distance_au = 100.0
    assert giant_disk.regular_system_chance(moved) == 0.0


def test_a_giant_in_a_far_disk_never_draws_a_regular_system_where_the_coin_gave_half(sun_like):
    """The old draw was an even chance whatever the giant: 100 AU out a Jupiter drew moons in about half the seeds."""
    drawn = 0
    for seed in range(60):
        draw.set_run_seed(seed)
        drawn += giant_at(sun_like, 100.0, 318.0)._draw_moons()
    assert drawn == 0


def test_a_giant_with_a_certain_disk_always_draws_a_regular_system(sun_like):
    drawn = 0
    for seed in range(60):
        draw.set_run_seed(seed)
        drawn += giant_at(sun_like, 5.2, 318.0)._draw_moons()
    assert drawn == 60


def test_the_moons_prevalence_dial_scales_the_chance_of_the_disk(sun_like):
    """-100 percent leaves none even where the disk is certain, and no capture is tried either."""
    giant = giant_at(sun_like, 5.2, 318.0, PREVALENCE={"moons": -100})
    draw.set_run_seed(1)
    assert giant._draw_moons() is False


def test_a_giant_without_a_disk_builds_no_regular_moon_and_asks_for_no_disk_system(sun_like, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("the disk system of a giant that has no disk was drawn")
    monkeypatch.setattr(moon_composition, "draw_disk_system", forbidden)
    for seed in range(30):
        draw.set_run_seed(seed)
        giant = giant_at(sun_like, 100.0, 318.0)
        planetPhysics.generate_moons(giant, regular=False)
        assert all(moon.moon_origin == "exchange" for moon in giant.moons)


def test_a_giant_that_formed_no_disk_still_draws_its_captured_moon_of_planet_size(sun_like, monkeypatch):
    """The capture of GEN.1157 needs no disk: with the capture forced, the giant of a far disk holds it and no regular moon."""
    from planetgen.physics import planet_moons
    monkeypatch.setattr(planet_moons, "draw_exchange_moon", lambda parent_kg, hill_m, speed_m_s, limit_kg, rng: planet_moons.PlanetMoon("exchange", min(limit_kg, 20.0 * EARTH)))
    held = []
    for seed in range(20):
        draw.set_run_seed(seed)
        giant = giant_at(sun_like, 100.0, 318.0)
        giant.add_moons()
        assert all(moon.moon_origin == "exchange" for moon in giant.moons)
        held.append(len(giant.moons))
    assert sum(held) >= 10      # a captured moon too dense for the parent to hold is given up (`moon.exchange_too_large`), so not every seed has one


def test_add_moons_gives_a_diskless_giant_the_capture_only_call_and_a_disked_one_the_whole(sun_like, monkeypatch):
    calls = []
    real = planetPhysics.generate_moons

    def spy(planet, moon_count=None, bare=False, regular=True):
        if moon_count is None:      # the build of a planet with `moon_count=0` is a call too
            calls.append(regular)
        return real(planet, moon_count=moon_count, bare=bare, regular=regular)
    monkeypatch.setattr(planetPhysics, "generate_moons", spy)
    draw.set_run_seed(5)
    giant_at(sun_like, 100.0, 318.0).add_moons()
    draw.set_run_seed(5)
    giant_at(sun_like, 5.2, 318.0).add_moons()
    assert calls == [False, True]
