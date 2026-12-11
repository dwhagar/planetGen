"""
Tests for the central validate module, `planetgen/generation/validation.py`
(TODO ADM.5): its checks find nothing wrong with generated systems and
find each kind of fault, and the stabilize pass fixes what an edit broke.
"""

import pytest

from planetgen.util import draw
from planetgen.generation import place_terms, validation
from planetgen.physics import constants, planets as planetPhysics
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.generation.system import StarSystem


def make_system(star_type="G2V", seed=None, **overrides):
    """A system of `star_type`; with a `seed` it is drawn from that fixed stream, so a test that looks for a kind of system finds the same one in every run (TEST.737)."""
    cfg = SystemConfig()
    cfg.STAR_TYPE = star_type
    cfg.MOONS = False
    for key, value in overrides.items():
        setattr(cfg, key, value)
    if seed is None:
        return StarSystem(cfg)
    with draw.bound(f"validation-{seed}"):
        return StarSystem(cfg)


@pytest.fixture
def star():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    return Star(cfg)


GIANT_EARTH, EARTH = 300.0, 1.0   # masses (Earth masses) that give a gas giant and an Earth-sized rocky planet


def planet_at(star, distance_au, mass_earth, moon_count=0):
    """A planet of the given mass; its class is derived from what it comes out as (GEN.646)."""
    return Planet(star.system_config, star, star.habitable_zone, distance_au,
                  mass=mass_earth * constants.EARTH_MASS_TO_KG, moon_count=moon_count)


@pytest.mark.parametrize("star_type", ["G2V", "M3V", "K1V", "F5V", "A0V"])
def test_generated_systems_validate(star_type):
    for trial in range(5):
        with draw.bound(draw.Stream(f"validate-generated:{star_type}:{trial}")):    # GEN.1783: a run seed of its own, so a failure replays alone or under xdist
            system = make_system(star_type, PLANETS=True)
        assert validation.check_star_system(system) == [], (star_type, trial)


def test_generated_wide_binaries_validate():
    for trial in range(5):
        with draw.bound(draw.Stream(f"validate-wide-binary:{trial}")):
            system = make_system("K1V", BINARY_SYSTEM=True, WIDE_BINARY=True)
        assert validation.check_star_system(system) == [], trial


@pytest.mark.parametrize("seed", [215, 217])
def test_a_wide_binary_planet_whose_eccentricity_rose_is_held_to_the_stability_limit(seed):
    """GEN.1783: F5V seeds 215 and 217 (a wide pair, MOONS off) left a planet whose apoapsis reached past the star's `a_crit_au` (0.1919 AU against 0.1886 AU; 41.17 AU in the other): the eccentricity
    the settle pass raised (the exchange, a resonant chain, the Kozai pump) closed no gap, so only a respaced star was trimmed to its ceiling. Every star's planets are held to it now."""
    with draw.bound(seed):
        system = make_system("F5V", PLANETS=True)
    assert validation.check_star_system(system) == []


def test_check_planet_reports_a_class_that_its_conditions_do_not_give(star):
    planet = planet_at(star, star.habitable_zone[1] * 3, GIANT_EARTH)
    assert validation.check_planet(planet) == []
    planet.planet_class = "C"  # a dead rock, on a gas giant
    messages = [p.message for p in validation.check_planet(planet)]
    assert any("its class is C but its conditions give class" in m for m in messages)


def test_check_planet_reports_a_stale_zone(star):
    planet = planet_at(star, star.habitable_zone[1] * 3, GIANT_EARTH)
    planet.zone = "h"
    assert any("its zone is 'h'" in p.message for p in validation.check_planet(planet))


def test_check_orbit_spacing_and_space_orbits(star):
    inner = planet_at(star, 5.0, GIANT_EARTH)
    outer = planet_at(star, 5.01, GIANT_EARTH)
    planets = [inner, outer]
    assert any("too close" in p.message for p in validation.check_orbit_spacing(planets))
    moved = validation.space_orbits(planets)
    assert moved == [outer]
    assert outer.distance > 5.01
    assert validation.check_orbit_spacing(planets) == []


def test_a_wide_belt_is_pushed_by_its_inner_edge_not_its_center(star):
    """GEN.1592: a belt whose center clears the planet inside it but whose lower limit is in that planet's keep-out zone is pushed out until its inner edge clears."""
    from planetgen.generation.belt import AsteroidBelt
    inner = planet_at(star, 1.0, EARTH)
    keep_out = inner.min_orbit_distance
    reach = validation.apoapsis_au(inner)
    belt = AsteroidBelt(star.system_config, star, reach + 3.0 * keep_out, reach + 0.2 * keep_out, reach + 6.0 * keep_out)
    assert belt.distance - validation.apoapsis_au(inner) > keep_out              # the center clears the keep-out zone
    assert belt.lower_limit - validation.apoapsis_au(inner) < keep_out           # the inner edge does not
    planets = [inner, belt]
    assert any("too close" in p.message for p in validation.check_orbit_spacing(planets))
    assert validation.belt_needs_pushing(belt, inner)
    width = belt.upper_limit - belt.lower_limit
    assert validation.space_orbits(planets) == [belt]
    assert belt.lower_limit - validation.apoapsis_au(inner) >= keep_out * (1.0 - validation.RELATIVE_TOLERANCE)
    assert belt.upper_limit - belt.lower_limit == pytest.approx(width)           # moved, not resized
    assert validation.check_orbit_spacing(planets) == [] and not validation.belt_needs_pushing(belt, inner)
    assert validation.space_orbits(planets) == []                                # a second pass finds nothing


def test_a_belt_whose_inner_edge_clears_is_not_moved(star):
    from planetgen.generation.belt import AsteroidBelt
    inner = planet_at(star, 1.0, EARTH)
    keep_out = inner.min_orbit_distance
    reach = validation.apoapsis_au(inner)
    belt = AsteroidBelt(star.system_config, star, reach + 4.0 * keep_out, reach + 2.0 * keep_out, reach + 6.0 * keep_out)
    before = (belt.distance, belt.lower_limit, belt.upper_limit)
    assert validation.space_orbits([inner, belt]) == []
    assert (belt.distance, belt.lower_limit, belt.upper_limit) == before


def test_a_planet_space_orbits_pushes_out_of_its_zone_has_its_class_derived_again(star):
    inner = planet_at(star, star.habitable_zone[0] * 1.01, GIANT_EARTH)
    outer = planet_at(star, star.habitable_zone[0] * 1.02, EARTH)
    outer.distance = star.habitable_zone[1] * 0.999
    inner.distance = star.habitable_zone[1] * 0.99
    validation.space_orbits([inner, outer])
    assert outer.zone == "c"
    assert validation.check_planet(outer) == []


def test_trim_to_orbit_ceiling_returns_what_it_removed(star):
    planets = [planet_at(star, 6.0, GIANT_EARTH), planet_at(star, 50.0, GIANT_EARTH)]
    # TEST.82: a planet reaches out by five Hill radii as well, so a heavy
    # giant at 6 AU can reach past 10 AU; the ceiling sits just past
    # whatever the inner one's reach was drawn to be.
    ceiling = validation.reach_au(planets[0]) + 1.0
    assert validation.reach_au(planets[1]) > ceiling
    removed = validation.trim_to_orbit_ceiling(planets, ceiling)
    assert [p.distance for p in removed] == [50.0]
    assert len(planets) == 1


def test_stabilize_lunar_system_respaces_crowded_moons(star):
    # A fixed seed, and a planet that did get two moons (the count asked
    # for is a maximum): the test's result no longer depends on what ran
    # before it (TEST.95).
    draw.set_run_seed(95)
    for _ in range(50):
        planet = planet_at(star, 5.0, GIANT_EARTH, moon_count=3)
        if len(planet.moons) >= 2:
            break
    assert len(planet.moons) >= 2
    planet.moons[1].distance = planet.moons[0].distance  # stack two moons
    assert any("too close" in p.message for p in validation.check_lunar_system(planet))
    moved = validation.stabilize_lunar_system(planet)
    assert moved
    assert validation.check_lunar_system(planet) == []


def test_check_lunar_system_reports_a_moon_outside_the_stable_range(star):
    planet = planet_at(star, 5.0, GIANT_EARTH, moon_count=1)
    _low, high = planetPhysics.moon_orbit_bounds_km(planet)
    planet.moons[0].distance = high * 2 / constants.AU_TO_KM
    assert any("outside" in p.message for p in validation.check_lunar_system(planet))


def test_stabilize_star_system_fixes_a_crowded_system():
    for seed in range(40):
        system = make_system("G2V", seed=seed, PLANETS=True, MAX_PLANETS=True)
        planets = [p for p in system.primary.orbiters if p.body_type != 'a']
        if len(planets) >= 2:
            break
    else:
        pytest.fail("none of 40 fixed streams drew a system with two planets")
    planets[1].distance = planets[0].distance * 1.0001
    report = validation.stabilize_star_system(system)
    assert report.moved
    assert report.removed == []
    assert [p for p in report.problems if "too close" in p.message] == []


def test_stabilize_reports_rather_than_removes_by_default():
    for seed in range(40):
        system = make_system("G2V", seed=seed, PLANETS=True)
        if system.primary.orbiters:
            break
    else:
        pytest.fail("none of 40 fixed streams drew a system with a body")
    outer = system.primary.orbiters[-1]
    ceiling = validation.orbit_ceiling_au(system.star)
    if outer.body_type == 'a':
        span = outer.upper_limit - outer.lower_limit
        outer.lower_limit = ceiling * 2
        outer.upper_limit = outer.lower_limit + span
        outer.distance = outer.lower_limit + span / 2
    else:
        outer.distance = ceiling * 2
    report = validation.stabilize_star_system(system)
    assert report.removed == []
    assert any("beyond the farthest stable orbit" in p.message for p in report.problems)

    report = validation.stabilize_star_system(system, allow_removal=True)
    assert report.removed
    assert not any("beyond" in p.message for p in report.problems)


def test_generation_ceiling_is_the_stable_orbit_cut_by_the_survival_limit():
    # Generation stops placing bodies at the tighter of the stable orbit (`validation.orbit_ceiling_au`, the one rule
    # the checks and the stabilize pass apply to every planet and belt) and the place's survival limit (GEN.325, a
    # chance of surviving the passing systems, not a stability limit, so no check or edit refuses a body past it).
    for _ in range(20):
        system = make_system("G2V")
        star = system.star
        stable = validation.orbit_ceiling_au(star)
        survival = place_terms.planet_limit_au(place_terms.SOLAR_NEIGHBOURHOOD, star.age)
        assert system._orbit_ceiling_au(star) == min(stable, survival)

    # Where nothing passes the survival limit is infinite and generation takes the validator's own ceiling.
    empty = make_system("G2V", PLACE_TERMS=place_terms.PlaceTerms(mass_density_solar_pc3=0.0, dispersion_kms=30.0))
    assert empty._orbit_ceiling_au(empty.star) == validation.orbit_ceiling_au(empty.star)


def test_a_body_past_the_survival_limit_but_inside_the_stable_orbit_validates():
    for seed in range(40):
        system = make_system("G2V", seed=seed, PLANETS=True)
        star = system.star
        survival = place_terms.planet_limit_au(place_terms.SOLAR_NEIGHBOURHOOD, star.age)
        if validation.orbit_ceiling_au(star) > survival * 2:
            break
    else:
        pytest.fail("none of 40 fixed streams drew a star with a stable orbit past the survival limit")
    system.primary.orbiters[:] = [planet_at(star, survival * 1.5, GIANT_EARTH)]
    assert not any("beyond" in p.message for p in validation.check_star_system(system))


def test_stabilizing_an_untouched_system_moves_nothing():
    # A body generation put exactly on its spacing limit must not be
    # pushed out again by a float rounding error: an edit elsewhere in
    # the system would otherwise move it (and a belt by a whole Hill
    # sphere).
    for _ in range(40):
        system = make_system("G2V", PLANETS=True, ASTEROID_BELT=True)
        if validation.check_star_system(system):
            continue
        report = validation.stabilize_star_system(system)
        assert report.moved == [] and report.reclassified == []


def test_a_planet_built_with_its_climate_deferred_has_no_air_or_moons_until_it_is_finished(star):
    """GEN.1282: the spacing of the orbits is settled before any air is worked out, so a planet that is pushed is built once.

    `moon_count=2` asks for up to two moons: a moon that cannot stay is not made (a planet built the usual way with the same request has one about a third of the time),
    so the planet is drawn from fixed seeds until one is given its two, and the state before `finish_climate` is checked for every one."""
    mass = EARTH * constants.EARTH_MASS_TO_KG
    for seed in range(20):
        draw.set_run_seed(seed)
        planet = Planet(star.system_config, star, star.habitable_zone, star.habitable_zone[0] * 1.1, mass=mass, moon_count=2, defer_climate=True)
        assert not planet.moons and not planet.planet_class
        before = planet.distance
        planet.distance = before * 1.2
        validation.reconcile_moved_planet(planet)
        assert not planet.moons and not planet.planet_class
        assert planet.period == pytest.approx(planetPhysics.calculate_orbital_period_years(planet.distance, star.mass, planet.mass), rel=1e-12)
        planet.finish_climate()
        assert planet.planet_class and len(planet.moons) <= 2
        assert validation.check_planet(planet) == []
        moons = planet.moons
        planet.finish_climate()          # a planet that is finished does nothing
        assert planet.moons is moons
        if len(moons) == 2:
            return
    pytest.fail("no seed of 20 gave the planet its two moons")


def test_a_system_makes_fewer_airs_when_the_climate_waits_for_the_spacing(monkeypatch):
    """GEN.1282: before it, a planet pushed out by `space_orbits` had its air, class and moons made again for each push."""
    real = planetPhysics.calculate_atmospheric_conditions
    real_init = Planet.__init__

    def total(deferred):
        calls = []

        def counted(body, *args, **kwargs):
            if not getattr(body, "is_moon", False):
                calls.append(id(body))
            return real(body, *args, **kwargs)

        def init(self, *args, **kwargs):
            kwargs["defer_climate"] = kwargs.get("defer_climate", False) and deferred
            real_init(self, *args, **kwargs)

        monkeypatch.setattr(planetPhysics, "calculate_atmospheric_conditions", counted)
        monkeypatch.setattr(Planet, "__init__", init)
        for seed in range(6):
            draw.set_run_seed(seed)
            make_system("G2V", PLANETS=True)
        monkeypatch.undo()
        return len(calls)

    assert total(True) < total(False)


def test_a_moved_planet_keeps_its_birth_spin_and_the_air_is_solved_on_its_new_period(star, monkeypatch):
    """GEN.1597: `reconcile_moved_planet` used to draw a new birth spin and set the period after the air was solved."""
    draw.set_run_seed(1597)
    planet = planet_at(star, 1.0, EARTH)
    born = planet.build.birth_spin
    planet.distance = 1.2
    seen = []
    real = planetPhysics.calculate_atmospheric_conditions
    monkeypatch.setattr(planetPhysics, "calculate_atmospheric_conditions", lambda *a, **k: (seen.append(planet.period), real(*a, **k))[1])
    validation.reconcile_moved_planet(planet)
    expected = planetPhysics.calculate_orbital_period_years(1.2, star.mass, planet.mass)
    assert planet.build.birth_spin == born
    assert seen[0] == pytest.approx(expected)
    assert planet.period == pytest.approx(expected)
