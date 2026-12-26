# tests/test_collision_apply.py

"""GEN.2136: the collision outcome applied to stored bodies (`physics/collision_apply.py`), branch by branch."""

import math

import pytest

from planetgen.physics import collision_apply as ca
from planetgen.physics import collision_outcome as co
from planetgen.physics import constants

EARTH_KG, EARTH_R = 5.972e24, 6.371e6


def planet(key, mass=EARTH_KG, radius=EARTH_R, velocity=(0.0, 0.0, 0.0), moons=(), spin=7.29e-5, core=0.32, air=5.1e18, ocean=1.4e21, kind="T"):
    return ca.StoredBody(key, kind, mass, radius, (0.0, 0.0, 0.0), velocity, "stony", core * mass, spin, moons, air, ocean, 1.0e9)


def resolved(a, b, miss=0.0):
    return co.resolve(a.as_collision_body(), b.as_collision_body(), miss, 0.0, always_destroy_terrestrial=False)


def test_a_slow_merger_sums_mass_core_air_and_ocean_and_keeps_the_density_the_outcome_gives():
    a, b = planet("a"), planet("b", mass=EARTH_KG * 0.1, radius=EARTH_R * 0.5, velocity=(3000.0, 0.0, 0.0))
    out = resolved(a, b)
    applied = ca.apply(a, b, out, 0.0, 5.0e8)
    assert out.code == "merger"
    (body,) = applied.survivors
    assert body.mass_kg == pytest.approx(a.mass_kg + b.mass_kg)
    assert body.core_kg == pytest.approx(a.core_kg + b.core_kg)
    assert body.air_kg == pytest.approx(a.air_kg + b.air_kg)
    assert body.ocean_kg == pytest.approx(a.ocean_kg + b.ocean_kg)
    assert applied.event["code"] == "merger" and applied.event["time_yr"] == 5.0e8


def test_a_head_on_hit_adds_its_orbital_angular_momentum_to_the_spin_and_never_passes_breakup():
    a, b = planet("a", spin=0.0), planet("b", mass=EARTH_KG * 0.1, radius=EARTH_R * 0.5, velocity=(8000.0, 0.0, 0.0), spin=0.0)
    out = resolved(a, b, miss=0.5 * (a.radius_m + b.radius_m))
    (body,) = ca.apply(a, b, out, 0.5 * (a.radius_m + b.radius_m), 0.0).survivors
    assert 0.0 < body.spin_rad_s <= math.sqrt(constants.G * body.mass_kg / body.radius_m ** 3)


def test_a_fast_big_hit_melts_the_product_and_restarts_its_clock_at_the_event():
    a, b = planet("a"), planet("b", mass=EARTH_KG * 0.3, radius=EARTH_R * 0.7, velocity=(20000.0, 0.0, 0.0))
    applied = ca.apply(a, b, resolved(a, b), 0.0, 4.4e8)
    assert applied.molten_restart and applied.restart_age_yr == 4.4e8
    assert applied.survivors[0].age_yr == 0.0


def test_a_gentle_hit_does_not_melt_and_the_survivor_keeps_its_age():
    a, b = planet("a"), planet("b", mass=EARTH_KG * 1e-4, radius=EARTH_R * 0.05, velocity=(100.0, 0.0, 0.0))
    applied = ca.apply(a, b, resolved(a, b), 0.0, 1.0)
    assert not applied.molten_restart and applied.survivors[0].age_yr == a.age_yr


def test_the_moons_of_a_destroyed_body_are_freed_and_those_of_the_survivor_are_kept_when_the_hit_is_small():
    moon = ("m1", 7.3e22, 3.8e8)
    a, b = planet("a", moons=(moon,)), planet("b", mass=EARTH_KG * 0.05, radius=EARTH_R * 0.3, velocity=(500.0, 0.0, 0.0), moons=(("m2", 1e20, 1e7),))
    applied = ca.apply(a, b, resolved(a, b), 0.0, 1.0)
    assert applied.survivors[0].moons == (moon,)
    assert applied.freed == (("m2", 1e20, 1e7, "b"),)


def test_a_disruption_frees_every_moon_and_leaves_the_debris():
    a, b = planet("a", moons=(("m1", 1e22, 4e8),)), planet("b", mass=EARTH_KG, radius=EARTH_R, velocity=(60000.0, 0.0, 0.0))
    out = co.resolve(a.as_collision_body(), b.as_collision_body(), 0.0, 0.0, always_destroy_terrestrial=False)
    applied = ca.apply(a, b, out, 0.0, 1.0)
    assert out.code == "disruption" and applied.survivors == ()
    assert applied.debris is out.debris and applied.freed == (("m1", 1e22, 4e8, "a"),)


def test_a_naming_error_is_refused():
    a, b = planet("a"), planet("b", mass=EARTH_KG * 0.1, radius=EARTH_R * 0.5)
    other = planet("c")
    with pytest.raises(ca.ApplyError):
        ca.apply(a, other, resolved(a, b), 0.0, 1.0)


def test_the_product_gets_an_orbit_when_a_primary_is_named_and_none_for_a_rogue():
    star = 1.989e30
    r = 1.496e11
    v = math.sqrt(constants.G * star / r)
    a = ca.StoredBody("a", "T", EARTH_KG, EARTH_R, (r, 0.0, 0.0), (0.0, v, 0.0), "stony", 0.0, 0.0, (), 0.0, 0.0, 1.0)
    b = ca.StoredBody("b", "T", EARTH_KG * 0.1, EARTH_R * 0.5, (r, 0.0, 0.0), (0.0, v + 3000.0, 0.0), "stony", 0.0, 0.0, (), 0.0, 0.0, 1.0)
    out = resolved(a, b)
    assert ca.apply(a, b, out, 0.0, 1.0, primary_mass_kg=star).orbit["kind"] == "elliptical"
    assert ca.apply(a, b, out, 0.0, 1.0).orbit is None


def test_a_stellar_merger_leaves_one_rejuvenated_star():
    sun, radius = 1.989e30, 6.957e8
    a = ca.StoredBody("a", "S", sun, radius, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), "stellar", age_yr=5.0e9)
    b = ca.StoredBody("b", "S", sun * 0.8, radius * 0.9, (0.0, 0.0, 0.0), (1000.0, 0.0, 0.0), "stellar", age_yr=5.0e9)
    out = resolved(a, b)
    applied = ca.apply(a, b, out, 0.0, 5.0e9, system_age_yr=5.0e9)
    assert out.code == "stellar_merger" and len(applied.survivors) == 1
    assert 0.0 < applied.survivors[0].age_yr < 5.0e9
    assert ca.apply(a, b, out, 0.0, 5.0e9, system_age_yr=5.0e9).survivors[0].age_yr == applied.survivors[0].age_yr


def test_a_planet_of_a_merged_star_is_kept_ejected_or_swallowed_by_its_orbit():
    star, radius = 3.0e30, 1.0e9
    au = constants.AU_M
    v = math.sqrt(constants.G * star / au)
    assert ca.reresolve_planet((au, 0.0, 0.0), (0.0, v, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), star, radius)[0] == "kept"
    assert ca.reresolve_planet((au, 0.0, 0.0), (0.0, 3.0 * v, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), star, radius)[0] == "ejected"
    assert ca.reresolve_planet((au, 0.0, 0.0), (0.0, 0.01 * v, 1e-6), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), star, 1.5e11)[0] == "swallowed"
