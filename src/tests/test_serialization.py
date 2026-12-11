"""
Object-graph serialization regression tests
(the planetgen.generation star, binary, belt, planet and system objects).

Round-trips each class's `to_dict()`/`from_dict()` and checks the
invariants the design (see TODO.md's Phase 1) is meant to guarantee: every
field survives exactly, `from_dict` never re-runs generation, a binary
proxy's derived fields are snapshotted rather than recomputed, life data
frozen at generation time survives, moon nesting stays exactly one level
deep, asteroid composition round-trips as tuples (not lists), shared
back-references (`star`/`system_config`) come back as the SAME object
everywhere -- including a binary's secondary star, whose generation-time-only
config asymmetry is deliberately collapsed on reload -- bookkeeping counts
are recomputed rather than trusted from disk, orbital order is preserved,
and rendering stays idempotent and byte-for-byte faithful to the original.

Run with: pytest tests/test_serialization.py
"""
from unittest.mock import patch

import pytest

from planetgen.generation.belt import AsteroidBelt, star_al26_ratio
from planetgen.generation.config import SystemConfig
from planetgen.generation.pair_host import PairHost
from planetgen.generation.phenomena.starless_host import StarlessHost
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.generation.system import SERIALIZATION_SCHEMA_VERSION, StarSystem
from planetgen.physics import bulk_draw
from tests import render_support

RETRIES = 30


def make_config(star_type="G2V", **overrides):
    cfg = SystemConfig()
    cfg.STAR_TYPE = star_type
    for attr, value in overrides.items():
        setattr(cfg, attr, value)
    return cfg


def make_system(star_type="G2V", **overrides):
    return StarSystem(system_config=make_config(star_type, **overrides))


def _first_matching(predicate, make):
    for _ in range(RETRIES):
        system = make()
        found = predicate(system)
        if found is not None:
            return system, found
    pytest.fail(f"could not generate a matching system in {RETRIES} tries")


# ---------------------------------------------------------------------------
# Star
# ---------------------------------------------------------------------------

def test_star_round_trip_preserves_every_field():
    cfg = make_config("G2V")
    star = Star(cfg)

    reloaded = Star.from_dict(star.to_dict(), cfg)

    for field in Star.SERIALIZABLE_FIELDS:
        assert getattr(reloaded, field) == getattr(star, field), field
    assert reloaded.system_config is cfg


def test_star_round_trip_preserves_white_dwarf_infinite_lifespan():
    star = Star(make_config("M2VII"))
    assert star.lifespan == float('inf')

    data = star.to_dict()
    assert data["lifespan"] is None

    reloaded = Star.from_dict(data, make_config("M2VII"))
    assert reloaded.lifespan == float('inf')


def test_star_from_dict_does_not_rerun_generation():
    cfg = make_config("G2V")
    star = Star(cfg)
    data = star.to_dict()

    with patch.object(Star, "generate_star", side_effect=AssertionError("should not be called")):
        reloaded = Star.from_dict(data, cfg)

    assert reloaded.type == star.type
    assert reloaded.mass == star.mass


# ---------------------------------------------------------------------------
# PairHost
# ---------------------------------------------------------------------------

def test_binary_star_proxy_round_trip_snapshots_without_recomputing():
    system = make_system("G2V", BINARY_SYSTEM=True, WIDE_BINARY=False, PLANETS=False)
    proxy = system.star
    assert isinstance(proxy, PairHost)
    data = proxy.to_dict()

    with patch("planetgen.generation.pair_host.calculate_habitable_zone",
               side_effect=AssertionError("habitable_zone should not be recomputed")), \
         patch.object(PairHost, "_calculate_system_perimeter_static",
                      side_effect=AssertionError("system_perimeter should not be recomputed")), \
         patch.object(Star, "_calculate_heliosphere_radius_static",
                      side_effect=AssertionError("heliosphere_radius should not be recomputed")), \
         patch.object(Star, "calculate_galactic_orbit",
                      side_effect=AssertionError("galactic_orbit should not be recomputed")):
        reloaded = PairHost.from_dict(data, system.system_config, proxy.orbit_node, proxy.turned)

    for field in PairHost.SERIALIZABLE_FIELDS:
        assert getattr(reloaded, field) == getattr(proxy, field), field
    assert reloaded.mass == proxy.mass
    assert reloaded.luminosity == proxy.luminosity
    assert reloaded.pair_orbit == proxy.pair_orbit      # the orbit is the node's, not a copy kept on the host
    assert not [name for name in PairHost.SERIALIZABLE_FIELDS if "mutual" in name or "separation" in name]
    assert reloaded._primary.name == proxy._primary.name
    assert reloaded._secondary.name == proxy._secondary.name
    assert reloaded.system_config is system.system_config


def test_binary_star_proxy_round_trip_keeps_the_primarys_fe_h():
    """
    GEN.2025: the pair's [Fe/H] is not stored (`__init__` takes the primary's), and a host read back with none (as `store.load_star_system`
    reads every close pair) sent each reader down its no-value branch: a metal share of 1 (a remnant's), the galaxy's mean aluminium-26 in
    place of the pair's own draw, and no [Fe/H] at all for a rogue thrown out of the pair (`StarlessHost` reads its donor's, and the top-up
    stage builds its rogues on the hosts it reads back).
    """
    system = make_system("G2V", BINARY_SYSTEM=True, WIDE_BINARY=False, PLANETS=False)
    proxy = system.star
    assert isinstance(proxy, PairHost) and proxy.metallicity_fe_h is not None
    reloaded = PairHost.from_dict(proxy.to_dict(), system.system_config, proxy.orbit_node, proxy.turned)

    assert reloaded.metallicity_fe_h == proxy.metallicity_fe_h == reloaded._primary.metallicity_fe_h
    assert bulk_draw.metal_ratio_to_solar(reloaded) == bulk_draw.metal_ratio_to_solar(proxy)
    assert star_al26_ratio(system.system_config, reloaded) == star_al26_ratio(system.system_config, proxy)
    assert StarlessHost(reloaded, 1.0).metallicity_fe_h == proxy.metallicity_fe_h


# ---------------------------------------------------------------------------
# AsteroidBelt
# ---------------------------------------------------------------------------

def test_asteroid_belt_round_trip_preserves_composition_as_tuples():
    system, belt = _first_matching(
        lambda s: next((o for o in s.primary.orbiters if o.body_type == "a"), None),
        lambda: make_system("G2V", ASTEROID_BELT=True, PLANETS=True),
    )

    data = belt.to_dict()
    assert all(isinstance(pair, list) for pair in data["composition"])

    reloaded = AsteroidBelt.from_dict(data, system.system_config)

    for field in AsteroidBelt.SERIALIZABLE_FIELDS:
        assert getattr(reloaded, field) == getattr(belt, field), field
    assert reloaded.composition == belt.composition
    assert all(isinstance(pair, tuple) for pair in reloaded.composition)
    assert reloaded.system_config is system.system_config


# ---------------------------------------------------------------------------
# Planet (and moons)
# ---------------------------------------------------------------------------

def test_planet_round_trip_preserves_frozen_life_data():
    system, planet = _first_matching(
        lambda s: next((p for p in s.primary.orbiters if p.body_type != "a" and p.life_class), None),
        lambda: make_system("G2V", HABITABLE_WORLD=True, PLANETS=True),
    )

    reloaded = Planet.from_dict(planet.to_dict(), system.star, system.system_config)

    for field in Planet.SERIALIZABLE_FIELDS:
        assert getattr(reloaded, field) == getattr(planet, field), field
    assert reloaded.star is system.star
    assert reloaded.system_config is system.system_config


def test_moon_nesting_invariant_is_preserved_through_round_trip():
    def find_planet_with_moon(s):
        return next((p for p in s.primary.orbiters if p.body_type != "a" and p.moons), None)

    system, planet = _first_matching(
        find_planet_with_moon,
        lambda: make_system("G2V", MOONS=True, MAX_PLANETS=True, PLANETS=True),
    )
    original_moon = planet.moons[0]
    assert original_moon.is_moon is True
    assert original_moon.moons == []

    reloaded_planet = Planet.from_dict(planet.to_dict(), system.star, system.system_config)
    reloaded_moon = reloaded_planet.moons[0]

    assert reloaded_moon.is_moon is True
    assert reloaded_moon.moons == []
    assert reloaded_moon.name == original_moon.name
    assert reloaded_moon.star is system.star
    assert reloaded_moon.system_config is system.system_config


# ---------------------------------------------------------------------------
# StarSystem (full object graph)
# ---------------------------------------------------------------------------

def test_star_system_round_trip_single_star_full_fidelity():
    def rich_enough(s):
        belts = [o for o in s.primary.orbiters if o.body_type == "a"]
        moons = [m for p in s.primary.orbiters if p.body_type != "a" for m in p.moons]
        return s if (belts and moons) else None

    system, _ = _first_matching(
        rich_enough,
        # BINARY_SYSTEM pinned False: this test is specifically the
        # single-star case (see test_star_system_round_trip_binary_...
        # below for the binary one) -- `reloaded.star is
        # reloaded.primary_star` a few lines down only holds for a single
        # star; `__init__` never repoints `primary_star` at the
        # `PairHost` it reassigns `star` to.
        lambda: make_system("G2V", MOONS=True, ASTEROID_BELT=True, MAX_PLANETS=True, HABITABLE_WORLD=True, BINARY_SYSTEM=False),
    )

    # distance (not name) is the one attribute common to both Planet and
    # AsteroidBelt, so it's the shared key for an order check across the
    # mixed planets/belts list.
    original_distances_in_order = [obj.distance for obj in system.primary.orbiters]
    original_render = render_support.text(system)

    reloaded = StarSystem.from_dict(system.to_dict())

    # Bookkeeping is recomputed, not trusted from any serialized count.
    assert reloaded.planet_count == system.planet_count
    assert reloaded.belt_count == system.belt_count
    assert reloaded.moon_count == system.moon_count
    assert reloaded.hab_count == system.hab_count
    assert reloaded.m_count == system.m_count
    assert reloaded.comet_count == system.comet_count

    # Orbital order preserved.
    assert [obj.distance for obj in reloaded.primary.orbiters] == original_distances_in_order

    # Shared back-references: the SAME star/system_config instance everywhere.
    assert reloaded.star is reloaded.primary_star
    for obj in reloaded.primary.orbiters:
        assert obj.system_config is reloaded.system_config
        if obj.body_type != "a":
            assert obj.star is reloaded.star
            for moon in obj.moons:
                assert moon.star is reloaded.star
                assert moon.system_config is reloaded.system_config

    # Rendering is idempotent and byte-for-byte faithful to the original.
    flavor_count_before = reloaded.system_config.system_flavor_count
    first_render = render_support.text(reloaded)
    second_render = render_support.text(reloaded)
    assert first_render == second_render
    assert reloaded.system_config.system_flavor_count == flavor_count_before
    assert first_render == original_render


def test_star_system_round_trip_preserves_comets():
    # Comets are their own list, separate from planets/secondary_planets
    # (see StarSystem._generate_comets' docstring) -- this confirms
    # to_dict/from_dict round-trips that list (and its comet_count
    # bookkeeping) the same fidelity guarantee the other lists already get
    # above, for both a single star and a wide binary's two independent
    # comet populations.
    system, _ = _first_matching(
        lambda s: s if s.comet_count > 0 else None,
        lambda: make_system("G2V", COMETS=True, PLANETS=False, BINARY_SYSTEM=False),
    )
    original_render = render_support.text(system)

    reloaded = StarSystem.from_dict(system.to_dict())

    assert reloaded.comet_count == system.comet_count
    assert sorted(c.name for c in reloaded.comets) == sorted(c.name for c in system.comets)
    for orig, new in zip(sorted(system.comets, key=lambda c: c.name), sorted(reloaded.comets, key=lambda c: c.name)):
        assert new.orbit_type == orig.orbit_type
        assert new.eccentricity == orig.eccentricity
        assert new.perihelion_distance_au == orig.perihelion_distance_au
        assert new.composition == orig.composition
        assert new.system_config is reloaded.system_config

    assert render_support.text(reloaded) == original_render


def test_star_system_round_trip_preserves_comets_for_a_wide_binary():
    system, _ = _first_matching(
        lambda s: s if s.binary_type == "wide" and (s.comets or s.secondary_comets) else None,
        lambda: make_system("G2V", COMETS=True, PLANETS=False, BINARY_SYSTEM=True, WIDE_BINARY=True),
    )

    reloaded = StarSystem.from_dict(system.to_dict())

    assert reloaded.comet_count == system.comet_count
    assert len(reloaded.comets) == len(system.comets)
    assert len(reloaded.secondary_comets) == len(system.secondary_comets)
    assert sorted(c.name for c in reloaded.comets) == sorted(c.name for c in system.comets)
    assert sorted(c.name for c in reloaded.secondary_comets) == sorted(c.name for c in system.secondary_comets)


def test_star_system_round_trip_binary_keeps_secondary_config_shared():
    system = make_system("G2V", BINARY_SYSTEM=True, WIDE_BINARY=False, PLANETS=False)
    # The secondary star shares the system's own SystemConfig object from
    # generation onward (StarSystem.__init__ only ever transiently forces
    # LARGE_STAR off on it, restoring the original value right after --
    # see that method's own docstring), not a `copy.deepcopy`d fork of its
    # own: a deep copy forks every field into an independent object.
    assert system.secondary_star.system_config is system.system_config

    reloaded = StarSystem.from_dict(system.to_dict())

    assert isinstance(reloaded.star, PairHost)
    assert reloaded.secondary_star.system_config is reloaded.system_config
    assert reloaded.primary_star.system_config is reloaded.system_config
    assert reloaded.star.system_config is reloaded.system_config
    assert reloaded.secondary_star.name == system.secondary_star.name
    assert reloaded.star.pair_orbit == system.star.pair_orbit


def test_star_system_from_dict_rejects_newer_schema_version():
    system = make_system("G2V", PLANETS=False)
    data = system.to_dict()
    data["schema_version"] = SERIALIZATION_SCHEMA_VERSION + 1

    with pytest.raises(ValueError):
        StarSystem.from_dict(data)
