# tests/test_belt_planets.py

"""
GEN.1510: the heaviest round members of a belt are planets (`generation/belt_planets.py`): made by the planet generator from the member's mass, orbit and makeup, in distance order among the star's planets, out of the belt's
members and mass, exempt from the slot spacing, and stored with the belt they came from.
"""


import types

import pytest

from planetgen import tuning
from planetgen.db import store
from planetgen.generation import belt_planets, late_accretion, validation
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.names import bodies as body_names
from planetgen.physics import body_strength, compaction, envelope_share
from planetgen.util import draw

SEEDS = range(1, 25)


def _config():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "M3V"
    cfg.PLANETS = True
    cfg.MOONS = False
    cfg.BINARY_SYSTEM = False
    return cfg


def _system(seed, config=None):
    draw.set_run_seed(seed)
    return StarSystem(system_config=config or _config())


def _promoted(system):
    return [body for body in system.primary.orbiters if getattr(body, "belt_rank", None) is not None]


@pytest.fixture(scope="module")
def promoted_system():
    """A seeded system with a belt that has promoted bodies, and its seed."""
    for seed in SEEDS:
        system = _system(seed)
        if _promoted(system):
            return seed, system
    pytest.fail(f"no system with a promoted belt body in {len(SEEDS)} seeds")


def test_a_belt_promotes_at_most_the_limit_of_its_heaviest_round_members(promoted_system):
    _seed, system = promoted_system
    made = _promoted(system)
    per_belt = {}
    for body in made:
        per_belt.setdefault(body.belt_order, []).append(body)
    assert made and all(len(planets) <= tuning.BELT_PLANETS_PER_BELT for planets in per_belt.values())      # GEN.1561: a member over the oligarch mass would be an exception; none is drawn in these seeds
    for planets in per_belt.values():
        assert all(planet.planet_class is not None for planet in planets)


def test_a_promoted_planet_has_the_orbit_and_makeup_of_its_member(promoted_system, monkeypatch):
    seed, system = promoted_system
    monkeypatch.setattr(tuning, "BELT_PLANETS_PER_BELT", 0)
    drawn = belt_planets.irregular_moons.belts_of(_system(seed).primary.orbiters)       # the belts as drawn, with every member still in them
    for body in _promoted(system):
        member = next(m for m in drawn[body.belt_order].members if m["rank"] == body.belt_rank)
        assert body.belt_member is None                                        # the member was only an input
        assert body.mass == pytest.approx(member["mass_kg"], rel=1e-9) and body.distance == pytest.approx(member["distance_au"], rel=1e-9)
        assert body.eccentricity == pytest.approx(member["eccentricity"], rel=1e-9)
        shares = {"metal": member["metal_fraction"], "rock": member["rock_fraction"], "water": member["water_fraction"], "ice": member["ice_fraction"]}
        if body.mass < compaction.TAPER_END_KG:
            assert body.density == pytest.approx(member["density_g_cm3"], rel=1e-6)          # the member's own density, below the taper's end
        assert body_strength.ratio_for(body.mass, body.water_mass_fraction + body.ice_mass_fraction) >= 1.0          # the floor is roundness, as Lane 21 asked, one call; the ice of the strength is the water and the other ices together, as the belt's own status reads it (`belt_page`)
        assert envelope_share.captured_fraction(body) == 0.0 and body.planet_class is not None        # no gas captured (a cold small body can hold a secondary hydrogen air, which the envelope fraction counts, GEN.1226), a class from the finished body
        total = sum(shares.values())
        kept = 1.0 - (body.envelope_mass_fraction or 0.0)          # a secondary hydrogen air the body holds now is a share of its mass beside the makeup (up to a few millionths), which the other shares make room for
        for name, share in shares.items():
            assert getattr(body, f"{name}_mass_fraction") == pytest.approx(share / total * kept, abs=1e-9)


def test_a_promoted_planet_stays_inside_the_ring_of_its_belt(promoted_system):
    """The orbit's closest and farthest points are between the belt's limits, so no promoted planet crosses what the generator cleared round the belt; a member on a long ellipse out of the ring stays a member."""
    _seed, system = promoted_system
    belts = belt_planets.irregular_moons.belts_of(system.primary.orbiters)
    for body in _promoted(system):
        belt = belts[body.belt_order]
        assert body.distance * (1.0 - body.eccentricity) >= belt.lower_limit * (1.0 - 1e-9)
        assert body.distance * (1.0 + body.eccentricity) <= belt.upper_limit * (1.0 + 1e-9)


def test_a_member_whose_orbit_leaves_the_ring_is_not_chosen():
    belt = types.SimpleNamespace(lower_limit=2.0, upper_limit=4.0, members=[
        {"rank": 1, "status": "dwarf planet", "mass_kg": 3e21, "distance_au": 3.0, "eccentricity": 0.2},
        {"rank": 2, "status": "dwarf planet", "mass_kg": 5e21, "distance_au": 3.0, "eccentricity": 0.5},
        {"rank": 3, "status": "dwarf planet", "mass_kg": 4e21, "distance_au": 2.1, "eccentricity": 0.0}])
    assert [member["rank"] for member in belt_planets.chosen(belt, 10)] == [3, 1]


def test_a_member_beside_a_planet_stays_a_member_unless_the_planet_is_of_its_belt():
    star = types.SimpleNamespace(mass=2.0e30)
    member = {"rank": 1, "mass_kg": 1e21, "distance_au": 3.0}
    near = types.SimpleNamespace(body_type="t", belt_order=None, mass=6e24, distance=3.1)
    far = types.SimpleNamespace(body_type="t", belt_order=None, mass=6e24, distance=5.0)
    sibling = types.SimpleNamespace(body_type="t", belt_order=0, mass=1e21, distance=3.001)
    belt = types.SimpleNamespace(body_type="a", belt_order=None, mass=1e21, distance=3.05)
    assert not belt_planets.clear_of_planets(star, member, 0, [near])
    assert belt_planets.clear_of_planets(star, member, 0, [far, sibling, belt])
    assert not belt_planets.clear_of_planets(star, member, 1, [sibling])


def test_the_planets_stand_in_distance_order_and_are_numbered_in_it(promoted_system):
    _seed, system = promoted_system
    distances = [body.distance for body in system.primary.orbiters]
    assert distances == sorted(distances)
    body_names.name_bodies("Test", system.primary.orbiters)
    names = [body.name for body in system.primary.orbiters if body.body_type != "a"]
    assert names == [f"Test {body_names.to_roman(number)}" for number in range(1, len(names) + 1)]


def test_the_same_seed_promotes_the_same_bodies(promoted_system):
    seed, system = promoted_system
    again = _system(seed)
    assert [(b.belt_order, b.belt_rank, b.mass, b.planet_class) for b in _promoted(system)] == [(b.belt_order, b.belt_rank, b.mass, b.planet_class) for b in _promoted(again)]


def test_the_belt_and_its_promoted_bodies_add_up_to_the_belt_that_was_drawn(promoted_system, monkeypatch):
    seed, system = promoted_system
    monkeypatch.setattr(tuning, "BELT_PLANETS_PER_BELT", 0)
    drawn = _system(seed)
    assert not _promoted(drawn)
    drawn_belts = {order: belt for order, belt in belt_planets.irregular_moons.belts_of(drawn.primary.orbiters).items()}
    belts = belt_planets.irregular_moons.belts_of(system.primary.orbiters)
    for order, belt in belts.items():
        taken = sum(b.mass for b in _promoted(system) if b.belt_order == order)
        assert belt.mass_kg + taken == pytest.approx(drawn_belts[order].mass_kg, rel=1e-9)
        left = {m["rank"] for m in belt.members}
        gone = {b.belt_rank for b in _promoted(system) if b.belt_order == order}
        assert not left & gone and left | gone == {m["rank"] for m in drawn_belts[order].members}


def test_a_promoted_planet_is_not_a_slot_of_the_spacing(promoted_system):
    _seed, system = promoted_system
    slots = validation.slot_planets(system.primary.orbiters)
    assert slots and all(getattr(body, "belt_rank", None) is None for body in slots)
    assert len(slots) < len(system.primary.orbiters)


def test_a_limit_of_zero_promotes_nothing(monkeypatch):
    monkeypatch.setattr(tuning, "BELT_PLANETS_PER_BELT", 0)
    assert not any(_promoted(_system(seed)) for seed in SEEDS[:4])


def test_a_system_with_a_fixed_number_of_orbits_promotes_nothing(promoted_system):
    seed, _system_made = promoted_system
    config = _config()
    config.NUM_ORBITS = 4
    assert not _promoted(_system(seed, config))


def test_a_promoted_planet_is_stored_with_its_belt_and_rank(promoted_system, mysql_config):
    _seed, system = promoted_system
    saved = store.save_system(system, _config(), config=mysql_config)
    with store.get_connection(mysql_config) as conn:
        rows = conn.execute("SELECT orbital_index, belt_order, belt_rank, distance_km FROM planets WHERE star_system_id = ? ORDER BY orbital_index", (saved,)).fetchall()
        loaded = store.load_star_system(conn, saved)
    stored = [(row["belt_order"], row["belt_rank"]) for row in rows if row["belt_rank"] is not None]
    assert sorted(stored) == sorted((b.belt_order, b.belt_rank) for b in _promoted(system))
    assert sorted((b.belt_order, b.belt_rank) for b in _promoted(loaded)) == sorted(stored)
    distances = [row["distance_km"] for row in rows]
    assert distances == sorted(distances)


def test_a_free_spinning_promoted_planet_has_the_range_its_tilt_wanders_over(promoted_system):
    """GEN.1668: the settle pass the promoted planets were missing gives a free-spinning one the tilt range of `settle_obliquity` (GEN.1535)."""
    from planetgen.physics import spin
    _seed, system = promoted_system
    free = [body for body in _promoted(system)
            if body.rotation_period_hours and body.period and spin.spin_state(body.rotation_period_hours, body.period)[0] == "free"]
    for body in free:
        assert body.obliquity_min_deg is not None and body.obliquity_max_deg is not None, body.name
        assert body.obliquity_min_deg <= body.obliquity_max_deg + 1e-9


def test_settling_only_some_planets_leaves_the_others_as_they_are(promoted_system):
    """GEN.1668: `only=` names the planets `settle_obliquity` and `settle_moon_tilts` judge; with none named, nothing moves."""
    from planetgen.physics import planets as planet_physics
    _seed, system = promoted_system
    before = [(body.name, body.axial_tilt_deg, body.obliquity_min_deg, body.obliquity_max_deg) for body in system.primary.orbiters if body.body_type != 'a']
    assert planet_physics.settle_obliquity(system.primary.orbiters, system.star.mass, only=[]) == 0
    assert planet_physics.settle_moon_tilts(system.primary.orbiters, system.star.mass, only=[]) == 0
    assert before == [(body.name, body.axial_tilt_deg, body.obliquity_min_deg, body.obliquity_max_deg) for body in system.primary.orbiters if body.body_type != 'a']


def test_a_belts_largest_body_is_the_largest_member_it_still_holds(promoted_system):
    """GEN.1561: the figure was the drawn belt's, a planet once a member is promoted."""
    _seed, system = promoted_system
    belts = belt_planets.irregular_moons.belts_of(system.primary.orbiters)
    taken = {body.belt_order for body in _promoted(system)}
    assert taken
    for order in taken:
        belt = belts[order]
        left = [2.0 * member["radius_km"] for member in belt.members if member["status"] != "moon"]
        assert belt.largest_body_km == pytest.approx(max(left, default=0.0), rel=1e-12)


def test_every_belts_largest_body_is_its_largest_member(promoted_system):
    """GEN.1605: a belt nothing was promoted from shows the largest member it lists too, not the size law's figure at another density."""
    _seed, system = promoted_system
    for belt in belt_planets.irregular_moons.belts_of(system.primary.orbiters).values():
        if belt.members:
            assert belt.largest_body_km == pytest.approx(belt_planets.largest_left_km(belt), rel=1e-12)


def test_a_member_over_the_oligarch_mass_is_promoted_whatever_the_limit(promoted_system, monkeypatch):
    """GEN.1561 (Boss, 10:06 PM EST 11-12): the ten is a cost limit; a round member heavier than the isolation mass of its stretch is a planet."""
    seed, system = promoted_system
    monkeypatch.setattr(tuning, "BELT_PLANETS_PER_BELT", 1)
    monkeypatch.setattr(belt_planets, "oligarch_cap_kg", lambda system, star, belt: float("inf"))
    capped = _promoted(_system(seed))
    assert capped and max(sum(1 for b in capped if b.belt_order == order) for order in {b.belt_order for b in capped}) == 1
    monkeypatch.setattr(belt_planets, "oligarch_cap_kg", lambda system, star, belt: 0.0)
    over = _promoted(_system(seed))
    assert len(over) > len(capped) and {(b.belt_order, b.belt_rank) for b in capped} <= {(b.belt_order, b.belt_rank) for b in over}
    monkeypatch.setattr(tuning, "BELT_PLANETS_PER_BELT", 0)
    assert not _promoted(_system(seed))           # a limit of zero still promotes nothing


def test_the_oligarch_mass_of_a_belt_is_the_isolation_mass_of_its_stretch(promoted_system):
    _seed, system = promoted_system
    belts = belt_planets.irregular_moons.belts_of(system.primary.orbiters)
    for belt in belts.values():
        cap = belt_planets.oligarch_cap_kg(system, system.star, belt)
        assert cap > 0.0 and cap == pytest.approx(belt_planets.oligarch_cap_kg(system, system.star, belt))
        assert all(member["mass_kg"] <= cap for member in belt.members if member["status"] != "moon")       # none is left over it


def test_the_oligarch_mass_is_worked_out_in_the_disk_the_belt_was_drawn_from(promoted_system):
    """A belt's mass is its disk's solids, scatter included, so its oligarch mass reads the same disk: the isolation mass goes as the surface density to the power 3/2 (a disk 64 times heavier, 512 times the mass)."""
    _seed, system = promoted_system
    star = system.star
    belt = next(iter(belt_planets.irregular_moons.belts_of(system.primary.orbiters).values()))
    architecture = types.SimpleNamespace(disk_scatter=1.0, separation=None)
    plain = belt_planets.oligarch_cap_kg(types.SimpleNamespace(architectures=[(star, architecture)]), star, belt)
    heavy = belt_planets.oligarch_cap_kg(types.SimpleNamespace(architectures=[(star, types.SimpleNamespace(disk_scatter=64.0, separation=None))]), star, belt)
    assert heavy / plain == pytest.approx(64.0 ** 1.5, rel=1e-6)


def _belt_with_light_members(promoted_system):
    """`(system, order, belt, light members)` of the first belt, in the promoted system and then in the other seeds, that still holds members under the taper's end: the belts of a star whose disk built little are
    all heavy bodies (GEN.1539 moved a red dwarf's belts in), so the first belt of the first system is not always one."""
    seed, system = promoted_system
    for other in (seed, *(candidate for candidate in SEEDS if candidate != seed)):
        system = system if other == seed else _system(other)
        for order, belt in belt_planets.irregular_moons.belts_of(system.primary.orbiters).items():
            light = [member for member in belt.members if member["mass_kg"] < compaction.TAPER_END_KG and member["radius_km"] > 0.0]
            if light and _promoted(system):
                return system, order, belt, light
    pytest.fail("no belt with members under the taper's end in the seeds")


def test_a_promoted_body_under_the_taper_has_the_radius_of_the_structure_model_even_where_its_member_was_denser_than_its_grains(promoted_system):
    """GEN.1692: below `compaction.TAPER_END_KG` the planet keeps the member's porosity but takes the radius the structure model gives it, as every planet does (`tests/audit/sweep_bulk.py`, 1e-6); a member
    denser than the grains' zero-pressure mix (porosity clamped to none) used to keep its own, smaller radius."""
    from tests.audit import sweep, sweep_bulk
    rule = next(rule for rule in sweep_bulk.RULES if rule.name == "radius-from-structure")
    system, order, belt, light = _belt_with_light_members(promoted_system)
    for member in (light[0], dict(light[0], radius_km=0.7 * light[0]["radius_km"])):       # as the belt drew it, and denser than any grain mix could be
        planet = belt_planets.planet_of(system, system.star, belt, order, member)
        assert rule.check(sweep.Entry(planet, None, None, "x")) == []


def test_a_promoted_planet_is_finished_as_every_planet_is_with_the_late_accretion_the_system_gives_it(monkeypatch):
    """PERF.290: a promoted planet is built bare and finished (`Planet.finish_climate`, `belt_planets.finish_planet`) with the late accretion of the system, so its air is made once: the number is on it
    when `late_accretion.apply`, which made the air again of every one of them, does nothing."""
    monkeypatch.setattr(late_accretion, "apply", lambda planets, lost=None, gate=None: 0)
    for seed in SEEDS:
        system = _system(seed)
        rocky = [body for body in _promoted(system) if late_accretion.is_rocky_of_a_star(body)]
        if rocky:
            break
    else:
        pytest.fail(f"no system with a rocky promoted belt body in {len(SEEDS)} seeds")
    for body in rocky:
        assert body.build.deferred_climate is None and body.belt_member is None
        assert body.build.late_accreted_percent is not None, body.name
