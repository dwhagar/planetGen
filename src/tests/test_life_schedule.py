# tests/test_life_schedule.py

"""
DB.100: a world keeps the whole schedule it drew (GEN.750: the age it reaches each of the five milestones), has a pace only with a
life class, and an edit that re-works its life keeps the class and the pace it has while the climate still allows them.
"""

import pytest

from planetgen import tuning
from planetgen.generation import evolution
from planetgen.generation import life as planet_life
from planetgen.generation import validation
from planetgen.physics import atmosphere, biogenic_oxygen, interior_heat, life_classes, life_timeline, star_age
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.util import draw

from tests.fuzz_support import deterministic_entropy


def _bodies(count, **overrides):
    for seed in range(count):
        config = SystemConfig()
        for key, value in overrides.items():
            setattr(config, key, value)
        with deterministic_entropy(7100 + seed):
            system = StarSystem(system_config=config)
        for planet in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
            if planet.body_type == "a":
                continue
            yield planet
            yield from getattr(planet, "moons", ())


def _a_world_with_life(**overrides):
    for body in _bodies(60, HABITABLE_WORLD=True, **overrides):
        if body.life_class:
            return body
    pytest.fail("no generated world with a life class")


def _ages(body):
    return tuple(getattr(body, field) for field in evolution.SCHEDULE_FIELDS)


def _in_order(ages, body=None):
    """Each age that is set is later than the one before it; once one is `None` (the oxygen never came) the rest are. The first is no earlier than the start of the body's life clock: its own (the body whole and its magma ocean frozen,
    `life_timeline.start_gyr`, GEN.2145) for a `body`, the flat `tuning.LIFE_START_AGE_GYR` for a bare schedule."""
    reached = [age for age in ages if age is not None]
    assert ages[:len(reached)] == tuple(reached), "an age is missing before a later one"
    start = tuning.LIFE_START_AGE_GYR if body is None else life_timeline.start_gyr(star_age.formation_delay_yr(body), interior_heat.freeze_age_gyr(body))
    return reached == sorted(reached) and (not reached or reached[0] >= start)


def test_the_schedule_fields_are_one_age_for_each_milestone():
    assert evolution.SCHEDULE_FIELDS == tuple(f"life_age_{key}_gyr" for key in tuning.LIFE_MILESTONES)
    for factor in (0.3, 1.0, 2.5):
        for oxygen_delay in (0.0, 2.0, None):
            ages = life_timeline.schedule(life_timeline.unit_waits(), factor, oxygen_delay)
            assert len(ages) == len(evolution.SCHEDULE_FIELDS)
            assert _in_order(ages), "a milestone is never reached before an easier one"


def _short_of_oxygen(body):
    """Whether the world's class breathes oxygen without making any and its air holds too little for complex cells."""
    row = life_classes.describe(body.life_class_id)
    return row.oxidant == "o2" and not row.releases_oxygen and atmosphere.partial_kpa(body, "o2") * 1000.0 < biogenic_oxygen.EUKARYOTE_MINIMUM_PA


def test_a_body_has_a_pace_and_a_schedule_exactly_when_it_has_a_class():
    with_life = without = 0
    for body in _bodies(40, HABITABLE_WORLD=True, MOONS=True):
        stored = _ages(body)
        if body.life_class:
            assert body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES, body.name
            assert stored[0] is not None and stored[1] is not None and _in_order(stored, body), body.name
            if _short_of_oxygen(body):
                assert stored[2:] == (None, None, None), f"{body.name}: complex cells without oxygen"
            with_life += 1
        else:
            assert body.evolutionary_pace is None and stored == (None,) * len(stored), body.name
            without += 1
    assert with_life > 3 and without > 3


def test_a_body_no_class_supports_loses_the_pace_it_had(monkeypatch):
    body = _a_world_with_life()
    assert body.evolutionary_pace is not None
    monkeypatch.setattr(planet_life.life_classes, "score_classes", lambda *args, **kwargs: {})
    planet_life.apply_life_data(body)
    assert body.life_class is None and body.evolutionary_pace is None and body.life_stage is None
    assert all(getattr(body, field) is None for field in evolution.SCHEDULE_FIELDS)


def test_an_edit_keeps_the_class_and_the_pace_while_they_still_fit():
    """The run's stream does not move (`apply_life_data`): the draws an edit makes again (the trace gases, a giant's heat) come from streams of the body's own."""
    body = _a_world_with_life()
    before = (body.life_class_id, body.evolutionary_pace, body.life_stage, body.life_milestone_age_gyr,
              body.life_system_age_gyr, *(getattr(body, field) for field in evolution.SCHEDULE_FIELDS))
    run_state = draw.getstate()
    validation.reapply_life(body)
    assert draw.getstate() == run_state, "an edit moved the run's stream"
    after = (body.life_class_id, body.evolutionary_pace, body.life_stage, body.life_milestone_age_gyr,
             body.life_system_age_gyr, *(getattr(body, field) for field in evolution.SCHEDULE_FIELDS))
    assert after == before


def test_an_edit_draws_a_class_again_only_when_the_old_one_no_longer_fits(monkeypatch):
    body = _a_world_with_life()
    old = body.life_class_id
    real = life_classes.score_classes

    def without_old(*args, **kwargs):
        found = real(*args, **kwargs)
        found.pop(old, None)
        return found

    monkeypatch.setattr(planet_life.life_classes, "score_classes", without_old)
    validation.reapply_life(body)
    assert body.life_class_id != old
    if body.life_class_id is not None:
        assert body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES
        assert _in_order(_ages(body), body)
        assert body.reflection_spectrum_visible == (life_classes.describe(body.life_class_id).life["reflection_spectrum_visible"] or None)


def test_a_class_whose_own_air_takes_its_solvent_does_not_live_on_the_world(monkeypatch):
    """GEN.1298: the greenhouse gas the dominant class draws down can leave it no liquid (an ammonia-water sea frozen below its eutectic); the class is
    not kept then (it is for a donor it used up, TEST.486): the world is made again from the body as it was, without that class."""
    body = _a_world_with_life()
    old = body.life_class_id
    real = life_classes.score_classes
    scored = [0]
    real_apply = planet_life._apply

    def a_pass(*args, **kwargs):
        scored[0] = 0
        return real_apply(*args, **kwargs)

    def frozen_after_the_air(*args, **kwargs):
        scored[0] += 1
        found = real(*args, **kwargs)
        if scored[0] > 1 and old in found:      # the first scoring of a pass is the body as it stands; the next ones are of the air the life made
            found[old] = life_classes.ClassScore(old, 0.0, {"solvent": 0.0}, ["solvent"], [], [])
        return found

    monkeypatch.setattr(planet_life, "_apply", a_pass)
    monkeypatch.setattr(planet_life.life_classes, "score_classes", frozen_after_the_air)
    planet_life.apply_life_data(body)
    assert body.life_class_id != old, "the class kept a world its own air took the solvent of"
    assert body.life_class_id is None or body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES
    assert body.life_class_id is None or _in_order(_ages(body), body)


def test_a_class_whose_own_air_leaves_it_too_little_carbon_dioxide_does_not_live_on_the_world(monkeypatch):
    """GEN.1736: the oxygen the dominant class raises, and the carbon sink asked again at the temperature the oxygen leaves (`biogenic_oxygen.rebalance_co2`), can leave the air under the
    carbon dioxide its carbon fixers need (seed 30143 of the class M meter: 1.2 Pa against the 2 Pa gate, with 35 kPa of oxygen). The class passed the gate before its air; it is not kept (it is
    for a donor it used up, TEST.486) once the final air fails the carbon gate: the world is made again from the body as it was, without that class."""
    body = _a_world_with_life()
    old = body.life_class_id
    real = life_classes.score_classes
    scored = [0]
    real_apply = planet_life._apply

    def a_pass(*args, **kwargs):
        scored[0] = 0
        return real_apply(*args, **kwargs)

    def short_of_carbon_after_the_air(*args, **kwargs):
        scored[0] += 1
        found = real(*args, **kwargs)
        if scored[0] > 1 and old in found:      # the first scoring of a pass is the body as it stands; the next ones are of the air the life made
            found[old] = life_classes.ClassScore(old, 0.0, {planet_life.CARBON_GATE: 0.0}, [planet_life.CARBON_GATE], [], [])
        return found

    monkeypatch.setattr(planet_life, "_apply", a_pass)
    monkeypatch.setattr(planet_life.life_classes, "score_classes", short_of_carbon_after_the_air)
    planet_life.apply_life_data(body)
    assert body.life_class_id != old, "the class kept a world whose own air left it too little carbon dioxide"
    assert body.life_class_id is None or body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES
    assert body.life_class_id is None or _in_order(_ages(body), body)


@pytest.mark.parametrize("failed", [["supply:nitrate_supply"], ["lit_liquid_hours", "band_light_vs_earth", "energy"]])
def test_a_class_whose_own_air_takes_a_supply_or_its_light_does_not_live_on_the_world(monkeypatch, failed):
    """GEN.1826: a class is drawn against the air before the life (seed 5007: class 4b at 306 K under an open sea), and the air the life makes can take what it needs (that air cooled the
    world, froze the sea under an ice lid and took the nitrate; class 1a loses its lit liquid hours the same way). It is not kept (it is for a donor or hydrogen the life used up and
    nothing names, TEST.486): the world is made again from the body as it was, without that class (GEN.1739: no class is assigned until the evolution is finished)."""
    body = _a_world_with_life()
    old = body.life_class_id
    real = life_classes.score_classes
    scored = [0]
    real_apply = planet_life._apply

    def a_pass(*args, **kwargs):
        scored[0] = 0
        return real_apply(*args, **kwargs)

    def lacking_after_the_air(*args, **kwargs):
        scored[0] += 1
        found = real(*args, **kwargs)
        if scored[0] > 1 and old in found:      # the first scoring of a pass is the body as it stands; the next ones are of the air the life made
            found[old] = life_classes.ClassScore(old, 0.0, {name: 0.0 for name in failed}, list(failed), [], [])
        return found

    monkeypatch.setattr(planet_life, "_apply", a_pass)
    monkeypatch.setattr(planet_life.life_classes, "score_classes", lacking_after_the_air)
    planet_life.apply_life_data(body)
    assert body.life_class_id != old, "the class kept a world whose own air took what it needs"
    assert body.life_class_id is None or body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES
    assert body.life_class_id is None or _in_order(_ages(body), body)


def test_every_class_that_lives_on_a_body_is_supported_by_its_final_air_on_seed_5007():
    """GEN.1826: on seed 5007 a body (Ehinaon II) held class 4b, drawn at 306 K under an open sea; the air its life made cooled it to 115 K under an ice lid, with no nitrate, and the class stayed
    at the score it was chosen at. Every class stored on every body of that system now scores above zero on the body as it ends."""
    config = SystemConfig()
    config.MOONS = True
    with deterministic_entropy(5007):
        system = StarSystem(system_config=config)
    for planet in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
        for body in (planet, *getattr(planet, "moons", ())):
            for entry in getattr(body, life_classes.LIVING_FIELD, None) or ():
                found = life_classes.score_classes(body).get(entry["life_class"])
                assert found is not None and found.score > 0, (body.name, entry["life_class"], None if found is None else found.failed)


def test_a_class_that_breathes_oxygen_but_makes_none_stops_at_photosynthesis_in_an_air_without_it():
    """Built by hand (TEST.737): generation seldom makes this world (class 4a is about 1 in 1,400 life worlds, and the ones made hold plenty of oxygen), so the test does not wait for one.
    A class 4a is dated on a generated world whose air has under the oxygen complex cells need, as `_date` dates the classes of a body: its first two steps come, the rest never do."""
    body = next((b for b in _bodies(60, HABITABLE_WORLD=True) if b.life_class and atmosphere.partial_kpa(b, "o2") * 1000.0 < biogenic_oxygen.EUKARYOTE_MINIMUM_PA), None)
    assert body is not None, "none of 60 fixed streams made a world with life and a thin air"
    row = life_classes.describe("4a")
    assert row.oxidant == "o2" and not row.releases_oxygen
    cand = planet_life._Cand(row, life_classes.ClassScore("4a", 1.0, {}, [], [], [], npp=1.0))
    cand.waits = planet_life._draw_waits(body, row, draw.Stream("oxygen-breather-without-oxygen"))
    planet_life._date(body, [cand])
    assert all(age is not None for age in cand.ages[:2]) and cand.ages[2:] == (None, None, None), cand.ages
    stage = evolution.get_evolutionary_state(body.star, cand.ages)["stage"]
    assert stage in (None, "abiogenesis", "first_producers"), stage


def test_the_first_light_comes_earlier_for_a_simpler_way_of_harvesting_it():
    """The first-step scale keeps anoxygenic photosynthesis (Class 2) before the oxygenic kind (Class 1)."""
    assert life_classes.describe("2").life["first_step_scale"] < life_classes.describe("1a").life["first_step_scale"]


def test_the_life_log_lines_say_what_their_numbers_are(monkeypatch):
    """API.33: the complexity and the schedule a world logs name their units (an index is a share of Earth's, ages are Gyr)."""
    from planetgen.util import log
    lines = []
    monkeypatch.setattr(log, "choice", lambda description, chosen, reason: lines.append((description, str(chosen), reason)))
    for body in _bodies(60, HABITABLE_WORLD=True):
        if body.life_class:
            break
    complexity = [line for line in lines if line[0] == "Life complexity"]
    schedule = [line for line in lines if line[0] == "Evolutionary schedule"]
    assert complexity and schedule
    assert all("Earth's net primary production" in chosen and "of 3" in reason for _, chosen, reason in complexity)
    assert all(part.strip().endswith("Gyr") or part.strip() == "never" for _, chosen, _ in schedule for part in chosen.split(","))
