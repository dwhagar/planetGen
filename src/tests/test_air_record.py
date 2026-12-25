# tests/test_air_record.py

"""GEN.1745 slice 4a: the record a body keeps of its air history (`physics/air_record.py`)."""

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import air_history, air_record, atmosphere
from tests.fuzz_support import deterministic_entropy


def _a_world_with_air():
    for seed in range(60):
        config = SystemConfig()
        config.HABITABLE_WORLD = True
        with deterministic_entropy(7400 + seed):
            system = StarSystem(system_config=config)
        for planet in system.primary.orbiters:
            if air_record.eligible(planet) and planet.star.age > 2.0 and planet.build.air_input is not None:
                return planet
    pytest.fail("no generated rocky world with an air of 500 Pa or more")


def test_a_world_with_an_air_gets_a_record_whose_last_step_is_the_world_s_own_air_and_age():
    body = _a_world_with_air()
    record = air_record.record_of(body)
    assert record is not None and 2 <= len(record.steps) <= air_record.MAX_STEPS
    ages = [step.age_gyr for step in record.steps]
    assert ages == sorted(ages) and ages[-1] == pytest.approx(body.star.age)
    last = record.steps[-1]
    stored = atmosphere.gas_partials_pa(body)
    assert set(last.partials_pa) == {formula for formula, pascal in stored.items() if pascal >= air_record.PARTIAL_FLOOR_PA}
    assert last.partials_pa == {formula: stored[formula] for formula in last.partials_pa}      # no life: the stored air at every age
    assert all(step.partials_pa == last.partials_pa for step in record.steps)
    assert all(step.temperature_k is None or step.temperature_k > 0.0 for step in record.steps)


def test_the_last_temperature_is_the_final_solve_s_own_to_a_kelvin_when_life_did_not_move_it():
    body = _a_world_with_air()
    record = air_record.record_of(body)
    assert record.steps[-1].temperature_k == pytest.approx(body.surface_temperature, abs=1.0)


def test_a_record_packs_to_a_short_text_and_back_to_the_digits_it_kept():
    body = _a_world_with_air()
    record = air_record.record_of(body)
    text = air_record.pack(record)
    assert len(text) < 8000
    again = air_record.unpack(text)
    assert len(again.steps) == len(record.steps)
    for one, other in zip(record.steps, again.steps):
        assert other.age_gyr == pytest.approx(one.age_gyr, rel=1e-4) and other.event == one.event and other.oxygen_law == one.oxygen_law
        assert set(other.partials_pa) == set(one.partials_pa)
        if one.temperature_k is not None:
            assert other.temperature_k == pytest.approx(one.temperature_k, rel=1e-4)


def test_a_step_keeps_only_the_gases_that_changed_since_the_step_before_and_unpacks_to_the_whole_air():
    """TEST.862: an air that does not move is one table in the text, not one per step; a gas that appears, changes or goes is said once."""
    import json
    first = {"N2": 78000.0, "O2": 21000.0, "Ar": 930.0}
    airs = [first, dict(first), {**first, "O2": 19000.0, "CH4": 1.5}, {"N2": 78000.0, "O2": 19000.0, "CH4": 1.5}, {"N2": 78000.0, "O2": 19000.0, "CH4": 1.5}]
    steps = tuple(air_record.RecordStep(0.5 * (k + 1), 288.0, 100000.0, air, "x", None) for k, air in enumerate(airs))
    text = air_record.pack(air_record.Record(steps, ()))
    packed = json.loads(text)["s"]
    assert [step[5] for step in packed] == [first, {}, {"O2": 19000.0, "CH4": 1.5}, {"Ar": None}, {}]
    assert [step.partials_pa for step in air_record.unpack(text).steps] == airs


def test_a_world_whose_air_does_not_move_packs_under_the_limit_however_many_gases_it_holds():
    gases = {f"G{k}": 1000.0 + 7.0 * k for k in range(30)}
    steps = tuple(air_record.RecordStep(0.01 * (k + 1), 381.38, 100000.0, dict(gases), None, None) for k in range(air_record.MAX_STEPS))
    assert len(air_record.pack(air_record.Record(steps, ()))) < 8000 / 2


def test_a_thin_air_gets_a_record_and_a_giant_or_a_body_that_cannot_hold_air_gets_none():
    """GEN.2097: any pressure above nothing has a history; the quick gate (the cosmic shoreline) is what leaves a body out."""
    body = _a_world_with_air()
    assert air_record.record_of(body) is not None
    saved = body.atmospheric_pressure
    body.atmospheric_pressure = 100.0
    try:
        assert air_record.record_of(body) is not None
    finally:
        body.atmospheric_pressure = saved
    saved_gate = air_record.can_hold_air
    air_record.can_hold_air = lambda body, starlight_w_m2=None: False
    try:
        assert air_record.record_of(body) is None
    finally:
        air_record.can_hold_air = saved_gate
    body.body_type = "g"
    try:
        assert air_record.record_of(body) is None
    finally:
        body.body_type = "t"


def test_the_steps_are_thinned_to_the_limit_keeping_the_first_the_last_and_the_special_ones():
    steps = [air_history.Step(age_gyr=0.01 * (index + 1), luminosity_ratio=1.0, heat_w_m2=None, heat_ratio=None, reductant_ratio=1.0, water_lost_kg=0.0, oxygen_law=None) for index in range(150)]
    special = {steps[40].age_gyr, steps[90].age_gyr}
    kept = air_record._thinned(steps, special)
    assert len(kept) <= air_record.MAX_STEPS + 1
    assert kept[0] is steps[0] and kept[-1] is steps[-1] and steps[40] in kept and steps[90] in kept
    assert [step.age_gyr for step in kept] == sorted(step.age_gyr for step in kept)


def test_the_shoreline_gate_lets_an_earth_pass_and_stops_a_small_hot_rock():
    """GEN.2097: an Earth at 1 AU holds an air; a body of a hundredth of a lunar mass in full sunlight past the shoreline does not."""
    import types
    from planetgen.physics import constants, radiation_field
    star = types.SimpleNamespace(temperature=5772.0, luminosity=3.828e26, mass=1.989e30, age=4.6)
    earth = types.SimpleNamespace(star=star, mass=5.972e24, radius=6371.0, distance=1.0, build=types.SimpleNamespace(air_light_au=1.0))
    rock = types.SimpleNamespace(star=star, mass=7.0e20, radius=300.0, distance=0.3, build=types.SimpleNamespace(air_light_au=0.3))
    assert air_record.can_hold_air(earth, constants.SOLAR_CONSTANT_W_M2)
    assert not air_record.can_hold_air(rock, constants.SOLAR_CONSTANT_W_M2 / 0.09)
