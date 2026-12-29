# tests/test_air_history.py

"""GEN.1745 slice 1: the step schedule and the clocks of a world's air history (`physics/air_history.py`)."""

import copy
import functools

import math

import pytest

from planetgen.generation.build_record import record_of
from planetgen.generation import evolution
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import air_history, atmosphere, runaway_history
from tests.fuzz_support import deterministic_entropy


def _worlds(count, **overrides):
    for seed in range(count):
        config = SystemConfig()
        for key, value in overrides.items():
            setattr(config, key, value)
        with deterministic_entropy(7100 + seed):
            system = StarSystem(system_config=config)
        for planet in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
            if planet.body_type != "a":
                yield planet


def _a_rocky_world_with_life():
    for body in _worlds(60, HABITABLE_WORLD=True):
        if body.body_type == "t" and body.life_class and body.star.age:
            return body
    pytest.fail("no generated rocky world with a life class")


def test_the_schedule_is_logarithmic_then_even_cut_where_asked_and_ends_at_the_star_s_age():
    ages = air_history.schedule(4.6, cuts=(0.7, 2.3, None, 9.0, -1.0))
    assert ages == sorted(set(ages)) and ages[-1] == 4.6
    assert ages[0] == air_history.FIRST_STEP_GYR
    assert 0.7 in ages and 2.3 in ages and 9.0 not in ages
    logarithmic = [age for age in ages if age < air_history.LOG_UNTIL_GYR]
    assert all(later / earlier == pytest.approx(10.0 ** (1.0 / air_history.LOG_STEPS_PER_DECADE), rel=1e-9) for earlier, later in zip(logarithmic, logarithmic[1:]) if later not in (0.7,) and earlier not in (0.7,))
    after = [age for age in ages if age >= air_history.LOG_UNTIL_GYR]
    assert max(later - earlier for earlier, later in zip(after, after[1:])) <= air_history.MAX_STEP_GYR + 1e-12
    assert air_history.schedule(0.5)[-1] == 0.5 and air_history.schedule(0.5)[0] == air_history.FIRST_STEP_GYR
    assert air_history.schedule(None) == [] and air_history.schedule(0.0) == []


def test_a_cut_at_the_star_s_age_or_next_to_a_step_does_not_make_a_second_step():
    ages = air_history.schedule(3.0, cuts=(3.0, 1.25 + 1e-12, 1.0))
    assert ages.count(3.0) == 1 and len(ages) == len(set(ages))
    assert sum(1 for age in ages if abs(age - 1.25) < 1e-6) == 1


def test_the_clocks_of_a_world_run_from_a_dim_hot_young_star_to_its_age_now():
    body = _a_rocky_world_with_life()
    steps = air_history.run(body, cuts=tuple(getattr(body, field) for field in evolution.SCHEDULE_FIELDS))
    assert steps and steps[-1].age_gyr == body.star.age
    last = steps[-1]
    assert last.reductant_ratio == pytest.approx(1.0) and (last.heat_ratio is None or last.heat_ratio == pytest.approx(1.0))
    assert last.luminosity_ratio is None or last.luminosity_ratio == pytest.approx(1.0)
    ages = [step.age_gyr for step in steps]
    assert ages == sorted(ages)
    heat = [step.heat_ratio for step in steps if step.heat_ratio is not None]
    assert heat and heat[0] >= heat[-1], "the interior gives off more heat when it is young"
    lost = [step.water_lost_kg for step in steps]
    assert lost == sorted(lost) and lost[0] >= 0.0
    assert all(step.oxygen_law in (None, *air_history.OXYGEN_LAWS) for step in steps)


def test_the_water_lost_by_the_last_step_is_the_water_the_runaway_history_gives():
    body = _a_rocky_world_with_life()
    steps = air_history.run(body)
    distance = body.build.star_distance_au or body.distance
    assert steps[-1].water_lost_kg == pytest.approx(runaway_history.loss_kg(body.star, distance, body.mass, body.radius), rel=1e-9)


def test_the_trace_of_the_runaway_history_changes_no_answer_and_the_light_of_the_last_age_is_the_light_now():
    body = _a_rocky_world_with_life()
    distance = body.build.star_distance_au or body.distance
    trace = []
    with_trace = runaway_history.loss_kg(body.star, distance, body.mass, body.radius, trace=trace)
    assert with_trace == runaway_history.loss_kg(body.star, distance, body.mass, body.radius)
    assert (not trace and with_trace == 0.0) or trace[-1][1] == pytest.approx(with_trace)
    light = runaway_history.light_at(body.star, body.star.age)
    assert light is None or light == (body.star.luminosity, body.star.temperature)
    early = runaway_history.light_at(body.star, 0.01)
    assert early is None or early[0] > 0.0


def test_a_body_with_no_star_age_has_no_history():
    class Bare:
        star = None
    assert air_history.run(Bare()) == []


@functools.lru_cache(maxsize=None)
def _a_world_with_its_air_input():
    """`(body, (setting, start_k, entry_state))` of a generated rocky world with life: the input of its final air solve, caught as it was made."""
    from planetgen.physics import surface_air
    from planetgen.util import draw
    caught = []
    real = surface_air.solve

    def spy(setting, start):
        state = draw.getstate()
        air = real(setting, start)
        caught.append((setting, start, state, air))
        return air

    surface_air.solve = spy
    try:
        for body in _worlds(60, HABITABLE_WORLD=True):
            if body.body_type != "t" or not body.life_class or not body.star.age:
                continue
            for setting, start, state, air in reversed(caught):
                if abs(setting.radius_m - body.radius * 1000.0) > 1e-6 * setting.radius_m:
                    continue
                now = air_history.aged_setting(setting, body, body.star.age)
                # GEN.1921: the final air is solved with the heat of the first build (default lid and surface, the regime is drawn after it), the aged setting with the finished body's: a
                # world whose two heats are one is a world where the aged setting of the star's age is the setting of the final air, which is what these tests hold up
                if now is not None and abs(now.heat_flux_w_m2 - setting.heat_flux_w_m2) <= 1e-9 * max(setting.heat_flux_w_m2, 1e-30):
                    return body, (setting, start, state)
    finally:
        surface_air.solve = real
    pytest.fail("no generated rocky world with a life class and an air solve")


def test_the_aged_setting_of_the_star_s_age_is_the_setting_of_the_final_air():
    body, (setting, _, _) = _a_world_with_its_air_input()
    now = air_history.aged_setting(setting, body, body.star.age)
    assert now.age_gy == body.star.age
    assert now.starlight_w_m2 == pytest.approx(setting.starlight_w_m2, rel=1e-9) and now.absorbed_flux_w_m2 == pytest.approx(setting.absorbed_flux_w_m2, rel=1e-9)
    assert now.heat_flux_w_m2 == pytest.approx(setting.heat_flux_w_m2, rel=1e-6)
    young = air_history.aged_setting(setting, body, 0.2)
    assert young.heat_flux_w_m2 > now.heat_flux_w_m2 and young.released_j < now.released_j
    assert young.water_kg == setting.water_kg and young.mantle_kg == setting.mantle_kg


def test_the_water_escape_had_not_yet_stripped_is_still_on_the_body_at_an_earlier_age(monkeypatch):
    """GEN.1921: the aged setting carries the water of its age: the final surface water plus what the runaway had not yet taken (at most the bulk water), the subject's water-lost flag only once any is gone; the star's age and a body that lost nothing keep the final water."""
    body, (setting, _, _) = _a_world_with_its_air_input()
    total = 1.0e-4 * body.mass
    trace_of = [(1.0e6, 0.2 * total), (1.0e8, 0.6 * total), (body.star.age * 1.0e9, total)]

    def loss(star, distance_au, mass_kg, radius_km, trace=None, locked=None):
        trace.extend(trace_of)
        return total

    monkeypatch.setattr(air_history.runaway_history, "loss_kg", loss)
    bulk_kg = (body.water_mass_fraction or 0.0) * body.mass
    record_of(body).first_surface_w = (setting.water_kg + total) / body.mass       # GEN.2014: the water the mantle first left is what the final water and the whole loss add up to
    now = air_history.aged_setting(setting, body, body.star.age)
    assert now.water_kg == setting.water_kg and now.ocean_cover == setting.ocean_cover and now.mantle_water_kg == setting.mantle_water_kg
    before_loss = air_history.aged_setting(setting, body, 1.0e-4)             # 0.1 Myr: nothing is gone yet
    assert before_loss.water_kg == pytest.approx(min(bulk_kg, setting.water_kg + total))
    assert before_loss.subject_of.water_lost is False and now.subject_of.water_lost == setting.subject_of.water_lost
    middle = air_history.aged_setting(setting, body, 0.05)                      # 50 Myr: the first step of the loss is gone
    assert middle.water_kg == pytest.approx(min(bulk_kg, setting.water_kg + 0.8 * total))
    assert middle.subject_of.water_lost is True
    assert before_loss.mantle_water_kg == pytest.approx(max(0.0, bulk_kg - before_loss.water_kg))
    assert before_loss.water_kg >= middle.water_kg >= setting.water_kg


def test_the_anchors_are_the_first_and_the_last_step_and_at_most_the_cap_and_move_where_light_or_heat_move():
    scale = [1.0 + 0.0005 * k for k in range(40)]
    steps = list(range(40))
    assert air_history._anchor_indices(steps, scale, [1.0] * 40) == [0, 39]
    moving = [1.0 * 1.2 ** k for k in range(40)]
    chosen = air_history._anchor_indices(steps, moving, [1.0] * 40)
    assert chosen[0] == 0 and chosen[-1] == 39 and chosen == sorted(set(chosen)) and len(chosen) <= air_history.MAX_ANCHORS
    heat = [1.0 * 1.5 ** k for k in range(40)]
    assert len(air_history._anchor_indices(steps, [1.0] * 40, heat)) > 2


def test_a_temperature_that_follows_the_light_is_read_exactly_between_anchors_and_solved_only_at_them(monkeypatch):
    body, air_input = _a_world_with_its_air_input()
    setting = air_input[0]
    solved = []

    def fake(aged, start_k, entry_state):
        solved.append(aged.age_gy)
        return 200.0 + 0.5 * aged.absorbed_flux_w_m2

    monkeypatch.setattr(air_history, "_solved_temperature", fake)
    steps = air_history.run(body, air_input=air_input)
    assert steps and all(step.temperature_k is not None for step in steps)
    assert solved and len(solved) == sum(1 for step in steps if step.anchor) <= air_history.MAX_ANCHORS
    assert steps[0].anchor and steps[-1].anchor and steps[-1].age_gyr == body.star.age
    for step in steps:
        aged = air_history.aged_setting(setting, body, step.age_gyr)
        if step.anchor:
            assert step.temperature_k == pytest.approx(200.0 + 0.5 * aged.absorbed_flux_w_m2)
        else:
            assert step.temperature_k == pytest.approx(200.0 + 0.5 * aged.absorbed_flux_w_m2, rel=0.02)


def test_the_history_says_how_many_of_its_anchors_are_solved_as_it_solves_them(monkeypatch):
    """OPS.311: a solve is seconds under load, so the unit that runs the history is told after each one (never a stretch of a dozen with the count standing)."""
    body, air_input = _a_world_with_its_air_input()
    told = []
    monkeypatch.setattr(air_history, "_solved_temperature", lambda aged, start_k, entry_state: 200.0 + 0.5 * aged.absorbed_flux_w_m2)
    steps = air_history.run(body, air_input=air_input, progress=lambda done, total: told.append((done, total)))
    anchors = sum(1 for step in steps if step.anchor)
    assert told == [(done, anchors) for done in range(anchors + 1)]


def test_a_history_asked_for_no_air_has_no_temperatures_and_an_anchor_with_no_air_leaves_none(monkeypatch):
    body, air_input = _a_world_with_its_air_input()
    assert all(step.temperature_k is None and not step.anchor for step in air_history.run(body))
    monkeypatch.setattr(air_history, "_solved_temperature", lambda *args: None)
    assert all(step.temperature_k is None for step in air_history.run(body, air_input=air_input))


def test_an_anchor_is_the_air_the_body_has_now_solved_under_the_light_and_heat_of_its_age():
    body, air_input = _a_world_with_its_air_input()
    setting, start_k, state = air_input
    from planetgen.physics import surface_air
    from planetgen.util import draw
    stream = draw.Stream(0)
    stream.setstate(state)
    with draw.bound(stream):
        final = surface_air.solve(setting, start_k)
    now = air_history._solved_temperature(air_history.aged_setting(setting, body, body.star.age), start_k, state)
    assert final is not None and now == pytest.approx(final.temperature_k, abs=0.5)
    assert air_history._solved_temperature(air_history.aged_setting(setting, body, 0.1), start_k, state) != now


def test_a_solve_tells_whoever_listens_at_every_step_it_makes():
    """OPS.311: `surface_air.solve` says `alive.moving()` at each step (a solve is seconds under load; the unit that runs it must not stand silent through it)."""
    body, air_input = _a_world_with_its_air_input()
    setting, start_k, state = air_input
    from planetgen.physics import surface_air
    from planetgen.util import alive, draw
    beats = []
    stream = draw.Stream(0)
    stream.setstate(state)
    with draw.bound(stream), alive.reporting(lambda: beats.append(1)):
        surface_air.solve(setting, start_k)
    assert len(beats) >= 2


@functools.lru_cache(maxsize=None)
def _a_world_the_oxygen_rises_on():
    """`(body, living, rise_gyr)` of a generated rocky world on which class 1a producers of 0.3 Gyr raise the oxygen before the star's age."""
    from planetgen.physics import biogenic_oxygen, life_air, life_classes
    living = [life_air.Living(life_classes.BY_ID["1a"], 1.0, 0.3)]
    for body in _worlds(60, HABITABLE_WORLD=True):
        if body.body_type != "t" or not body.star.age or not getattr(body, "radius", None):
            continue
        rise, _ = life_air.oxygen_state(body, living)
        if rise is None:
            continue
        have = biogenic_oxygen.air_moles(body).get("O2", 0.0)
        ages = air_history.schedule(body.star.age, air_history.oxygen_cuts(body, living))
        if air_history.oxygen_trajectory(body, living, ages)[-1][1] > have:
            return body, living, rise
        # a rise date with nothing to raise: the air already holds more oxygen than the balance gives (the oxygen of its lost water, 6.6e19 mol on the only world of 60 systems that has a rise
        # since GEN.1732), and the trajectory rightly stays at what the air has, since it never takes oxygen out; the same world with no abiotic oxygen is the world the rise acts on
        bare = copy.copy(body)
        setattr(bare, atmosphere.GAS_FIELD, {formula: pascal for formula, pascal in atmosphere.gas_partials_pa(body).items() if formula != "O2"})
        return bare, living, rise
    pytest.fail("no generated rocky world on which the oxygen of class 1a rises")


def test_the_oxygen_trajectory_is_the_air_as_found_until_the_rise_and_never_falls_after_it():
    """GEN.1745 slice 2a: before the rise the oxygen the air has (the abiotic oxygen, none for most), from the rise the plateau then the balance as the reductant sink falls with the interior's heat."""
    from planetgen.physics import biogenic_oxygen
    body, living, rise = _a_world_the_oxygen_rises_on()
    cuts = air_history.oxygen_cuts(body, living)
    assert any(math.isclose(rise, cut, rel_tol=1e-6) for cut in cuts) and 0.3 in cuts        # the rise is found twice by a solve that stops at its tolerance, so to a few parts in a billion
    ages = air_history.schedule(body.star.age, cuts)
    trajectory = air_history.oxygen_trajectory(body, living, ages)
    have = biogenic_oxygen.air_moles(body).get("O2", 0.0)
    assert [age for age, _ in trajectory] == ages
    assert all(value == have for age, value in trajectory if age < rise * (1.0 - 1.0e-6))
    after = [value for age, value in trajectory if age >= rise * (1.0 - 1.0e-6)]
    assert after and all(b >= a - 1e-6 * max(a, 1.0) for a, b in zip(after, after[1:]))        # the reductant only falls, so the oxygen never does
    assert after[-1] > have                                                                       # the rise put oxygen into the air


def test_the_oxygen_trajectory_ends_at_the_oxygen_the_air_is_given_at_the_star_s_age():
    """The last value is what `stage_target_mol` gives, held to the fire limit and not under what the burnt air holds (what `biogenic_oxygen.apply` puts in); a world with no rise stays as found."""
    from planetgen.physics import biogenic_oxygen, life_air
    body, living, rise = _a_world_the_oxygen_rises_on()
    ages = air_history.schedule(body.star.age, air_history.oxygen_cuts(body, living))
    last = air_history.oxygen_trajectory(body, living, ages)[-1][1]
    rise_again, target = life_air.oxygen_state(body, living)
    burnt, _ = biogenic_oxygen.burn(biogenic_oxygen.air_moles(body))
    assert rise_again == pytest.approx(rise, rel=1e-6)
    assert last == pytest.approx(max(burnt.get("O2", 0.0), min(target, biogenic_oxygen._fire_limit_mol(body, burnt))), rel=1e-9)
    none = [life_air.Living(living[0].life_class, 1.0, 1.0e3)]            # producers older than the star can be: no rise
    assert air_history.oxygen_cuts(body, none) == []
    flat = air_history.oxygen_trajectory(body, none, ages)
    assert len({value for _, value in flat}) == 1


def _class(number):
    from planetgen.physics import life_classes
    return next(row for row in life_classes.CLASSES if row.number == number)


def _a_world_for_the_ledger_gases(monkeypatch, fluxes):
    """A copy of the oxygen world with an oxygen-free air of nitrogen, water and carbon dioxide stored on it, and the methane flux of each class number fixed."""
    from planetgen.physics import biogenic_oxygen, life_air
    body, _, _ = _a_world_the_oxygen_rises_on()
    body = copy.deepcopy(body)
    biogenic_oxygen.store_air(body, {"N2": 70000.0, "CO2": 30000.0})
    body.star.age = 3.0
    monkeypatch.setattr(life_air, "methane_flux_mol_yr", lambda b, life_class, supplies=None: fluxes.get(life_class.number, 0.0))
    return body


def test_the_methane_of_a_class_is_in_the_air_from_the_age_its_producers_begin_and_a_second_class_adds_to_it(monkeypatch):
    """GEN.1745 slice 2b: the ledger gases are counted at each age: none before the first producers, the first class's methane, then both classes' fuels summed from the age the second begins."""
    from planetgen.physics import biogenic_oxygen, life_air, life_classes
    body = _a_world_for_the_ledger_gases(monkeypatch, {2: 1.0e12, 8: 3.0e11})
    living = [life_air.Living(_class(2), 0.6, 0.5), life_air.Living(_class(8), 0.4, 1.5)]
    found = biogenic_oxygen.air_moles(body)
    ages = air_history.schedule(body.star.age, [0.5, 1.5])
    trajectory = air_history.gas_trajectory(body, living, ages, found)
    assert [age for age, _ in trajectory] == ages
    methane = [moles.get("CH4", 0.0) for _, moles in trajectory]
    assert all(value == 0.0 for (age, _), value in zip(trajectory, methane) if age < 0.5)
    assert all(value > 0.0 for (age, _), value in zip(trajectory, methane) if age >= 0.5)
    assert len({round(value, 3) for (age, _), value in zip(trajectory, methane) if 0.5 <= age < 1.5}) == 1
    assert methane[-1] > max(value for (age, _), value in zip(trajectory, methane) if age < 1.5)          # the second class's fuel is added
    assert methane[-1] == pytest.approx(life_air.methane_target_mol(1.0e12 + 3.0e11, found), rel=1e-3)


def test_the_last_step_of_the_ledger_gases_is_the_air_apply_gases_stores(monkeypatch):
    """The last value is `life_air.ledger_air` at the star's age: the air `apply_gases` stores (the same body, the same gases)."""
    from planetgen.physics import biogenic_oxygen, life_air, life_classes
    body = _a_world_for_the_ledger_gases(monkeypatch, {2: 1.0e12})
    living = [life_air.Living(_class(2), 1.0, 0.5)]
    found = biogenic_oxygen.air_moles(body)
    last = air_history.gas_trajectory(body, living, air_history.schedule(body.star.age, [0.5]), found)[-1][1]
    twin = copy.deepcopy(body)
    assert life_air.apply_gases(twin, living, False)
    biogenic_oxygen.store_air(body, biogenic_oxygen.partials_pa(body, {formula: mol for formula, mol in last.items() if mol > 0.0}))
    now, stored = biogenic_oxygen.air_moles(body), biogenic_oxygen.air_moles(twin)
    assert set(now) == set(stored)
    assert all(now[formula] == pytest.approx(stored[formula], rel=1e-9) for formula in now)


def test_a_methane_row_that_ends_at_the_oxygen_rise_gives_the_risen_air_from_the_rise_on(monkeypatch):
    """Class 1a gives methane until the oxygen: from `rise_gyr` the trajectory reads the risen air (the caller's burnt air) and its methane row is over; before it the air as found."""
    from planetgen.physics import biogenic_oxygen, life_air, life_classes
    body = _a_world_for_the_ledger_gases(monkeypatch, {1: 1.0e12})
    row = life_classes.BY_ID["1a"]
    assert life_air.row_of(row)["methane"].get("until") == "oxygen"
    living = [life_air.Living(row, 1.0, 0.5)]
    found = biogenic_oxygen.air_moles(body)
    risen = {**found, "O2": 5.0e19}
    trajectory = air_history.gas_trajectory(body, living, air_history.schedule(body.star.age, [0.5, 2.0]), found, risen, 2.0)
    before = [moles for age, moles in trajectory if 0.5 <= age < 2.0]
    after = [moles for age, moles in trajectory if age >= 2.0]
    assert before and all(moles.get("CH4", 0.0) > 0.0 and "O2" not in moles for moles in before)
    assert after and all(moles.get("CH4", 0.0) == 0.0 and moles["O2"] == 5.0e19 for moles in after)


def test_a_giant_and_a_body_with_no_air_get_the_air_they_have_at_every_age(monkeypatch):
    from planetgen.physics import life_air, life_classes
    body = _a_world_for_the_ledger_gases(monkeypatch, {2: 1.0e12})
    living = [life_air.Living(_class(2), 1.0, 0.5)]
    ages = air_history.schedule(body.star.age)
    assert [moles for _, moles in air_history.gas_trajectory(body, living, ages, {})] == [{}] * len(ages)
    body.body_type = "g"
    found = {"H2": 1.0e20}
    assert [moles for _, moles in air_history.gas_trajectory(body, living, ages, found)] == [found] * len(ages)


# --- GEN.1921: the air a body ends with is the one its own history reaches ---

class _FakeAir:
    def __init__(self, temperature_k):
        self.temperature_k = temperature_k
        self.partials_pa = {"CO2": 1.0}
        self.converged = True


def test_a_followed_history_solves_its_anchors_in_order_each_from_the_temperature_before_and_ends_at_the_final_setting(monkeypatch):
    """GEN.1921: the first anchor starts from the steam start, every later one from the temperature the one before settled at, all on the draws the final air began with, and the last is the final setting itself."""
    from planetgen import tuning
    from planetgen.physics import surface_air
    from planetgen.util import draw
    body, (setting, _, state) = _a_world_with_its_air_input()
    calls = []

    def fake(aged, start_k):
        calls.append((aged, start_k, draw.getstate()))
        return _FakeAir(300.0 + 10.0 * len(calls))

    monkeypatch.setattr(surface_air, "solve", fake)
    followed = air_history.follow(body, setting, state)
    assert followed is not None and 2 <= len(calls) <= air_history.MAX_ANCHORS
    assert calls[0][1] == tuning.RUNAWAY_START_TEMPERATURE_K
    assert [call[1] for call in calls[1:]] == [310.0 + 10.0 * k for k in range(len(calls) - 1)]
    assert calls[-1][0] is setting and all(call[2] == state for call in calls)
    assert [age for age, _ in followed.path][0] == air_history.schedule(body.star.age)[0] and followed.path[-1][0] == body.star.age
    assert followed.air.temperature_k == followed.path[-1][1] == 300.0 + 10.0 * len(calls)


def test_a_followed_history_that_cannot_be_followed_leaves_the_air_to_the_solver(monkeypatch):
    from planetgen.physics import gas_equilibrium, surface_air
    import dataclasses
    body, (setting, _, state) = _a_world_with_its_air_input()
    assert air_history.follow(body, dataclasses.replace(setting, giant=True), state) is None
    assert air_history.follow(body, dataclasses.replace(setting, starlight_w_m2=setting.starlight_w_m2 * 1.5), state) is None      # a setting the history does not give at the star's age

    def hopeless(aged, start_k):
        raise gas_equilibrium.EquilibriumError("no convergence")

    monkeypatch.setattr(surface_air, "solve", hopeless)
    assert air_history.follow(body, setting, state) is None
    monkeypatch.setattr(surface_air, "solve", lambda aged, start_k: None)
    assert air_history.follow(body, setting, state) is None


def test_a_temperature_history_reads_the_anchors_a_followed_air_settled_at_and_solves_nothing_again(monkeypatch):
    body, (setting, start_k, state) = _a_world_with_its_air_input()
    steps = air_history.run(body)
    ages = [step.age_gyr for step in steps]
    path = tuple((ages[index], 250.0 + index) for index in (0, len(ages) // 2, len(ages) - 1))
    monkeypatch.setattr(air_history, "_solved_temperature", lambda *args: pytest.fail("a followed history is not solved again"))
    result = air_history.run(body, air_input=(setting, start_k, state, path))
    assert [step.temperature_k for step in result if step.anchor] == [temperature for _, temperature in path]
    assert result[0].temperature_k == 250.0 and result[-1].temperature_k == 250.0 + len(ages) - 1
    unmatched = ((ages[0], 250.0), (ages[3] * 1.01, 255.0), (ages[-1], 260.0))        # an age the schedule has no step at: the history is solved in full as before
    monkeypatch.setattr(air_history, "_solved_temperature", lambda aged, start_k, entry_state: 200.0)
    assert all(step.temperature_k == 200.0 for step in air_history.run(body, air_input=(setting, start_k, state, unmatched)) if step.anchor)


def test_a_thick_air_keeps_half_the_anchors_and_the_first_and_the_last():
    steps = list(range(60))
    light = [1.0 + 0.05 * k for k in range(60)]          # moves by more than the anchor step at every step: far over the cap
    thin = air_history._anchor_indices(steps, light, [1.0] * 60)
    thick = air_history._anchor_indices(steps, light, [1.0] * 60, air_history.THICK_MAX_ANCHORS)
    assert len(thin) == air_history.MAX_ANCHORS and len(thick) == air_history.THICK_MAX_ANCHORS == air_history.MAX_ANCHORS // 2
    assert thick[0] == 0 and thick[-1] == 59 and set(thick) <= set(range(60))
