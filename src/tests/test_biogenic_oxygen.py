# tests/test_biogenic_oxygen.py

"""GEN.855: `physics.biogenic_oxygen`, the oxygen oxygenic life puts in the air, and its wiring in `generation.life`."""

from types import SimpleNamespace

import pytest

from planetgen import tuning
from planetgen.generation import evolution, life
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import atmosphere, biogenic_oxygen as bo, constants, gases, habitability_world, life_air, life_classes, surface_refuge
from planetgen.generation.build_record import BuildRecord, HasBuildRecord

from tests.fuzz_support import deterministic_entropy


def _worlds(seeds):
    for seed in seeds:
        config = SystemConfig()
        config.STAR_TYPE = "G2V"
        config.PLANETS = True
        config.HABITABLE_WORLD = True
        with deterministic_entropy(seed):
            system = StarSystem(system_config=config)
        for planet in system.primary.orbiters:
            if planet.body_type != "g" and planet.body_type != "a":
                yield planet


OXYGENIC_WORLDS_WANTED = 1
"""int: How many worlds whose oxygenic life built oxygen into the air the sample must hold for the tests that read them. TEST.664: it was 3 worlds of oxygenic life that could, and a sample of three took 600 s on
4 vCPUs (a G2V system with a request for a habitable world costs 8 to 18 s and about one in 25 holds such a world); one that holds the oxygen it built shows the rise and the air it left."""

FIRST_SEEDS = 4
"""int: The seeds always drawn; more follow until `OXYGENIC_WORLDS_WANTED` worlds hold oxygen their life built."""

LAST_SEED = 200
"""int: The seed after which the sample stops growing (the tests then fail on the missing oxygenic worlds)."""

DECISIONS = {}
"""dict: `{id(world): (rise_gyr, took_oxygen)}` as the generator decided it: the age the oxygen of the world's classes rises (`life_air.oxygen_state`, `None` when it never does) and whether the air took
oxygen at that call (`generation.life._build_oxygen`). The last call for a world is the one its stored air follows."""


def _makes_oxygen(world):
    """Whether the world has oxygenic life whose oxygen the generator put in the air (`DECISIONS`): a request for a habitable world only raises the odds (GEN.1130), so a sample of them holds worlds that cannot, and the tests
    read the ones that can."""
    return bool(world.life_class_id and evolution.releases_oxygen(world.life_class_id)) and DECISIONS.get(id(world), (None, False))[1]


@pytest.fixture(scope="module")
def worlds():
    patch = pytest.MonkeyPatch()
    real = life._build_oxygen

    def recording(planet, living):
        rise, _target = life_air.oxygen_state(planet, living)
        took = real(planet, living)
        DECISIONS[id(planet)] = (rise, took)
        return took

    patch.setattr(life, "_build_oxygen", recording)
    try:
        held = list(_worlds(range(0, FIRST_SEEDS)))
        seed = FIRST_SEEDS
        while seed < LAST_SEED and sum(1 for w in held if _makes_oxygen(w) and atmosphere.partial_kpa(w, "o2") > 1.0) < OXYGENIC_WORLDS_WANTED:
            held += list(_worlds([seed]))
            seed += 1
    finally:
        patch.undo()
    return held


def test_earth_numbers_balance_at_the_oxygen_of_earths_air():
    assert bo.EARTH_SURPLUS_MOL_YR == pytest.approx(bo.EARTH_BURIAL_MOL_YR - bo.EARTH_REDUCTANT_MOL_YR)
    assert bo.balance_pa(bo.EARTH_SURPLUS_MOL_YR, bo.EARTH_AREA_M2) == pytest.approx(bo.EARTH_O2_PA)
    # GEN.1463: the store is the surplus summed over the 0.714 Gyr after the biomarkers (2.7 Ga) with the reductant at 2.2 times its present value falling to 1.9 times (the model's heat
    # history of an Earth-mass body, whose heat now is 1.07 of the model's Earth twin, `EARTH_HEAT_W`, GEN.1762), so the delay at today's reductant is 0.3 to 1 Gyr of the published bracket and shorter than it was when R was held at today's value
    now_delay = bo.EARTH_STORE_MOL / (bo.EARTH_BURIAL_MOL_YR - bo.EARTH_REDUCTANT_MOL_YR) / 1e9
    then_delay = bo.EARTH_STORE_MOL / (bo.EARTH_BURIAL_MOL_YR - 2.2 * 1.07 * bo.EARTH_REDUCTANT_MOL_YR) / 1e9
    assert 0.3 < now_delay < 1.0
    assert then_delay == pytest.approx(0.714, abs=0.12)


def test_the_earth_twins_heat_is_the_one_reference_of_the_reductant_flux():
    # GEN.1762: R is Earth's times the heat over the model's Earth twin's (`surface_pressure.HEAT_FLUX_EARTH_W_M2`, row AM33), not over the measured 44 TW: no fourth Earth heat constant
    from planetgen.physics import surface_pressure
    assert bo.EARTH_HEAT_W == pytest.approx(surface_pressure.HEAT_FLUX_EARTH_W_M2 * bo.EARTH_AREA_M2)
    twin = SimpleNamespace(internal_heat_flux_w_m2=surface_pressure.HEAT_FLUX_EARTH_W_M2, tidal_flux_w_m2=0.0, mantle_delta_iw=bo.EARTH_MANTLE_DELTA_IW)
    assert bo.reductant_flux(twin, bo.EARTH_AREA_M2) == pytest.approx(bo.EARTH_REDUCTANT_MOL_YR, rel=1e-6)


def test_a_more_reduced_mantle_puts_out_more_reductants_inside_the_range():
    assert bo.redox_factor(None) == 1.0
    assert bo.redox_factor(bo.EARTH_MANTLE_DELTA_IW) == pytest.approx(1.0)
    assert bo.redox_factor(bo.EARTH_MANTLE_DELTA_IW - 1.0) == pytest.approx(10 ** bo.REDOX_DECADE_PER_UNIT)
    low, high = bo.REDOX_FACTOR_RANGE
    assert bo.redox_factor(-50.0) == high and bo.redox_factor(50.0) == low


def test_the_sea_makes_nothing_outside_its_liquid_range_and_most_near_the_reference():
    cold, _, _, hot = bo.OCEAN_SPAN_K
    assert bo.temperature_factor(None) == 0.0
    assert bo.temperature_factor(cold) == 0.0 and bo.temperature_factor(hot) == 0.0
    assert bo.temperature_factor(bo.REFERENCE_TEMPERATURE_K) == pytest.approx(1.0)
    assert 0.0 < bo.temperature_factor(295.0)


def test_burning_takes_the_oxygen_the_reduced_gases_want_and_leaves_their_oxides():
    moles = {"N2": 10.0, "CH4": 1.0, "H2": 2.0, "CO": 1.0, "O2": 0.5}
    burnt, taken = bo.burn(moles)
    assert taken == pytest.approx(1.0 * 2.0 + 2.0 * 0.5 + 1.0 * 0.5)
    assert set(burnt) == {"N2", "CO2", "O2"} and burnt["CO2"] == pytest.approx(2.0) and burnt["O2"] == 0.5


class _Body(HasBuildRecord):
    """A bare body for the fire limit: Earth's radius and gravity unless given."""

    def __init__(self, gravity=1.0, radius=6371.0):
        self.gravity, self.radius = gravity, radius


def _fire_limit_state(body, moles):
    limit = bo._fire_limit_mol(body, moles)
    air = bo.partials_pa(body, {**moles, "O2": limit})
    return limit, air["O2"], air["O2"] / sum(air.values())


def test_the_fire_limit_is_a_pressure_of_oxygen_on_a_thick_air():
    from planetgen.physics import mixture_oxygen
    body = _Body()
    column = 1.0e6 / (9.80665 * 0.028) * bo.area_m2(body)       # about 10 bar of nitrogen over the surface, mol
    _, pascal, share = _fire_limit_state(body, {"N2": column})
    assert pascal == pytest.approx(mixture_oxygen.BIOTIC_O2_PRESSURE_MAX_PA, rel=1e-6)
    assert share < 0.05                                                 # a thick air holds 35 kPa as a small share


def test_a_thin_air_may_hold_a_larger_share_than_35_percent():
    from planetgen.physics import mixture_oxygen
    body = _Body()
    for kilopascal, ceiling_first in ((1.0, True), (14.0, False), (50.0, False)):
        column = kilopascal * 1.0e3 / (9.80665 * 0.028) * bo.area_m2(body)         # nitrogen over the surface, mol
        _, pascal, share = _fire_limit_state(body, {"N2": column})
        if ceiling_first:                                  # 1 kPa of nitrogen: the 95 percent ceiling is reached before the pressure cap
            assert share == pytest.approx(mixture_oxygen.ABIOTIC_O2_MAX, rel=1e-6)
            assert pascal < mixture_oxygen.BIOTIC_O2_PRESSURE_MAX_PA
        else:
            assert pascal == pytest.approx(mixture_oxygen.BIOTIC_O2_PRESSURE_MAX_PA, rel=1e-6)
            assert 0.35 < share < mixture_oxygen.ABIOTIC_O2_MAX
    assert _fire_limit_state(body, {"N2": 14.0e3 / (9.80665 * 0.028) * bo.area_m2(body)})[2] > _fire_limit_state(
        body, {"N2": 50.0e3 / (9.80665 * 0.028) * bo.area_m2(body)})[2]            # the thinner air holds the larger share


def _air_after_apply(monkeypatch, partials, cap, target_mol):
    """The air `apply` stores on a bare body holding `partials` (Pa) whose retention regime keeps at most `cap` Pa (`None` for no cap)."""
    stored = {}
    monkeypatch.setattr(bo, "store_air", lambda body, air: stored.update(air))
    body = _Body()
    setattr(body, atmosphere.GAS_FIELD, dict(partials))
    body.build.retention_cap_pa = cap
    return body, stored, bo.apply(body, target_mol)


def test_the_oxygen_goes_in_under_the_pressure_the_retention_regime_keeps(monkeypatch):
    # GEN.1340: a moderate-regime air (10 kPa cap) of nitrogen took 22 to 35 kPa of oxygen on top, 23 to 45 kPa of air that was 75 to 95 percent oxygen
    target = 40.0e3 / (9.80665 * 0.032) * bo.area_m2(_Body())            # the mol of 40 kPa of oxygen, far more than the air has room for
    _body, free, took_free = _air_after_apply(monkeypatch, {"N2": 10.0e3}, None, target)
    assert took_free and sum(free.values()) > 20.0e3                        # no cap known: the old behaviour, the oxygen piles on
    _body, held, took = _air_after_apply(monkeypatch, {"N2": 10.0e3}, 10.0e3, target)
    assert took and sum(held.values()) == pytest.approx(10.0e3, rel=1e-9)   # the regime's cap, the oxygen and nitrogen shares kept
    assert held["O2"] / held["N2"] == pytest.approx(free["O2"] / free["N2"], rel=1e-9)
    assert held["O2"] < 10.0e3


def test_an_air_under_its_cap_is_not_touched_by_it(monkeypatch):
    target = 5.0e3 / (9.80665 * 0.032) * bo.area_m2(_Body())
    _body, free, _ = _air_after_apply(monkeypatch, {"N2": 80.0e3}, None, target)
    _body, held, _ = _air_after_apply(monkeypatch, {"N2": 80.0e3}, 1.0e6, target)
    assert held == pytest.approx(free)


def test_the_fire_limit_of_an_air_with_nothing_else_is_zero():
    assert bo._fire_limit_mol(_Body(), {"O2": 5.0}) == 0.0


def test_the_oxygen_stands_at_the_plateau_until_the_reductant_sink_is_the_second_rise_share_of_the_source(monkeypatch):
    """GEN.1707: the first rise holds `PLATEAU_PA`, never more than the balance; the second, once R is under S over `SECOND_RISE_RATIO`, holds the balance."""
    body = _Body()
    column = 1.0e5 / (9.80665 * 0.028) * bo.area_m2(body)       # about 1 bar of nitrogen, mol
    monkeypatch.setattr(bo, "air_moles", lambda b: {"N2": column})
    balance = bo._fire_limit_mol(body, {"N2": column})
    over, under = 10.0 * 1.1 / bo.SECOND_RISE_RATIO, 10.0 * 0.9 / bo.SECOND_RISE_RATIO
    plateau = bo.stage_target_mol(body, bo.Profile(10.0, over, 1.0, balance, 2.0e4, 1.0))        # R / S just over 1 / SECOND_RISE_RATIO (0.44 at 2.5)
    assert bo.partials_pa(body, {"N2": column, "O2": plateau})["O2"] == pytest.approx(bo.PLATEAU_PA, rel=1e-6)
    assert bo.stage_target_mol(body, bo.Profile(10.0, under, 1.0, balance, 2.0e4, 1.0)) == pytest.approx(balance)        # R / S just under it (0.36 at 2.5)
    assert bo.stage_target_mol(body, bo.Profile(10.0, over, 1.0, 0.5 * plateau, 5.0e2, 1.0)) == pytest.approx(0.5 * plateau)       # a balance under the plateau stays under it
    assert bo.stage_target_mol(body, bo.NONE) == 0.0


def test_the_oxygen_rises_after_the_delay_and_not_before(monkeypatch):
    monkeypatch.setattr(bo, "profile_of", lambda body, share=1.0, extra_store_mol=0.0, producers=None: bo.Profile(2.0 * (share if producers is None else sum(one for one, _ in producers)), 1.0, 4.0e9 + extra_store_mol, 3.0, 2.0e4, 4.0))
    assert bo.rise_age_gyr(None, [(0.5, 1.0)]) == pytest.approx(4.5)
    assert bo.rise_age_gyr(None, []) is None


def test_a_world_without_a_sunlit_sea_makes_oxygen_only_from_a_refuge_and_a_small_one(worlds):
    seen = 0
    for world in worlds:
        if getattr(world, "hydrosphere", None) not in bo.LIVING_HYDROSPHERES:
            source = bo.productivity(world, 5.1e14)
            assert source == bo.refuge_productivity(world, 5.1e14)          # GEN.1723: a seep, a melt or a spring is a refuge, and the only source such a world has
            assert source <= 0.15 * bo.EARTH_BURIAL_MOL_YR * 5.1e14 / bo.EARTH_AREA_M2            # a tenth of an ocean's at the most (the cover cap, 0.1 over 0.71 of the surface): under Earth's reductant flux of 0.3, so a refuge never carries a world alone
            seen += 1
    assert seen > 3


def test_only_oxygenic_life_holds_oxygen_it_made_and_only_in_a_sunlit_sea(worlds):
    seen = 0
    for world in worlds:
        if not world.life_class_id:
            continue
        o2_kpa = atmosphere.partial_kpa(world, "o2")
        if o2_kpa > 0.2 and not evolution.releases_oxygen(world.life_class_id):
            # an abiotic oxygen air is allowed, but an oxygenic world is the only one that grows its own
            assert world.life_age_complex_cells_gyr is not None
        if evolution.releases_oxygen(world.life_class_id):
            # TEST.740: the oxygen rise burns away the methane and the other reduced gases of the air and can cool the world until its sea freezes over (Earth's own went into the Huronian
            # glaciation after its rise); the life was in a sunlit sea when it made the oxygen, so a world that ends under ice may still hold oxygenic life
            # GEN.1723: or in a refuge, where light and a seep, a melt or a spring give the life a place
            assert (world.hydrosphere in bo.LIVING_HYDROSPHERES + ("ice-covered ocean",)
                    or surface_refuge.refuge_of(habitability_world.values_from_body(world)).hours > 0.0), (world.name, world.hydrosphere)
            seen += 1
    assert seen >= 1


def test_the_stored_air_stays_one_air_after_the_oxygen_goes_in(worlds):
    for world in worlds:
        if world.life_class_id and evolution.releases_oxygen(world.life_class_id) and atmosphere.partial_kpa(world, "o2") > 1.0:
            partials = atmosphere.gas_partials_pa(world)
            assert sum(partials.values()) == pytest.approx(world.atmospheric_pressure, rel=2e-3), world.name
            assert not (set(partials) & set(bo.REDUCED_GASES)) or partials["O2"] < 1e-3 * sum(partials.values())
            assert all(gases.gas(f) for f in partials)
            return
    pytest.fail("no oxygen made in these seeds")


def test_an_oxygenic_class_eats_light():
    oxygenic = [row for row in life_classes.CLASSES if row.releases_oxygen]
    assert oxygenic
    for row in oxygenic:
        assert row.light and row.metabolism == "oxygenic", row.id


def test_an_oxygenic_world_past_its_rise_holds_oxygen_and_one_before_it_holds_none(worlds):
    """GEN.873, GEN.1213: the air follows the age the oxygen of all the world's classes rises (`life_air.oxygen_state`): a world whose star is older than the rise holds the oxygen, one whose
    oxygen never rises, or rises after its star's age, holds what its air had before (none made by life). TEST.664: the test compared the star's age less the photosynthesis age with the delay of
    the headline class alone (`biogenic_oxygen.profile_of(world)`), which GEN.1213 replaced: the rise also counts the methane the earlier classes made (it takes oxygen to burn) and the producers' shares,
    so four of twelve sampled worlds disagreed with it in both directions while each one's air agreed with the rise the generator decided."""
    past = before = 0
    for world in worlds:
        if not (world.life_class_id and evolution.releases_oxygen(world.life_class_id)) or id(world) not in DECISIONS:
            continue
        rise, took = DECISIONS[id(world)]
        o2 = atmosphere.partial_kpa(world, "o2")
        if rise is not None and rise <= world.star.age:
            assert took and o2 > 0.5, (world.name, o2, rise, world.star.age)
            past += 1
        else:
            assert not took and o2 < 0.2, (world.name, o2, rise, world.star.age)
            before += 1
    assert past + before >= 1


class _Sink:
    """A carbon sink that holds more CO2 the colder the surface (the weathering rate falls with the temperature): 0.001 bar at 300 K, doubling every 10 K colder."""

    supply_bar = 1.0
    solved_bar = 0.001
    solved_temperature_k = 300.0

    @staticmethod
    def kept_at(temperature_k, burial=0.0):
        return 0.001 * 2.0 ** ((300.0 - temperature_k) / 10.0)


def _fake_air(monkeypatch, body, partials, greenhouse_k_per_kpa=None):
    """Patches the air reads and the store of `bo` to a body that keeps its partials in `body.air` and has a temperature that falls by `greenhouse_k_per_kpa` per kPa of CO2 less than 1 kPa."""
    monkeypatch.setattr(atmosphere, "gas_partials_pa", lambda b: dict(b.air))

    def store(b, air):
        b.air = dict(air)
        if greenhouse_k_per_kpa is not None:
            b.surface_temperature = 280.0 + greenhouse_k_per_kpa * air.get("CO2", 0.0) / 1000.0
    monkeypatch.setattr(bo, "store_air", store)


def test_a_world_with_no_carbon_sink_is_left_as_it_is(monkeypatch):
    body = SimpleNamespace(air={"N2": 80000.0, "O2": 20000.0, "CO2": 100.0}, surface_temperature=285.0, build=BuildRecord(co2_sink=None))
    _fake_air(monkeypatch, body, body.air)
    assert bo.rebalance_co2(body) is False and body.air["CO2"] == 100.0


def test_a_sink_that_asks_no_change_gives_the_body_back_as_it_was(monkeypatch):
    """GEN.1853: the trials store the air again at each try, and a store that solves the warming a little differently each time left the body a little off the air it was
    given while the answer said "no change" (so what read the air, the doses, was not made again and was stale, TEST.830). A no-change answer gives every field back."""
    body = SimpleNamespace(air={"N2": 80000.0, "O2": 20000.0, "CO2": 100.0}, surface_temperature=300.0, greenhouse_factor=0.5, build=BuildRecord(co2_sink=_Sink()))
    monkeypatch.setattr(atmosphere, "gas_partials_pa", lambda b: dict(b.air))

    def store(b, air):
        b.air = dict(air)
        b.surface_temperature = 300.0 + 1.0e-4 * len(b.air) + 1.0e-6 * air.get("CO2", 0.0)       # the re-solved air ends a little apart each time
        b.extra_field = True
    monkeypatch.setattr(bo, "store_air", store)
    before = dict(vars(body))
    assert bo.rebalance_co2(body) is False
    assert vars(body) == before


def test_the_co2_follows_the_sink_to_the_temperature_the_oxygen_rise_left(monkeypatch):
    """The air was solved at 300 K with 100 Pa of CO2; the rise left it at 280 K, where the sink holds four times as much. With no greenhouse from the CO2 the
    fixed point is the sink's answer at 280 K: 100 + (400 - 100) Pa."""
    body = SimpleNamespace(air={"N2": 80000.0, "O2": 20000.0, "CO2": 100.0}, surface_temperature=280.0, build=BuildRecord(co2_sink=_Sink()))
    _fake_air(monkeypatch, body, body.air)
    assert bo.rebalance_co2(body) is True
    expected = 100.0 + 300.0 * bo._column_to_partial({"N2": 80000.0, "O2": 20000.0, "CO2": 400.0})      # GEN.2031: the sink's change is a weight of column; the CO2's partial pressure is M / 44 of it
    assert 0.6 < bo._column_to_partial({"N2": 80000.0, "O2": 20000.0, "CO2": 400.0}) < 0.7
    assert body.air["CO2"] == pytest.approx(expected, rel=0.03)
    assert body.air["N2"] == 80000.0 and body.air["O2"] == 20000.0


def test_the_sinks_change_reaches_a_carbon_dioxide_air_whole_and_a_nitrogen_air_by_the_ratio_of_molar_masses():
    """GEN.2031: a column's weight is `n g M`, its CO2's partial pressure `n g M_mean`: 1 in an air of CO2 alone, M / 44 (0.65) in nitrogen air."""
    assert bo._column_to_partial({"CO2": 1000.0}) == pytest.approx(1.0)
    assert bo._column_to_partial({"N2": 100000.0, "CO2": 1.0}) == pytest.approx(28.0134 / 44.0095, rel=1e-3)
    assert bo._column_to_partial({}) == 1.0


def test_the_co2_and_the_temperature_settle_against_each_other(monkeypatch):
    """With a greenhouse (20 K per kPa of CO2) the warmer air holds less: the pair settles where the CO2 is what the sink holds at the temperature that CO2 gives."""
    body = SimpleNamespace(air={"N2": 80000.0, "O2": 20000.0, "CO2": 100.0}, surface_temperature=280.0, build=BuildRecord(co2_sink=_Sink()))
    _fake_air(monkeypatch, body, body.air, greenhouse_k_per_kpa=20.0)
    bo.rebalance_co2(body)
    held = (_Sink.kept_at(body.surface_temperature) * 1.0e5 - _Sink.solved_bar * 1.0e5) * bo._column_to_partial(body.air) + 100.0
    assert body.air["CO2"] == pytest.approx(held, rel=0.1)
    assert body.air["CO2"] > 100.0


def test_a_warmer_air_drives_the_co2_down_to_nothing_not_below(monkeypatch):
    body = SimpleNamespace(air={"N2": 80000.0, "O2": 20000.0, "CO2": 100.0}, surface_temperature=340.0, build=BuildRecord(co2_sink=_Sink()))
    _fake_air(monkeypatch, body, body.air)
    bo.rebalance_co2(body)
    assert 0.0 <= body.air.get("CO2", 0.0) < 100.0


def test_the_sink_of_a_generated_world_gives_the_pressure_it_solved_at_the_temperature_it_solved_at(worlds):
    sinks = [planet.build.co2_sink for planet in worlds if planet.build.co2_sink is not None]
    assert sinks, "no generated world kept a carbon sink"
    for sink in sinks:
        assert sink.kept_at(sink.solved_temperature_k) == pytest.approx(sink.solved_bar, rel=1e-9)


def test_the_carbon_dioxide_takes_only_the_room_the_retention_cap_leaves(monkeypatch):
    """A 10 kPa cap on an air of 6.5 kPa of oxygen and nitrogen: the sink asks for far more CO2, but the oxygen is not squeezed out; the CO2 stops at the cap."""
    body = SimpleNamespace(air={"N2": 1000.0, "O2": 6500.0, "CO2": 100.0}, surface_temperature=250.0, build=BuildRecord(co2_sink=_Sink(), retention_cap_pa=10000.0), )
    _fake_air(monkeypatch, body, body.air)
    bo.rebalance_co2(body)
    assert body.air["O2"] == 6500.0 and body.air["N2"] == 1000.0
    assert sum(body.air.values()) <= 10000.0 + 1e-9
    assert body.air["CO2"] > 100.0


# --- GEN.1564: the air the life makes is frozen out again at the temperature it leaves ------------------------------------------------------------------------------


def _cold_body():
    import types
    return types.SimpleNamespace(radius=6371.0, gravity=1.0)


def test_a_gas_standing_over_its_saturation_pressure_at_the_new_temperature_condenses():
    from planetgen.physics import saturation
    body = _cold_body()
    air = {"N2": 8.0e4, "NH3": 9.0e4, "CH4": 1.0e4}
    frozen = bo.freeze_out_at(body, air, 170.0)
    assert frozen["NH3"] < air["NH3"] and frozen["NH3"] <= saturation.pressure_pa("NH3", 170.0) * 1.001
    assert frozen["N2"] == pytest.approx(air["N2"], rel=0.5) and set(frozen) <= set(air)
    warm = bo.freeze_out_at(body, air, 300.0)
    assert warm["NH3"] == pytest.approx(air["NH3"], rel=1e-6)       # at 300 K ammonia holds 1 MPa: nothing condenses


def test_air_with_no_gas_over_its_saturation_pressure_is_left_as_it_is():
    body = _cold_body()
    air = {"N2": 7.8e4, "O2": 2.1e4, "CO2": 40.0}
    frozen = bo.freeze_out_at(body, air, 288.0)
    for formula, pascal in air.items():
        assert frozen[formula] == pytest.approx(pascal, rel=1e-6)


def _lit_sea_world(temperature_k, luminosity_w=None):
    """A sea world of Earth's size and warmth under a star of `temperature_k` that gives Earth's bolometric flux at one AU (so only the colour differs)."""
    star = SimpleNamespace(luminosity=luminosity_w or constants.SOLAR_LUMINOSITY, temperature=temperature_k)
    return SimpleNamespace(star=star, distance=1.0, hydrosphere="surface ocean", ocean_fraction=0.71, surface_temperature=288.0, radius=6371.0, gravity=1.0, build=BuildRecord())


def test_each_oxygenic_class_eats_the_light_of_its_own_band_and_the_sun_gives_class_1a_earths_own():
    """GEN.1744: `active_light_ratio` of class 1a is 1 under the Sun; 1b (blue, 300 to 500 nm) and 1c (far red, 700 to 800 nm at 0.8) count their own band and efficiency."""
    from planetgen.physics import life_classes, stellar_spectrum
    rows = {row.id: row for row in life_classes.CLASSES if row.id in ("1a", "1b", "1c")}
    sun = _lit_sea_world(constants.SOLAR_TEMPERATURE_K)
    assert bo.active_light_ratio(sun) == pytest.approx(1.0, rel=1e-6) == pytest.approx(bo.active_light_ratio(sun, bo.band_of(rows["1a"])), rel=1e-6)
    for name in ("1b", "1c"):
        band = bo.band_of(rows[name])
        assert (band.nm, band.efficiency) == (tuple(rows[name].energy["band_nm"]), rows[name].energy["efficiency"])
        expected = (float(stellar_spectrum.blackbody_fraction(*band.nm, constants.SOLAR_TEMPERATURE_K)) * band.efficiency
                    / float(stellar_spectrum.blackbody_fraction(*bo.PAR_NM, constants.SOLAR_TEMPERATURE_K)))
        assert bo.active_light_ratio(sun, band) == pytest.approx(expected, rel=1e-6)
    blue, red = bo.band_of(rows["1b"]), bo.band_of(rows["1c"])
    hot, cool = _lit_sea_world(9500.0), _lit_sea_world(3200.0)
    assert bo.active_light_ratio(hot, blue) > bo.active_light_ratio(hot, red)         # a hot star is rich in blue light, a cool one in the far red
    assert bo.active_light_ratio(cool, red) > bo.active_light_ratio(cool, blue)
    assert bo.active_light_ratio(cool, red) / bo.active_light_ratio(sun, red) > 3.0 * bo.active_light_ratio(cool, blue) / bo.active_light_ratio(sun, blue)


def test_a_class_makes_oxygen_in_proportion_to_the_light_of_its_band_and_the_classes_add_by_their_shares():
    area = bo.EARTH_AREA_M2
    cool = _lit_sea_world(3200.0)
    blue, red = bo.Band((300.0, 500.0), 1.0), bo.Band((700.0, 800.0), 0.8)
    assert bo.productivity(cool, area) == bo.productivity(cool, area, bo.PAR_BAND)
    assert bo.productivity(cool, area, red) > bo.productivity(cool, area, blue)
    mixed = bo.source_of(cool, area, [(0.25, blue), (0.5, red)])
    assert mixed == pytest.approx(0.25 * bo.productivity(cool, area, blue) + 0.5 * bo.productivity(cool, area, red))
    assert bo.source_of(cool, area, [(0.7, bo.PAR_BAND)]) == pytest.approx(0.7 * bo.productivity(cool, area))


def test_the_oxygen_rise_counts_each_classs_source_in_its_own_band(monkeypatch):
    """GEN.1744: a class that eats light the star hardly gives carries a smaller source, so the store fills later."""
    blue, red = bo.Band((300.0, 500.0), 1.0), bo.Band((700.0, 800.0), 0.8)
    scale = {bo.PAR_BAND: 2.0, blue: 0.5, red: 4.0}

    def profile(body, share=1.0, extra_store_mol=0.0, producers=None):
        source = sum(one * scale[band] for one, band in (producers if producers is not None else [(share, bo.PAR_BAND)]))
        return bo.Profile(source, 1.0, 4.0e9 + extra_store_mol, 3.0, 2.0e4, 4.0)

    monkeypatch.setattr(bo, "profile_of", profile)
    monkeypatch.setattr(bo, "reductant_history_factor", lambda body, age_gyr: 1.0)
    assert bo.rise_age_gyr(None, [(0.0, 1.0)]) == pytest.approx(4.0)                  # class 1a's band: S 2, R 1, a store of 4 Gyr of surplus 1
    assert bo.rise_age_gyr(None, [(0.0, 1.0, red)]) == pytest.approx(4.0 / 3.0)       # S 4: a surplus of 3
    assert bo.rise_age_gyr(None, [(0.0, 1.0, blue)]) is None                          # S 0.5 under R 1: never
    assert bo.rise_age_gyr(None, [(0.0, 0.5, red), (2.0, 0.5, blue)]) == pytest.approx(3.6)   # S 2 from the start (a surplus of 1 for 2 Gyr, half the store); the blue class then adds 0.25: the rest fills in 2 / 1.25 Gyr


def test_the_balance_pressure_goes_with_the_surplus_per_area_to_the_power_one_over_the_exponent_and_not_with_the_gravity():
    """GEN.1733: weathering follows the oxygen's partial pressure, so a world's balance depends on its surplus per area and not on how heavy it is."""
    exponent, earth = bo.OXIDATIVE_WEATHERING_EXPONENT, bo.EARTH_SURPLUS_MOL_YR
    assert bo.balance_pa(0.0, bo.EARTH_AREA_M2) == 0.0 and bo.balance_pa(-1.0, bo.EARTH_AREA_M2) == 0.0
    assert bo.balance_pa(0.7 * earth, bo.EARTH_AREA_M2) == pytest.approx(bo.EARTH_O2_PA * 0.7 ** (1.0 / exponent))
    assert bo.balance_pa(4.0 * earth, 4.0 * bo.EARTH_AREA_M2) == pytest.approx(bo.EARTH_O2_PA)          # a larger world with the same surplus per area: the same pressure
    low, high = bo.OXIDATIVE_WEATHERING_EXPONENT_RANGE
    assert low <= exponent <= high


def test_a_heavy_world_with_earths_balance_holds_the_same_oxygen_pressure_and_not_a_pressure_that_goes_with_its_gravity(monkeypatch):
    """The mole form of the sink gave 1.5 times the pressure at 1.5 g (GEN.1733 measured 46 of 64 oxygen-making worlds pinned at the fire limit, all but 4 of them over 1.2 g)."""
    surplus_per_area = 0.8 * bo.EARTH_SURPLUS_MOL_YR / bo.EARTH_AREA_M2
    pressures = []
    for gravity in (0.6, 1.0, 1.5, 2.5):
        body = _Body(gravity=gravity)
        area = bo.area_m2(body)
        monkeypatch.setattr(bo, "productivity", lambda b, a, band=None, s=surplus_per_area: s * a + 0.0)
        monkeypatch.setattr(bo, "reductant_flux", lambda b, a: 0.0)
        monkeypatch.setattr(bo, "air_moles", lambda b, a=area, g=gravity: {"N2": 1.0e5 * a / (g * 9.80665 * 0.028)})
        pressures.append(bo.profile_of(body).steady_pa)
    assert pressures[1] == pytest.approx(bo.EARTH_O2_PA * 0.8 ** (1.0 / bo.OXIDATIVE_WEATHERING_EXPONENT), rel=0.05)
    assert all(pressure == pytest.approx(pressures[1], rel=0.06) for pressure in pressures), pressures


def test_a_mat_exports_nothing_in_a_day_under_twelve_hours_and_earths_share_at_twenty_four():
    """GEN.2103: the study's points (no net oxygen under 12 h, 2 and 3 times the 16 h export at 21 and 24 h), linear between, capped at Earth's 24 h; no solar day means the cap."""
    assert bo.day_export_factor(8.0) == 0.0 and bo.day_export_factor(12.0) == 0.0
    assert bo.day_export_factor(16.0) == pytest.approx(1.0 / 3.0)
    assert bo.day_export_factor(21.0) == pytest.approx(2.0 / 3.0)
    assert bo.day_export_factor(24.0) == 1.0 and bo.day_export_factor(40.0) == 1.0 and bo.day_export_factor(None) == 1.0
    assert bo.day_export_factor(14.0) == pytest.approx(1.0 / 6.0)
    assert 0.0 < bo.day_export_factor(18.5) < bo.day_export_factor(22.5) < 1.0
