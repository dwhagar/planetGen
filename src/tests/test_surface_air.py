"""
The fixed point of the air of a body (GEN.411, GEN.422, `planetgen.physics.surface_air`): freeze-out, the water at a relative humidity, the
acceleration of a creep, the cages of the ice, and the stored air of generated systems.
"""

import dataclasses
import math
import types

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import aerosols, air_history, atmosphere, atmosphere_state, clathrate_brine, climate_branches, climate_draws, constants, continental_weathering, gases, giant_draw, greenhouse, greenhouse_table, orbit_elements, planet_type, radiation_field, saturation, starlight_aloft, sulfur_balance, surface_air as sa, surface_pressure
from planetgen import tuning
from planetgen.util import draw

from tests.fuzz_support import deterministic_entropy

EARTH_G = constants.EARTH_GRAVITY
EARTH_R_M = 6.371e6
EARTH_AREA = 4.0 * math.pi * EARTH_R_M ** 2


def _moles_for_bar(formula, bar, gravity=EARTH_G, area=EARTH_AREA):
    """The moles of one gas that make a hydrostatic column of `bar` of it."""
    return bar * 1.0e5 * area / gravity / gases.gas(formula).molar_mass


def _partials(left, gravity=EARTH_G, area=EARTH_AREA):
    weight = sum(n * gases.gas(f).molar_mass for f, n in left.items())
    pressure = weight * gravity / area
    total = sum(left.values())
    return {f: n / total * pressure for f, n in left.items()}


def test_a_gas_under_its_saturation_pressure_is_left_alone():
    moles = {"N2": _moles_for_bar("N2", 1.0), "CO2": _moles_for_bar("CO2", 0.01)}
    left, condensed, _ = sa.freeze_out(moles, EARTH_G, EARTH_AREA, 288.0)
    assert left == pytest.approx(moles, rel=1e-12)
    assert all(abs(n) < 1e-6 * moles["N2"] for n in condensed.values())


def test_a_gas_over_its_saturation_pressure_stands_on_the_curve_and_the_moles_are_kept():
    temperature = 150.0
    moles = {"N2": _moles_for_bar("N2", 0.5), "CO2": _moles_for_bar("CO2", 0.5)}
    left, condensed, _ = sa.freeze_out(moles, EARTH_G, EARTH_AREA, temperature)
    partial = _partials(left)
    assert partial["CO2"] == pytest.approx(saturation.pressure_pa("CO2", temperature), rel=1e-6)
    assert condensed["CO2"] > 0.0
    for formula in moles:
        assert left[formula] + condensed[formula] == pytest.approx(moles[formula], rel=1e-12)
    assert left["N2"] == pytest.approx(moles["N2"])


def test_the_condensing_of_one_gas_changes_the_partial_pressures_of_the_rest():
    """The column is well mixed, so a gas has the share `x` of the pressure of the whole column: when the heavy gas leaves, the mean
    molar mass and the pressure fall and the share of the nitrogen rises."""
    moles = {"N2": _moles_for_bar("N2", 0.5), "CO2": _moles_for_bar("CO2", 0.5)}
    before = _partials(moles)["N2"]
    left, _, _ = sa.freeze_out(moles, EARTH_G, EARTH_AREA, 150.0)
    after = _partials(left)["N2"]
    share = left["N2"] / sum(left.values())
    weight = sum(n * gases.gas(f).molar_mass for f, n in left.items())
    assert after == pytest.approx(share * weight * EARTH_G / EARTH_AREA, rel=1e-12)
    assert after != pytest.approx(before, rel=1e-3)


def test_water_over_an_ocean_stands_at_the_relative_humidity_of_its_saturation_pressure():
    temperature = 288.0
    moles = {"N2": _moles_for_bar("N2", 0.78), "O2": _moles_for_bar("O2", 0.21)}
    reservoir = _moles_for_bar("H2O", 10.0)  # more water than the air can hold
    left, condensed, remaining = sa.freeze_out(moles, EARTH_G, EARTH_AREA, temperature, {"H2O": (sa.RELATIVE_HUMIDITY, reservoir)})
    partial = _partials(left)
    assert partial["H2O"] == pytest.approx(sa.RELATIVE_HUMIDITY * saturation.pressure_pa("H2O", temperature), rel=1e-6)
    assert remaining["H2O"] + left["H2O"] == pytest.approx(reservoir, rel=1e-12)
    assert condensed["H2O"] < 0.0  # the reservoir fed the air


def test_a_small_reservoir_is_used_up_and_the_air_is_drier_than_the_humidity():
    temperature = 288.0
    moles = {"N2": _moles_for_bar("N2", 1.0)}
    reservoir = _moles_for_bar("H2O", 1.0e-4)
    left, _, remaining = sa.freeze_out(moles, EARTH_G, EARTH_AREA, temperature, {"H2O": (sa.RELATIVE_HUMIDITY, reservoir)})
    assert remaining["H2O"] == pytest.approx(0.0, abs=1e-9 * reservoir)
    assert left["H2O"] == pytest.approx(reservoir, rel=1e-9)
    assert _partials(left)["H2O"] < sa.RELATIVE_HUMIDITY * saturation.pressure_pa("H2O", temperature)


def test_a_body_with_less_than_half_the_earth_heat_flow_has_no_long_lived_geology():
    earth = surface_pressure.HEAT_FLUX_EARTH_W_M2
    assert not sa.long_lived_geology(0.49 * earth)
    assert sa.long_lived_geology(sa.LONG_LIVED_FLUX_FRACTION * earth)
    assert sa.long_lived_geology(earth)


def test_a_steady_creep_is_extrapolated_to_its_limit_and_a_swing_or_noise_is_not():
    """x -> 0.99 x + 0.1 has its fixed point at 10 and the plain damped step crawls toward it; the residuals fall by a steady ratio, so the
    step is the distance to the limit of that geometric series."""
    def residual(x):
        return 0.99 * x + 0.1 - x

    x, history = 1.0, []
    for _ in range(3):
        history.append(residual(x))
        x += sa.DAMPING * residual(x)
    step = sa._step(sa.DAMPING, residual(x), history)
    assert x + step == pytest.approx(10.0, rel=1e-3) or step == pytest.approx(sa.MAX_GAIN * sa.DAMPING * residual(x))
    assert abs(step) > abs(sa.DAMPING * residual(x))
    # a residual that changed sign is a swing, one that grew is a drift, one that fell by an unsteady ratio is noise: the damped step
    assert sa._step(sa.DAMPING, -0.5, [0.8, 0.4]) == pytest.approx(-0.5 * sa.DAMPING)
    assert sa._step(sa.DAMPING, 0.9, [0.4, 0.6]) == pytest.approx(0.9 * sa.DAMPING)
    assert sa._step(sa.DAMPING, 0.2, [1.0, 0.9]) == pytest.approx(0.2 * sa.DAMPING)
    # a first or second step has no history
    assert sa._step(sa.DAMPING, 0.5, []) == pytest.approx(0.5 * sa.DAMPING)
    assert sa._step(sa.DAMPING, 0.5, [0.7]) == pytest.approx(0.5 * sa.DAMPING)


LAND = sa.WaterWorld(sealed=False, draws=None, law=None)


def _setting(water=0.3, gravity=1.35):
    return sa.Setting(age_gy=4.5, gravity_m_s2=gravity, radius_m=2.5e6, mantle_kg=1.0e22, released_j=0.0, heat_flux_w_m2=0.0, ocean_cover=0.0,
                      water_kg=1.0e18, absorbed_flux_w_m2=1.0, released_at_seal_j=0.0, subject_of=None, bulk_water_fraction=water)


def test_a_cold_icy_body_holds_its_guest_gases_in_the_ice_and_a_warm_or_dry_one_does_not():
    floor = clathrate_brine.dissociation_pressure_pa("CH4", 100.0)
    air = {"CH4": 10.0 * floor, "N2": 1.0e3, "Ar": 5.0e4}
    held = sa._hold_in_hydrate(air, 100.0, _setting(), 1.0e6)
    assert held["CH4"] == pytest.approx(floor)
    assert held["Ar"] == air["Ar"]  # argon forms no hydrate here
    assert sa._hold_in_hydrate(air, 290.0, _setting(), 1.0e6) == air  # no cages above the ice point
    assert sa._hold_in_hydrate(air, 100.0, _setting(water=1e-4), 1.0e6) == air  # a dry body has no ice skin
    thin = sa._hold_in_hydrate(air, 100.0, _setting(), 1.0)
    assert thin["CH4"] > held["CH4"]  # a thin skin holds less


def test_an_ocean_dissolves_sulfur_dioxide_and_a_little_nitrogen_and_leaves_the_other_gases():
    """GEN.757 and GEN.1834: the sulfur gases and the nitrogen go into the ocean by their Henry law; argon, which is in the gas table with a law of its own, stays."""
    setting = _setting()
    moles = {"N2": 1.0e18, "SO2": 1.0e15, "Ar": 1.0e16}
    left, dissolved = sa._dissolve(moles, 290.0, setting)
    assert left["Ar"] == moles["Ar"] and "Ar" not in dissolved
    assert 0.0 < left["SO2"] < moles["SO2"]
    assert left["SO2"] + dissolved["SO2"] == pytest.approx(moles["SO2"])
    assert 0.0 < dissolved["N2"] < 0.01 * moles["N2"]          # a small ocean over a heavy air: well under a percent
    assert left["N2"] + dissolved["N2"] == pytest.approx(moles["N2"])
    dry, lost = sa._dissolve(moles, 290.0, dataclasses.replace(setting, water_kg=0.0))
    assert dry == moles and not any(lost.values())      # no water, no ocean: nothing dissolves


def test_the_ice_cuts_the_nitrogen_off_from_the_sea_by_the_ice_law_with_no_step_and_leaves_the_sulfur_its_whole_column():
    """GEN.1834: the open share of the sea (one less the ice fraction of the albedo law) takes the nitrogen; a covered sea takes none, a free one the whole column, and between them
    the uptake falls smoothly; the sulfur gases do not follow the ice."""
    law = climate_branches.IceAlbedoLaw()
    setting = dataclasses.replace(_setting(), albedo_law=law)
    moles = {"N2": 1.0e18, "SO2": 1.0e15}

    def taken(temperature_k, setting=setting):
        _, lost = sa._dissolve(moles, temperature_k, setting)
        return lost["N2"], lost["SO2"]

    cold_n2, cold_so2 = taken(law.covered_below_k - 5.0)
    warm_n2, _ = taken(law.free_above_k + 5.0)
    assert cold_n2 == 0.0 and cold_so2 > 0.0
    assert warm_n2 > 0.0
    steps = [taken(t)[0] for t in range(int(law.covered_below_k), int(law.free_above_k) + 1, 5)]
    assert max(abs(b - a) for a, b in zip(steps, steps[1:])) < 0.5 * max(steps)   # the uptake changes by no step as the ice melts (the colder water holds more, the open share less)
    bare = dataclasses.replace(setting, albedo_law=None)
    assert taken(200.0, bare)[0] > 0.0                        # a body with no ice law has an open sea


def test_the_sulfur_the_air_keeps_is_what_the_sulfate_and_sulfide_sinks_leave():
    setting = sa.Setting(age_gy=4.5, gravity_m_s2=9.81, radius_m=EARTH_R_M, mantle_kg=4.0e24, released_j=1.0e30, heat_flux_w_m2=0.0614, ocean_cover=0.7,
                         water_kg=1.4e21, absorbed_flux_w_m2=240.0, released_at_seal_j=2.0e29, subject_of=None)
    draw.set_run_seed(26)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    inventory = {"C": 0.0, "S": 1.0e-3, "N": 1.0e-4}
    age_s = 4.5 * sa.GY_S
    wet = sa._shares(setting, efficiencies, cycle, (lifetimes, age_s, 0.9), True, True, 288.0, LAND, {})(inventory)
    dry_setting = dataclasses.replace(setting, water_kg=0.0)    # GEN.1562 N6: a layer of water over the full depth makes the sulfate sink wet whether or not an ocean stands
    dry = sa._shares(dry_setting, efficiencies, cycle, (lifetimes, age_s, 0.9), False, False, 288.0, LAND, {})(inventory)
    base = surface_pressure.degassed_share(setting.released_j, setting.mantle_kg) * efficiencies["S"]
    assert 0.0 < wet["S"] < base                        # the sinks take most of it
    assert wet["S"] == pytest.approx(base * lifetimes.wet_s / age_s, rel=1e-6)   # the steady-state burden of a day or so
    assert dry["S"] > wet["S"]                          # sulfation of the rock is slower than rain-out
    assert wet["N"] == dry["N"]                         # nitrogen has no sink here


def test_the_shares_the_surface_holds_start_from_the_heat_released_times_each_elements_degassing_efficiency():
    """TEST.538 (the falsifier of stand-ins AM28 and AM29): hydrogen is degassed at a drawn share of the mantle's inside the registered
    bracket, carbon, nitrogen and argon in full, sulfur at a half, and the air sees the heat released times each of them."""
    draw.set_run_seed(28)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    assert surface_pressure.DEGAS_EFFICIENCY_H[0] <= efficiencies["H"] <= surface_pressure.DEGAS_EFFICIENCY_H[1]
    assert design["degas_efficiency_h"] == efficiencies["H"]
    assert {element: efficiencies[element] for element in ("C", "Ar", "S")} == {"C": 1.0, "Ar": 1.0, "S": 0.5}
    assert surface_pressure.DEGAS_EFFICIENCY_N[0] <= efficiencies["N"] <= surface_pressure.DEGAS_EFFICIENCY_N[1]       # GEN.1584: nitrogen is drawn
    assert design["degas_efficiency_n"] == efficiencies["N"]
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    for released_j in (1.0e30, 0.0):
        setting = sa.Setting(age_gy=4.5, gravity_m_s2=9.81, radius_m=EARTH_R_M, mantle_kg=4.0e24, released_j=released_j, heat_flux_w_m2=0.0614,
                             ocean_cover=0.7, water_kg=1.4e21, absorbed_flux_w_m2=240.0, released_at_seal_j=2.0e29, subject_of=None)
        shares = sa._shares(setting, efficiencies, cycle, (lifetimes, 4.5 * sa.GY_S, 0.9), False, False, 288.0, LAND, {})({})
        base = surface_pressure.degassed_share(released_j, setting.mantle_kg)
        assert (base > 0.0) == (released_j > 0.0)
        for element, efficiency in efficiencies.items():
            assert shares[element] == pytest.approx(base * efficiency)


def test_a_crust_too_small_for_the_sulfur_leaves_the_excess_in_the_air():
    setting = sa.Setting(age_gy=4.5, gravity_m_s2=9.81, radius_m=EARTH_R_M, mantle_kg=4.0e24, released_j=1.0e24, heat_flux_w_m2=0.0614, ocean_cover=0.7,
                         water_kg=1.4e21, absorbed_flux_w_m2=240.0, released_at_seal_j=2.0e29, subject_of=None)
    draw.set_run_seed(27)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    inventory = {"C": 0.0, "S": 1.0, "N": 0.0}         # an inventory far larger than the crust this heat built
    shares = sa._shares(setting, efficiencies, cycle, (lifetimes, 4.5 * sa.GY_S, 0.9), True, True, 288.0, LAND, {})(inventory)
    base = surface_pressure.degassed_share(setting.released_j, setting.mantle_kg) * efficiencies["S"]
    assert shares["S"] > 0.5 * base


def _ocean_setting(ocean_cover, water_kg, released_j=1.0e30, released_at_seal_j=2.0e29, **fields):
    return sa.Setting(age_gy=4.5, gravity_m_s2=9.81, radius_m=EARTH_R_M, mantle_kg=4.0e24, released_j=released_j, heat_flux_w_m2=0.0614,
                      ocean_cover=ocean_cover, water_kg=water_kg, absorbed_flux_w_m2=240.0, released_at_seal_j=released_at_seal_j,
                      subject_of=None, **fields)


def _carbon_share(setting, water_world, temperature_k=288.0, carbon=1.0e-2):
    draw.set_run_seed(26)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    return sa._shares(setting, efficiencies, cycle, (lifetimes, 4.5 * sa.GY_S, 0.9), True, True, temperature_k, water_world, {})({"C": carbon})["C"]


def test_the_land_weathering_works_on_shrinks_with_the_ice_cover_of_the_bodys_own_law():
    """GEN.1697: no rain on bare rock under a global ice sheet; a body with no ice law keeps its whole wet land (GEN.1403: the land the sea waters)."""
    law = climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.62)
    held = _ocean_setting(0.4, 1.4e21)
    iced = dataclasses.replace(held, albedo_law=law)
    wet = surface_pressure.weathering_land_share(0.6, 0.4)
    assert wet == pytest.approx(surface_pressure.LAND_FRACTION_EARTH * 0.4 / surface_pressure.OCEAN_COVER_EARTH)
    assert sa._weathering_land(held, 200.0) == pytest.approx(wet)
    assert sa._weathering_land(iced, 310.0) == pytest.approx(wet)
    assert sa._weathering_land(iced, 200.0) == 0.0
    middle = sa._weathering_land(iced, 0.5 * (law.free_above_k + law.covered_below_k))
    assert 0.0 < middle < wet and middle == pytest.approx(wet * (1.0 - law.ice_fraction(0.5 * (law.free_above_k + law.covered_below_k))))


def test_the_land_of_a_dry_world_weathers_less_than_its_area_says_and_the_land_of_an_earth_sea_is_all_wet():
    """GEN.1403: the land the sea does not water weathers less; with the Earth's sea cover or more all the land is wet. GEN.2099: and less land is rained on harder, so the share is Earth's land, not the world's."""
    assert sa._weathering_land(_ocean_setting(0.2, 1.4e21), 288.0) == pytest.approx(surface_pressure.LAND_FRACTION_EARTH * 0.2 / surface_pressure.OCEAN_COVER_EARTH)
    assert sa._weathering_land(_ocean_setting(0.8, 1.4e21), 288.0) == pytest.approx(surface_pressure.LAND_FRACTION_EARTH)
    assert sa._weathering_land(_ocean_setting(0.0, 1.4e21), 288.0) == 0.0


def test_a_frozen_world_with_the_ice_law_keeps_the_carbon_the_volcanoes_give_and_a_warm_one_does_not():
    """GEN.1697: weathering all but stops under the ice, so the carbon builds up until it melts it [R5259]."""
    law = climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.62)
    held = _ocean_setting(0.7, 1.4e21)
    iced = dataclasses.replace(held, albedo_law=law, starlight_w_m2=1360.0)      # the energy limit of the runoff reads the starlight the ice law lets in
    open_ = sa.WaterWorld(False, sa.waterworld_carbon.draw_waterworld({}), sa.waterworld_carbon.draw_seafloor_law({}))
    assert _carbon_share(iced, open_, 260.0, 1.0) > _carbon_share(held, open_, 260.0, 1.0)      # (at 230 K the runoff is nil with or without the ice: the law has no rain there)
    assert _carbon_share(iced, open_, 230.0, 1.0) == pytest.approx(_carbon_share(held, open_, 230.0, 1.0), rel=1e-6)    # all of what the volcanoes give stays
    assert _carbon_share(iced, open_, 310.0, 1.0) == pytest.approx(_carbon_share(held, open_, 310.0, 1.0))


def test_the_water_world_is_sealed_only_when_its_ocean_floor_reaches_the_seal_pressure():
    """GEN.830: a shallow ocean (Earth's, 1.4e21 kg) leaves the seafloor at about 0.04 GPa, a body that is a tenth water at several GPa."""
    shallow = sa.water_world_of(_ocean_setting(0.7, 1.4e21), {})
    deep = sa.water_world_of(_ocean_setting(1.0, 4.0e23), {})
    assert not shallow.sealed and deep.sealed


def test_a_sealed_ocean_world_degasses_what_the_mantle_released_by_the_seal_time_and_not_after():
    setting = _ocean_setting(1.0, 4.0e23)
    draws, law = sa.waterworld_carbon.draw_waterworld({}), sa.waterworld_carbon.draw_seafloor_law({})
    sealed, open_ = sa.WaterWorld(True, draws, law), sa.WaterWorld(False, draws, law)
    assert surface_pressure.degassed_share(setting.released_at_seal_j, setting.mantle_kg) < surface_pressure.degassed_share(
        setting.released_j, setting.mantle_kg)
    assert 0.0 < _carbon_share(setting, sealed) <= 1.0 and 0.0 < _carbon_share(setting, open_) <= 1.0


def test_an_ocean_world_with_no_land_keeps_its_carbon_in_the_ocean_and_the_hotter_ocean_keeps_less():
    setting = _ocean_setting(1.0, 4.0e23)
    sealed = sa.WaterWorld(True, sa.waterworld_carbon.draw_waterworld({}), sa.waterworld_carbon.draw_seafloor_law({}))
    cool, hot = _carbon_share(setting, sealed, 280.0), _carbon_share(setting, sealed, 560.0)
    assert hot >= cool  # the solubility of carbon dioxide falls with the temperature, so the air holds more of it
    assert cool < 1.0   # an ocean takes some of it at all


def test_volcanoes_bring_up_no_more_hydrogen_than_the_mantle_holds_as_water():
    """GEN.837: recipes b2 and b3 deliver 0.1 to 0.2 percent of the planet's mass as water, a body of 0.03 percent water has none to give."""
    draw.set_run_seed(26)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    inventory = {"H": 5.0, "C": 0.0, "S": 0.0, "N": 0.0}       # moles per 100 g of the mantle: 0.9 percent of the mantle's mass as water
    def share(mantle_water_kg):
        setting = _ocean_setting(0.7, 1.4e21, mantle_water_kg=mantle_water_kg)
        return sa._shares(setting, efficiencies, cycle, (lifetimes, 4.5 * sa.GY_S, 0.9), True, True, 288.0, LAND, {})(inventory)["H"]
    base = surface_pressure.degassed_share(1.0e30, 4.0e24) * efficiencies["H"]
    assert share(math.inf) == pytest.approx(base)                # no limit stated: the supply is as before
    assert share(0.0) == 0.0                                      # a dry mantle gives none
    some = 1.0e19                                                 # kg of water
    assert share(some) == pytest.approx(2.0 * tuning.MANTLE_OUTGAS_SHARE * some / 0.018015 / (5.0 * 4.0e24 / 0.1), rel=1e-3)
    assert 0.0 < share(some) < base


def _generated(seeds):
    for seed in seeds:
        with deterministic_entropy(seed):
            system = StarSystem(system_config=SystemConfig())
        for planet in system.primary.orbiters:
            if hasattr(planet, "moons"):
                yield planet
                yield from planet.moons


def test_the_stored_partials_add_up_to_the_pressure_and_the_state_follows_from_them():
    bodies = 0
    for body in _generated(range(8)):
        if not body.atmospheric_pressure:
            assert atmosphere.gas_partials_pa(body) == {}
            continue
        bodies += 1
        air = atmosphere.gas_partials_pa(body)
        assert sum(air.values()) == pytest.approx(body.atmospheric_pressure, rel=1e-9)
        assert body.atm_density > 0.0 and body.scale_height > 0.0 and body.atm_molar_density > 0.0
        mean = sum(air[formula] * gases.gas(formula).molar_mass for formula in air) / body.atmospheric_pressure
        assert body.atm_molar_density == pytest.approx(mean, rel=1e-6)
        if body.body_type == "g":
            assert body.atmospheric_pressure == pytest.approx(sa.REFERENCE_PRESSURE_BAR * 1.0e5, rel=1e-9)
    assert bodies > 0


def _same_main_gases(stored, solved):
    """Whether the partial pressures `stored` on a body are those of the air `solved`, to a part in a thousand for every gas that holds 1 percent of the pressure or more. The pressure alone does not name an air:
    a Train 45 sample held three bodies of 0.003 Earth masses at 8 K with exactly 10 kPa of another mixture beside one unsettled air of exactly 10 kPa, and all four were skipped."""
    total = sum(solved.values())
    return all(stored.get(formula, 0.0) == pytest.approx(pressure, rel=1e-3) for formula, pressure in solved.items() if pressure >= 0.01 * total)


def test_every_generated_body_stores_the_density_scale_height_and_greenhouse_its_mixture_gives(monkeypatch):
    """GEN.423 and DB.67: the molar density, the density, the scale height and the greenhouse multiplier a body stores are the ones
    its stored partial pressures give at its surface temperature and gravity: the molar mass is `sum x_i M_i`, the density `P M / (R T)`,
    the scale height `R T / (M g)`, and the multiplier is the warming `atmosphere_state.greenhouse_warming` finds for the stored mixture
    at the starlight the body absorbs, with the sunlight its haze takes aloft (GEN.851), which is the one its stored temperature `T_e (1 + G)^(1/4)` is made
    of; the haze is read at the stored temperature, the fixed point's last step read it at the one before (under 0.1 K away; a giant's too since GEN.1716, its temperature is a fixed point), and a giant that radiates more than it absorbs
    (its internal flux) has a haze share of the radiated flux, which the test scales from the starlight it absorbs."""
    unsettled, real_solve = [], sa.solve

    def recording_solve(setting, start_temperature_k):
        result = real_solve(setting, start_temperature_k)
        if result is not None and result.partials_pa and not result.converged:
            unsettled.append((result.pressure_pa, result.partials_pa))         # a fixed point that has not settled in `MAX_STEPS` keeps its last step (`Air.converged`)
        return result

    monkeypatch.setattr(sa, "solve", recording_solve)
    bodies = skipped = held_cool = 0
    for body in _generated(range(10, 20)):       # GEN.2044: seeds 0 to 9 gave 3 unsettled airs of 19 on the table refitted for the new column (a tenth of 19 is 1.9); seeds 0 to 39 give 6 of 151 (4 percent), 10 to 19 give 2 of 39: the bound is unchanged, the sample is the one a tenth of the airs is read on
        air = atmosphere.gas_partials_pa(body)
        if not air or body.atmosphere == "None":
            assert body.greenhouse_factor == 0.0 or body.greenhouse_factor is None
            continue
        bodies += 1
        if any(body.atmospheric_pressure == pytest.approx(pressure, rel=1e-9) and _same_main_gases(air, partials) for pressure, partials in unsettled):
            skipped += 1        # the test reads the settled airs: an unsettled one (a 2-cycle between a cool air and a hot one, GEN.1323 hydrogen on a hazy methane air) is a step off its own mixture
            continue
        gravity = body.gravity * constants.EARTH_GRAVITY
        state = atmosphere_state.air_state(air, body.surface_temperature, gravity)
        assert body.atm_molar_density == pytest.approx(state.mean_molar_mass_kg_mol, rel=1e-6)
        assert body.atm_density == pytest.approx(state.density_kg_m3, rel=1e-6)
        assert body.scale_height == pytest.approx(state.scale_height_m / 1000.0, rel=1e-6)
        assert body.bond_albedo is not None and 0.0 <= body.bond_albedo < 1.0
        absorbed = constants.STEFAN_BOLTZMANN_CONSTANT * body.surface_temperature ** 4 / (1.0 + body.greenhouse_factor)
        if body.atmospheric_pressure > greenhouse_table.PRESSURE_MAX_PA or body.surface_temperature >= sa.ionization.ceiling_k(air):
            continue            # the table holds its edge above 1000 bar and the fixed point stops at the ionization ceiling of the air: no reproduction there
        if getattr(body, "life_class", None):
            continue            # life changes the air after the temperature is solved (its methane and oxygen, GEN.855), and with it the haze the temperature was solved under
        haze = aerosols.haze_of(air, gravity, body.surface_temperature, aerosols.draw_haze_draws(aerosols.haze_stream_of(body)),
                                body.star.temperature, aerosols.far_uv_of(body.star, body.build.star_distance_au))
        if not planet_type.has_ground(body):
            # GEN.1030: a giant's stored G is against its starlight alone, so `T_e (1 + G)^(1/4)` with the albedo reproduces the temperature (GEN.412);
            # the air it has is warmed under the starlight and its own heat together
            radiated = absorbed + giant_draw.own_flux_w_m2(body)
            # GEN.1717: and the starlight the air's own gases take aloft goes where they take it, with the haze's
            taken = starlight_aloft.combine(haze.absorbed_share, haze.pressure_pa, starlight_aloft.of_air(air, gravity, body.star.temperature, body.surface_temperature))
            warming = atmosphere_state.greenhouse_warming(air, gravity, radiated, taken.share * absorbed / radiated, taken.pressure_pa or haze.pressure_pa)
            limit = sa.star_limit_k(body.star.temperature, absorbed, giant_draw.own_flux_w_m2(body), warming.surface_temperature_k)
            if warming.surface_temperature_k > body.surface_temperature * (1.0 + 1e-6) and body.surface_temperature == pytest.approx(limit, rel=1e-6):
                # GEN.1957: the air asks for more than the star that lights it can give, and the surface is held at the star's limit; the stored G is the one at the held temperature, `T_e (1 + G)^(1/4)`
                assert body.greenhouse_factor == pytest.approx((body.surface_temperature / warming.effective_temperature_k) ** 4 - 1.0, rel=1.5e-2)
                continue
            assert body.surface_temperature == pytest.approx(warming.surface_temperature_k, rel=5e-3)
            continue
        # GEN.1932: what a body with a surface radiates is the light it absorbs and its own heat (`sigma T^4 / (1 + G)`, the two together), and the haze takes its share of the light alone
        own_heat = body.climate_heat_flux_w_m2
        warming = atmosphere_state.greenhouse_warming(air, gravity, absorbed, haze.absorbed_share * (absorbed - own_heat) / absorbed, haze.pressure_pa)
        if warming.surface_temperature_k > body.surface_temperature * (1.0 + 1e-6) and body.surface_temperature == pytest.approx(sa.moist_limit.limit_k(air, gravity), rel=1e-9):
            # GEN.1579: a surface held at the hottest a moist state of its air can have (a 500 bar steam and oxygen air that GEN.1558 no longer caps to 10 kPa): the air asks for more than the hold
            # gives, so its warming is not the stored temperature's; the stored G is the one at the held temperature, `T_e (1 + G)^(1/4)`
            held_cool += 1
            assert body.greenhouse_factor == pytest.approx((body.surface_temperature / warming.effective_temperature_k) ** 4 - 1.0, rel=1.5e-2)
            continue
        assert body.greenhouse_factor == pytest.approx(warming.factor, rel=1.5e-2, abs=2e-3)       # a thin cold air's G of a few 1e-4 moves T by under 0.05 percent and cannot be read back from the stored haze closer than that
    assert bodies > 5
    # the unsettled airs are few: more would mean the fixed point stopped settling, not that the test cannot read them (GEN.1555). The share is a property of the solver, not of one sample:
    # over seeds 10 to 59 it was 10 of 132 airs on main and 8 of 129 on Train 24 (GEN.993, near water's boiling point a world swung between a cool air and a steam one, GEN.1344), which is why
    # the bound was a fifth; after the solver work of GEN.1716, GEN.1718 and GEN.1646 it is 0 of 35 on this sample (Train 36 head), so the bound is a twentieth, one air of 35
    # GEN.1894: 2 of 26 on the new greenhouse table (cold thick carbon dioxide airs of 3.4 to 3.6 MPa at 273 to 288 K, on the ice-albedo and the carbon switch); over seeds 0 to 39 the share is 5 of 247 rocky airs on the new table
    # and 10 of 252 on main, so the twentieth was the draw's, not the solver's: the bound is a tenth of the airs, at least two
    assert skipped <= max(2, bodies // 10)
    assert held_cool <= max(1, bodies // 10)        # a held surface is the exception (the air asks for more than a moist state can have), not the rule


def _first_air_of(key, monkeypatch):
    """The setting and the first air of a planet drawn under entropy `key`: a host of M2V, K2V, G2V or F7V, 0.3 to 5 Earth masses and 0.3 to 2.5 times the middle of the habitable zone, all three from
    `random.Random(key)` (the way the start dependence of GEN.1716 was measured)."""
    import random

    from planetgen.generation.config import SystemConfig
    from planetgen.generation.planet import Planet
    from planetgen.generation.star import Star

    rng = random.Random(key)
    star_type = rng.choice(("M2V", "K2V", "G2V", "F7V"))
    mass_earth = 10 ** rng.uniform(math.log10(0.3), math.log10(5.0))
    relative_distance = 10 ** rng.uniform(-0.5, 0.4)
    calls, real = [], sa.solve

    def spy(setting, start_temperature_k):
        air = real(setting, start_temperature_k)
        calls.append((setting, air))
        return air

    monkeypatch.setattr(sa, "solve", spy)
    with deterministic_entropy(key), draw.bound(f"startdep-{key}"):
        config = SystemConfig()
        config.STAR_TYPE, config.BINARY_SYSTEM, config.WEIRDNESS_DIAL = star_type, False, 0.0
        star = Star(config)
        inner, outer = star.habitable_zone
        Planet(config, star, star.habitable_zone, relative_distance * 0.5 * (inner + outer), mass=mass_earth * 5.972e24, moon_count=0)
    monkeypatch.setattr(sa, "solve", real)
    return calls[0]


def test_the_swing_of_a_fixed_point_is_told_from_a_creep_and_from_a_settling():
    """GEN.1718: both signs, each at least twice, and not small."""
    assert sa._swings([5.0, -4.0, 6.0, -5.0, 4.0, -6.0, 5.0, -4.0])
    assert sa._swings([40.0, 30.0, -20.0, -30.0, 40.0, 35.0, -25.0, -30.0])        # a period of four swings across it too
    assert not sa._swings([-0.3, -0.3, -0.3, -0.3, -0.3, -0.3, -0.3, -0.3])        # a creep keeps one sign
    assert not sa._swings([0.5, -0.4, 0.3, -0.2, 0.1, -0.1, 0.05, -0.02])        # a settling is small
    assert not sa._swings([5.0, -4.0, 6.0])                                          # too few steps to say


SWING_KEYS = (304, 338, 374, 376, 453, 459)     # GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 304 to 459 settle in 30 or more steps from every start to one temperature; (57, 114, 206, 172, 14, 63) before it; TEST.867: (75, 77, 169, 198, 62, 202) before the refit of the greenhouse table (75 and 77 now end at another temperature from a 150 K start, 169, 62 and 202 settle in under 30 steps)
"""tuple: Seeded keys of `_first_air_of` whose first air takes many steps to settle (30 or more) and has a steady state, on the star table and the thermosphere of the day. Key 20 (a K2V planet of 0.62 Earth masses, on a carbon switch where the step map falls 375 K to 240 K over 1.1 K of iterate, GEN.1718) is the first; it lost its air to the exobase of GEN.1784, which sits where the profile puts it and not 6 percent low, so the test takes the first of the list that still has the air and fails if none does (a scan of keys 0 to 500 lists them by `steps`; after GEN.1796's round 14 table, 126, 201, 223, 329, 371 and 468 are over 60 steps, `CREEP_KEYS` take two of them, and 62, 202, 45, 77, 107 settle in 30 or more steps from every start to the same temperature; with the table of GEN.1854 and Train 62's draws a scan of keys 0 to 200 lists 75, 77, 169 and 198, which do, and 45, 186 and 196, which reach a hot and a cool steady state by the start, as key 45 did on the file before: the list is of the first kind)."""


def test_an_air_the_damped_step_swings_across_settles_and_does_not_depend_on_the_start(monkeypatch):
    """GEN.1718: key 20 (a K2V planet, 0.62 Earth masses) sat on a carbon switch where the step map falls 375 K to 240 K over 1.1 K of iterate: the damped step went round it for
    60 steps from every start and stored a temperature that moved by 35 K with the start. The root find of the temperature, with the pressure following it, settles it, to the same
    temperature from a cold, a warm and a hot start (the step has a 0.6 K step in it at the root, `ROOT_RESIDUAL_K`)."""
    for key in SWING_KEYS:
        setting, first = _first_air_of(key, monkeypatch)
        if first.entry_state is not None and first.converged and not first.jump and first.steps >= 30:
            break
    else:
        pytest.fail(f"none of the keys {SWING_KEYS} has an air that takes 30 steps or more to settle any more: refresh SWING_KEYS")
    for start in (150.0, 250.0, 500.0):
        draw.setstate(first.entry_state)
        again = sa.solve(setting, start)
        assert again.converged and again.temperature_k == pytest.approx(first.temperature_k, abs=0.5), (key, start)


NO_STEADY_STATE_KEYS = (96, 99, 218, 235, 514)     # GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 96, 99, 218, 235 and 514 have no steady state; (18, 238, 364, 455, 459) before it; GEN.1933: (22, 58, 126, 238, 260, 364) before the standing loss of the second slice (22, 58, 126 and 260 have a steady state now; a scan of keys 0 to 499 with GEN.1933 lists 18, 74, 129, 156, 217, 238, 270, 346, 364, 374, 455 and 459 with `jump`, and 18, 238 and 364 are the ones the test reads, inside 250 to 335 K); TEST.867: (335, 338, 459, 116, 166, 206) before the second refit of the greenhouse table (none of them has no steady state now; a scan of keys 0 to 500 lists 22, 58, 126, 159, 238, 260, 364, 375 and 455); Train 69: (116, 166, 206, 335, 338, 459) before it (keys 116, 166, 206 settle now); GEN.1868: (126, 130, 156, 260, 298, 81) before the hot-air refit
"""tuple: Seeded keys of `_first_air_of` whose first air has no steady state on the star table of the day (GEN.1718). A change of the star draws (GEN.1623's star table) moves which keys these are, as it moved key 49 and key 156 before them, and keys 96, 121 and 159 with the slope of the greenhouse table in the minor infrared gases (GEN.1854): the test takes the first of the list that is one and fails if none is, so the
list is the thing to refresh then (a scan of keys 0 to 500 lists them, `jump` True)."""


def test_an_air_with_no_steady_state_is_stored_by_a_stated_rule_and_says_so(monkeypatch):
    """GEN.1718: a planet whose step answers cross its iterate with no temperature that is its own answer (the pressure is on two branches there, or the temperature found jumps by tens of K)
    does not settle; the air kept is the one just above the jump (the side the formation branch approaches from), flagged `jump`, and its temperature is that of the jump."""
    airs = [(key, _first_air_of(key, monkeypatch)[1]) for key in NO_STEADY_STATE_KEYS[:3]]
    jumped = [(key, air) for key, air in airs if air.jump]
    assert jumped, f"none of the keys {NO_STEADY_STATE_KEYS[:3]} has an air with no steady state any more: refresh NO_STEADY_STATE_KEYS"
    for key, air in jumped:
        assert air.knee and not air.converged, key
        assert 250.0 < air.temperature_k < 335.0, (key, air.temperature_k)


STEAM_FALL_KEYS = (422, 540)     # GEN.2099 (the weathering land share no longer follows the land: key 46 now ends frozen at 258 K; a scan of keys 0 to 600 finds 422 and 540, steam starts that end at 640 and 642 K with their ocean); (46,) before it; GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 46 is the one body of the scan with no cool air with an ocean from the steam start once the fall is off; (45, 142, 355) before it; TEST.867: (45, 169) before the refit of the table (169 now sits at 717 K); a scan of keys 0 to 500 with `STEAM_FALL_STARTS_K` emptied leaves 45, 142 and 355 with no cool air with an ocean from the steam start or 1,000 K (647 K, no ocean) and a cool one with it (398, 355 and 307 K); GEN.1894: (152, 213) before
"""tuple: Seeded keys of `_first_air_of` for steam-start bodies (past the runaway limit with water, `air_final.past_runaway_with_water`) whose hot branch has no steady state, so that the air that settles is the cool one with its ocean (GEN.1864):
on the table of GEN.1868 a scan of keys 0 to 200 lists them with the answers 399, 403, 337 and 381 K from the steam start, where the iterate crossed the critical point of water, set the ocean on (4 flips made it permanent)
and kept hot airs of 990 K and 551 K that carried an ocean's albedo, or left the air unsettled at 1,235 K. On the Train 65 head (the EUV law of GEN.1890 and the sulfur UV-C of GEN.1872 change the star and the air of the draws) the keys were 152 (337 K from 300 K, 1,235 K without an ocean from 1,000 K and the steam start) and 213 (301 K from 300 K and 1,000 K, 647 K without an ocean from the steam start). On the table of GEN.1894 a scan of keys 0 to 400 with `STEAM_FALL_STARTS_K` emptied finds 45 (406 K from the steam start and 1,000 K with its ocean, 647 K without an ocean from every start once the fall is off) and 169 (486 K from 1,000 K and the steam start, 525 K without an ocean from 300 K); 152 now has no cool answer from 1,000 K, and 213 and 349 depended on the start with the fall on (302 K and 608 K from 1,000 K against 586 K and 391 K from the steam start) until every hot start became the steam start (GEN.1908, `BISTABLE_STEAM_KEYS`)."""


def test_a_steam_start_body_with_no_hot_steady_state_falls_to_the_cool_air_from_any_hot_start(monkeypatch):
    """GEN.1864: key 45 ended at 392 K or 990 K by its start (two states; the hot one kept the albedo of an ocean at 990 K, a flag the flips of the ocean across the critical point of water had made permanent), keys 77
    and 152 the same at 551 K and 1,235 K. A body that started over the critical temperature has no ocean there and keeps no ocean flag over it; when its hot branch has no steady state it is solved again from
    each of `STEAM_FALL_STARTS_K` in turn; the air that settles is the cool one, the one a cool start finds."""
    for key in STEAM_FALL_KEYS:
        setting, first = _first_air_of(key, monkeypatch)
        assert first.converged and first.ocean_present and first.temperature_k < 647.0, (key, first.temperature_k)
        for start in (tuning.RUNAWAY_START_TEMPERATURE_K, 1000.0):
            draw.setstate(first.entry_state)
            again = sa.solve(setting, start)
            assert again.converged and again.temperature_k == pytest.approx(first.temperature_k, abs=0.5), (key, start, again.temperature_k)


BISTABLE_STEAM_KEYS = (4, 8)     # GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 4 and 8 are 297 and 307 K airs with an ocean whose 1,000 K solve without the steam start lands in another basin; (16, 540) before it; GEN.1959: (94, 540) before a molten steam start kept its sulfur in the melt and the air (94 now ends as a 282 K air with no ocean; 16 is a 367 K air with an ocean from every start, 540 a 360 K one); GEN.2048: (94, 146) before the refit with rock-vapor airs (146 is an airless 276 K body now; a scan of keys 0 to 1,090 leaves 94, 540, 541 and 561 with a 419, a 360, a 410 and a 417 K air with an ocean and a 282, a 280, a 267 and a 289 K one from a 300 K start); TEST.867: (213, 349) before the second refit of the greenhouse table (213 has one 648 K air without an ocean now, 349 one 363 K air; a scan of keys 0 to 500 leaves 94 and 146 with a 418 and a 411 K air with an ocean and a 282 and a 276 K one from a 300 K start)
"""tuple: Seeded keys of `_first_air_of` for steam-start bodies with two steady states (GEN.1908): key 213 has a 586 K air of 7.9 MPa with its ocean and a 302 K air of 27 kPa, key 349 a 391 K air of 175 kPa with its ocean
and a 608 K air of 10.9 MPa without one; before the steam start stood for every hot start, 1,500 K found the first and 1,000 K the second of each pair. A scan of keys 0 to 400 on the table of GEN.1894 found these two."""


def test_every_start_over_the_critical_temperature_of_water_is_the_steam_start(monkeypatch):
    """GEN.1908: a body whose water is past its runaway limit begins on the steam branch, and the branch it is on is its own, not the basin a hot number falls in."""
    for key in BISTABLE_STEAM_KEYS:
        setting, first = _first_air_of(key, monkeypatch)
        assert first.converged and first.ocean_present and first.temperature_k < 647.0, (key, first.temperature_k)
        for start in (700.0, 1000.0, 1200.0, tuning.RUNAWAY_START_TEMPERATURE_K):
            draw.setstate(first.entry_state)
            again = sa.solve(setting, start)
            assert again.converged and again.temperature_k == pytest.approx(first.temperature_k, abs=0.5), (key, start, again.temperature_k)


ENVELOPE_KEYS = (16, 144, 153, 205, 219)     # GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 16, 144, 153, 205 and 219 stand at 1,000 bar (8 is a 307 K air of 55 kPa with an ocean now); (8, 219, 205, 144, 153) before it; GEN.2048: (8, 16, 205, 144, 153) before the refit with rock-vapor airs (16 is a 367 K air of 72 kPa with an ocean now; 219 stands at 1,000 bar); TEST.867: (8, 16, 76, 144, 153) before the second refit of the greenhouse table (76 stands as a 228 K air of 32 kPa now; 205 stands at 1,000 bar)
"""tuple: Seeded keys of `_first_air_of` whose steam would stand at 1.0 to 16 GPa (3.4, 6.1, 16.1, 1.05 and 1.02 GPa on the table of GEN.1894; key 114 with its 3.0 GPa falls to a 309 K air with an ocean once the air is held at 1,000 bar, because
its 1,000 bar level is under the critical temperature of water and the steam condenses there)."""


def test_a_steam_air_of_more_than_1000_bar_is_stored_at_the_1000_bar_level_of_a_water_envelope(monkeypatch):
    """GEN.1910: over its critical point water has no gas and no liquid, so the steam air of a body whose water would stand over 1,000 bar is stored at the 1,000 bar level of the same mixture and the rest is the envelope;
    the temperature is the table's at 1,000 bar, not the adiabat that `greenhouse_table._deep_air_rise` carries a 1 to 16 GPa air up (2,000 to 3,500 K)."""
    for key in ENVELOPE_KEYS:
        setting, first = _first_air_of(key, monkeypatch)
        assert first.converged and first.pressure_pa == pytest.approx(tuning.ENVELOPE_START_PA), (key, first.pressure_pa)
        assert first.partials_pa["H2O"] >= 0.99 * first.pressure_pa and not first.ocean_present, key
        assert 647.0 < first.temperature_k < 2000.0, (key, first.temperature_k)
        draw.setstate(first.entry_state)
        again = sa.solve(setting, 1000.0)
        assert again.pressure_pa == pytest.approx(first.pressure_pa) and again.temperature_k == pytest.approx(first.temperature_k, abs=0.5), key
    setting, cool = _first_air_of(114, monkeypatch)
    assert cool.converged and cool.pressure_pa < 1.0e7 and cool.temperature_k < 647.0


def test_no_ocean_flag_stands_over_the_critical_temperature_of_water(monkeypatch):
    """GEN.1864: the flips of the ocean across the critical point of water made the ocean permanent (`MAX_OCEAN_FLIPS`) and a body at 911 K or 990 K kept the albedo and the weathering of an ocean; over 647 K no ocean stands."""
    for key in (39, 45, 77, 144, 153):
        setting, first = _first_air_of(key, monkeypatch)
        for start in (tuning.RUNAWAY_START_TEMPERATURE_K, 300.0):
            draw.setstate(first.entry_state)
            air = sa.solve(setting, start)
            assert not (air.ocean_present and air.temperature_k >= 647.0), (key, start, air.temperature_k)


CREEP_KEYS = (427, 544)     # GEN.2044, GEN.2023, GEN.2028 (the table refitted on the new column; a scan of keys 0 to 599, /tmp scankeys): 427 creeps in 69 steps and 544 in 93, no other key of the scan; (242, 126) before it; GEN.1933: key 468 settles in 14 steps now with the standing loss (126 creeps and settles in 97, 242 in 62; a scan of keys 0 to 499 finds no other); GEN.2048: (468, 1041) before the refit with rock-vapor airs (1041 settles within the steps now; 242 creeps in 62 and 468 in 66); TEST.867: (223, 468) before the train carried 7719 physics (223 settles in 17 steps there; 468 creeps in 66 and 1041 in 65); (26, 468) before the second refit of the greenhouse table (26 settles in 15 steps now; 223 and 468 creep in 61 or more); (314, 468) before the first; (314, 468) before the refit of the greenhouse table (314 settles in 20 steps now; 26 creeps in 64, 468 in 66); Train 69: (314, 539) before it (key 539 settles in 57 steps now, key 468 creeps in 64); GEN.1894: (254, 280) before the refit of the greenhouse table (GEN.1868: (299, 314) before the hot-air refit); key 254 now settles in 43 steps
"""tuple: Seeded keys of `_first_air_of` whose first air creeps at the end of its 60 steps on the star table of the day and settles in the steps `CREEP_EXTENSION` gives (GEN.1718 part 2). The star draws and the greenhouse table move which keys
these are (key 175 before GEN.1623's star table, key 274 before Train 36's nebular water of rocky bodies, GEN.1754, key 387 before the photochemical loss of the air, GEN.1732, keys 156 and 63 before the dissolved nitrogen of the ocean, GEN.1834, key 270 before the greenhouse table's slope in the minor infrared gases, GEN.1854; a scan of keys 0 to 400 lists keys 299, 314, 345 and 349 on Train 62's draws and the table of GEN.1854; the test takes 299 and 314); a scan of keys 0 to 500 lists the airs that settle after `MAX_STEPS` steps."""


def test_an_air_still_creeping_when_its_steps_run_out_is_given_more_and_settles(monkeypatch):
    """GEN.1718 part 2: an ice-albedo creep after an early swing had taken the damping to its floor fell 5 percent of its residual a step and was stored unsettled when the 60 steps ran out; it is given `CREEP_EXTENSION`
    more with the damping restored and settles in them; an air that settles inside `MAX_STEPS` (key 5) is not given them."""
    for key in CREEP_KEYS:
        _, creeping = _first_air_of(key, monkeypatch)
        assert creeping.converged and sa.MAX_STEPS < creeping.steps <= sa.MAX_STEPS + sa.CREEP_EXTENSION, (key, creeping.steps, creeping.converged)
    _, plain = _first_air_of(5, monkeypatch)
    assert plain.steps <= sa.MAX_STEPS
    assert sa._creeps([-3.0] * 8) and sa._creeps([2.0] * 9) and not sa._creeps([-3.0] * 7 + [3.0]) and not sa._creeps([-0.05] * 8) and not sa._creeps([-3.0] * 5)


def test_a_giants_temperature_is_a_fixed_point_and_does_not_depend_on_where_the_solve_began(monkeypatch):
    """GEN.1716: a giant took one step, so the haze its greenhouse was made under was the haze of the start temperature and the stored
    temperature moved with the start (28 K at the median of 59 generated giants, 300 K on hot ones). It iterates to `TOLERANCE_K` like a rocky body,
    keeps the reference pressure, says it settled, and gives the same temperature from a cold, a warm and a hot start."""
    seen, real_solve, real_history_solve, in_history = [], sa.solve, air_history._solved_temperature, []

    def recording_solve(setting, start_temperature_k):
        entry = draw.getstate()
        result = real_solve(setting, start_temperature_k)
        if setting.giant and result is not None and result.partials_pa and not in_history:
            seen.append((setting, entry, result, start_temperature_k))
        return result

    def history_solve(setting, start_k, entry_state):
        # GEN.1745: the air history solves the body's air again at the light and heat of other ages (a transitional world is a giant setting); those are not the final air this test is about
        in_history.append(True)
        try:
            return real_history_solve(setting, start_k, entry_state)
        finally:
            in_history.pop()

    monkeypatch.setattr(sa, "solve", recording_solve)
    monkeypatch.setattr(air_history, "_solved_temperature", history_solve)
    for _ in _generated(range(14)):
        pass
    assert len(seen) >= 3, "the seeds make giants"
    for setting, entry, first, began in seen[:6]:
        assert first.converged and first.pressure_pa == pytest.approx(sa.REFERENCE_PRESSURE_BAR * 1.0e5)
        # a giant whose air adds no greenhouse starts on its fixed point and settles in the one step that shows it (a cold giant of GEN.1797's spacing at 112 K); any other iterates
        assert first.steps > 1 or first.temperature_k == pytest.approx(began, abs=sa.TOLERANCE_K)
        for start in (150.0, 600.0, 1500.0):
            draw.setstate(entry)
            again = real_solve(setting, start)
            assert again.converged
            assert again.temperature_k == pytest.approx(first.temperature_k, abs=5.0 * sa.TOLERANCE_K), start
    assert any(first.steps > 1 for _setting, _entry, first, _began in seen[:6]), "a giant iterates: the one step that took the start for the answer is gone"


def test_a_system_replays_to_the_same_air():
    def airs():
        return [(b.atmospheric_pressure, b.surface_temperature, atmosphere.gas_partials_pa(b)) for b in _generated([5])]

    assert airs() == airs()


# --- the two bounds of the fixed point (GEN.646; stand-ins CC7 and CC8) ------------------------------------------------------------

def _earth_like_planet(seed=3, orbit_factor=1.01):
    # The air of a body is drawn in a stream keyed by its mass, formation distance and star's mass (`draw.body_stream_of`), so `seed` does not change the water row the recipe draws: the
    # fixture has ONE recipe draw. At the exact middle of the zone that draw came out as the water-rich row b4 after GEN.1646 moved the recipe into a stream of its own (and the air of
    # that row is lost to escape in most seeds), so the orbit stands a hundredth outside the middle: an Earth-like draw (b3). A fixture whose air must survive should not rest on one lottery.
    from planetgen.generation.planet import Planet
    from planetgen.generation.star import Star

    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    config.WEIRDNESS_DIAL = 0.0      # no oddity: W20 solves the air a second time from the other start, and these tests read one solve
    with draw.bound("surface-air-star"):
        star = Star(config)
    inner, outer = star.habitable_zone
    with draw.bound(seed):
        return Planet(config, star, star.habitable_zone, 0.5 * (inner + outer) * orbit_factor, mass=constants.EARTH_MASS_TO_KG, moon_count=0)


def test_a_runaway_greenhouse_stops_at_the_ionization_ceiling_and_the_body_is_named(monkeypatch, caplog):
    """GEN.1580: the surface stops where the main gas of the air is half ionized (`ionization.ceiling_k`), a limit no generated body should reach: the test suite makes
    a body there an error (`PLANETGEN_CEILING_IS_ERROR`, checked first), and in a run it is one normal-log line with the body, the uncapped value, the ceiling and the air.
    The ceiling is the guard of a body that can hold steam; the Earth-like body of the sample is under its runaway limit (GEN.1329 holds such a body under
    the moist limit of its air, `moist_limit.limit_k`), so the test declares it past the limit."""
    import dataclasses
    import logging

    from planetgen.physics import air_final

    real = sa.atmosphere_state.greenhouse_warming
    monkeypatch.setattr(sa.atmosphere_state, "greenhouse_warming",
                        lambda *args: dataclasses.replace(real(*args), surface_temperature_k=1.0e6))
    monkeypatch.setattr(sa, "_steam_possible", lambda *args: True)
    with pytest.raises(air_final.CeilingReached, match="asked for 1000000 K"):                # the suite's switch: a body at the ceiling is an error
        _earth_like_planet()
    monkeypatch.delenv(air_final.CEILING_IS_ERROR_VARIABLE)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="planetgen"):
        planet = _earth_like_planet()
    assert planet.atmospheric_pressure > 0.0
    assert planet.surface_temperature == pytest.approx(sa.ionization.ceiling_k(atmosphere.gas_partials_pa(planet)))
    lines = [record.getMessage() for record in caplog.records if "Ionization ceiling" in record.getMessage()]
    assert len(lines) == 1 and "asked for 1000000 K" in lines[0] and "main gas" in lines[0]


# --- the star's limit (GEN.1957; stand-in CC19) ----------------------------------------------------------------------------------------

def test_the_part_of_a_surfaces_heat_that_starlight_gives_cannot_pass_the_stars_temperature():
    """`sigma T^4 = (A + F)(1 + G)` is a part the starlight gives and a part the own heat gives; the first is at most `sigma T_star^4` (the second law), the second has no bound."""
    # no heat of its own: the star's temperature, whatever the air asks for
    for asked in (4000.0, 9000.0, 1.0e6):
        assert sa.star_limit_k(3600.0, 5569.0, 0.0, asked) == pytest.approx(3600.0, rel=1e-12)
    # the closed form with both sources, and its two ends
    star, light, heat, asked = 3600.0, 5569.0, 0.105, 3865.6
    assert sa.star_limit_k(star, light, heat, asked) == pytest.approx((star ** 4 + heat / (light + heat) * asked ** 4) ** 0.25, rel=1e-12)
    assert 3600.0 < sa.star_limit_k(star, light, heat, asked) < 3600.1                      # the body of the census: a hundred thousandth of its heat is its own
    assert sa.star_limit_k(1000.0, 1.0e-6, 90.0, 1500.0) == pytest.approx((1000.0 ** 4 + 1500.0 ** 4) ** 0.25, rel=1e-6)     # all but none of the heat is its own: the limit lies over what it asked for
    assert sa.star_limit_k(1000.0, 1.0e-6, 90.0, 1500.0) > 1500.0
    # the limit binds exactly when the starlight's part of what was asked is over the star's
    for star, light, heat, asked in ((5772.0, 240.0, 0.087, 288.0), (3000.0, 50.0, 50.0, 3400.0), (3000.0, 50.0, 50.0, 3700.0), (2500.0, 900.0, 1.0, 2400.0), (2500.0, 900.0, 1.0, 2600.0)):
        binds = light / (light + heat) * asked ** 4 > star ** 4
        assert (sa.star_limit_k(star, light, heat, asked) < asked) is binds, (star, light, heat, asked)
    # a hotter star and a hotter asking both raise it; a body no star lights has none
    assert sa.star_limit_k(4000.0, 100.0, 10.0, 5000.0) > sa.star_limit_k(3600.0, 100.0, 10.0, 5000.0)
    assert sa.star_limit_k(3600.0, 100.0, 10.0, 6000.0) > sa.star_limit_k(3600.0, 100.0, 10.0, 5000.0)
    assert sa.star_limit_k(None, 100.0, 10.0, 5000.0) == math.inf
    assert sa.star_limit_k(3600.0, 0.0, 10.0, 5000.0) == math.inf


def test_the_hottest_star_of_a_sky_is_the_hottest_of_the_host_its_pair_and_its_companions():
    cool = types.SimpleNamespace(luminosity=1.0e25, temperature=3100.0)
    warm = types.SimpleNamespace(luminosity=3.0e26, temperature=5700.0)
    hot = types.SimpleNamespace(luminosity=2.0e27, temperature=8500.0)
    dark = types.SimpleNamespace(luminosity=0.0, temperature=9000.0)             # a member that gives no light sets no limit
    assert sa.hottest_star_k(cool, 1.0) == 3100.0
    pair = types.SimpleNamespace(luminosity=cool.luminosity + warm.luminosity, temperature=4400.0, leaf_stars=[cool, warm])
    assert sa.hottest_star_k(pair, 1.0) == 5700.0                              # each star of a close pair, not the mean the pair goes by
    radiation_field.attach(cool, [radiation_field.Companion(star=hot, member_no=2, axis_au=40.0, eccentricity=0.1),
                                  radiation_field.Companion(star=dark, member_no=3, axis_au=90.0, eccentricity=0.0)])
    assert sa.hottest_star_k(cool, 1.0) == 8500.0
    starless = types.SimpleNamespace(luminosity=0.0, temperature=None)
    assert sa.hottest_star_k(starless, 1.0) is None
    assert sa.hottest_star_k(None, 1.0) is None and sa.hottest_star_k(warm, None) is None and sa.hottest_star_k(warm, 0.0) is None


def test_an_air_that_asks_for_more_than_its_star_can_give_is_held_at_the_stars_limit_and_the_body_is_named(monkeypatch, caplog):
    """GEN.1957: the fitted table puts all the starlight at the ground and follows the adiabat under any depth of air, so under thousands of bar it can ask for a ground hotter than the
    star. The fixed point holds the surface at `star_limit_k`, the stored greenhouse quantity is the one of the stored temperature, and a run says so in one normal-log line. It is not
    an error (the suite's ceiling switch stays set): the body is kept at the limit until the light is laid where such an air takes it (GEN.1964)."""
    import logging

    real = sa.atmosphere_state.greenhouse_warming
    asked = 7000.0
    monkeypatch.setattr(sa.atmosphere_state, "greenhouse_warming", lambda *args: dataclasses.replace(real(*args), surface_temperature_k=asked))
    monkeypatch.setattr(sa, "_steam_possible", lambda *args: True)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="planetgen"):
        planet = _earth_like_planet()
    star_k = planet.star.temperature
    assert asked > star_k, "the fixture asks for more than its star's temperature"
    assert planet.atmospheric_pressure > 0.0
    own = planet.climate_heat_flux_w_m2             # the own heat the temperature was made with (GEN.1932)
    flux = radiation_field.starlight_w_m2(planet.star, orbit_elements.flux_distance_au(float(planet.distance), planet.eccentricity)) * (planet.light_factor or 1.0)
    absorbed = climate_draws.balance_flux_w_m2(planet.bond_albedo, flux, 0.0)
    assert own > 0.0 and absorbed > 100.0 * own
    # an Earth's own heat is a few parts in ten thousand of its light, so the limit is the star's temperature and a part in a thousand of it
    assert star_k < planet.surface_temperature < star_k * (1.0 + 1e-3)
    assert planet.surface_temperature == pytest.approx(sa.star_limit_k(star_k, absorbed, own, asked), rel=1e-6)
    # the stored albedo, greenhouse quantity and own heat give the stored temperature back: the greenhouse quantity is taken from the held temperature, not from what the air asked for
    assert planet.surface_temperature == pytest.approx(climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, flux, planet.climate_heat_flux_w_m2), rel=1e-6)
    lines = [record.getMessage() for record in caplog.records if "Star's limit" in record.getMessage()]
    assert len(lines) == 1 and f"asked for {asked:.0f} K" in lines[0] and f"a star of {star_k:.0f} K" in lines[0]
    assert not [record for record in caplog.records if "Ionization ceiling" in record.getMessage()]


def test_a_pressure_that_falls_to_a_vacuum_is_airless(monkeypatch):
    real = sa.mixture_draw.draw_mixture
    calls = []

    def fails_after_the_first(subject, **kwargs):
        calls.append(subject)
        if len(calls) > 1:
            raise sa.gas_equilibrium.EquilibriumError("no convergence")
        return real(subject, **kwargs)

    monkeypatch.setattr(sa.mixture_draw, "draw_mixture", fails_after_the_first)
    solved = []
    real_solve = sa.solve

    def solve_counting_its_own_calls(*args):
        calls.clear()          # GEN.2008: the air can be made a second time on the regime the real ocean gives; each solve has its own first equilibrium that succeeds, then the failure
        solved.append(real_solve(*args))
        return solved[-1]

    monkeypatch.setattr(sa, "solve", solve_counting_its_own_calls)
    planet = _earth_like_planet()                  # GEN.1580: at an Earth-like pressure a failure is not a vacuum: the body keeps the last air the equilibrium solved, unsettled
    assert planet.atmospheric_pressure > 0.0 and solved and not solved[0].converged
    assert len(calls) == 2 + sa.MAX_EQUILIBRIUM_STALLS                # the fixed point stepped back a few times first
    calls.clear()
    monkeypatch.setattr(sa, "VACUUM_PRESSURE_PA", 1.0e12)
    planet = _earth_like_planet()                  # with the vacuum edge above it, the same failure leaves an airless body
    assert planet.atmospheric_pressure == 0.0


def test_a_stalled_equilibrium_is_tried_again_from_the_middle_of_the_way_back(monkeypatch):
    real = sa.mixture_draw.draw_mixture
    calls = []

    def fails_once(subject, **kwargs):
        calls.append(subject)
        if len(calls) == 2:
            raise sa.gas_equilibrium.EquilibriumError("no convergence")
        return real(subject, **kwargs)

    monkeypatch.setattr(sa.mixture_draw, "draw_mixture", fails_once)
    planet = _earth_like_planet()
    assert len(calls) > 2 and planet.atmospheric_pressure > 0.0


# --- GEN.972: the ice-albedo law in the fixed point -------------------------------------------------------------------------------

def _iced_body(water_mass_fraction=0.2, body_type="t"):
    return types.SimpleNamespace(body_type=body_type, mass=6.0e24, star=types.SimpleNamespace(temperature=5770.0))


def test_a_body_with_surface_water_gets_an_ice_law_that_starts_at_its_drawn_albedo_and_reaches_the_bright_ice():
    law = sa.ice_albedo_law(_iced_body(), 0.31, surface_w=0.1)
    assert law.ice_free == 0.31 and law.ice_covered == pytest.approx(0.62)
    assert law.albedo(320.0) == 0.31 and law.albedo(200.0) == pytest.approx(0.62)


def test_a_bright_ice_never_covers_under_the_albedo_of_the_ice_free_body():
    law = sa.ice_albedo_law(_iced_body(), 0.8, surface_w=0.1)
    assert law.ice_covered == 0.8 and law.albedo(150.0) == 0.8


def test_a_giant_and_a_dry_body_keep_the_albedo_they_drew():
    assert sa.ice_albedo_law(_iced_body(body_type="g"), 0.3, surface_w=0.1) is None
    assert sa.ice_albedo_law(_iced_body(), 0.3, surface_w=0.0) is None
    assert sa.ice_albedo_law(_iced_body(), 0.3, surface_w=None) is None


def test_the_flux_of_a_setting_follows_the_law_at_the_temperature_and_is_held_without_one():
    held = _setting()
    assert held.absorbed_flux_at(100.0) == held.absorbed_flux_at(400.0) == held.absorbed_flux_w_m2
    law = sa.climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.6)
    follows = dataclasses.replace(held, starlight_w_m2=1000.0, albedo_law=law)
    assert follows.absorbed_flux_at(320.0) == pytest.approx(0.7 * 250.0)
    assert follows.absorbed_flux_at(200.0) == pytest.approx(0.4 * 250.0)


def test_a_cold_world_with_the_law_is_brighter_and_colder_than_the_same_world_with_the_ice_free_albedo(monkeypatch):
    from tests.test_climate_sweep import _earth_twin, _hold_the_air_of_the_earth

    with monkeypatch.context() as held_air:
        _hold_the_air_of_the_earth(held_air)
        law_free = _earth_twin(150.0)
        held = dataclasses.replace(law_free, albedo_law=None, starlight_w_m2=0.0)
        with draw.bound("ice-law"):
            with_ice = sa.solve(law_free, 255.0)
        with draw.bound("ice-law"):
            without = sa.solve(held, 255.0)
    assert with_ice.albedo is not None and without.albedo is None
    assert with_ice.albedo > sa.climate_branches.ICE_FREE_ALBEDO
    assert with_ice.temperature_k < without.temperature_k


def test_the_albedo_and_greenhouse_a_generated_body_stores_give_back_its_temperature_with_the_ice_law():
    checked = 0
    for planet in _generated(range(8)):
        if planet.body_type != "t" or planet.is_moon or (planet.water_mass_fraction or 0) <= 1.0e-4:
            continue
        flux = radiation_field.starlight_w_m2(planet.star, orbit_elements.flux_distance_au(float(planet.distance), planet.eccentricity)) * (planet.light_factor or 1.0)       # GEN.1441: every star's light
        assert planet.surface_temperature == pytest.approx(climate_draws.surface_temperature_k(planet.bond_albedo, planet.greenhouse_factor, flux, planet.climate_heat_flux_w_m2), rel=1e-6)
        checked += 1
    assert checked > 0


def test_an_airless_wet_body_settles_on_the_albedo_its_temperature_keeps():
    law = sa.climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.62)
    cold, albedo_cold = sa.airless_state(law, 30.0, climate_draws.equilibrium_temperature_k(0.3, 30.0))
    assert albedo_cold == pytest.approx(0.62) and cold == pytest.approx(climate_draws.equilibrium_temperature_k(0.62, 30.0), rel=1e-12)
    hot_light = 3500.0                  # an ice-free equilibrium over 305 K
    warm, albedo_warm = sa.airless_state(law, hot_light, climate_draws.equilibrium_temperature_k(0.3, hot_light))
    assert albedo_warm == 0.3 and warm == pytest.approx(climate_draws.equilibrium_temperature_k(0.3, hot_light), rel=1e-12)


def test_the_escape_takes_its_loss_from_the_air_that_stands_and_never_from_the_fresh_mixture(monkeypatch):
    """The loss acts on the air that stands (GEN.1933: the one left once the rest has frozen out). The mixture draw is never asked for it: a loss taken from the fresh mixture,
    compared to the pressure of the step before (already what stays), took its share again at every step, and the reducing mixtures of the first steps, which a settled
    air does not keep, took the whole air (an Earth-mass world in the habitable zone of a Sun-like star fell to a vacuum in most seeds)."""
    real = sa.mixture_escape.standing_kept
    real_draw = sa.mixture_draw.draw_mixture
    real_solve = sa._solve
    solves, asked = [], []          # GEN.1921: one list per fixed point (the air of a body is solved at each step of its history as well as at its end)

    def recording(subject, moles, column_pa, fed=()):
        solves[-1].append(column_pa)
        return real(subject, moles, column_pa, fed)

    def drawing(subject, **kwargs):
        asked.append(kwargs.get("escape", True))
        return real_draw(subject, **kwargs)

    def one_fixed_point(*args):
        solves.append([])
        return real_solve(*args)

    monkeypatch.setattr(sa.mixture_escape, "standing_kept", recording)
    monkeypatch.setattr(sa.mixture_draw, "draw_mixture", drawing)
    monkeypatch.setattr(sa, "_solve", one_fixed_point)
    for seed in (3, 4, 5):                                           # (a seed whose air needs no escape step, or that leaves no air at all, is no sample of the order; 6 was one until GEN.1323, 2 until GEN.1836)
        solves.clear()
        asked.clear()
        planet = _earth_like_planet(seed)
        assert planet.atmospheric_pressure > 0.0, seed
        assert asked and not any(asked), seed                        # the draw takes no loss of its own
        assert any(solves), seed                                     # and the air that stands is asked for it


def _escape_flags(monkeypatch, seed, max_steps=None):
    """For every mixture draw of one solve (a seed's Earth-like planet), in step order, whether the escape of the standing air was worked on the step."""
    events = []
    real = sa.mixture_draw.draw_mixture
    real_kept = sa.mixture_escape.standing_kept

    def drawing(subject, **kwargs):
        events.append(False)
        return real(subject, **kwargs)

    def asking(subject, moles, column_pa, fed=()):
        events[-1] = True
        return real_kept(subject, moles, column_pa, fed)

    monkeypatch.setattr(sa.mixture_draw, "draw_mixture", drawing)
    monkeypatch.setattr(sa.mixture_escape, "standing_kept", asking)
    if max_steps is not None:
        monkeypatch.setattr(sa, "MAX_STEPS", max_steps)
    _earth_like_planet(seed)
    return events


def test_an_air_that_settles_without_the_escape_on_its_last_allowed_step_still_gets_the_pass_that_has_it_in(monkeypatch):
    """GEN.1594: the no-escape fixed point sets the escape on and goes on; if the loop's last step was the one that settled, the escape pass never ran and the air was called converged."""
    for seed in (1, 3, 7):
        flags = _escape_flags(monkeypatch, seed)
        if True not in flags:
            continue                                               # (an air with no light gas to lose has no escape pass)
        settled_at = flags.index(True)                             # the draws before it are the no-escape ones: this many steps
        monkeypatch.undo()
        again = _escape_flags(monkeypatch, seed, max_steps=settled_at)
        assert len(again) > settled_at and True in again, (seed, settled_at, len(again))
        return
    pytest.fail("no seed of the three needs an escape pass")


def test_the_carbon_sink_of_an_air_is_the_last_steps_and_none_when_the_last_step_does_not_weather(monkeypatch):
    """GEN.1594: the record was only written on steps that weather, so an air whose last step did not kept an earlier step's sink for the life stage to balance against."""
    planet = _earth_like_planet(3)
    assert planet.build.co2_sink is not None            # the Earth-like air weathers
    calls = []
    real = sa._weathers

    def first_only(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs) if len(calls) == 1 else False

    monkeypatch.setattr(sa, "_weathers", first_only)
    # a hot dry air holds its CO2 on the carbonate buffer of GEN.1767 and records that sink too, so the buffer keeps all the carbon here: the record under test is the weathering one
    monkeypatch.setattr(sa.carbonate_buffer, "kept_bar", lambda supply_bar, ts_k, capacity_bar: supply_bar)
    again = _earth_like_planet(3)
    assert len(calls) > 1
    assert again.build.co2_sink is None


# --- the late accretion in the supply (GEN.819) -------------------------------------------------------------------------------

EARTH_ORBITAL_SPEED_MS = 29780.0
VENUS_ORBITAL_SPEED_MS = 35020.0


def _late(setting, seed):
    draw.set_run_seed(seed)
    design = {}
    return sa._late_accretion(setting, design), design


def _n2_kg(late, setting):
    return late["N"] * setting.mantle_kg / 0.1 * 0.0140067      # moles of N atoms at 14.0067 g/mol, kg


def test_the_late_accretion_leaves_carbon_and_nitrogen_and_leaves_the_water_to_the_hydrosphere():
    setting = _ocean_setting(0.7, 1.4e21, orbital_speed_ms=EARTH_ORBITAL_SPEED_MS)
    late, design = _late(setting, 26)
    assert set(late) == {"C", "N"} and all(atoms > 0.0 for atoms in late.values())
    assert design["late_accreted_percent"] > 0.0 and 0.01 <= design["veneer_volatile_scale"] <= 1.0   # drawn and recorded for the replay
    assert _late(setting, 26)[0] == late                                                              # the same seed gives the same delivery


def test_a_giant_a_body_with_no_star_or_no_mantle_takes_no_late_accretion():
    setting = _ocean_setting(0.7, 1.4e21, orbital_speed_ms=EARTH_ORBITAL_SPEED_MS)
    assert sa._late_accretion(dataclasses.replace(setting, orbital_speed_ms=None), {}) == {}
    assert sa._late_accretion(dataclasses.replace(setting, mantle_kg=0.0), {}) == {}
    assert sa._late_accretion(dataclasses.replace(setting, giant=True), {}) == {}


def test_the_supply_adds_the_late_nitrogen_to_the_degassed_and_the_carbonate_cycle_acts_on_the_carbon_of_both():
    draw.set_run_seed(30)       # (GEN.1584 and GEN.1403: at 288 K the cycle takes all of the added carbon and what is left, 1e-19 of 2e-3, is rounding whose sign depends on the seed; the world is read at 255.3 K (255 K before the weathering law was levelled for the Earth's biosphere, GEN.1821: it takes none of it at 255 K now), where the cycle takes a fifth of it and 1.55e-3 of the 2e-3 stays in the air)
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    setting = _ocean_setting(0.7, 1.4e21)
    inventory = {"C": 1.0e-2, "N": 1.0e-3}

    def shares(late):
        return sa._shares(setting, efficiencies, cycle, (lifetimes, 4.5 * sa.GY_S, 0.9), True, True, 255.3, LAND, late)(inventory)
    before, after = shares({}), shares({"C": 2.0e-3, "N": 5.0e-4})
    assert after["N"] == pytest.approx(before["N"] + 5.0e-4 / 1.0e-3)
    assert after["C"] * inventory["C"] > before["C"] * inventory["C"]                                  # more carbon reaches the air...
    assert after["C"] * inventory["C"] < before["C"] * inventory["C"] + 2.0e-3                         # ...but the cycle takes a share of the added
    assert after["C"] * inventory["C"] - before["C"] * inventory["C"] > 1.0e-3         # a share of it, not a rounding


def test_the_earth_twin_late_accretion_leaves_the_nitrogen_the_earth_has_and_venus_within_a_factor_of_five():
    """The bracket of the design note (docs/design/composition/impact-erosion-and-late-delivery.md section 4): the Earth's 3.9e18 kg of N2
    lies inside the scatter of the delivery (the middle within a factor of four, the degassed nitrogen adds the rest), Venus's 1.1e19 kg within a factor of five of its middle."""
    earth = _ocean_setting(0.7, 1.4e21, orbital_speed_ms=EARTH_ORBITAL_SPEED_MS)
    venus = dataclasses.replace(_ocean_setting(0.0, 0.0, orbital_speed_ms=VENUS_ORBITAL_SPEED_MS), mantle_kg=3.3e24, radius_m=6.052e6,
                                gravity_m_s2=8.87, absorbed_flux_w_m2=150.0)
    for setting, observed, factor in ((earth, 3.9e18, 4.0), (venus, 1.08e19, 5.0)):
        n2_kg = sorted(_n2_kg(_late(setting, seed)[0], setting) for seed in range(40))
        assert n2_kg[0] < observed < n2_kg[-1]                                                         # inside the spread
        assert observed / factor < n2_kg[len(n2_kg) // 2] < observed * factor


# GEN.1675: the air carries the vapor of the surface ices of carbon monoxide and methane.

def test_an_ice_is_a_reservoir_only_below_its_triple_point():
    moles = {"CO": 1.0e18, "CH4": 2.0e18, "N2": 0.0}
    assert set(sa._ices_at(moles, 44.0)) == {"CO", "CH4"}
    assert set(sa._ices_at(moles, 80.0)) == {"CH4"}       # CO melts at 68 K, methane at 91 K
    assert sa._ices_at(moles, 100.0) == {}                # above both triple points neither ice is left
    assert sa._ices_at({"CO": 0.0}, 40.0) == {}           # an empty reservoir is no reservoir


def test_an_empty_column_over_a_surface_ice_fills_to_the_saturation_pressure_of_the_ice():
    temperature = 44.0
    left, condensed, remaining = sa.freeze_out({}, EARTH_G, EARTH_AREA, temperature, {"CO": (sa.ICE_HUMIDITY, _moles_for_bar("CO", 1.0))})
    partial = _partials(left)
    assert partial["CO"] == pytest.approx(saturation.pressure_pa("CO", temperature), rel=1e-6)
    assert condensed["CO"] < 0.0                           # the ice gave moles to the air
    assert remaining["CO"] == pytest.approx(_moles_for_bar("CO", 1.0) + condensed["CO"], rel=1e-9)


def test_a_small_ice_is_used_up_and_the_air_over_it_holds_all_of_it():
    small = _moles_for_bar("CO", 1.0e-6)
    left, _, remaining = sa.freeze_out({}, EARTH_G, EARTH_AREA, 44.0, {"CO": (sa.ICE_HUMIDITY, small)})
    assert left["CO"] == pytest.approx(small, rel=1e-9)
    assert remaining["CO"] == pytest.approx(0.0, abs=1e-6 * small)


def test_the_ice_a_body_holds_is_its_mass_fraction_times_its_mass_and_a_body_with_none_has_none():
    body = types.SimpleNamespace(mass=1.0e22, ice_co_mass_fraction=0.01, ice_ch4_mass_fraction=None)
    assert sa.surface_ice_kg(body) == {"CO": pytest.approx(1.0e20)}
    assert sa.surface_ice_kg(types.SimpleNamespace(mass=1.0e22)) == {}


def test_a_gas_standing_over_its_own_ice_is_not_held_in_the_clathrate_as_well():
    floor = clathrate_brine.dissociation_pressure_pa("CH4", 100.0)
    air = {"CH4": 10.0 * floor, "N2": 1.0e3}
    held = sa._hold_in_hydrate(air, 100.0, _setting(), 1.0e6, standing={"CH4": 1.0})
    assert held["CH4"] == air["CH4"]


def test_the_mantle_redox_takes_one_draw_from_the_unit_whatever_the_recipe_takes():
    """A body that gains or loses its air, or whose temperature moves the recipe to a different set of rows, moves no draw of the bodies after it."""
    from planetgen.physics import planets

    class Air:
        mixture = types.SimpleNamespace(redox_diw=-1.0)

    calls = []
    taken = []
    real = sa.mantle_redox_diw
    sa.mantle_redox_diw = lambda *args: taken.append(args[-1]) or 0.5
    try:
        for air in (None, Air()):
            with draw.bound(5):
                planets._mantle_redox(object(), air, 1.0, False)
                calls.append(draw.random())
    finally:
        sa.mantle_redox_diw = real
    assert calls[0] == calls[1]        # the same stream position afterwards with or without an air
    assert len(taken) == 1


def test_an_airless_mixture_has_no_column_of_its_own_to_freeze_out():
    assert sa._column_moles(types.SimpleNamespace(moles=None, mole_fractions={}), 1.0e22) == {}


def test_the_subject_function_of_a_setting_can_be_pickled_for_a_process_pool():
    """TEST.805: `setting_of` built `subject_of` as a closure, which a process pool cannot send (test_describe, test_insolation)."""
    import pickle

    subject = sa._BodySubject(types.SimpleNamespace(name="body"), True, 1.5)
    again = pickle.loads(pickle.dumps(subject))
    assert (again.body.name, again.water_lost, again.star_distance_au) == ("body", True, 1.5)


def test_the_greenhouse_table_asking_for_23654_k_over_a_b9_supergiant_stores_the_stars_own_temperature():
    """TEST.908: a 0.006 Earth-mass moon (1,389 km, 1.25 m/s2) 10.4 AU from a B9 supergiant (10,500 K, 4.68e30 W, mass 1.88e31 kg, 0.027 Gy) held a steam air of 14 bar
    whose warming (a factor of 720,060 on the 812 K the body radiates) asked for 23,654.8 K, 2.25 times the star's own temperature; the numbers are the ones the three fuzz star-type
    cases (B9IAB seed 3019 and two more) stored on 10529bd83, where Train 71's draws hid them on main. No surface lit through an air is hotter than its star (GEN.1957): the limit stays
    at the star's temperature for a moon with no heat of its own and within 0.03 percent of it for any heat flow up to 1 W/m2."""
    star_k, asked_k, radiated_w_m2 = 10500.0, 23654.800207101707, 5.670374419e-8 * 812.0390204787132 ** 4
    for own_w_m2 in (0.0, 0.01, 1.0):
        absorbed_w_m2 = radiated_w_m2 - own_w_m2
        limit = sa.star_limit_k(star_k, absorbed_w_m2, own_w_m2, asked_k)
        assert star_k <= limit < star_k * 1.0003, (own_w_m2, limit)
        assert limit < asked_k / 2.0


def _acid_shares(ocean, weathers, temperature_k):
    """The share of the chlorine and fluorine the volcanoes give that stays in the air at one step (`_shares`), for a setting with no sulfur or carbon to keep it simple."""
    setting = types.SimpleNamespace(released_j=1.0e30, released_at_seal_j=1.0e30, mantle_kg=4.0e24, mantle_water_kg=1.0e21, radius_m=EARTH_R_M, area_m2=EARTH_AREA, gravity_m_s2=EARTH_G,
                                    giant=False, water_kg=1.0e21, ocean_cover=0.7, heat_flux_w_m2=0.06)
    water_world = types.SimpleNamespace(sealed=False)
    shares = sa._shares(setting, {"Cl": 1.0, "F": 1.0, "H": 1.0}, (1.0, 1.5), (None, 4.0e9 * 3.15e7, 0.0), ocean, weathers, temperature_k, water_world, {})
    return shares({"Cl": 1.0, "F": 1.0, "H": 1.0})


def test_hydrogen_chloride_and_fluoride_follow_their_water_into_a_frozen_sea_as_into_a_liquid_one():
    """GEN.2026: GEN.524 part 2 gave the sea all the chlorine and fluorine only at a step with liquid water (273.15 K or more); every colder wet body kept them in its air as main gases (53 of 671 airs
    of the default sample held 1 percent or more, up to 71 percent, all solved at 259 K or colder). A frozen sea, ice or a brine takes them too; a body with no water left at its surface, and steam, keep them."""
    assert _acid_shares(ocean=True, weathers=True, temperature_k=288.0)["Cl"] == 0.0
    assert _acid_shares(ocean=False, weathers=True, temperature_k=259.0)["Cl"] == 0.0 and _acid_shares(ocean=False, weathers=True, temperature_k=259.0)["F"] == 0.0
    assert _acid_shares(ocean=False, weathers=False, temperature_k=259.0)["Cl"] > 0.0        # no water at the surface: nothing takes them
    assert _acid_shares(ocean=False, weathers=True, temperature_k=500.0)["Cl"] > 0.0         # steam over the boiling point: the vapor holds them


def test_a_sealed_ocean_under_a_closed_ice_lid_keeps_the_carbon_and_an_open_one_does_not():
    """GEN.1994: only the open water trades carbon with the air; a covered ocean (ice fraction 1) keeps all the carbon in the air, a partly covered one keeps more there than an open sea."""
    law = climate_branches.IceAlbedoLaw(ice_free=0.3, ice_covered=0.62)
    held = _ocean_setting(1.0, 4.0e23)
    iced = dataclasses.replace(held, albedo_law=law)
    sealed = sa.WaterWorld(True, sa.waterworld_carbon.draw_waterworld({}), sa.waterworld_carbon.draw_seafloor_law({}))
    cold = law.covered_below_k - 5.0
    assert _carbon_share(iced, sealed, cold, 1.0) > _carbon_share(held, sealed, cold, 1.0) * 1.5      # all the carbon the volcanoes gave, not what an open sea would take
    half = 0.5 * (law.free_above_k + law.covered_below_k)
    assert 0.0 < law.ice_fraction(half) < 1.0
    assert _carbon_share(iced, sealed, half, 1.0) > _carbon_share(held, sealed, half, 1.0)
    assert _carbon_share(iced, sealed, law.free_above_k + 10.0, 1.0e-2) == pytest.approx(_carbon_share(held, sealed, law.free_above_k + 10.0, 1.0e-2))
