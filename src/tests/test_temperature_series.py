# tests/test_temperature_series.py

"""
GEN.1263: the temperature of every place at every time (`planetgen.physics.seasonal_swing.temperature_series`, on `surface_cycle`'s cells): the energy the cells emit together
(GEN.1931: the series closes on energy, not on the plain mean), the worlds of the research note (a thick-air locked world livable everywhere, a 0.1 bar one about a quarter,
Nitrikin-like at 1 and 0.3 bar), the ocean's damping, the ice laid by place, the filter against a time-stepped integration of the same equation, and the periodic span.
"""

import math

import numpy as np
import pytest

from planetgen.physics import climate_branches, constants, regional_temperature, surface_cycle
from planetgen.physics import seasonal_swing as ss

YEAR_H = 8766.0
EARTH = (24.0, YEAR_H, 23.4, 288.0, 1361.0, 0.30, 101325.0, 9.8, 0.7)
NITRIKIN = (27.9 * 24.0, 28.5 * 24.0, 128.3, 288.0, 1361.0, 0.30, 101325.0, 9.8, 0.0)
SIGMA = constants.STEFAN_BOLTZMANN_CONSTANT
COSMIC_K = constants.COSMIC_BACKGROUND_TEMPERATURE_K


LOCKED_ALBEDO, LOCKED_MEAN_K = 0.30, 285.0
LOCKED_GREENHOUSE_AT_ONE_BAR = 1.13       # the greenhouse quantity of the 285 K world that this fixture has always held under one atmosphere (285 K over its equilibrium 236 K, to the fourth, less one)


def locked_flux(pressure_pa):
    """The flux at which the greenhouse of `pressure_pa` of air (the one atmosphere's in proportion to the pressure) keeps the world at its 285 K."""
    greenhouse = LOCKED_GREENHOUSE_AT_ONE_BAR * pressure_pa / 101325.0
    return 4.0 * SIGMA * (LOCKED_MEAN_K / (1.0 + greenhouse) ** 0.25) ** 4 / (1.0 - LOCKED_ALBEDO)


def locked(pressure_pa):
    """A world that keeps one face to its star at 285 K under `pressure_pa` of air. GEN.2038: the heat the air and the sea carry across such a world is [R2434]'s, which reads the air's
    longwave thickness, which grows with the greenhouse; the greenhouse of a hundredth of an atmosphere is a hundredth of the one atmosphere's, and the flux that keeps the world at its
    285 K is the one that greenhouse needs, where the pressure-only share it had before held every pressure at one flux."""
    return (720.0, 720.0, 0.0, LOCKED_MEAN_K, locked_flux(pressure_pa), LOCKED_ALBEDO, pressure_pa, 9.8, 0.0)


def livable_share(series, low_c=-20.0, high_c=45.0):
    """The share of area and time in the Green band."""
    inside = (series.temperature_k - 273.15 >= low_c) & (series.temperature_k - 273.15 <= high_c)
    return float(np.sum(inside.mean(axis=(1, 2)) * series.grid.row_weight))


def livable_always(series, low_c=-20.0, high_c=45.0):
    inside = (series.temperature_k - 273.15 >= low_c) & (series.temperature_k - 273.15 <= high_c)
    return float(np.sum((inside.mean(axis=2) >= 0.999) * series.grid.row_weight[:, None]) / series.temperature_k.shape[1])


def equilibrium_k(flux, albedo):
    """The temperature a body with no air and no heat of its own radiates at: the one the generator stores for it."""
    return ((1.0 - albedo) * flux / 4.0 / SIGMA) ** 0.25


def zenith_limit_k(world, emissivity=1.0):
    """The hottest a surface of this world can get: all the light of its star at the zenith sent straight back out."""
    return ((1.0 - world[5]) * world[4] / (emissivity * SIGMA)) ** 0.25


MONTH_TURNER = (708.7, YEAR_H, 1.5, equilibrium_k(1361.0, 0.11), 1361.0, 0.11, 0.0, 1.62, 0.0)
"""An airless body that turns once a month under the Sun's light at 1 AU: the Moon's numbers, a check and not an input."""
SLOW_AND_CLOSE = (4222.6, 2111.3, 0.03, equilibrium_k(9083.0, 0.088), 9083.0, 0.088, 0.0, 3.7, 0.0)
"""An airless body that turns three times in two orbits close to its star: Mercury's numbers, a check and not an input."""
LOCKED_AND_BARE = (72.0, 72.0, 0.0, equilibrium_k(2.0e6, 0.1), 2.0e6, 0.1, 0.0, 9.8, 0.0)
"""An airless body that keeps one face to its star, three days out."""


@pytest.mark.parametrize("world", [EARTH, NITRIKIN, locked(101325.0), locked(10132.0), (24.6, 687.0 * 24.0, 25.2, 235.0, 590.0, 0.25, 600.0, 3.7, 0.0),
                                   (12.0, YEAR_H, 30.0, 288.0, 1361.0, 0.30, 30000.0, 9.8, 0.0)])
def test_the_cells_radiate_together_at_the_stored_temperature_and_their_plain_mean_lies_under_it(world):
    """GEN.1931: the series closes on energy. The cells emit together what the stored record takes in, so the mean of their fourth powers is the fourth power of the stored
    temperature; the plain mean is under it, by more the larger the contrast of the hot and cold places."""
    series = ss.temperature_series(*world)
    assert series.radiating_mean_k() == pytest.approx(world[3], rel=5.0e-4)
    assert series.area_time_mean_k() < world[3]
    assert series.emissivity == pytest.approx((1.0 - world[5]) * world[4] / 4.0 / (SIGMA * world[3] ** 4))
    assert series.mean_k.shape == series.temperature_k.shape[:2] and series.mean_k.shape[0] == 12
    assert series.temperature_k.min() >= COSMIC_K
    assert series.temperature_k.max() <= zenith_limit_k(world, series.emissivity) * (1.0 + 1.0e-9)
    assert series.converged


def test_the_plain_mean_falls_under_the_stored_temperature_by_what_the_contrast_costs():
    """An Earth-like world is a kelvin or two under, a thin-air one several, an airless one that turns slowly tens of kelvin (its night side is that cold)."""
    earth, thin, bare = (ss.temperature_series(*world) for world in (EARTH, (24.6, 687.0 * 24.0, 25.2, 210.0, 586.0, 0.25, 600.0, 3.7, 0.0), MONTH_TURNER))
    gaps = [world[3] - series.area_time_mean_k() for world, series in ((EARTH, earth), ((0, 0, 0, 210.0), thin), (MONTH_TURNER, bare))]
    assert 0.5 < gaps[0] < 3.0
    assert 4.0 < gaps[1] < 15.0
    assert 40.0 < gaps[2] < 80.0


@pytest.mark.parametrize("world", [MONTH_TURNER, SLOW_AND_CLOSE, LOCKED_AND_BARE, (3.6, 56.5 * 24.0, 125.0, 558.0, 36454.0, 0.1, 0.0, 9.8, 0.0)])
def test_no_place_of_an_airless_body_is_hotter_than_its_star_can_make_a_black_surface(world):
    """The finding behind GEN.1931. A bare body's stored temperature is its equilibrium temperature, the fourth root of the mean flux; closing the series on the plain mean lowered
    the rock's emission to 0.41 of a black body's (0.24 close in, 0.11 for a body that keeps one face to its star) and gave day sides of 473 K under a zenith limit of 382 K,
    881 K under 618 K and 1.7 times the limit. Closed on energy the emissivity is 1 and the hottest place is at the limit, never over it."""
    series = ss.temperature_series(*world)
    limit = zenith_limit_k(world)
    assert series.emissivity == pytest.approx(1.0)
    assert 0.9 * limit < series.temperature_k.max() <= limit * (1.0 + 1.0e-9)
    assert series.radiating_mean_k() == pytest.approx(world[3], rel=6.0e-3)        # the passes of a hot bare body stop at their tolerance


def test_a_thick_air_locked_world_is_livable_everywhere_and_a_thin_one_about_a_quarter():
    thick, thin, bare = (ss.temperature_series(*locked(p)) for p in (101325.0, 10132.0, 1013.0))
    assert livable_share(thick) == pytest.approx(1.0, abs=0.02)
    assert 0.12 < livable_share(thin) < 0.35
    # GEN.2038: a tenth of an atmosphere with a tenth of its greenhouse is optically thin and carries 15 percent of the contrast ([R2434]) where the pressure-only share gave it half; on this
    # grid the terminator belt alone is livable (7 cells of 36) with that air and with a hundredth of it, so the air's share is what is told apart
    assert livable_share(bare) <= livable_share(thin) and livable_share(bare) < 0.25
    assert bare.share < thin.share < 0.3 and thick.share > 0.9
    equilibrium_k = ((1.0 - LOCKED_ALBEDO) * locked_flux(101325.0) / 4.0 / SIGMA) ** 0.25
    assert thick.share == pytest.approx(regional_temperature.locked_transport_share(101325.0, 9.8, equilibrium_k, LOCKED_GREENHOUSE_AT_ONE_BAR), abs=2.0e-3)


def test_a_locked_world_is_hot_under_its_star_and_cold_away_from_it():
    series = ss.temperature_series(*locked(10132.0))
    columns = series.mean_k.mean(axis=0)
    hottest = int(np.argmax(columns))
    assert hottest in (0, 11)
    assert columns[hottest] - columns.min() > 100.0
    assert columns.min() == pytest.approx(columns[5:7].min(), abs=1.0e-6) or int(np.argmin(columns)) in (5, 6)


def test_nitrikin_like_at_one_bar_is_livable_and_at_a_third_of_a_bar_is_not_always_so():
    full, thin = ss.temperature_series(*NITRIKIN), ss.temperature_series(*NITRIKIN[:6], 30000.0, *NITRIKIN[7:])
    assert livable_share(full) > 0.9
    assert 0.4 < livable_share(thin) < 0.9
    assert livable_always(thin) < 0.2
    assert full.solar_days == pytest.approx(14.25, abs=0.3)
    assert full.span_days == pytest.approx(28.5)


def test_earth_has_cold_poles_and_a_warm_equator_and_the_ocean_damps_its_cycles():
    wet = ss.temperature_series(*EARTH)
    dry = ss.temperature_series(*EARTH[:8], 0.0)
    equator = slice(5, 7)
    assert wet.mean_k[0:2].mean() < wet.mean_k[equator].mean() - 20.0
    assert wet.mean_k[10:12].mean() < wet.mean_k[equator].mean() - 20.0
    swing_wet = np.ptp(wet.temperature_k[equator], axis=2).mean()
    swing_dry = np.ptp(dry.temperature_k[equator], axis=2).mean()
    assert swing_wet < 0.5 * swing_dry
    assert livable_share(wet) > 0.8


def test_a_world_with_no_tilt_has_no_seasons_and_one_that_turns_slowly_swings_more_than_one_that_turns_fast():
    flat = ss.temperature_series(24.0, YEAR_H, 0.0, 288.0, 1361.0, 0.3, 101325.0, 9.8, 0.0)
    slow = ss.temperature_series(60.0 * 24.0, YEAR_H, 5.0, 288.0, 1361.0, 0.3, 101325.0, 9.8, 0.0)
    fast = ss.temperature_series(12.0, YEAR_H, 5.0, 288.0, 1361.0, 0.3, 101325.0, 9.8, 0.0)
    daily = np.ptp(flat.temperature_k[5], axis=1)
    assert np.all(daily < 30.0)
    assert np.ptp(slow.temperature_k[5:7], axis=2).mean() > 2.0 * np.ptp(fast.temperature_k[5:7], axis=2).mean()


def test_ice_is_laid_by_place_to_the_stored_share_and_brightens_the_cold_cells():
    law = climate_branches.IceAlbedoLaw(ice_free=0.25, ice_covered=0.60)
    iced = ss.temperature_series(*EARTH, ice_fraction=0.2, ice_law=law)
    assert float(np.sum(iced.ice_cover.mean(axis=1) * iced.grid.row_weight)) == pytest.approx(0.2, abs=0.01)
    assert iced.ice_cover[0].mean() > iced.ice_cover[5:7].mean()
    assert iced.albedo[0].mean() > iced.albedo[5:7].mean()
    bare = ss.temperature_series(*EARTH, ice_fraction=0.0, ice_law=law)
    assert bare.ice_cover.max() == 0.0 and np.allclose(bare.albedo, 0.25)
    no_law = ss.temperature_series(*EARTH)
    assert no_law.ice_cover.max() == 0.0 and np.allclose(no_law.albedo, EARTH[5])
    assert iced.mean_k[0].mean() < no_law.mean_k[0].mean()


def _stepped(world, capacity, years, max_steps):
    """A time-stepped implicit integration of the same equation with one heat capacity: the reference the filter is held to. Nothing is added to it afterwards either."""
    rotation, orbital, tilt, mean_k, flux, albedo, pressure, gravity, _ = world
    light = surface_cycle.series(rotation, orbital, tilt, None, None, samples_per_day=24, max_steps=max_steps, periodic=True)
    sunlight = np.maximum(light.cosine, 0.0)
    rows, columns, steps = sunlight.shape
    weights = np.repeat(light.grid.row_weight / columns, columns).reshape(rows, columns)
    emission = min((1.0 - albedo) * flux / 4.0 / (SIGMA * mean_k ** 4), 1.0) * SIGMA
    share = min(regional_temperature.transport_share(regional_temperature.column_in_earths(pressure, gravity)), ss.MAX_SHARE)
    carried = 4.0 * emission * mean_k ** 3 * share / (1.0 - share)
    forcing = emission * mean_k ** 4 / float(np.sum(sunlight.mean(axis=2) * weights)) * sunlight
    dt = light.step_days * 86400.0
    state = np.full((rows, columns), mean_k)
    record = np.empty_like(sunlight)
    for _ in range(years):
        for k in range(steps):
            world_mean = float(np.sum(state * weights))
            guess = state.copy()
            for _newton in range(4):
                residual = capacity * (guess - state) / dt - forcing[:, :, k] + emission * guess ** 4 + carried * (guess - world_mean)
                guess = guess - residual / (capacity / dt + 4.0 * emission * guess ** 3 + carried)
            state = guess
            record[:, :, k] = state
    return record


def test_the_filter_agrees_with_a_time_stepped_integration_of_the_same_equation(monkeypatch):
    capacity = 2.0e5
    monkeypatch.setattr(ss, "capacity_by_harmonic", lambda span_s, harmonics, *a, **k: np.full(harmonics, capacity))
    world = (27.9 * 24.0, 28.5 * 24.0, 128.3, 288.0, 1361.0, 0.30, 30000.0, 9.8, 0.0)
    series = ss.temperature_series(*world, max_steps=1500, columns=12, samples_per_day=24, steps_per_year=3000)
    reference = _stepped(world, capacity, 6, 1500)
    assert series.temperature_k.shape == reference.shape
    assert float(np.sqrt(np.mean((series.temperature_k - reference) ** 2))) < 1.0
    assert float(np.max(np.abs(series.temperature_k - reference))) < 4.0


def test_a_cycle_reaches_a_thin_layer_of_the_sea_by_day_and_a_thick_one_by_year():
    year = YEAR_H * 3600.0
    capacity = ss.capacity_by_harmonic(year, 400, 0.0, 9.8, 1.0)
    assert capacity[1] == pytest.approx(ss.WATER_HEAT_CAPACITY_J_M3_K * ss.OCEAN_MIXED_LAYER_M, rel=0.02)
    day = int(round(365.25))
    assert capacity[day] == pytest.approx(ss.WATER_HEAT_CAPACITY_J_M3_K * math.sqrt(ss.OCEAN_EDDY_DIFFUSIVITY_M2_S * 86400.0 / math.pi), rel=0.02)
    assert capacity[day] < 0.1 * capacity[1]
    ground = ss.capacity_by_harmonic(year, 400, 0.0, 9.8, 0.0)
    assert ground[1] == pytest.approx(regional_temperature.GROUND_INERTIA * math.sqrt(year / math.pi))
    assert ss.capacity_by_harmonic(year, 5, 101325.0, 9.8, 0.0)[1] > ground[1]


def test_the_span_holds_whole_orbits_and_whole_solar_days():
    span, day = surface_cycle.periodic_span(28.5, 14.2)
    assert span == pytest.approx(28.5) and day == pytest.approx(14.25)
    span, day = surface_cycle.periodic_span(365.25, 1.0007)
    assert span == pytest.approx(365.25) and 365.25 / day == pytest.approx(365.0)
    assert surface_cycle.periodic_span(30.0, math.inf) == (30.0, math.inf)
    span, day = surface_cycle.periodic_span(30.0, 30.0 * 1000.0)
    assert span == 30.0 and day == math.inf
    span, day = surface_cycle.periodic_span(10.0, 25.0)
    assert span == pytest.approx(50.0) and day == pytest.approx(25.0)
    span, day = surface_cycle.periodic_span(10.0, 3.7)
    assert span / 10.0 <= surface_cycle.MAX_PERIODIC_ORBITS and abs(span / day - round(span / day)) < 1.0e-9
    series = surface_cycle.series(27.9 * 24.0, 28.5 * 24.0, 128.3, periodic=True, max_steps=3000)
    assert series.cosine.shape[2] * series.step_days == pytest.approx(28.5)
    first, last = series.cosine[:, :, 0], series.cosine[:, :, -1]
    assert np.max(np.abs(first - last)) < 0.1


def test_the_series_is_deterministic_and_refuses_what_it_cannot_use():
    first, second = ss.temperature_series(*EARTH), ss.temperature_series(*EARTH)
    assert np.array_equal(first.temperature_k, second.temperature_k)
    with pytest.raises(ss.SeasonalSwingError):
        ss.temperature_series(24.0, YEAR_H, 23.4, 0.0, 1361.0, 0.3, 101325.0, 9.8, 0.7)
    with pytest.raises(ss.SeasonalSwingError):
        ss.temperature_series(24.0, YEAR_H, 23.4, 288.0, 1361.0, 0.3, 101325.0, 9.8, 1.5)
    with pytest.raises(ss.SeasonalSwingError):
        ss.temperature_series(0.0, YEAR_H, 23.4, 288.0, 1361.0, 0.3, 101325.0, 9.8, 0.5)


def test_a_body_with_no_air_has_no_transport_and_the_floor_holds():
    series = ss.temperature_series(24.6 * 24.0, 24.6 * 24.0 * 3.0, 0.0, 250.0, 1361.0, 0.1, 0.0, 1.6, 0.0)
    assert series.share == 0.0
    assert series.temperature_k.min() >= COSMIC_K


# GEN.1950: the coldest a place can be is what the body's own heat keeps it at, not a 20 K that stood in for that heat.

COLD_MOON = (15.510450232411804, 15.510465265756103 * 1031736.5135464674, 32.1906418298757, 9.079300998976642, 1.372e-3, 0.4898, 0.0, 0.014846601769152099 * 9.80665, 0.0)
"""A moon the review's census drew (seed 7039, the first moon of planet 11): 1.6e20 kg of ice and rock stored at 9.08 K, 45 percent of it its star's work and the rest its own heat."""
COLD_MOON_HEAT_W_M2 = 0.00021036438014067593


def test_the_coldest_place_is_what_the_bodys_own_heat_keeps_it_at_and_never_under_the_cosmic_background():
    assert ss.coldest_place_k(0.0, SIGMA) == COSMIC_K == 2.725
    assert ss.coldest_place_k(1.0e-9, SIGMA) == COSMIC_K                                           # a heat that alone gives 0.4 K
    assert ss.coldest_place_k(0.087, SIGMA) == pytest.approx(35.2, abs=0.05)                       # the heat flow of an Earth
    assert ss.coldest_place_k(0.087, SIGMA / 1.6) == pytest.approx(35.2 * 1.6 ** 0.25, abs=0.05)   # under the same blanket as the starlight
    assert ss.coldest_place_k(COLD_MOON_HEAT_W_M2, SIGMA) == pytest.approx(7.80, abs=0.01)


def test_the_map_of_a_body_colder_than_20_k_is_the_bodys_own():
    """GEN.1950: the series held every place at 20 K or more, which is above the whole of this body. With the energy closure of GEN.1931 its map read 11.8 K at every place
    and every hour (the upper bound of the clip, which numpy returns when the lower one is above it) and its passes never settled."""
    series = ss.temperature_series(*COLD_MOON, internal_flux_w_m2=COLD_MOON_HEAT_W_M2)
    assert series.converged and series.passes < 10
    assert series.radiating_mean_k() == pytest.approx(COLD_MOON[3], rel=5.0e-4)                    # the cells radiate together what the body does
    own_k = ss.coldest_place_k(COLD_MOON_HEAT_W_M2, SIGMA)
    assert own_k - 1.0e-9 <= series.temperature_k.min() < COLD_MOON[3] < series.temperature_k.max()         # a night under the stored temperature, a day over it
    assert series.temperature_k.max() <= ((COLD_MOON_HEAT_W_M2 + (1.0 - 0.4898) * 1.372e-3) / SIGMA) ** 0.25      # the star at the zenith and the heat: 11.3 K
    assert series.temperature_k.max() - series.temperature_k.min() > 0.5


@pytest.mark.parametrize("heat, night_k", [(0.5, 54.5), (0.01, 20.5), (0.001, 11.5)])
def test_the_night_side_of_an_airless_world_that_keeps_one_face_to_its_star_is_as_warm_as_its_own_heat(heat, night_k):
    flux, albedo = 2000.0, 0.2
    mean = ((heat + (1.0 - albedo) * flux / 4.0) / SIGMA) ** 0.25
    series = ss.temperature_series(240.0, 240.0, 0.0, mean, flux, albedo, 0.0, 9.8, 0.0, internal_flux_w_m2=heat)
    assert series.converged and series.radiating_mean_k() == pytest.approx(mean, rel=5.0e-4)
    assert series.temperature_k.min() == pytest.approx((heat / SIGMA) ** 0.25, rel=1.0e-6) == pytest.approx(night_k, abs=0.05)     # 0.01 and 0.001 W/m2: at 20 K before


def test_a_row_with_no_heat_stored_has_a_night_side_at_the_cosmic_background():
    series = ss.temperature_series(240.0, 240.0, 0.0, equilibrium_k(2000.0, 0.2), 2000.0, 0.2, 0.0, 9.8, 0.0)
    assert series.converged and series.temperature_k.min() == COSMIC_K
    assert series.radiating_mean_k() == pytest.approx(equilibrium_k(2000.0, 0.2), rel=5.0e-4)


def test_a_body_that_turns_many_times_an_orbit_has_few_columns_and_a_slow_one_has_twelve():
    assert ss.columns_for(24.0, YEAR_H, 23.4) == ss.FEW_COLUMNS
    assert ss.columns_for(27.9 * 24.0, 28.5 * 24.0, 128.3) == surface_cycle.CELL_COLUMNS
    assert ss.columns_for(720.0, 720.0, 0.0) == surface_cycle.CELL_COLUMNS
    assert ss.temperature_series(*EARTH).temperature_k.shape[1] == ss.FEW_COLUMNS
    assert ss.temperature_series(*NITRIKIN).temperature_k.shape[1] == surface_cycle.CELL_COLUMNS


def test_the_default_resolution_gives_the_livable_share_of_the_fine_one_for_the_ten_worlds():
    from tests.test_temperature_coverage import WORLDS
    from planetgen.physics import temperature_coverage as tc
    for name, world in WORLDS.items():
        quick, fine = (tc.coverage(ss.temperature_series(*world, **kw)) for kw in ({}, ss.FINE))
        assert quick.livable_share == pytest.approx(fine.livable_share, abs=0.06), name
        assert quick.blue == pytest.approx(fine.blue, abs=0.06), name


def test_the_series_stays_inside_its_budget_of_points_and_passes():
    """PERF.238: the work of a body is bounded by the points of the series and the passes, whatever the body (the time is measured in the change note)."""
    import time
    worlds = (EARTH, NITRIKIN, locked(10132.0), (24.6, 687.0 * 24.0, 25.2, 235.0, 590.0, 0.25, 600.0, 3.7, 0.0), (3.6, 56.5 * 24.0, 125.0, 558.0, 36454.0, 0.1, 0.0, 9.8, 0.0))
    started = time.perf_counter()
    for world in worlds:
        series = ss.temperature_series(*world)
        rows, columns, steps = series.temperature_k.shape
        assert rows * columns * steps <= 12 * 12 * ss.TEMPERATURE_MAX_STEPS
        assert series.passes <= ss.NONLINEAR_PASSES
    # 26 ms is the median of 310 drawn bodies on a lane machine; the five hardest kinds together take about a second, so 15 s catches a loop that has gone wrong, not a slow machine
    assert time.perf_counter() - started < 15.0
