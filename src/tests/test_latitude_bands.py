# tests/test_latitude_bands.py

"""
GEN.1108 part A: the climate of a body in seven latitude bands (`physics/latitude_bands.py`), a pure function of stored columns. Earth, Uranus, Venus and a locked planet
are test targets, never inputs.
"""

import math

import pytest

from planetgen.physics import constants, latitude_bands as lb

EARTH = dict(surface_temperature_k=288.0, atmospheric_pressure_pa=101325.0, gravity_g=1.0, rotation_period_hours=23.934, axial_tilt_deg=23.44, period_years=1.0)
URANUS_LIKE = dict(EARTH, axial_tilt_deg=97.77, rotation_period_hours=17.24, period_years=84.0)
VENUS = dict(surface_temperature_k=737.0, atmospheric_pressure_pa=9.2e6, gravity_g=0.9, rotation_period_hours=5832.5, axial_tilt_deg=177.4, period_years=0.6152)
LOCKED = dict(surface_temperature_k=270.0, atmospheric_pressure_pa=50000.0, gravity_g=1.0, rotation_period_hours=8766.0 * 0.05, axial_tilt_deg=0.0, period_years=0.05)
ALPHA_EARTH_DEG = 0.267


def radiating_mean_k(bands):
    """The temperature the bands radiate at together: the fourth root of the area mean of their fourth powers."""
    return (sum(b.area_share * b.mean_k ** 4 for b in bands) / sum(b.area_share for b in bands)) ** 0.25


def test_the_seven_bands_tile_the_sphere_with_the_equator_band_in_the_middle():
    bands = lb.compute(EARTH, ALPHA_EARTH_DEG)
    assert [b.name for b in bands] == list(lb.NAMES) and len(bands) == 7
    assert bands[0].from_deg == 90.0 and bands[-1].to_deg == -90.0
    assert bands[3].from_deg == pytest.approx(-bands[3].to_deg) == pytest.approx(lb.BAND_WIDTH_DEG / 2.0)
    for upper, lower in zip(bands, bands[1:]):
        assert upper.to_deg == pytest.approx(lower.from_deg)
    assert sum(b.area_share for b in bands) == pytest.approx(1.0)
    assert [b.area_share for b in bands] == pytest.approx([b.area_share for b in reversed(bands)])


def test_earth_has_twelve_hours_of_day_a_polar_day_of_about_half_a_year_and_cold_poles():
    bands = {b.name: b for b in lb.compute(EARTH, ALPHA_EARTH_DEG)}
    equator, pole = bands["equator"], bands["north_polar"]
    assert equator.day_hours == pytest.approx(12.0, abs=0.15) and equator.night_hours == pytest.approx(12.0, abs=0.15)
    assert equator.longest_day_days == pytest.approx(0.5, abs=0.05) and equator.longest_night_days == pytest.approx(0.5, abs=0.05) and equator.state == lb.CYCLE      # half a solar day
    assert pole.longest_day_days == pytest.approx(184.0, abs=3.0)       # 186 with refraction, which the model leaves out
    assert pole.longest_night_days == pytest.approx(181.0, abs=3.0)       # the star's disk keeps the day the longer; 179 for a point star
    assert pole.state == lb.POLAR
    assert pole.mean_k < bands["north_middle"].mean_k < bands["north_tropic"].mean_k < equator.mean_k
    assert equator.mean_k - pole.mean_k == pytest.approx(50.0, abs=15.0)
    assert bands["north_polar"].mean_k == pytest.approx(bands["south_polar"].mean_k)      # a circular orbit


def test_the_day_and_night_temperatures_straddle_the_mean_and_the_swing_falls_toward_the_poles():
    bands = lb.compute(EARTH, ALPHA_EARTH_DEG)
    for band in bands:
        assert band.night_k < band.mean_k < band.day_k
        assert band.day_k - band.night_k == pytest.approx(band.swing_k)
    swings = [b.swing_k for b in bands[:4]]
    assert swings == sorted(swings)


def test_uranus_has_polar_days_and_nights_of_years_in_every_band():
    bands = lb.compute(URANUS_LIKE, 0.0)
    assert {b.state for b in bands} == {lb.POLAR}
    assert bands[0].longest_day_days == pytest.approx(84.0 * 365.25 / 2.0, rel=0.01)       # the pole: half the 84-year orbit
    assert bands[3].longest_day_days > 365.0                                                  # even the equator band
    assert bands[0].mean_k > bands[3].mean_k       # the poles take more of the year's light than the equator at a tilt past 90 degrees


def test_venus_turns_slowly_backwards_with_a_solar_day_of_117_days():
    bands = {b.name: b for b in lb.compute(VENUS, 0.5)}
    equator = bands["equator"]
    assert equator.day_hours + equator.night_hours == pytest.approx(116.75 * 24.0, rel=0.01)
    assert equator.state == lb.CYCLE
    assert equator.mean_k > bands["north_polar"].mean_k > 650.0      # a thick air column barely lets the poles cool


def test_a_locked_planet_has_rings_from_a_day_side_to_a_night_side():
    bands = lb.compute(LOCKED, 0.5)
    assert [b.name for b in bands] == list(lb.RING_NAMES)
    assert [b.state for b in bands] == [lb.DAY_SIDE] * 3 + [lb.TERMINATOR] + [lb.NIGHT_SIDE] * 3
    assert sum(b.area_share for b in bands) == pytest.approx(1.0)
    temperatures = [b.mean_k for b in bands]
    assert temperatures == sorted(temperatures, reverse=True)
    assert all(b.day_hours is None and b.longest_day_days is None and b.swing_k == 0.0 for b in bands)
    assert min(temperatures) >= 20.0
    assert radiating_mean_k(bands) == pytest.approx(LOCKED["surface_temperature_k"], rel=1e-9)       # no ring of this world is at the floor
    assert max(temperatures) < 2.0 ** 0.5 * LOCKED["surface_temperature_k"]      # the most its star can make of a place it stands over: four times the mean light


def test_the_day_center_of_a_locked_airless_world_is_no_hotter_than_its_star_can_make_it():
    """GEN.1931: the rings were scaled so that their plain mean was the stored temperature, which put the day center of a bare locked world at 2.2 times that temperature. The star
    at the zenith gives four times the mean light, so no place can pass `sqrt(2)` times it; the rings now radiate together what the body does."""
    bands = lb.compute(dict(LOCKED, atmospheric_pressure_pa=0.0), 0.5)
    mean = LOCKED["surface_temperature_k"]
    assert 1.2 * mean < bands[0].mean_k < 2.0 ** 0.5 * mean
    assert bands[-1].mean_k == constants.COSMIC_BACKGROUND_TEMPERATURE_K     # the night side of a row with no heat of its own stored (GEN.1950)
    assert radiating_mean_k(bands) == pytest.approx(mean, rel=1e-3)           # the floor adds the little the night side radiates


def test_the_air_carries_heat_so_a_thin_air_world_has_more_contrast_than_a_thick_one():
    thin = lb.compute(dict(EARTH, atmospheric_pressure_pa=1000.0), ALPHA_EARTH_DEG)
    thick = lb.compute(dict(EARTH, atmospheric_pressure_pa=9.0e6), ALPHA_EARTH_DEG)
    assert thin[3].mean_k - thin[0].mean_k > thick[3].mean_k - thick[0].mean_k


def test_the_bands_radiate_together_what_the_world_does_at_its_stored_temperature():
    """GEN.1931: the stored temperature is the one the body radiates at, so the mean of the fourth powers of the bands is its fourth power and their plain mean lies under it."""
    for values in (EARTH, URANUS_LIKE, VENUS, dict(EARTH, atmospheric_pressure_pa=600.0)):
        bands = lb.compute(values, ALPHA_EARTH_DEG)
        assert radiating_mean_k(bands) == pytest.approx(values["surface_temperature_k"], rel=1e-9)
        assert sum(b.area_share * b.mean_k for b in bands) < values["surface_temperature_k"]
    earth = lb.compute(EARTH, ALPHA_EARTH_DEG)
    assert EARTH["surface_temperature_k"] - sum(b.area_share * b.mean_k for b in earth) == pytest.approx(1.2, abs=0.6)


def test_a_body_without_a_temperature_or_a_spin_has_no_bands():
    assert lb.compute(dict(EARTH, surface_temperature_k=None)) == []
    assert lb.compute(dict(EARTH, rotation_period_hours=None)) == []


def test_the_angular_radius_of_the_star_comes_back_from_the_stored_share_of_time_it_is_up():
    """GEN.1108: the stored mean day share is `(1 + sin alpha) / 2`, so the bands of a stored body see the star the generator saw."""
    assert lb.alpha_deg_of({}) == 0.0 and lb.alpha_deg_of({"day_share_mean": 0.5}) == 0.0
    share = (1.0 + math.sin(math.radians(ALPHA_EARTH_DEG))) / 2.0
    assert lb.alpha_deg_of({"day_share_mean": share}) == pytest.approx(ALPHA_EARTH_DEG)
    assert lb.RING_STATES == (lb.DAY_SIDE, lb.TERMINATOR, lb.NIGHT_SIDE)


RING = dict(ring_inner_km=1.2 * 6371.0, ring_outer_km=2.3 * 6371.0, ring_optical_depth=1.0, radius_km=6371.0)


def test_a_ring_shades_the_bands_behind_it_and_leaves_the_poles_alone():
    """GEN.1055 R8: a tilted world with a broad ring keeps less sunlight in its tropic and equator bands; a pole sees the Sun above the ring."""
    shade = lb.ring_shade(dict(EARTH, **RING), 26.7)
    assert len(shade) == 7 and shade == pytest.approx(list(reversed(shade)))
    assert shade[0] == pytest.approx(1.0) and shade[-1] == pytest.approx(1.0)
    assert shade[3] < shade[2] < shade[1] <= 1.0 and 0.6 < shade[3] < 0.9


def test_the_ring_cools_the_shaded_bands_and_the_mean_of_the_world_stays():
    plain = lb.compute(dict(EARTH, axial_tilt_deg=26.7), ALPHA_EARTH_DEG)
    ringed = lb.compute(dict(EARTH, axial_tilt_deg=26.7, **RING), ALPHA_EARTH_DEG)
    assert ringed[3].mean_k < plain[3].mean_k and ringed[0].mean_k > plain[0].mean_k
    assert radiating_mean_k(ringed) == pytest.approx(radiating_mean_k(plain), rel=1e-9) == pytest.approx(EARTH["surface_temperature_k"], rel=1e-9)


def test_a_thicker_ring_shades_more_and_no_ring_or_no_tilt_shades_nothing():
    thin = lb.ring_shade(dict(EARTH, **dict(RING, ring_optical_depth=0.1)), 26.7)
    thick = lb.ring_shade(dict(EARTH, **RING), 26.7)
    assert thick[3] < thin[3] < 1.0
    assert lb.ring_shade(EARTH, 26.7) is None
    assert lb.ring_shade(dict(EARTH, **dict(RING, ring_optical_depth=0.0)), 26.7) is None
    assert lb.ring_shade(dict(EARTH, **RING), 0.0) is None
    # a world that turns once an orbit has rings of its own (the day side to the night side), and its ring is not asked for
    assert [b.mean_k for b in lb.compute(dict(LOCKED, **RING), 0.0)] == [b.mean_k for b in lb.compute(LOCKED, 0.0)]


def test_the_climate_values_of_a_body_carry_its_ring():
    from planetgen.physics import habitability_world

    class Body:
        ring_inner_km, ring_outer_km, ring_optical_depth = 8000.0, 14000.0, 0.5
    values = habitability_world.values_from_body(Body())
    assert (values["ring_inner_km"], values["ring_outer_km"], values["ring_optical_depth"]) == (8000.0, 14000.0, 0.5)


def longest_spells(latitude, tilt, alpha, orbital_hours, solar_day_hours, **options):
    """`(longest day, longest night, step)` at one latitude from `latitude_bands.spells`."""
    found = lb.spells([latitude], tilt, alpha, orbital_hours, solar_day_hours, **options)
    return float(found.longest_day[0]), float(found.longest_night[0]), found.step


# --- GEN.1260: the longest unbroken day and night of a slow spinner -------------------------------------------------------------

NITRIKIN_LIKE = dict(surface_temperature_k=280.0, atmospheric_pressure_pa=101325.0, gravity_g=1.0, rotation_period_hours=27.9 * 24.0, axial_tilt_deg=127.0,
                     period_years=28.5 / 365.25)
"""dict: A body that turns backwards in 27.9 days round a 28.5-day orbit, so its solar day is 14.1 days (the shape of Nitrikin III, which is a target and never an input)."""


def test_a_slow_spinner_has_an_equator_day_of_half_a_solar_day_and_a_pole_day_of_half_a_year():
    orbital, solar = 28.5 * 24.0, 24.0 / (1.0 / 27.9 + 1.0 / 28.5)
    assert solar == pytest.approx(14.1 * 24.0, rel=0.002)
    day, night, _ = longest_spells(0.0, 127.0, 0.0, orbital, solar)
    assert day == pytest.approx(7.05, abs=0.2) and night == pytest.approx(7.05, abs=0.2)       # about 7.1 days, not 0
    day, night, _ = longest_spells(25.7, 127.0, 0.0, orbital, solar)
    assert day == pytest.approx(8.4, abs=0.3) and night == pytest.approx(8.4, abs=0.3)
    day, night, _ = longest_spells(38.6, 127.0, 0.0, orbital, solar)
    assert day == pytest.approx(17.0, abs=1.5) and night == pytest.approx(17.0, abs=1.5) and day > solar / 24.0      # the star stays up past a solar day
    pole_day, pole_night, _ = longest_spells(90.0, 127.0, 0.0, orbital, solar)
    assert pole_day == pytest.approx(14.25, abs=0.2) and pole_night == pytest.approx(14.25, abs=0.2)       # half the 28.5-day year


def test_the_bands_of_a_slow_spinner_show_the_spell_and_not_the_polar_day_alone():
    bands = {b.name: b for b in lb.compute(NITRIKIN_LIKE, 0.0)}
    solar_days = 14.1
    equator = bands["equator"]
    assert 7.0 < equator.longest_day_days < 8.2 and 7.0 < equator.longest_night_days < 8.2      # read at the band's edge, 12.9 degrees
    assert equator.state == lb.CYCLE
    assert bands["north_tropic"].longest_day_days > solar_days and bands["north_tropic"].state == lb.POLAR       # its poleward edge, 38.6 degrees, sees a day past the solar day
    assert bands["north_middle"].longest_day_days > solar_days and bands["north_middle"].state == lb.POLAR
    assert bands["north_polar"].longest_day_days == pytest.approx(14.25, abs=0.2) and bands["north_polar"].longest_night_days == pytest.approx(14.25, abs=0.2)
    assert all(b.longest_day_days > 0.0 and b.longest_night_days > 0.0 for b in bands.values())


def _closed_form_polar_days(latitude_deg, tilt_deg, alpha, orbital_days):
    """The textbook polar day and night for a fast spinner: the star is up all day while its declination is at least `90 - |latitude| - alpha` (an oracle, not the search)."""
    sin_tilt = math.sin(math.radians(tilt_deg))
    day_ratio = math.cos(math.radians(latitude_deg) + alpha) / sin_tilt
    night_ratio = math.cos(math.radians(latitude_deg) - alpha) / sin_tilt
    day = 0.0 if day_ratio >= 1.0 else (math.pi - 2.0 * math.asin(day_ratio)) / (2.0 * math.pi)
    night = 0.0 if night_ratio >= 1.0 else (math.pi - 2.0 * math.asin(night_ratio)) / (2.0 * math.pi)
    return day * orbital_days, night * orbital_days


def test_the_search_finds_the_textbook_polar_day_and_night_without_a_case_for_it():
    alpha = math.radians(0.267)
    for latitude in (70.0, 80.0, 90.0):
        day, night, step = longest_spells(latitude, 23.44, alpha, 8766.0, 24.0)
        expected = _closed_form_polar_days(latitude, 23.44, alpha, 365.25)
        assert day == pytest.approx(expected[0], abs=2.0) and night == pytest.approx(expected[1], abs=2.0)       # the search adds the day before and the day after the polar one: the sun is up from the sunrise before it to the sunset after


def test_a_body_with_a_year_of_many_thousand_days_is_searched_by_the_same_function():
    alpha = math.radians(0.267)
    day, night, step = longest_spells(90.0, 97.77, 0.0, 84.0 * 8766.0, 17.24)
    assert step > 17.24 / 24.0 / lb._MIN_SAMPLES_PER_DAY      # the steps hold whole solar days, so the search takes the average through a step
    assert day == pytest.approx(84.0 * 365.25 / 2.0, rel=0.01) and night == pytest.approx(84.0 * 365.25 / 2.0, rel=0.01)
    equator = longest_spells(12.9, 97.77, alpha, 84.0 * 8766.0, 17.24)
    assert equator[0] > 365.0       # even the equator has a day of years at that tilt
    short = longest_spells(0.0, 23.44, alpha, 84.0 * 8766.0, 17.24)
    assert short[0] == pytest.approx(17.24 / 48.0, rel=0.1)       # a tilt of 23 degrees leaves the equator its half solar day


def test_the_day_and_night_of_a_band_are_the_mean_length_of_a_stretch_not_half_a_solar_day_at_every_latitude():
    bands = {b.name: b for b in lb.compute(NITRIKIN_LIKE, 0.0)}
    equator = bands["equator"]
    assert equator.day_hours == pytest.approx(14.1 * 24.0 / 2.0, rel=0.03) and equator.night_hours == pytest.approx(14.1 * 24.0 / 2.0, rel=0.03)      # about 7 days
    polar = bands["north_polar"]
    assert polar.day_hours > 1.2 * equator.day_hours and polar.night_hours > 1.2 * equator.night_hours      # the long stretches near the pole pull the mean up
    earth = {b.name: b for b in lb.compute(EARTH, ALPHA_EARTH_DEG)}
    assert earth["north_polar"].day_hours > 20.0 and earth["equator"].day_hours == pytest.approx(12.0, abs=0.15)      # a polar day of months is one stretch


def test_the_mean_is_the_time_up_over_the_number_of_stretches():
    orbital, solar = 28.5 * 24.0, 24.0 / (1.0 / 27.9 + 1.0 / 28.5)
    found = lb.spells([0.0, 25.7, 90.0], 127.0, 0.0, orbital, solar)
    assert list(found.mean_day) == pytest.approx([7.05, 6.9, 14.25], abs=0.4) and list(found.mean_night) == pytest.approx([7.05, 7.0, 14.25], abs=0.4)
    assert all(found.mean_day <= found.longest_day + 1e-9) and all(found.mean_night <= found.longest_night + 1e-9)


def test_the_climate_values_of_a_body_carry_the_share_of_the_time_its_star_is_up():
    """TEST.606: the hours of the bands are worked with the star's angular radius, which comes from the stored `day_share_mean`. A body scored at
    generation gave `values_from_body` without it (a point star), so a re-score from the stored row (which has it) gave other hours, 18.297 against 18.487."""
    from planetgen.physics import habitability_world, regional_temperature

    share = (1.0 + math.sin(math.radians(0.9))) / 2.0       # a star of 0.9 degrees, as a wide binary's close companion shows

    class Body:
        surface_temperature = 288.0
        atmospheric_pressure = 101325.0
        gravity = 1.0
        rotation_period_hours = 23.934
        axial_tilt_deg = 23.44
        period = 1.0
        day_share_mean = share
    values = habitability_world.values_from_body(Body())
    assert values["day_share_mean"] == share
    row = {**EARTH, "day_share_mean": share}                  # what the stored row gives a re-score
    assert regional_temperature.compute(values) == regional_temperature.compute(row)
    assert regional_temperature.compute(values) != regional_temperature.compute({**EARTH})


# GEN.1969: the body's own heat is in its stored temperature (GEN.1932) and has no pattern, so only the starlight's part of the balance is spread by the light.

SIGMA = constants.STEFAN_BOLTZMANN_CONSTANT
FAR_ICE_WORLD = dict(surface_temperature_k=20.915984797745903, atmospheric_pressure_pa=0.0, gravity_g=0.13077289580462087, rotation_period_hours=22.981876287799285,
                     axial_tilt_deg=31.930250519838236, period_years=4194.937623822609, greenhouse_factor=0.0, climate_heat_flux_w_m2=0.010852088505694048)
"""The body the review's census found (seed 7109, planet 14): 0.014 Earth masses of rock and ice 222 au from a white dwarf, kept at 20.9 K by its own heat. Its star gives it
27 millionths of its balance."""


def _with_heat(values, share):
    """`values` with the own heat that is `share` of its surface balance, at a greenhouse quantity of 0.5."""
    return dict(values, greenhouse_factor=0.5, climate_heat_flux_w_m2=share * SIGMA * values["surface_temperature_k"] ** 4 / 1.5)


@pytest.mark.parametrize("values", [EARTH, URANUS_LIKE, VENUS, LOCKED])
def test_a_body_with_no_heat_of_its_own_keeps_the_bands_it_had_to_the_last_bit(values):
    plain = lb.compute(values, ALPHA_EARTH_DEG)
    # GEN.2038: a world that keeps one face to its star shares its heat by the air's longwave thickness ([R2434]), which is read from the greenhouse quantity, so the quantity given
    # is part of what such a world's bands are; every other body reads it only to tell its own heat's share
    with_greenhouse = lb.compute(dict(values, greenhouse_factor=0.5), ALPHA_EARTH_DEG)
    for heat in ({}, {"climate_heat_flux_w_m2": None}, {"climate_heat_flux_w_m2": 0.0}):
        assert lb.compute(dict(values, greenhouse_factor=0.5, **heat), ALPHA_EARTH_DEG) == with_greenhouse
    assert lb.compute(dict(values, climate_heat_flux_w_m2=0.05), ALPHA_EARTH_DEG) == plain       # a heat with no greenhouse quantity to work the balance from is not read
    if not lb.rt.star_stands_still(values):
        assert with_greenhouse == plain


def test_a_body_its_own_heat_keeps_warm_has_no_contrast_its_star_cannot_make():
    mean = FAR_ICE_WORLD["surface_temperature_k"]
    as_before = lb.compute(dict(FAR_ICE_WORLD, climate_heat_flux_w_m2=None))
    assert as_before[0].mean_k == pytest.approx(19.14, abs=0.01) and as_before[3].mean_k == pytest.approx(21.76, abs=0.01)       # the whole temperature spread by the light
    bands = lb.compute(FAR_ICE_WORLD)
    assert all(abs(b.mean_k - mean) < 1e-4 for b in bands)                               # its star moves no band by a ten-thousandth of a kelvin
    assert bands[0].mean_k < bands[1].mean_k < bands[2].mean_k < bands[3].mean_k         # what contrast there is, is still the light's
    assert all(0.0 < b.swing_k < 1e-6 for b in bands) and as_before[3].swing_k > 0.01
    assert radiating_mean_k(bands) == pytest.approx(mean, rel=1e-12)
    assert [b.state for b in bands] == [b.state for b in as_before] and [b.day_hours for b in bands] == [b.day_hours for b in as_before]       # the sky is what it was


@pytest.mark.parametrize("values", [EARTH, URANUS_LIKE, dict(EARTH, atmospheric_pressure_pa=0.0)])
def test_the_more_of_the_balance_is_the_bodys_own_heat_the_less_the_bands_differ(values):
    mean = values["surface_temperature_k"]
    contrasts, swings = [], []
    for share in (0.0, 0.1, 0.5, 0.9, 0.999, 2.0):                                        # the last: a heat over the whole balance is read as all of it
        bands = lb.compute(_with_heat(values, share), ALPHA_EARTH_DEG)
        assert radiating_mean_k(bands) == pytest.approx(mean, rel=1e-12)                 # the bands still radiate what the body does (GEN.1931)
        contrasts.append(max(b.mean_k for b in bands) - min(b.mean_k for b in bands))
        swings.append(bands[3].swing_k)
    assert all(a > b for a, b in zip(contrasts, contrasts[1:])) and all(a > b for a, b in zip(swings, swings[1:]))
    assert contrasts[-1] == pytest.approx(0.0, abs=1e-12) and swings[-1] == 0.0          # all its own heat: one temperature everywhere, at every hour
    assert contrasts[1] == pytest.approx(0.9 * contrasts[0], rel=0.06)                   # a tenth of the balance takes about a tenth of the contrast


@pytest.mark.parametrize("values", [EARTH, dict(EARTH, atmospheric_pressure_pa=0.0), URANUS_LIKE, VENUS])
def test_a_band_takes_the_heat_and_its_share_of_the_light(values):
    plain = lb.compute(values, ALPHA_EARTH_DEG)
    mean, share = values["surface_temperature_k"], 0.4
    bands = lb.compute(_with_heat(values, share), ALPHA_EARTH_DEG)
    for before, after in zip(plain, bands):       # the heat is added as heat: a band that radiated `p` of the mean balance radiates `f + (1 - f) p`, with an air or with none
        assert (after.mean_k / mean) ** 4 == pytest.approx(share + (1.0 - share) * (before.mean_k / mean) ** 4, rel=1e-12)


def test_a_little_heat_moves_a_night_side_the_air_keeps_warm_by_no_more_than_it_can_warm_it():
    # the review's census, seed 7043 planet 2: an ocean world that keeps one face to its star under 0.9 bar, 276 K, with 1.7 parts in ten thousand of its balance its own heat
    # (0.035 W/m2). The heat was put in before the air's share at first, and the fourth root of so small a share lifted the night rings 3.2 K and changed the world's class.
    world = dict(surface_temperature_k=275.9581201145863, atmospheric_pressure_pa=89235.97386577378, gravity_g=1.3577905123717826, rotation_period_hours=24.0 * 20.0,
                 axial_tilt_deg=0.0, period_years=20.0 / 365.25, greenhouse_factor=0.5514262928617661)
    plain = lb.compute(world)
    bands = lb.compute(dict(world, climate_heat_flux_w_m2=0.03526590088277713))
    # GEN.2038: the night side stood at 250 K under the pressure-only share (0.9 of the contrast); [R2434]'s share for this air (0.9 bar, greenhouse 0.55, 1.36 g) is 0.75 and it stands at 222 K
    assert plain[-1].state == lb.NIGHT_SIDE and plain[-1].mean_k == pytest.approx(222.1, abs=0.1)
    assert 0.0 < bands[-1].mean_k - plain[-1].mean_k < 0.02                              # the night side: warmer by what the heat can do, hundredths of a kelvin
    assert 0.0 < plain[0].mean_k - bands[0].mean_k < 0.02                                # the day center gives it up
    assert all(abs(after.mean_k - before.mean_k) < 0.02 for before, after in zip(plain, bands))
    assert radiating_mean_k(bands) == pytest.approx(world["surface_temperature_k"], rel=1e-12)


def test_the_night_side_of_a_locked_world_is_as_warm_as_its_own_heat_keeps_it():
    airless = dict(LOCKED, atmospheric_pressure_pa=0.0)
    mean = airless["surface_temperature_k"]
    cold = lb.compute(airless)
    assert cold[-1].mean_k == constants.COSMIC_BACKGROUND_TEMPERATURE_K and cold[-1].state == lb.NIGHT_SIDE       # no heat of its own stored: the cosmic background (GEN.1950)
    warm = lb.compute(_with_heat(airless, 0.5))
    assert warm[-1].mean_k == pytest.approx(mean * 0.5 ** 0.25, rel=1e-12) and warm[-2].mean_k == warm[-1].mean_k       # no light reaches the night: the heat alone, 227 K
    assert warm[0].mean_k < cold[0].mean_k and warm[0].mean_k > mean                     # the day center is nearer the mean
    assert radiating_mean_k(warm) == pytest.approx(mean, rel=1e-12)
    assert [b.state for b in warm] == [b.state for b in cold]




def test_the_stored_bands_are_read_off_the_temperature_of_every_place():
    """GEN.1954: the mean and the swing of a band are read off the series of the world's temperature (GEN.1265) wherever the series and the bands agree on whether the star
    stands still. The test of that was the other way round, so every ordinary body stored the analytic law's bands and the series was read only where the two disagree."""
    from planetgen.physics import regional_temperature as rt, temperature_coverage as tc
    for values in (dict(EARTH, bond_albedo=0.3, greenhouse_factor=0.63, ground_ocean_fraction=0.7, day_share_mean=0.5),
                   dict(LOCKED, bond_albedo=0.3, greenhouse_factor=0.4, day_share_mean=0.5)):
        series = tc.series_of_values(values)
        analytic = lb.compute(values, lb.alpha_deg_of(values))
        assert series is not None and math.isfinite(series.solar_days) != (analytic[0].state in lb.RING_STATES)       # the two agree
        out = rt.compute(values)
        read = tc.band_climate(series)
        assert all(math.isfinite(mean) for mean, _ in read)
        for number, ((mean, swing), band) in enumerate(zip(read, analytic), 1):
            assert out[rt.column(number, "mean_k")] == pytest.approx(mean, rel=1e-12)
            assert out[rt.column(number, "swing_k")] == pytest.approx(swing, rel=1e-12)
            assert out[rt.column(number, "state")] == band.state and out[rt.column(number, "day_hours")] == band.day_hours       # the hours and the state stay the bands' own
        assert any(abs(out[rt.column(number, "mean_k")] - band.mean_k) > 0.1 for number, band in enumerate(analytic, 1))            # and they are not the analytic law's numbers
        assert out["temp_mean_swing_k"] == pytest.approx(sum(band.area_share * swing for band, (_, swing) in zip(analytic, read)) / sum(band.area_share for band in analytic), rel=1e-12)


def test_the_bands_keep_their_own_climate_where_the_series_disagrees_on_the_star_standing_still(monkeypatch):
    """GEN.1954: the guard's own case. A series that holds the star still (no solar day) for a body whose bands are latitude bands would give ring numbers to latitude bands,
    so it is dropped and the bands keep the analytic law's climate."""
    import dataclasses
    from planetgen.physics import regional_temperature as rt, temperature_coverage as tc
    values = dict(EARTH, bond_albedo=0.3, greenhouse_factor=0.63, ground_ocean_fraction=0.7, day_share_mean=0.5)
    series = tc.series_of_values(values)
    still = dataclasses.replace(series, solar_days=math.inf)
    monkeypatch.setattr(tc, "series_of_values", lambda _values: still)
    out = rt.compute(values)
    for number, band in enumerate(lb.compute(values, lb.alpha_deg_of(values)), 1):
        assert out[rt.column(number, "mean_k")] == band.mean_k and out[rt.column(number, "swing_k")] == band.swing_k

MOON = dict(surface_temperature_k=250.0, atmospheric_pressure_pa=0.0, gravity_g=0.165, rotation_period_hours=655.72, axial_tilt_deg=1.54, period_years=655.72 / 8766.0,
            solar_day_hours=708.73, days_per_year=8766.0 / 708.73)
"""dict: A moon held by its planet, as its row stores it: it turns once a month (27.3 days), its star rises every 29.5 days, and the year of its star is its planet's, 365.25 days."""


def test_the_year_of_a_moons_star_is_its_planets_year_and_not_its_month():
    """GEN.1966: a moon's own orbit is of its planet. Its solar day and its days in a year (`daylight`) were counted in the planet's year, and their product gives it back; a body
    that stores neither is on its own orbit of its star."""
    from planetgen.physics import regional_temperature as rt
    assert rt.star_year_hours(MOON) == pytest.approx(8766.0, rel=1e-12)
    assert rt.star_year_hours(EARTH) == pytest.approx(8766.0, rel=1e-12)
    assert rt.star_year_hours({"rotation_period_hours": 10.0}) is None
    assert rt.is_locked(MOON["rotation_period_hours"], MOON["period_years"])       # it is locked to what it orbits, its planet
    assert not rt.star_stands_still(MOON)                                           # and its star rises and sets all the same
    assert rt.star_stands_still(LOCKED) and not rt.star_stands_still(EARTH)
    assert not rt.star_stands_still({"rotation_period_hours": 10.0})


def test_a_moon_locked_to_its_planet_has_days_and_nights_and_the_seasons_of_its_planets_year():
    """GEN.1966: the bands tested "the star stands still" against the body's own orbit, so a moon that turns once a month had the rings of a permanent day side and night side,
    with no hours. Its star rises and sets every 29.5 days: it has the seven latitude bands, about two weeks of day at the equator, and a polar day of half its planet's year."""
    bands = lb.compute(MOON)
    assert [b.name for b in bands] == list(lb.NAMES)
    assert all(b.state not in lb.RING_STATES for b in bands)
    equator = bands[lb.BAND_COUNT // 2]
    assert equator.day_hours == pytest.approx(708.73 / 2.0, rel=0.02) and equator.night_hours == pytest.approx(708.73 / 2.0, rel=0.02)
    assert bands[0].longest_day_days == pytest.approx(365.25 / 2.0, rel=0.1)        # the pole's day is half the planet's year, not half the month (13.7 days)
    assert equator.swing_k > 100.0                                                   # bare ground through two weeks of night
    # a moon that turns on its own, 62 days round a planet whose year is 329 years: its polar day is half that year (it was stored as 31 days, half the month)
    free = dict(MOON, rotation_period_hours=28.3, period_years=62.19 / 365.25, axial_tilt_deg=7.2, solar_day_hours=28.3, days_per_year=120120.0 * 24.0 / 28.3)
    assert lb.compute(free)[0].longest_day_days == pytest.approx(120120.0 / 2.0, rel=0.05)
