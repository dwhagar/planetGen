# tests/test_light_series.py

"""GEN.2172: the light series library (`physics/light_series.py`): a lone star gives today's value, a companion's swing matches `insolation.companion_swing`, a pass gives the closed-form flux."""

import math

import pytest

from planetgen.physics import constants
from planetgen.physics import daylight
from planetgen.physics import insolation
from planetgen.physics import light_series as ls

L_SUN = constants.SOLAR_LUMINOSITY


def test_a_lone_star_on_a_circle_gives_the_inverse_square_value_with_no_swing():
    s = ls.orbit_statistics(L_SUN, 1.0, 0.0)
    assert s.mean == pytest.approx(ls.SOLAR_CONSTANT_W_M2) and s.minimum == pytest.approx(s.maximum) and s.flux_variation == pytest.approx(0.0, abs=1e-9)


def test_an_eccentric_orbit_has_the_known_mean_and_extremes():
    e = 0.3
    s = ls.orbit_statistics(L_SUN, 1.0, e, samples=7200)
    assert s.mean == pytest.approx(ls.SOLAR_CONSTANT_W_M2 / math.sqrt(1.0 - e * e), rel=1e-3)
    assert s.maximum == pytest.approx(ls.SOLAR_CONSTANT_W_M2 / (1.0 - e) ** 2, rel=1e-3)
    assert s.minimum == pytest.approx(ls.SOLAR_CONSTANT_W_M2 / (1.0 + e) ** 2, rel=1e-3)


def test_the_time_over_a_threshold_is_the_fraction_of_the_cycle():
    s = ls.orbit_statistics(L_SUN, 1.0, 0.5, thresholds={"runaway": 1.5 * ls.SOLAR_CONSTANT_W_M2}, samples=3600)
    r_threshold = math.sqrt(1.0 / 1.5)
    # time at r < r_threshold from Kepler's equation: E from r = a (1 - e cos E)
    cos_e = (1.0 - r_threshold) / 0.5
    big_e = math.acos(cos_e)
    expected = (2.0 * (big_e - 0.5 * math.sin(big_e))) / (2.0 * math.pi)
    assert s.time_above["runaway"] == pytest.approx(expected, abs=2e-3)
    assert s.time_above["runaway"] + s.time_below["runaway"] == pytest.approx(1.0, abs=1e-2)


def test_a_companion_at_fifty_au_reproduces_the_swing_of_the_insolation_module():
    host_l, comp_l = 1.0, 0.5
    series = ls.companion_orbit_series(host_l * L_SUN, 1.0, 0.0, comp_l * L_SUN, 50.0, 0.5, samples=3600)
    stats = ls.statistics(series)
    expected = insolation.companion_swing(host_l, 1.0, comp_l, 25.0, 75.0)
    assert stats.flux_variation == pytest.approx(expected, rel=2e-2)
    assert stats.source_shares[0] > 0.99


def test_a_pass_at_half_an_au_gives_four_times_the_solar_constant():
    assert ls.pass_flux_w_m2(L_SUN, 0.5) == pytest.approx(4.0 * ls.SOLAR_CONSTANT_W_M2)


def test_a_g_star_at_five_au_gives_four_percent_of_the_sun_at_one_au():
    assert ls.pass_flux_w_m2(L_SUN, 5.0) / ls.SOLAR_CONSTANT_W_M2 == pytest.approx(0.04)


def test_the_shadow_record_mean_matches_the_daylight_module_and_the_longest_span_is_the_central_pass():
    record = ls.shadow_record(400000.0, 70000.0, 5.0, 300.0)
    assert record["mean_share"] == pytest.approx(daylight.parent_shadow_share(400000.0, 70000.0, 5.0), rel=0.02)
    assert record["longest_dark_hours"] == pytest.approx(daylight.longest_eclipse_hours(400000.0, 70000.0, 300.0))
    assert 0.0 < record["eclipse_season_share"] <= 1.0 and max(record["share_by_season"]) == pytest.approx(daylight.shadow_share_at(400000.0, 70000.0, 0.0), rel=0.05)


def test_a_moon_inclined_out_of_the_shadow_has_a_season_only_part_of_the_year():
    seasonal = ls.shadow_record(400000.0, 70000.0, 30.0, 300.0)
    flat = ls.shadow_record(400000.0, 70000.0, 0.0, 300.0)
    assert seasonal["eclipse_season_share"] < flat["eclipse_season_share"] == 1.0


def test_bad_inputs_are_refused():
    with pytest.raises(ls.LightSeriesError):
        ls.orbit_statistics(-1.0, 1.0, 0.0)
    with pytest.raises(ls.LightSeriesError):
        ls.flux_series((L_SUN,), ((1.0, 2.0), (1.0, 2.0)))
    with pytest.raises(ls.LightSeriesError):
        ls.kepler_distances(1.0, 1.0, 10)
