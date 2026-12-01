# tests/test_companion_law.py

"""GEN.448, GEN.1869: the companions-per-decade law of Moe and Di Stefano ([R3108: Table 13]) as the density the tree draws a pair's period from."""

import math

import numpy as np
import pytest

from planetgen import tuning
from planetgen.generation import companion_law as cl


def test_period_and_separation_are_inverse_and_follow_keplers_third_law():
    # One AU around one solar mass is one year: 365.25 days.
    assert cl.log_period_days(1.0, 1.0) == pytest.approx(math.log10(365.25), abs=2e-3)
    for au, mass in ((0.05, 0.3), (3.0, 2.5), (1.0e4, 40.0)):
        assert cl.separation_au(cl.log_period_days(au, mass), mass) == pytest.approx(au, rel=1e-9)


def test_the_density_passes_through_the_tables_values_at_its_anchors():
    for mass, values in tuning.COMPANIONS_PER_DECADE_BY_PRIMARY_MASS:
        for log_period, value in zip(tuning.COMPANION_LOG_PERIODS_DAYS, values):
            assert cl.companions_per_decade(log_period, mass) == pytest.approx(value, rel=1e-3)


def test_the_density_is_flat_under_the_first_point_and_the_mass_bins_ends_and_rises_with_primary_mass():
    assert cl.companions_per_decade(-2.0, 1.0) == pytest.approx(cl.companions_per_decade(1.0, 1.0))
    assert cl.companions_per_decade(5.0, 0.1) == pytest.approx(cl.companions_per_decade(5.0, 1.0))
    assert cl.companions_per_decade(5.0, 80.0) == pytest.approx(cl.companions_per_decade(5.0, 25.0))
    values = [cl.companions_per_decade(3.0, mass) for mass in (1.0, 2.0, 4.0, 8.0, 16.0, 25.0)]
    assert values == sorted(values)


def test_past_the_last_point_the_last_line_carries_on_while_it_falls_and_never_goes_under_zero():
    # The table's last point is log P 7 (a = 10^3 AU for two solar masses). Every row of the table falls from log P 5 to 7, so the line goes on
    # falling past 7 at its own slope, to a floor of zero, instead of staying at its value there (GEN.1869, a stand-in).
    for mass, values in tuning.COMPANIONS_PER_DECADE_BY_PRIMARY_MASS:
        slope = (values[-1] - values[-2]) / (tuning.COMPANION_LOG_PERIODS_DAYS[-1] - tuning.COMPANION_LOG_PERIODS_DAYS[-2])
        assert slope < 0.0
        at_eight = float(cl.companions_per_decade(8.0, mass))
        assert at_eight == pytest.approx(max(values[-1] + slope, 0.0), rel=1e-6)
        assert at_eight < values[-1]
        assert float(cl.companions_per_decade(30.0, mass)) == 0.0
    grid = np.linspace(1.0, 12.0, 111)
    assert np.all(np.diff(cl.companions_per_decade(grid, 10.0)[grid > 7.0]) <= 0.0)


def test_the_weight_of_a_range_is_the_density_integrated_over_log_period():
    total = 1.55
    low, high = 0.3, 300.0
    grid = np.linspace(cl.log_period_days(low, total), cl.log_period_days(high, total), 4001)
    assert cl.weight(1.0, total, low, high) == pytest.approx(float(np.trapezoid(cl.companions_per_decade(grid, 1.0), grid)), rel=1e-3)
    assert cl.weight(1.0, total, high, low) == 0.0
    inside, outside = cl.weights_in_out(1.0, grid[0], grid[2000], grid[-1])
    assert inside + outside == pytest.approx(cl.weight(1.0, total, low, high), rel=1e-6)


def _log_periods(count, born, log_lo, log_hi, **kwargs):
    rng = np.random.default_rng(11)
    return np.array([cl.sample_log_period(born, log_lo, log_hi, float(u), **kwargs) for u in rng.random(count)])


def test_sampled_periods_stay_inside_the_range_and_follow_the_density():
    found = _log_periods(6000, 1.0, 1.0, 8.0)
    assert found.min() >= 1.0 - 1e-9 and found.max() <= 8.0 + 1e-9
    # The share inside log P 5 to 7 is the density's integral there over the whole range.
    grid = np.linspace(1.0, 8.0, 7001)
    density = cl.companions_per_decade(grid, 1.0)
    whole = float(np.trapezoid(density, grid))
    part = float(np.trapezoid(density[(grid >= 5.0) & (grid <= 7.0)], grid[(grid >= 5.0) & (grid <= 7.0)]))
    assert ((found >= 5.0) & (found <= 7.0)).mean() == pytest.approx(part / whole, abs=0.03)


def test_the_inside_weight_moves_the_share_under_the_edge_and_leaves_the_shape_outside_it():
    plain = _log_periods(6000, 1.0, 1.0, 8.0, edge=3.0)
    heavy = _log_periods(6000, 1.0, 1.0, 8.0, edge=3.0, inside_weight=4.0)
    assert (heavy < 3.0).mean() > (plain < 3.0).mean() + 0.1
    outer_plain, outer_heavy = plain[plain >= 3.0], heavy[heavy >= 3.0]
    assert (outer_plain < 6.0).mean() == pytest.approx((outer_heavy < 6.0).mean(), abs=0.04)


def test_the_tight_weight_thins_the_part_under_a_day_only():
    plain = _log_periods(6000, 1.0, -1.0, 8.0)
    thin = _log_periods(6000, 1.0, -1.0, 8.0, tight_weight=0.25)
    assert (thin < 0.0).mean() < (plain < 0.0).mean()
    assert ((thin >= 0.0) & (thin < 3.0)).mean() > ((plain >= 0.0) & (plain < 3.0)).mean() - 1e-9


def test_the_inside_share_is_the_density_integral_under_the_edge_over_the_whole_range():
    total = 1.55
    share = cl.inside_share(1.0, total, 10.0, 0.05, 20_000.0)
    assert share == pytest.approx(cl.weight(1.0, total, 0.05, 10.0) / cl.weight(1.0, total, 0.05, 20_000.0), rel=1e-9)
    assert 0.0 < share < 1.0
    assert cl.inside_share(1.0, total, 1.0e9, 0.05, 20_000.0) == pytest.approx(1.0)


def test_a_range_with_no_room_gives_its_lower_end():
    assert cl.sample_log_period(1.0, 3.0, 3.0, 0.4) == 3.0
    assert cl.sample_log_period(1.0, 5.0, 2.0, 0.4) == 5.0


def test_the_same_unit_gives_the_same_period():
    assert cl.sample_log_period(2.0, 0.5, 7.0, 0.31, edge=3.0, inside_weight=2.0) == cl.sample_log_period(2.0, 0.5, 7.0, 0.31, edge=3.0, inside_weight=2.0)
