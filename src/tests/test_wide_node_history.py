# tests/test_wide_node_history.py

"""GEN.2140: the wide-node pericentre walk (`physics/wide_node_history.py`): determinism, its drivers and the planet-loss calibration."""

import math
import random

import pytest

from planetgen.physics import wide_node_history as w

MASS, RHO2, SIGMA, STRETCH = 1.5, 0.029, 40.0, 2.85e-30


def tau_of(a):
    return w.combined_time_yr(w.diffusion_time_yr(a, MASS, RHO2, SIGMA), w.tide_time_yr(a, MASS, STRETCH))


def test_the_same_seed_and_node_give_the_same_walk_and_another_node_a_different_one():
    one = w.walk(10000.0, 0.5, tau_of(10000.0), 1.0e10, "s", 1)
    assert one == w.walk(10000.0, 0.5, tau_of(10000.0), 1.0e10, "s", 1)
    assert one != w.walk(10000.0, 0.5, tau_of(10000.0), 1.0e10, "s", 2)


def test_a_node_at_or_under_the_wide_edge_keeps_its_ellipse():
    result = w.walk(500.0, 0.4, 1.0e9, 1.0e10, "s", 1)
    assert result == w.Walk(500.0 * 0.6, 0.0, 0.4)


def test_no_age_or_no_disturbance_keeps_the_ellipse():
    assert w.walk(10000.0, 0.4, 1.0e9, 0.0, "s", 1).q_min_au == pytest.approx(6000.0)
    assert w.walk(10000.0, 0.4, math.inf, 1.0e10, "s", 1).q_min_au == pytest.approx(6000.0)


def test_the_smallest_pericentre_never_exceeds_the_start_and_the_time_lies_in_the_age():
    for node in range(20):
        r = w.walk(8000.0, 0.3, tau_of(8000.0), 5.0e9, "s", node)
        assert r.q_min_au <= 8000.0 * 0.7 + 1e-9 and 0.0 <= r.t_min_yr <= 5.0e9 and 0.0 <= r.e_end < 1.0


def test_a_wider_pair_is_disturbed_faster():
    assert w.diffusion_time_yr(30000.0, MASS, RHO2, SIGMA) < w.diffusion_time_yr(3000.0, MASS, RHO2, SIGMA)
    assert w.tide_time_yr(30000.0, MASS, STRETCH) < w.tide_time_yr(3000.0, MASS, STRETCH)


def test_the_two_drivers_add_as_squares_of_rates_and_infinity_drops_out():
    assert w.combined_time_yr(3.0, 4.0) == pytest.approx(2.4)
    assert w.combined_time_yr(math.inf, 4.0) == 4.0 and w.combined_time_yr(math.inf, math.inf) == math.inf
    assert w.diffusion_time_yr(1000.0, MASS, 0.0, SIGMA) == math.inf and w.tide_time_yr(1000.0, MASS, 0.0) == math.inf


def test_the_thermal_eccentricity_is_the_square_root_of_the_uniform_number():
    assert w.thermal_eccentricity(0.25) == 0.5
    with pytest.raises(w.WideNodeError):
        w.thermal_eccentricity(1.0)


def test_the_planet_loss_share_of_sun_like_systems_with_a_wide_companion_matches_the_study():
    """Companions log-uniform from 1,000 to 30,000 AU, thermal eccentricity, 10 Gyr: 30 to 60 percent unseat an outer giant at 30 AU; 15 to 35 percent reach a pericentre that strips planets to 5 AU."""
    rng = random.Random(1)
    n, giants, inner = 600, 0, 0
    for node in range(n):
        a = 10 ** rng.uniform(3.0, math.log10(30000.0))
        e0 = w.thermal_eccentricity(rng.random())
        r = w.walk(a, e0, tau_of(a), 1.0e10, "calibration", node)
        giants += r.q_min_au < w.lost_planet_pericentre_au(30.0)
        inner += r.q_min_au < w.lost_planet_pericentre_au(5.0)
    assert 0.30 <= giants / n <= 0.60
    assert 0.15 <= inner / n <= 0.35


def test_bad_inputs_are_refused():
    with pytest.raises(w.WideNodeError):
        w.walk(-1.0, 0.1, 1.0, 1.0, "s", 1)
    with pytest.raises(w.WideNodeError):
        w.walk(5000.0, 1.0, 1.0, 1.0, "s", 1)
