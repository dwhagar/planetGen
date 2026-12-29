# tests/test_planet_spiral_in.py

"""GEN.2215: the tidal spiral-in of `physics/planet_spiral_in.py`: the closed form against the stepped path, the corotation sign, and the four fates."""

import pytest

from planetgen.physics import constants, planet_spiral_in as si

SUN_KG, SUN_R = constants.SOLAR_MASS_TO_KG, 6.957e8
JUP_KG, JUP_R = 1.898e27, 7.1492e7
AU = constants.AU_TO_M


def test_the_stepped_path_follows_the_closed_form_of_a_slow_star():
    a0 = 0.02 * AU
    time = si.inspiral_time_yr(a0, JUP_KG, SUN_KG, SUN_R, q_prime=1.0e6)
    assert time > 0.0
    half = si.evolve(a0, 0.5 * time, JUP_KG, JUP_R, SUN_KG, SUN_R, 0.0, q_prime=1.0e6)
    assert half.fate in (si.KEPT, si.STRIPPING)
    expected = (a0 ** 6.5 - 6.5 * (a0 ** 6.5 - SUN_R ** 6.5) / (13.0 / 2.0) * 0.5) ** (1.0 / 6.5)
    assert half.semi_major_axis_m == pytest.approx(expected, rel=2e-2)


def test_a_hot_jupiter_falls_in_and_is_engulfed_when_the_star_is_given_time():
    a0 = 0.02 * AU
    time = si.inspiral_time_yr(a0, JUP_KG, SUN_KG, SUN_R, q_prime=1.0e6)
    result = si.evolve(a0, 3.0 * time, JUP_KG, JUP_R, SUN_KG, SUN_R, 0.0, q_prime=1.0e6)
    assert result.fate in (si.ENGULFED, si.DISRUPTED)
    assert result.years < 3.0 * time


def test_a_planet_outside_corotation_moves_out_and_one_at_corotation_stays():
    a = 0.1 * AU
    n = si.mean_motion_s(a, SUN_KG)
    assert si.rate_m_s(a, JUP_KG, SUN_KG, SUN_R, 0.0) < 0.0
    assert si.rate_m_s(a, JUP_KG, SUN_KG, SUN_R, 2.0 * n) > 0.0
    assert si.rate_m_s(a, JUP_KG, SUN_KG, SUN_R, n) == pytest.approx(0.0, abs=1e-30)


def test_a_far_planet_does_not_move_in_the_age_of_the_universe():
    result = si.evolve(1.0 * AU, 1.4e10, constants.EARTH_MASS_TO_KG, constants.EARTH_RADIUS_M, SUN_KG, SUN_R, 0.0)
    assert result.fate == si.KEPT and result.semi_major_axis_m == pytest.approx(1.0 * AU, rel=1e-6)


def test_the_four_fates_by_orbit():
    m, r = JUP_KG, JUP_R
    assert si.fate_at(0.9 * SUN_R, m, r, SUN_KG, SUN_R) == si.ENGULFED
    limit = si.roche_limit_m(r, m, SUN_KG)
    assert si.fate_at(max(1.01 * SUN_R, 0.99 * limit), m, r, SUN_KG, SUN_R) in (si.DISRUPTED, si.STRIPPING, si.KEPT)
    assert si.fate_at(0.5 * limit, m, r, SUN_KG, 0.1 * limit) == si.DISRUPTED
    assert si.fate_at(1.0 * AU, m, r, SUN_KG, SUN_R) == si.KEPT
    outside = 1.1 * limit
    gas = 1.05 * outside * si.roche.roche_lobe_fraction(m, SUN_KG)
    assert si.fate_at(outside, m, r, SUN_KG, SUN_R, gas_radius_m=gas) == si.STRIPPING
    assert si.fate_at(outside, m, r, SUN_KG, SUN_R, gas_radius_m=0.5 * gas) == si.KEPT
