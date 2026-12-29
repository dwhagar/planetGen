# tests/test_roche_overflow.py

"""GEN.2214: Roche-lobe overflow of `physics/roche_overflow.py`: the rate continuous at the lobe, a lobe-filling hot giant and a lobe-filling rocky body with air, and the end states."""

import math

import pytest

from planetgen.physics import constants, roche_overflow as ro

EARTH_M, EARTH_R = constants.EARTH_MASS_TO_KG, constants.EARTH_RADIUS_M
SUN_KG, AU = constants.SOLAR_MASS_TO_KG, constants.AU_TO_M


def test_rate_is_continuous_at_the_lobe_and_grows_with_the_excess():
    args = dict(gas_kg=1.0e25, body_mass_kg=1.0e26, scale_height=1.0e6)
    below = ro.overflow_rate_kg_s(radius_m=1.0e8 - 1.0, lobe_m=1.0e8, **args)
    above = ro.overflow_rate_kg_s(radius_m=1.0e8 + 1.0, lobe_m=1.0e8, **args)
    assert above == pytest.approx(below, rel=1e-4)
    assert ro.overflow_rate_kg_s(radius_m=1.2e8, lobe_m=1.0e8, **args) > ro.overflow_rate_kg_s(radius_m=1.1e8, lobe_m=1.0e8, **args)
    far_below = ro.overflow_rate_kg_s(radius_m=0.5e8, lobe_m=1.0e8, **args)
    assert 0.0 <= far_below < below


def test_a_gas_far_inside_its_lobe_loses_nothing():
    assert ro.overflow_rate_kg_s(1.0e25, 1.0e26, 5.0e7, 1.0e8, 1.0e6) < 1.0e-20 * ro.overflow_rate_kg_s(1.0e25, 1.0e26, 1.0e8 - 1.0, 1.0e8, 1.0e6)


def _giant(radius_inflation=1.0):
    core = 10.0 * EARTH_M
    return core, 1.0 * EARTH_M * 20.0, lambda total, gas: 3.0e7 * radius_inflation * (total / (30.0 * EARTH_M)) ** -0.1, lambda total, gas, radius: 5.0e5


def test_a_hot_giant_filling_its_lobe_ends_as_a_core():
    core, gas, radius_of, height = _giant()
    separation = 0.005 * AU
    lobe = ro.lobe_radius_m(separation, core + gas, SUN_KG)
    assert radius_of(core + gas, gas) > lobe
    result = ro.strip(core, gas, 1.0e9, separation, SUN_KG, radius_of, height, 6.0e6)
    assert result.filled and result.core and not result.disrupted
    assert result.gas_kg == 0.0 and result.lost_kg == pytest.approx(gas, rel=1e-9)
    assert result.core_kg == core


def test_a_giant_far_from_its_star_keeps_all_its_gas():
    core, gas, radius_of, height = _giant()
    result = ro.strip(core, gas, 1.0e10, 1.0 * AU, SUN_KG, radius_of, height, 6.0e6)
    assert not result.filled and result.lost_kg == 0.0 and result.gas_kg == gas


def test_a_rocky_body_with_a_thin_air_inside_its_lobe_is_stripped_to_bare_rock():
    core, gas = 1.0 * EARTH_M, 1.0e-4 * EARTH_M
    separation = 0.004 * AU
    lobe = ro.lobe_radius_m(separation, core + gas, SUN_KG)
    radius_of = lambda total, g: 1.2 * lobe + 0.0 * total
    result = ro.strip(core, gas, 1.0e6, separation, SUN_KG, radius_of, lambda *a: 1.0e5, 0.5 * lobe)
    assert result.filled and result.lost_kg == pytest.approx(gas, rel=1e-9)


def test_a_core_that_fills_the_lobe_is_disrupted():
    core, gas = 1.0 * EARTH_M, 1.0e-3 * EARTH_M
    separation = 1.0e8
    result = ro.strip(core, gas, 1.0e3, separation, SUN_KG, lambda t, g: 2.0e7, lambda *a: 1.0e5, EARTH_R)
    assert result.disrupted and result.core_kg == 0.0 and result.lost_kg == pytest.approx(core + gas)


def test_what_leaves_is_split_by_mass_share_and_held_to_what_is_held():
    held = {"H2": 1.0e24, "He": 1.0e23}
    mass = {"H2": 0.002016, "He": 0.004003}
    taken = ro.split_moles(0.5 * (1.0e24 * 0.002016 + 1.0e23 * 0.004003), held, mass)
    assert taken["H2"] == pytest.approx(0.5e24, rel=1e-9) and taken["He"] == pytest.approx(0.5e23, rel=1e-9)
    assert ro.split_moles(1.0e40, held, mass) == held
