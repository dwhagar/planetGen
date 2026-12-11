"""The water ice a small body still holds after its age (GEN.1991, [R5394])."""

import dataclasses
import math

import pytest

from planetgen.physics import belt_member, comet_ice_budget, constants, dry_oxidation, ice_retention as ir

YEAR = constants.SECONDS_PER_YEAR
SNOW_LINE_AU = 2.7


def test_the_ice_table_starts_at_the_surface_and_ends_at_the_center():
    assert ir.ice_table_radius(0.0) == pytest.approx(1.0)
    assert ir.ice_table_radius(1.0) == 0.0
    assert ir.ice_table_radius(3.0) == 0.0
    assert 0.0 < ir.ice_table_radius(0.5) < 1.0


def test_the_paper_s_milestones_hold():
    """Half the ice volume is gone at t/t_D = 2 - 3/cbrt(4) = 0.11, and an eighth is left at t_D / 2 [R5394]."""
    assert ir.ice_table_radius(2.0 - 3.0 / 4.0 ** (1.0 / 3.0)) ** 3 == pytest.approx(0.5, abs=0.005)
    assert ir.ice_table_radius(0.5) ** 3 == pytest.approx(0.125, abs=0.005)


def test_desiccation_time_goes_as_the_radius_squared_and_falls_steeply_with_temperature():
    t = comet_ice_budget.disk_temperature_k(3.0, SNOW_LINE_AU)
    assert ir.desiccation_time_s(2000.0, t) == pytest.approx(4.0 * ir.desiccation_time_s(1000.0, t))
    assert ir.desiccation_time_s(1000.0, t + 10.0) < 0.2 * ir.desiccation_time_s(1000.0, t)


def test_a_few_kilometre_body_of_the_outer_belt_keeps_its_ice_for_the_age_of_the_system():
    """[R5394]: bodies of about 3 km and over at 2.5 AU and out hold ice over the age of the system; a hundred metres has lost it."""
    t = comet_ice_budget.disk_temperature_k(3.2, SNOW_LINE_AU)
    assert ir.retained_fraction(100.0, t, 4.6e9 * YEAR) == 0.0
    assert 0.2 < ir.retained_fraction(1.0e4, t, 4.6e9 * YEAR) < 1.0
    assert ir.retained_fraction(1.0e4, t, 1.0e8 * YEAR) > ir.retained_fraction(1.0e4, t, 4.6e9 * YEAR)


def test_a_cold_body_loses_nothing():
    t = comet_ice_budget.disk_temperature_k(30.0, SNOW_LINE_AU)
    assert ir.retained_fraction(100.0, t, 1.0e10 * YEAR) == pytest.approx(1.0)


def test_a_younger_system_has_lost_less():
    t = comet_ice_budget.disk_temperature_k(3.0, SNOW_LINE_AU)
    assert ir.retained_fraction(1000.0, t, 1.0e8 * YEAR) > ir.retained_fraction(1000.0, t, 4.0e9 * YEAR)


def test_retain_scales_only_the_water_ice_and_keeps_the_sum():
    grains = {"forsterite": 0.4, "complex_organics": 0.1, "water_ice": 0.4, "nh4cl": 0.1}
    kept = ir.retain(grains, 0.5)
    assert math.fsum(kept.values()) == pytest.approx(1.0)
    assert kept["water_ice"] / kept["forsterite"] == pytest.approx(0.5 * 0.4 / 0.4)
    assert kept["nh4cl"] / kept["complex_organics"] == pytest.approx(1.0)
    assert "water_ice" not in ir.retain(grains, 0.0)
    assert ir.retain({"forsterite": 1.0}, 0.3) == {"forsterite": 1.0}
    with pytest.raises(ValueError):
        ir.retain(grains, 1.5)


def _dry(age_gy):
    host = dataclasses.replace(dry_oxidation.reference_ratios(), age_gy=age_gy)
    return dry_oxidation.belt_dry(1000.0, 3.2, SNOW_LINE_AU, 3.0e-5, host)


def test_a_small_member_has_lost_its_ice_and_a_large_one_has_not():
    dry = _dry(4.6)
    small = belt_member.kept_grains("P", dry, 1.0e12, 3.2, SNOW_LINE_AU, 0.5)
    large = belt_member.kept_grains("P", dry, 1.0e19, 3.2, SNOW_LINE_AU, 0.5)
    assert "water_ice" not in small
    assert large["water_ice"] == pytest.approx(dry.taxon_grains()["P"]["water_ice"], rel=0.02)
    assert math.fsum(small.values()) == pytest.approx(1.0)


def test_a_belt_with_no_star_age_keeps_what_it_was_made_with():
    dry = _dry(None)
    assert belt_member.kept_grains("P", dry, 1.0e12, 3.2, SNOW_LINE_AU, 0.5) == dry.taxon_grains()["P"]


def test_a_member_in_a_colder_place_keeps_more_than_one_in_a_warmer_one():
    dry = _dry(4.6)
    warm = belt_member.kept_grains("P", dry, 1.0e15, 3.2, SNOW_LINE_AU, 0.5).get("water_ice", 0.0)
    cold = belt_member.kept_grains("P", dry, 1.0e15, 5.0, SNOW_LINE_AU, 0.5).get("water_ice", 0.0)
    assert cold > warm


def test_a_dry_taxon_is_unchanged():
    dry = _dry(4.6)
    assert belt_member.kept_grains("S", dry, 1.0e12, 3.2, SNOW_LINE_AU, 0.5) == dry.taxon_grains()["S"]


def _limit_k(formula, column_kg_m2, age_s, partial_pa=0.0):
    """The warmest temperature at which the exposed ice still stands, K, by bisection."""
    low, high = 20.0, 400.0
    for _ in range(60):
        mid = 0.5 * (low + high)
        if ir.exposed_ice_stands(formula, mid, column_kg_m2, age_s, partial_pa):
            low = mid
        else:
            high = mid
    return low


def test_exposed_ice_loses_what_the_hertz_knudsen_flux_says():
    """GEN.2029: 4 mm a year at 160 K, 26 cm a year at 180 K and 115 m a year at 220 K for water ice in a vacuum."""
    for temperature, meters_a_year in ((160.0, 4.0e-3), (180.0, 0.26), (220.0, 115.0)):
        loss_m_a_year = ir.exposed_loss_rate_kg_m2_s("H2O", temperature) * YEAR / 917.0
        assert loss_m_a_year == pytest.approx(meters_a_year, rel=0.15), temperature
    assert ir.exposed_loss_rate_kg_m2_s("H2O", 220.0) > 1.0e4 * ir.exposed_loss_rate_kg_m2_s("H2O", 160.0)
    flux = ir.exposed_loss_rate_kg_m2_s("H2O", 200.0)
    assert ir.exposed_loss_rate_kg_m2_s("H2O", 200.0, partial_pa=0.5 * ir.saturation_pressure_pa(200.0)) == pytest.approx(0.5 * flux)
    assert ir.exposed_loss_rate_kg_m2_s("H2O", 200.0, partial_pa=2.0 * ir.saturation_pressure_pa(200.0)) == 0.0, "air that holds more vapor than the ice's pressure takes none"


def test_the_temperature_ice_stands_at_in_a_vacuum_follows_the_body_not_one_number():
    """GEN.2029: 130 to 145 K for the bodies of the census (a small body holds a tenth of its mass as water for 4.5 Gyr), lower for a thin layer, and never 220 K."""
    age = 4.5e9 * YEAR
    small = _limit_k("H2O", ir.surface_column_kg_m2(0.2, 0.22), age)             # a 500 km body, a fifth water
    ceres = _limit_k("H2O", ir.surface_column_kg_m2(0.25, 0.28), age)
    mars_like = _limit_k("H2O", ir.surface_column_kg_m2(0.001, 3.7), age)
    comet = _limit_k("H2O", ir.surface_column_kg_m2(0.3, 1.0e-4), age)
    assert 135.0 < small < 145.0 and 135.0 < ceres < 145.0 and 125.0 < mars_like < 140.0
    assert comet < small and comet < mars_like, "a thin layer is gone at a lower temperature"
    assert _limit_k("H2O", ir.surface_column_kg_m2(0.2, 0.22), 1.0e6 * YEAR) > small + 20.0, "a young body keeps it to a higher one"
    assert all(limit < 150.0 for limit in (small, ceres, mars_like, comet))


def test_any_other_ice_follows_its_own_vapor_pressure_and_the_air_over_it():
    age = 4.5e9 * YEAR
    column = ir.surface_column_kg_m2(0.05, 0.22)
    assert ir.exposed_ice_stands("CO2", 60.0, column, age) and not ir.exposed_ice_stands("CO2", 140.0, column, age)
    assert ir.exposed_ice_stands("CO2", 140.0, column, age, partial_pa=570.0 * 1.2), "the air holds as much vapor as the ice makes: no loss"
    assert not ir.exposed_ice_stands("XeF6", 50.0, column, age), "an ice with no vapor pressure law does not stand"
    assert not ir.exposed_ice_stands("CH4", 227.0, column, age), "above the critical temperature of methane there is no ice"
    assert not ir.exposed_ice_stands("CO", 134.0, column, age)
    with pytest.raises(ValueError):
        ir.exposed_ice_stands("H2O", 100.0, -1.0, age)
    with pytest.raises(ValueError):
        ir.surface_column_kg_m2(0.1, 0.0)
