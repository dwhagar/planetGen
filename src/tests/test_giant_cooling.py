"""
GEN.1982: the heat a giant radiates of its own, from the evolution models of [R0252] (`planetgen.physics.giant_cooling`), and the
way `rogue_surface` joins it to the brown dwarf track. Jupiter, Saturn and Neptune are checks and are not inputs.
"""

import math

import pytest

from planetgen.physics import constants, giant_cooling as gc, giant_cooling_tables as tables, mass_boundaries, rogue_surface as rs

JUPITER_KG = constants.JUPITER_MASS_TO_KG


def test_the_grid_nodes_come_back_as_published():
    for z in tables.Z_GRID:
        for i, age in enumerate(tables.AGES_GY):
            for j, mass in enumerate(tables.MASSES_EARTH[z]):
                assert gc.log_luminosity_sol(mass, z, age) == pytest.approx(tables.LOG_L[z][i][j], abs=1e-9)


def test_a_planet_cools_with_age_and_a_heavier_one_is_brighter_at_every_composition():
    for z in (0.02, 0.1, 0.5, 0.9):
        for mass in (10.0, 50.0, 318.0):
            ages = [gc.log_luminosity_sol(mass, z, age) for age in (0.05, 0.5, 2.0, 4.5, 7.0, 12.0)]
            assert ages == sorted(ages, reverse=True)
        masses = [gc.log_luminosity_sol(m, z, 4.5) for m in (10.0, 30.0, 100.0, 300.0)]
        assert masses == sorted(masses)


def test_neptune_saturn_and_jupiter_are_near_the_models_without_being_inputs():
    """Measured: Neptune 0.433 W/m2 over 24,622 km (log L -11.07), Saturn 2.0 W/m2 (-9.65), Jupiter 5.4 W/m2 (-9.07), the last two with
    the helium's rain on top of the contraction the models hold."""
    assert gc.log_luminosity_sol(17.1, 0.9, 4.5) == pytest.approx(-11.07, abs=0.15)
    assert gc.log_luminosity_sol(95.2, 0.2, 4.5) == pytest.approx(-9.65, abs=0.6)
    assert gc.log_luminosity_sol(317.8, 0.1, 4.5) == pytest.approx(-9.07, abs=0.3)


def test_the_age_is_held_under_the_youngest_isochrone_and_runs_on_past_the_oldest_by_the_last_slope():
    assert gc.log_luminosity_sol(100.0, 0.1, 0.001) == pytest.approx(gc.log_luminosity_sol(100.0, 0.1, 0.01))
    slope = (gc.log_luminosity_sol(100.0, 0.1, 7.0) - gc.log_luminosity_sol(100.0, 0.1, 5.0)) / math.log(7.0 / 5.0)
    assert gc.log_luminosity_sol(100.0, 0.1, 14.0) == pytest.approx(gc.log_luminosity_sol(100.0, 0.1, 7.0) + slope * math.log(2.0))


def test_a_share_of_heavy_elements_outside_the_tables_takes_the_edge_and_a_mix_runs_between_two_tables():
    assert gc.log_luminosity_sol(50.0, 0.001, 4.5) == pytest.approx(gc.log_luminosity_sol(50.0, 0.02, 4.5))
    assert gc.log_luminosity_sol(50.0, 0.99, 4.5) == pytest.approx(gc.log_luminosity_sol(50.0, 0.9, 4.5))
    low, high = (gc.log_luminosity_sol(50.0, z, 4.5) for z in (0.1, 0.5))
    assert gc.log_luminosity_sol(50.0, 0.3, 4.5) == pytest.approx(0.5 * (low + high))


def test_the_watts_are_the_solar_luminosity_times_the_table():
    assert gc.luminosity_w(100.0, 0.1, 4.5) == pytest.approx(10.0 ** gc.log_luminosity_sol(100.0, 0.1, 4.5) * constants.SOLAR_LUMINOSITY)


def test_a_giant_between_the_models_and_the_deuterium_limit_runs_straight_in_log_mass_between_them():
    top = gc.TOP_MASS_EARTH * constants.EARTH_MASS_TO_KG
    at_top = rs._giant_luminosity_w(top, 4.5, 0.05)
    limit = mass_boundaries.kg("deuterium_burning_limit")
    at_limit = rs._giant_luminosity_w(limit, 4.5, 0.05)
    middle = math.sqrt(top * limit)
    assert rs._giant_luminosity_w(middle, 4.5, 0.05) == pytest.approx(math.sqrt(at_top * at_limit), rel=1e-6)
    assert at_top == pytest.approx(gc.luminosity_w(gc.TOP_MASS_EARTH, 0.05, 4.5))


def test_a_giant_with_no_composition_given_takes_the_heavy_element_laws_median():
    mass = 100.0
    share = rs.default_heavy_fraction(mass)
    assert 0.01 <= share <= 0.9
    assert rs._giant_luminosity_w(mass * constants.EARTH_MASS_TO_KG, 4.5) == pytest.approx(
        rs._giant_luminosity_w(mass * constants.EARTH_MASS_TO_KG, 4.5, share))
