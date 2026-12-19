# src/tests/test_aerial_habitat.py

"""GEN.2092: the temperate liquid water cloud of a thick, hot air as a habitat for the water classes."""

import copy

from planetgen import tuning
from planetgen.physics import aerial_habitat, atmosphere, life_classes
from test_class_5a_cloud_life import EARTH


def steam_world(surface_k=520.0, pressure_pa=5.0e6, water_share=0.3):
    values = copy.deepcopy(EARTH)
    values.update(surface_temperature_k=surface_k, atmospheric_pressure_pa=pressure_pa, hydrosphere="dry", ocean_ph=None, water_activity=None, water_mass_fraction=0.0, gravity_g=1.0)
    values[atmosphere.GAS_FIELD] = {"CO2": pressure_pa * (0.95 - water_share), "N2": pressure_pa * 0.05, "H2O": pressure_pa * water_share}
    return values


def test_a_thick_wet_hot_air_holds_a_temperate_liquid_cloud():
    found = aerial_habitat.layer(steam_world())
    low, high = tuning.AERIAL_HABITAT["window_k"]
    assert found.exists and low <= found.temperature_k <= high and found.pressure_pa >= tuning.AERIAL_HABITAT["min_pa"]


def test_no_layer_for_a_dry_air_a_ground_inside_the_window_or_no_air():
    assert not aerial_habitat.layer(steam_world(water_share=0.0)).exists
    assert not aerial_habitat.layer(steam_world(surface_k=300.0, pressure_pa=1.0e5)).exists
    assert not aerial_habitat.layer(steam_world(pressure_pa=0.0)).exists


def test_the_quantities_and_the_clock_read_the_layer_not_the_ground():
    values = steam_world()
    layer = aerial_habitat.layer(values)
    found = life_classes.quantities(values)
    assert found["temperature_k"] == layer.temperature_k and found["pressure_pa"] == layer.pressure_pa
    assert found["lit_liquid_hours"] == life_classes.AERIAL_LIT_HOURS
    assert life_classes.clock_temperature_k(life_classes.BY_ID["1a"], values) == layer.temperature_k
    dry = steam_world(water_share=0.0)
    assert life_classes.quantities(dry)["temperature_k"] == dry["surface_temperature_k"]


def test_the_upper_limit_of_water_life_rises_with_the_pressure_of_its_habitat():
    """GEN.2093: no shift to the reference pressure, `k_per_decade` per decade over it, never more than `max_k`."""
    limits = tuning.PRESSURE_LIMITS
    assert life_classes.pressure_shift_k(None) == 0.0 and life_classes.pressure_shift_k(limits["reference_pa"]) == 0.0
    assert life_classes.pressure_shift_k(limits["reference_pa"] * 10.0) == limits["k_per_decade"]
    assert life_classes.pressure_shift_k(1.0e15) == limits["max_k"]
    window = life_classes.BY_ID["3a"].windows[0]
    row = life_classes.BY_ID["3a"]
    low = life_classes._window_of(row, window, {}, {"atmospheric_pressure_pa": 1.0e5, "hydrosphere": "surface ocean", "gravity_g": 1.0})
    deep = life_classes._window_of(row, window, {}, {"atmospheric_pressure_pa": 2.0e9, "hydrosphere": "surface ocean", "gravity_g": 1.0})
    assert low["high"] == window["high"] and deep["high"] > window["high"]
    acid = life_classes.BY_ID["5a"]
    assert life_classes._window_of(acid, window, {}, {"atmospheric_pressure_pa": 2.0e9}) is window
