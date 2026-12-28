# tests/test_sealed_fuel.py

"""GEN.1825, GEN.2225: the chemical life of an ocean under an ice lid is held by the electrons of its reductants when they are fewer than its heat gives, and an open ocean by its heat (no cap on either)."""

import pytest

from planetgen.physics import life_classes, life_power, life_supply, ocean_oxygen

ICE = {"hydrosphere": "ice-covered ocean", "ocean_depth_km": None, "surface_dose_msv_yr": 0.0, "internal_heat_flux_w_m2": 0.0614, "tidal_flux_w_m2": 0.0,
       "h2_supply": 1.0, "donor_supply": 1.0}
"""A sealed ocean with a heat flow of 0.0614 W/m2 and hydrothermal reductant shares of 1, no water depth counted for the radiolysis."""

CHEMICAL = ("3a", "3b", "4a", "4b", "4c", "8")


def production(class_id, values):
    return life_classes.net_primary_production(life_classes.describe(class_id), {}, None, values)


def carbon(class_id, values):
    return life_power.chemical_carbon(class_id, values)


def test_a_sealed_oceans_fuel_is_four_electrons_a_mol_of_its_reductants_when_that_is_the_smaller_supply():
    electrons = life_power.electron_flux("h2", ICE)
    assert electrons == pytest.approx(min(life_power.body_heat_j_yr_m2(ICE) * life_power.number("h2_electrons_per_joule") * life_supply.contact(ICE) * life_supply.redox_factor("h2_redox", None), 4.0 * ocean_oxygen.sink(ICE)))
    starved = {**ICE, "h2_supply": 0.0, "donor_supply": 0.0}
    assert life_power.electron_flux("h2", starved) == 0.0
    assert production("3a", starved) == 0.0


def test_the_radiolysis_of_a_deep_sealed_sea_fuels_it_with_no_vents():
    deep = {**ICE, "h2_supply": 0.0, "donor_supply": 0.0, "ocean_depth_km": 100.0}
    assert life_power.electron_flux("h2", deep) == pytest.approx(4.0 * ocean_oxygen.radiolysis(deep))
    assert production("3a", deep) > 0.0


def test_the_carbon_of_an_electron_is_the_thermodynamic_yield_of_the_couple():
    assert life_power.carbon_per_electron(16.4) == pytest.approx(0.19 * 16.4 / (479.0 / 4.0))
    assert carbon("4a", ICE) / carbon("3a", ICE) == pytest.approx(
        (life_power.electron_flux("donor", ICE) * life_power.carbon_per_electron(100.0)) / (life_power.electron_flux("h2", ICE) * life_power.carbon_per_electron(16.4)))


def test_a_sealed_ocean_with_more_heat_gets_no_more_fuel_than_its_reductants_give():
    hot = {**ICE, "internal_heat_flux_w_m2": 6.0}
    assert production("3a", hot) == pytest.approx(life_power.carbon_per_electron(16.4) * 4.0 * ocean_oxygen.sink(hot) / life_power.unit_mol_c_m2_yr())     # the reductants are the smaller supply
    assert production("3a", hot) == pytest.approx(production("3a", {**hot, "internal_heat_flux_w_m2": 60.0}))


def test_an_open_ocean_is_held_by_its_heat_with_no_cap():
    one = {**ICE, "hydrosphere": "surface ocean"}
    more = {**one, "internal_heat_flux_w_m2": one["internal_heat_flux_w_m2"] * 100.0}
    assert production("3a", more) == pytest.approx(100.0 * production("3a", one))     # no heat_share_max (the old cap of 10 times Earth's)


def test_a_class_that_is_not_chemical_does_not_read_the_fuel():
    assert life_classes.describe("1a").energy["source"] != "chemical"
    assert "sealed_fuel_efficiency" in life_supply.NUMBERS and "ocean_production_mol_c_m2_yr" in life_supply.NUMBERS
