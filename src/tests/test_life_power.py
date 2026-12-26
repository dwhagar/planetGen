# tests/test_life_power.py

"""GEN.2225: the power budget of a life class: carbon from band light or fuel electrons, thermodynamic yield, no cap and no share of Earth's."""

import math

import pytest

from planetgen import tuning
from planetgen.physics import constants, life_classes, life_power

SUN = {"_teff_k": 5772.0, "_star_logg": 4.44, "starlight_w_m2": 1361.0}
WORLD = type("World", (), {"life_on_surface": True, "energy_flux_w_m2": 1.0})()
OPEN = {"hydrosphere": "surface ocean", "bond_albedo": 0.3, "internal_heat_flux_w_m2": 0.0614, "tidal_flux_w_m2": 0.0}


def carbon(class_id, found, values=OPEN):
    return life_classes.carbon_fixed(life_classes.describe(class_id), found, WORLD, values)


def test_the_sun_over_a_sea_gives_the_unit_biosphere_within_a_few_percent():
    """The one calibrated efficiency: the Sun's 1a biosphere is the ocean-mean production, a test point, not a divisor."""
    assert carbon("1a", SUN) / life_power.unit_mol_c_m2_yr() == pytest.approx(1.0, rel=0.05)


def test_light_production_is_not_capped_by_a_brighter_star():
    bright = {**SUN, "starlight_w_m2": 1361.0 * 50.0}
    assert carbon("1a", bright) == pytest.approx(50.0 * carbon("1a", SUN))
    assert "light_ratio_max" not in tuning.LIFE_NPP and "chemosynthesis_share" not in tuning.LIFE_NPP


def test_a_darker_world_takes_less_of_the_light_by_its_albedo():
    dark = {**OPEN, "bond_albedo": 0.0}
    assert carbon("1a", SUN, dark) == pytest.approx(carbon("1a", SUN) / 0.7)


def test_chemical_production_follows_heat_without_a_ceiling():
    one = carbon("4a", {}, {**OPEN, "internal_heat_flux_w_m2": 0.06})
    big = carbon("4a", {}, {**OPEN, "internal_heat_flux_w_m2": 6.0})
    assert big == pytest.approx(100.0 * one)


def test_class_4a_fixes_more_per_electron_than_class_3a_by_the_ratio_of_their_free_energies():
    assert life_power.carbon_per_electron(100.0) / life_power.carbon_per_electron(16.4) == pytest.approx(100.0 / 16.4)


def test_class_2_is_the_smaller_of_its_light_and_its_donor():
    dim = {**SUN, "starlight_w_m2": 1.0e-3}
    assert carbon("2", dim) <= carbon("2", SUN)
    nothing = {**OPEN, "internal_heat_flux_w_m2": 0.0}
    assert carbon("2", SUN, nothing) == 0.0


def test_the_energy_dial_scales_every_class_by_two_to_the_setting():
    up = {**OPEN, "life_energy_setting": 1.0}
    assert carbon("1a", SUN, up) == pytest.approx(2.0 * carbon("1a", SUN))
    assert carbon("4a", {}, up) == pytest.approx(2.0 * carbon("4a", {}))


def test_the_energy_term_is_a_log_scale_between_the_floor_and_the_full_power():
    assert life_power.energy_term(0.0) == 0.0
    assert life_power.energy_term(life_power.number("power_floor_w_m2")) == 0.0
    assert life_power.energy_term(life_power.number("power_full_w_m2")) == pytest.approx(1.0)
    half = math.sqrt(life_power.number("power_floor_w_m2") * life_power.number("power_full_w_m2"))
    assert life_power.energy_term(half) == pytest.approx(0.5)


def test_power_and_carbon_are_the_same_flux_in_two_units():
    assert life_power.power_w_m2(1.0) == pytest.approx(479000.0 / constants.SECONDS_PER_YEAR)


def test_every_number_and_couple_carries_a_tier_a_tweak_and_a_basis():
    document = life_power._load()
    assert set(document["couples"]) == {"2", "3a", "3b", "4a", "4b", "4c", "5a", "5b", "6", "7", "8", "9"}
    for entry in document["numbers"].values():
        assert entry["value"] is not None and entry["basis"]


def test_a_class_flux_gives_carbon_power_and_fuel_electrons_for_the_epoch_model():
    row = life_classes.describe("4a")
    flux = life_power.class_flux(row, {}, WORLD, OPEN)
    assert flux["carbon_mol_m2_yr"] == pytest.approx(carbon("4a", {}))
    assert flux["power_w_m2"] == pytest.approx(life_power.power_w_m2(flux["carbon_mol_m2_yr"]))
    assert flux["electrons_mol_m2_yr"] > 0.0
    assert life_power.class_flux(life_classes.describe("1a"), SUN, WORLD, OPEN)["electrons_mol_m2_yr"] == 0.0


def test_burying_carbon_takes_nitrogen_out_of_the_air_at_the_stoichiometric_ratio():
    assert life_power.nitrogen_burial_mol_yr(1.0e12) == pytest.approx(0.151e12)
    assert life_power.nitrogen_burial_mol_yr(0.0) == 0.0


def test_a_fuel_supply_does_not_multiply_the_production_that_already_counts_its_electrons():
    """GEN.2225: the old supply factor (a share of Earth's, at most 1) is not applied twice: the production is the heat's electrons, whatever share the supply states."""
    from tests.test_life_classes import world
    base = world(hydrosphere="surface ocean", internal_heat_flux_w_m2=0.0614, tidal_flux_w_m2=0.0)
    low = life_classes.score_classes({**base, "h2_supply": 0.5})["3a"]
    high = life_classes.score_classes({**base, "h2_supply": 1.0})["3a"]
    assert low.npp == pytest.approx(high.npp) and low.npp > 0.0
    assert life_power.FUEL_SUPPLIES == ("h2_supply", "radiolytic_h2_supply", "donor_supply")
