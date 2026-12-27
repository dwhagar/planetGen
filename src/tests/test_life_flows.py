"""Life flows (GEN.2130 closure, GEN.2133 ladder)."""

import pytest

from planetgen.physics import life_flows


def test_photosynthesis_and_respiration_at_equal_flux_close_to_the_water_and_nothing_else():
    fluxes = {"oxygenic_photosynthesis": 10.0, "aerobic_respiration": 10.0}
    assert life_flows.residuals(fluxes) == {"species": {}, "elements": {}}


def test_burial_is_the_unmatched_flux_and_the_air_exchange_closes_it():
    fluxes = {"oxygenic_photosynthesis": 10.0, "aerobic_respiration": 9.0}
    left = life_flows.residuals(fluxes)
    assert left["species"] == {"CH2O": pytest.approx(1.0), "O2": pytest.approx(1.0), "CO2": pytest.approx(-1.0), "H2O": pytest.approx(-1.0)}
    assert left["elements"] == {}       # the carbon that is buried is the carbon the air gave: the elements close with no exchange at all
    closed = life_flows.residuals(fluxes, exchanged={"CH2O": 1.0, "O2": 1.0, "CO2": -1.0, "H2O": -1.0})        # one mole buried, one of oxygen to the air, one of each taken in
    assert closed == {"species": {}, "elements": {}}


def test_a_flow_that_makes_carbon_from_nothing_fails_the_element_count():
    left = life_flows.residuals({"supply:hydrogen_acetylene_supply": 1.0})      # acetylene given and nothing takes it: two carbons made from nowhere
    assert left["species"] == {"C2H2": pytest.approx(1.0)}
    assert left["elements"] == {"C": pytest.approx(2.0)}


def test_an_acid_base_pair_is_one_pool():
    # a reaction that gives bicarbonate and one that takes carbon dioxide at the same flux close the pool
    fluxes = {"oxygenic_photosynthesis": 1.0, "aerobic_respiration": 1.0}
    net = life_flows.species_balance(fluxes)
    assert net["CO2"] == pytest.approx(0.0) and net["O2"] == pytest.approx(0.0)


def test_an_abiotic_reaction_and_a_supply_are_named_with_their_prefix():
    net = life_flows.species_balance({"supply:" + next(iter(life_flows.life_air.ABIOTIC_SUPPLIES.values()))["supply"]: 2.0})
    assert sum(net.values()) == pytest.approx(2.0)
    with pytest.raises(KeyError):
        life_flows.species_balance({"supply:nothing": 1.0})


def test_the_ladder_falls_by_the_efficiency_each_step():
    assert life_flows.ladder(1000.0, 3) == pytest.approx([1000.0, 100.0, 10.0, 1.0])
    with pytest.raises(ValueError):
        life_flows.ladder(1.0, 2, efficiency=1.5)


def test_levels_above_the_floor_count_from_the_producers():
    assert life_flows.steps_above(1000.0, 1.0) == 3
    assert life_flows.steps_above(999.0, 1.0) == 2
    assert life_flows.steps_above(0.5, 1.0) == 0
    assert life_flows.steps_above(100.0, 100.0) == 0
