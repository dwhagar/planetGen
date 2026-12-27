# tests/test_air_life.py

"""GEN.2241 (epoch-stepped air, slice E5): a class's fluxes read the air and give gas back (`physics/air_life.py`)."""

import pytest

from planetgen.physics import air_integrator, air_life as life, air_state as ledger
from planetgen.physics.air_state import AIR, CRUST, LOST, OCEAN, AirState

G, R = 9.80665, 6.371e6


def _world(oxygen=0.0, hydrogen=0.0, sulfide=0.0):
    state = AirState()
    for species, moles in (("N2", 1.4e20), ("CO2", 2.0e19), ("Ar", 1.6e18), ("O2", oxygen), ("H2", hydrogen), ("H2S", sulfide)):
        if moles:
            state.add(AIR, species, moles)
    state.add(OCEAN, "H2O", 7.0e22)
    return state


def _same(before, after):
    assert after.elements() == pytest.approx(before.elements(), rel=1e-9)
    assert after.electrons() == pytest.approx(before.electrons(), rel=1e-9, abs=1e6)


def test_every_reaction_of_life_balances_atoms_and_electrons():
    for name in life.REACTIONS:
        state = AirState()
        for (place, species), per_carbon in life.REACTIONS[name].items():
            if per_carbon < 0:
                state.add(place, species, 10.0)
        flux = life.life_flux(state, name, 1.0)
        ledger.check_balanced(flux)


def test_oxygenic_photosynthesis_makes_oxygen_and_organic_carbon_from_carbon_dioxide_and_water():
    state = _world()
    after = ledger.apply(state, life.life_flux(state, "oxygenic", 1.0e18))
    assert after.get(AIR, "O2") == pytest.approx(1.0e18) and after.get(OCEAN, "CH2O") == pytest.approx(1.0e18)
    assert after.get(AIR, "CO2") == pytest.approx(2.0e19 - 1.0e18)
    _same(state, after)


def test_a_class_needing_a_reagent_the_air_lacks_does_nothing_and_the_order_of_life_is_what_the_reagents_allow():
    state = _world()
    assert not life.can_run(state, "sulfide") and not life.can_run(state, "respiration") and life.can_run(state, "oxygenic")
    assert all(t.moles == 0 for t in life.life_flux(state, "sulfide", 1.0e18).terms)
    state = ledger.apply(state, life.life_flux(state, "oxygenic", 1.0e18))
    state = ledger.apply(state, life.life_flux(state, "oxygenic", 1.0e18))
    assert life.can_run(state, "respiration") and life.can_run(state, "fermentation")


def test_a_reaction_is_held_to_its_scarcest_reagent():
    state = _world(hydrogen=4.0e17)
    flux = life.life_flux(state, "methanogen", 1.0e19)
    after = ledger.apply(state, flux)
    assert after.get(AIR, "CH4") == pytest.approx(1.0e17) and after.get(AIR, "H2") == 0.0
    _same(state, after)


def test_sulfide_photosynthesis_uses_the_sulfide_and_leaves_sulfur():
    state = _world(sulfide=2.0e17)
    after = ledger.apply(state, life.life_flux(state, "sulfide", 1.0e18))
    assert after.get(OCEAN, "S") == pytest.approx(2.0e17) and after.get(AIR, "H2S") == 0.0
    _same(state, after)


def test_burial_keeps_the_oxygen_the_fixation_made():
    state = _world()
    state = ledger.apply(state, life.life_flux(state, "oxygenic", 1.0e18))
    state = ledger.apply(state, life.burial_flux(state, 4.0e17))
    state = ledger.apply(state, life.life_flux(state, "respiration", 6.0e17))
    assert state.get(AIR, "O2") == pytest.approx(4.0e17), "the net oxygen is the burial, not the fixation"
    assert state.get(CRUST, "CH2O") == 4.0e17


def test_a_biosphere_run_by_the_integrator_raises_oxygen_with_the_burial_and_conserves_everything():
    state = _world()
    fixed = lambda s: {"carbon_mol_m2_yr": 1.0e-9 * s.get(AIR, "CO2") / 5.1e14 * 1.0e9 / 1.0e9 * 5.0}
    laws = life.biosphere_laws(fixed, 5.1e14, "oxygenic", buried_share=0.2)
    records = air_integrator.run(state, laws, [0.0, 0.1, 0.5, 1.0])
    final = records[-1].state
    assert final.get(AIR, "O2") > 0 and final.get(CRUST, "CH2O") > 0
    assert final.elements() == pytest.approx(state.elements(), rel=1e-9)
    assert ledger.read(final, G, R).redox < ledger.read(state, G, R).redox, "life oxidized the air"
    assert life.photon_budget_w_m2({"power_w_m2": 3.0}) == 3.0
    assert life.carbon_mol_yr({"carbon_mol_m2_yr": 2.0}, 10.0) == 20.0 and life.carbon_mol_yr({}, 10.0) == 0.0
