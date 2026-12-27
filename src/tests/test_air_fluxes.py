# tests/test_air_fluxes.py

"""GEN.2238 (epoch-stepped air, slice E2): the flux library of `physics/air_fluxes.py`, each flux balanced by the ledger of `physics/air_state.py`."""

import math

import pytest

from planetgen.physics import air_fluxes as fluxes, air_state as ledger, continental_weathering
from planetgen.physics.air_state import AIR, CRUST, LOST, MANTLE, AirState, LedgerError

EARTH_G, EARTH_R = 9.80665, 6.371e6


def _world():
    state = AirState()
    for species, moles in (("N2", 1.4e20), ("O2", 3.8e19), ("Ar", 1.6e18), ("CO2", 8.0e16), ("H2O", 1.0e18), ("H2", 1.0e15)):
        state.add(AIR, species, moles)
    state.add(CRUST, "CaSiO3", 1.0e22)
    state.add(CRUST, "FeO", 1.0e21)
    state.add(MANTLE, "CO2", 1.0e22)
    state.add(MANTLE, "H2O", 1.0e23)
    return state


def _same_totals(before, after):
    assert after.elements() == pytest.approx(before.elements(), rel=1e-9)
    assert after.electrons() == pytest.approx(before.electrons(), rel=1e-9, abs=1e6)


def test_hydrogen_leaves_by_jeans_escape_far_faster_than_nitrogen():
    args = dict(exobase_k=1000.0, gravity_m_s2=EARTH_G * 0.9, exobase_radius_m=EARTH_R + 5.0e5)
    hydrogen = fluxes.jeans_rate_mol_yr("H2", 1.0e13, **args)
    nitrogen = fluxes.jeans_rate_mol_yr("N2", 1.0e13, **args)
    assert hydrogen > 0 and nitrogen >= 0
    assert hydrogen > 1.0e10 * max(nitrogen, 1e-300)
    colder = fluxes.jeans_rate_mol_yr("H2", 1.0e13, **{**args, "exobase_k": 500.0})
    assert colder < hydrogen


def test_the_energy_budget_goes_lightest_first_and_is_held_to_each_diffusion_cap_and_inventory():
    held = {"H2": 5.0, "N2": 1.0e6, "Ar": 1.0e6}
    fractions = {"H2": 0.1, "N2": 0.8, "Ar": 0.1}
    h2_mass = 2.016e-3
    loss = fluxes.hydrodynamic_loss_mol(3.0 * h2_mass, {"H2": math.inf}, fractions, held)
    assert loss == {"H2": pytest.approx(3.0)}
    loss = fluxes.hydrodynamic_loss_mol(100.0 * h2_mass, {"H2": 4.0}, fractions, held)
    assert loss["H2"] == 4.0 and "N2" in loss, "what the lightest gas cannot use goes to the next"
    assert sum(loss[s] * m for s, m in (("H2", 2.016e-3), ("N2", 28.0134e-3), ("Ar", 39.948e-3)) if s in loss) == pytest.approx(100.0 * h2_mass, rel=1e-3)
    assert fluxes.hydrodynamic_loss_mol(0.0, {}, fractions, held) == {}
    assert fluxes.hydrodynamic_loss_mol(1.0e9, {}, fractions, {"H2": 5.0}) == {"H2": 5.0}


def test_an_escape_flux_balances_and_cannot_take_more_than_the_air_holds():
    state = _world()
    after = ledger.apply(state, fluxes.escape_flux(state, {"H2": 5.0e18, "Ar": 1.0e17}))
    assert after.get(AIR, "H2") == 0.0 and after.get(LOST, "H2") == 1.0e15
    assert after.get(LOST, "Ar") == 1.0e17
    _same_totals(state, after)


def test_photolysis_makes_oxygen_from_water_and_balances():
    state = _world()
    after = ledger.apply(state, fluxes.photolysis_flux(state, 4.0e16))
    assert after.get(AIR, "O2") == pytest.approx(state.get(AIR, "O2") + 2.0e16)
    assert after.get(AIR, "H2") == pytest.approx(state.get(AIR, "H2") + 4.0e16)
    _same_totals(state, after)


def test_hydrogen_escape_oxidizes_the_body():
    state = _world()
    state = ledger.apply(state, fluxes.photolysis_flux(state, 4.0e17))
    before = state.electrons()
    state = ledger.apply(state, fluxes.escape_flux(state, {"H2": 4.0e17}))
    assert state.get(LOST, "H2") == 4.0e17
    assert state.electrons() == pytest.approx(before, rel=1e-9), "all places counted, the electrons are the same"
    air_only = sum(v * ledger.reducing_equivalents(s) for s, v in state.gas_moles().items())
    assert air_only < before - 1.0e17, "the air alone lost 8e17 reducing equivalents to space"


def test_outgassing_moves_mantle_species_to_air_and_refuses_a_speciation_that_does_not_conserve():
    state = _world()
    good = fluxes.outgassing_flux(state, {"CO2": 1.0e18, "H2O": 5.0e18}, {"CO2": 1.0e18, "H2O": 5.0e18})
    _same_totals(state, ledger.apply(state, good))
    methane = fluxes.outgassing_flux(state, {"CO2": 1.0e18, "H2O": 2.0e18}, {"CH4": 1.0e18, "O2": 1.0e18})
    with pytest.raises(LedgerError):
        ledger.apply(state, methane)
    reduced = fluxes.outgassing_flux(state, {"CO2": 1.0e18, "H2O": 2.0e18}, {"CH4": 1.0e18, "O2": 2.0e18})
    # CO2 + 2 H2O -> CH4 + 2 O2 is atom-balanced and electron-balanced: the ledger allows it (the energy cost is the caller's, in the equilibrium)
    _same_totals(state, ledger.apply(state, reduced))


def test_silicate_weathering_uses_the_gp20_rate_with_no_earth_identity_and_is_held_to_the_calcium_silicate():
    state = _world()
    args = (288.0, 4.0e-4, 238.0, 1.5e14, 1.0e6)
    rate = continental_weathering.rate_mol_m2_yr(288.0, 4.0e-4, 238.0)
    flux = fluxes.silicate_weathering_flux(state, *args)
    taken = -[t for t in flux.terms if t.species == "CO2"][0].moles
    assert taken == pytest.approx(min(rate * 1.5e14 * 1.0e6, state.get(AIR, "CO2")), rel=1e-12)
    after = ledger.apply(state, flux)
    _same_totals(state, after)
    assert after.get(CRUST, "SiO2") == after.get(CRUST, "CaCO3")
    starved = AirState()
    starved.add(AIR, "CO2", 1.0e17)
    assert ledger.apply(starved, fluxes.silicate_weathering_flux(starved, *args)).get(AIR, "CO2") == 1.0e17
    frozen = fluxes.silicate_weathering_flux(state, 200.0, 4.0e-4, 238.0, 1.5e14, 1.0e6)
    assert all(t.moles == 0 for t in frozen.terms), "no runoff, no weathering"


def test_a_warmer_wetter_world_weathers_faster_and_more_carbon_dioxide_weathers_faster():
    state = _world()
    def taken(temperature, pco2):
        flux = fluxes.silicate_weathering_flux(state, temperature, pco2, 238.0, 1.5e14, 1.0)
        return -[t for t in flux.terms if t.species == "CO2"][0].moles
    assert taken(300.0, 4.0e-4) > taken(280.0, 4.0e-4) > 0
    assert taken(288.0, 4.0e-3) > taken(288.0, 4.0e-4)


def test_oxidative_weathering_takes_oxygen_and_balances():
    state = _world()
    after = ledger.apply(state, fluxes.oxidative_weathering_flux(state, 4.0e18))
    assert after.get(AIR, "O2") == pytest.approx(state.get(AIR, "O2") - 1.0e18)
    assert after.get(CRUST, "Fe2O3") == pytest.approx(2.0e18)
    _same_totals(state, after)
    dry = AirState()
    dry.add(CRUST, "FeO", 1.0e21)
    assert ledger.apply(dry, fluxes.oxidative_weathering_flux(dry, 4.0e18)).get(CRUST, "FeO") == 1.0e21


def test_delivery_comes_from_outside_and_the_totals_over_all_places_stay():
    state = _world()
    after = ledger.apply(state, fluxes.delivery_flux({"H2O": 1.0e19, "N2": 1.0e17}, place=ledger.OCEAN))
    assert after.get(ledger.OCEAN, "H2O") == 1.0e19 and after.get(ledger.DELIVERED, "N2") == -1.0e17
    _same_totals(state, after)


def test_every_earth_anchor_not_replaced_is_named_with_its_reason():
    assert set(fluxes.EARTH_ANCHORS) >= {"reductant_flux", "weathering_identity", "processing_energy", "fire_limit"}
    assert all(len(reason) > 30 for reason in fluxes.EARTH_ANCHORS.values())


def test_a_melt_gives_its_vapor_to_the_air_and_takes_it_back_with_the_ledger_balanced():
    state = AirState()
    state.add(ledger.MELT, "Na", 5.0e18)
    state.add(ledger.MELT, "SiO", 2.0e18)
    state.add(AIR, "O2", 1.0e18)
    up = ledger.apply(state, fluxes.phase_flux(state, "Na", 1.0e18, ledger.MELT, AIR))
    assert up.get(AIR, "Na") == 1.0e18 and up.get(ledger.MELT, "Na") == 4.0e18
    _same_totals(state, up)
    back = ledger.apply(up, fluxes.phase_flux(up, "Na", 9.0e18, AIR, ledger.MELT))
    assert back.get(ledger.MELT, "Na") == 5.0e18, "held to the vapor the air has"
    assert ledger.reducing_equivalents("Na") == 1 and ledger.reducing_equivalents("SiO") == 2
    assert ledger.read(up, EARTH_G, EARTH_R).dominant == "O2" or ledger.read(up, EARTH_G, EARTH_R).dominant == "Na"
