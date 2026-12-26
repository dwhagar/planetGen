# tests/test_air_integrator.py

"""GEN.2240 (epoch-stepped air, slice E4): the implicit integrator of `physics/air_integrator.py`."""

import math

import pytest

from planetgen.physics import air_fluxes, air_integrator as integrator, air_nitrogen, air_state as ledger
from planetgen.physics.air_state import AIR, CRUST, LOST, MANTLE, OCEAN, AirState, Flux, Term


def _escape_law(species, per_year):
    def law(state, years):
        return air_fluxes.escape_flux(state, {species: per_year * years * state.get(AIR, species)})
    return law


def _world():
    state = AirState()
    for species, moles in (("N2", 1.4e20), ("O2", 3.8e19), ("Ar", 1.6e18), ("CO2", 8.0e16), ("H2O", 1.0e18), ("H2", 1.0e15)):
        state.add(AIR, species, moles)
    state.add(OCEAN, "H2O", 7.0e22)
    state.add(CRUST, "CaSiO3", 1.0e22)
    state.add(CRUST, "FeO", 1.0e21)
    return state


def test_a_stiff_decay_is_the_implicit_answer_and_never_goes_below_nothing():
    state = AirState()
    state.add(AIR, "H2", 1.0e20)
    after, iterations = integrator.step(state, [_escape_law("H2", 1.0e-3)], 1.0e6)
    assert after.get(AIR, "H2") == pytest.approx(1.0e20 / (1.0 + 1.0e3), rel=1e-6)
    assert after.get(AIR, "H2") + after.get(LOST, "H2") == pytest.approx(1.0e20)
    assert iterations >= 1


def test_a_run_follows_the_exponential_and_conserves_everything_each_step():
    state = AirState()
    state.add(AIR, "H2", 1.0e20)
    records = integrator.run(state, [_escape_law("H2", 1.0e-9)], [0.0, 1.0, 4.0])
    assert [r.age_gyr for r in records] == [0.0, 1.0, 4.0]
    assert records[-1].state.get(AIR, "H2") == pytest.approx(1.0e20 * math.exp(-4.0), rel=0.1)  # backward Euler is first order: the step cap (5 percent) bounds the error near 10 percent over four e-folds
    last = records[-1].state
    assert last.elements() == pytest.approx(state.elements(), rel=1e-9)
    assert last.electrons() == pytest.approx(state.electrons(), rel=1e-9)


def test_photolysis_and_hydrogen_escape_oxidise_the_air_over_a_run_and_balance():
    state = _world()
    def photolysis(s, years):
        return air_fluxes.photolysis_flux(s, 1.0e-9 * years * s.get(AIR, "H2O"))
    records = integrator.run(state, [photolysis, _escape_law("H2", 1.0e-5)], [0.0, 0.5, 2.0])
    final = records[-1].state
    assert final.get(AIR, "O2") > state.get(AIR, "O2") and final.get(LOST, "H2") > 0
    assert final.elements() == pytest.approx(state.elements(), rel=1e-9)


def test_an_event_pulse_lands_at_its_age_and_the_run_is_cut_there():
    state = _world()
    pulse = air_fluxes.delivery_flux({"CO2": 5.0e18})
    records = integrator.run(state, [_escape_law("H2", 1.0e-9)], [0.0, 1.0, 2.0], events=[(1.5, pulse)])
    assert records[1].state.get(AIR, "CO2") == pytest.approx(8.0e16)
    assert records[2].state.get(AIR, "CO2") == pytest.approx(8.0e16 + 5.0e18, rel=1e-9)
    assert records[2].state.get(ledger.DELIVERED, "CO2") == pytest.approx(-5.0e18, rel=1e-9)


def test_a_run_is_deterministic():
    state = _world()
    laws = [_escape_law("H2", 1.0e-6), _escape_law("Ar", 1.0e-12)]
    a = integrator.run(state, laws, [0.0, 0.3, 1.0, 3.0])
    b = integrator.run(state, laws, [0.0, 0.3, 1.0, 3.0])
    assert [r.state.moles for r in a] == [r.state.moles for r in b]


def test_a_law_that_drops_an_atom_is_caught_by_the_conservation_check():
    state = _world()
    def leaky(s, years):
        return Flux("leak", (Term(AIR, "CO2", -1.0e10 * years),))
    with pytest.raises(ledger.LedgerError):
        integrator.run(state, [leaky], [0.0, 1.0e-6])


def test_nitrogen_burial_and_the_argon_clock_run_together_into_an_argon_richer_air():
    state = _world()
    state.add(MANTLE, "N2", 3.0e20)
    def fixation(s, years):
        return air_nitrogen.fixation_flux(s, 2.0e-10 * years * s.get(AIR, "N2"))
    def burial(s, years):
        return air_nitrogen.burial_flux(s, "NH3", 1.0e-6 * years * s.get(OCEAN, "NH3"))
    def argon(s, years):
        return air_nitrogen.argon_degassing_flux(s, 1.0e-10 * years)
    start = ledger.apply(state, air_nitrogen.radiogenic_argon_flux(2.0e21, 0.0, 4.5))
    records = integrator.run(start, [fixation, burial, argon], [0.0, 1.0, 3.0, 4.5])
    first, last = ledger.read(records[0].state, 9.8, 6.4e6).fractions, ledger.read(records[-1].state, 9.8, 6.4e6).fractions
    assert last["Ar"] / last["N2"] > first["Ar"] / first["N2"]
    assert records[-1].state.elements() == pytest.approx(start.elements(), rel=1e-9)


def test_the_cost_of_a_twelve_reservoir_history_stays_under_the_ceiling():
    state = _world()
    def photolysis(s, years):
        return air_fluxes.photolysis_flux(s, 1.0e-10 * years * s.get(AIR, "H2O"))
    def weathering(s, years):
        return air_fluxes.silicate_weathering_flux(s, 288.0, 4.0e-4, 238.0, 1.5e14, years)
    laws = [photolysis, weathering, _escape_law("H2", 1.0e-5), _escape_law("Ar", 1.0e-14)]
    ages = [0.0, 0.01, 0.1, 0.5, 1.0, 2.0, 3.0, 4.0, 4.57]
    records, seconds = integrator.timed(state, laws, ages)
    assert len(records) == len(ages)
    assert seconds < 10.0, f"a history took {seconds:.2f} s; the design's ceiling is 10 s at the worst"
