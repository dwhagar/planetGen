# tests/test_air_state.py

"""GEN.2237 (epoch-stepped air, slice E1): the state and the conservation ledger of `physics/air_state.py`."""

import pytest

from planetgen.physics import air_state as ledger
from planetgen.physics.air_state import AIR, CORE, CRUST, DELIVERED, LOST, OCEAN, AirState, Flux, LedgerError, Term


def _air():
    state = AirState()
    for species, moles in (("N2", 2.0e20), ("O2", 5.0e19), ("Ar", 3.0e18), ("CO2", 1.0e17), ("H2O", 1.0e18)):
        state.add(AIR, species, moles)
    state.add(OCEAN, "H2O", 7.0e22)
    state.add(CRUST, "CaCO3", 4.0e21)
    return state


def test_every_listed_species_is_neutral_and_reads_its_known_reducing_equivalents():
    for species in ledger.SPECIES:
        ledger.reducing_equivalents(species)
    expected = {"H2O": 0, "CO2": 0, "N2": 0, "O2": -4, "CH4": 8, "H2": 2, "NH3": 3, "CO": 2, "CH2O": 4, "H2S": 8, "SO2": 2, "HNO3": -5, "CaSO4": 0, "N2O": -2, "CaCO3": 0, "Fe": 3, "FeO": 1, "Fe2O3": 0}
    for species, value in expected.items():
        assert ledger.reducing_equivalents(species) == value, species


def test_a_species_with_wrong_oxidation_numbers_is_refused(monkeypatch):
    monkeypatch.setitem(ledger.SPECIES, "CO2", {"C": 3, "O": -2})
    with pytest.raises(LedgerError, match="sum to"):
        ledger.reducing_equivalents("CO2")


def test_an_unknown_species_or_place_is_refused_and_the_air_holds_only_gases():
    state = AirState()
    with pytest.raises(LedgerError):
        state.add(AIR, "XeF6", 1.0)
    with pytest.raises(LedgerError):
        state.add("sky", "N2", 1.0)
    with pytest.raises(LedgerError, match="not a gas"):
        state.add(AIR, "CaCO3", 1.0)


def test_combustion_balances_and_moves_the_reducing_equivalents_nowhere():
    state = AirState()
    state.add(AIR, "CH4", 1.0e18)
    state.add(AIR, "O2", 3.0e18)
    burn = Flux("burn", (Term(AIR, "CH4", -1.0e18), Term(AIR, "O2", -2.0e18), Term(AIR, "CO2", 1.0e18), Term(AIR, "H2O", 2.0e18)))
    after = ledger.apply(state, burn)
    assert after.get(AIR, "CH4") == 0.0 and after.get(AIR, "O2") == pytest.approx(1.0e18)
    assert after.elements() == pytest.approx(state.elements(), rel=1e-12)
    assert after.electrons() == pytest.approx(state.electrons(), abs=1e6)
    assert state.get(AIR, "CH4") == 1.0e18, "the state given is not changed"


def test_a_flux_that_drops_an_atom_or_an_electron_is_refused():
    state = _air()
    with pytest.raises(LedgerError, match="unaccounted"):
        ledger.apply(state, Flux("leak", (Term(AIR, "CO2", -1.0e16), Term(CRUST, "CaCO3", 1.0e16))))
    with pytest.raises(LedgerError, match="electrons"):
        ledger.check_balanced(Flux("water from hydrogen and nothing", (Term(AIR, "H2", -1.0e16), Term(AIR, "H2O", 1.0e16))))


def test_a_reservoir_cannot_go_below_nothing():
    state = _air()
    with pytest.raises(LedgerError, match="below zero"):
        ledger.apply(state, ledger.loss("N2", 3.0e20))
    assert state.get(AIR, "N2") == 2.0e20


def test_loss_and_delivery_keep_every_element_and_the_electrons_over_all_places():
    state = _air()
    before = state.elements(), state.electrons()
    state = ledger.apply(state, ledger.loss("N2", 1.0e19))
    state = ledger.apply(state, ledger.delivery("H2O", 4.0e18, place=OCEAN))
    state = ledger.apply(state, ledger.delivery("CO2", 2.0e16))
    assert state.get(LOST, "N2") == 1.0e19 and state.get(AIR, "N2") == pytest.approx(1.9e20)
    assert state.get(DELIVERED, "H2O") == -4.0e18
    assert state.elements() == pytest.approx(before[0], rel=1e-12)
    assert state.electrons() == pytest.approx(before[1], rel=1e-12)


def test_a_chain_of_balanced_reactions_keeps_the_totals():
    state = _air()
    start = state.elements(), state.electrons()
    chain = (
        ledger.delivery("H2O", 1.0e19, place=OCEAN),
        Flux("photolysis and escape", (Term(AIR, "H2O", -2.0e17), Term(AIR, "O2", 1.0e17), Term(LOST, "H2", 2.0e17))),
        Flux("photosynthesis and burial", (Term(AIR, "CO2", -3.0e15), Term(OCEAN, "H2O", -3.0e15), Term(AIR, "O2", 3.0e15), Term(CRUST, "CH2O", 3.0e15))),
    )
    for flux in chain:
        state = ledger.apply(state, flux)
    assert state.elements() == pytest.approx(start[0], rel=1e-9)
    assert state.electrons() == pytest.approx(start[1], rel=1e-9)
    assert state.get(LOST, "H2") == 2.0e17
    assert state.get(CRUST, "CH2O") == 3.0e15


def test_carbonate_cannot_be_made_from_air_carbon_alone_because_calcium_is_not_made_from_nothing():
    with pytest.raises(LedgerError, match="unaccounted"):
        ledger.apply(_air(), Flux("carbonate from nothing", (Term(AIR, "CO2", -1.0e16), Term(CRUST, "CaCO3", 1.0e16))))


def test_the_reading_is_the_column_of_the_air_and_names_the_dominant_gas_from_the_state_alone():
    state = _air()
    reading = ledger.read(state, 9.80665, 6.371e6)
    assert reading.dominant == "N2"
    assert sum(reading.fractions.values()) == pytest.approx(1.0)
    assert sum(reading.partial_pa.values()) == pytest.approx(reading.pressure_pa)
    assert 5.0e4 < reading.pressure_pa < 2.0e5
    assert reading.redox < 0, "an air with free oxygen reads oxidised"
    argon = AirState()
    argon.add(AIR, "Ar", 1.0e20)
    argon.add(AIR, "N2", 1.0e19)
    assert ledger.read(argon, 9.8, 6.4e6).dominant == "Ar"
    assert ledger.read(AirState(), 9.8, 6.4e6).dominant is None


def test_a_reduced_air_reads_reduced():
    state = AirState()
    state.add(AIR, "CH4", 1.0e18)
    state.add(AIR, "N2", 1.0e19)
    assert ledger.read(state, 9.8, 6.4e6).redox > 0


def test_core_nitrogen_is_a_place_of_its_own_and_counts_in_the_element_totals():
    state = AirState()
    state.add(CORE, "N2", 5.0)
    state.add(AIR, "N2", 3.0)
    assert state.elements()["N"] == 16.0
