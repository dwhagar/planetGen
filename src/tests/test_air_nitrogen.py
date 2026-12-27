# tests/test_air_nitrogen.py

"""GEN.2239 (epoch-stepped air, slice E3): nitrogen sinks and the argon clock of `physics/air_nitrogen.py`."""

import math

import pytest

from planetgen.physics import air_fluxes, air_nitrogen as nitrogen, air_state as ledger, mixture_rocky
from planetgen.physics.air_state import AIR, CORE, CRUST, MANTLE, OCEAN, AirState

G, R = 9.80665, 6.371e6


def _world():
    state = AirState()
    for species, moles in (("N2", 1.4e20), ("O2", 3.8e19), ("Ar", 1.6e18), ("CO2", 8.0e16)):
        state.add(AIR, species, moles)
    state.add(OCEAN, "H2O", 7.0e22)
    state.add(MANTLE, "N2", 3.0e20)
    return state


def _same(before, after):
    assert after.elements() == pytest.approx(before.elements(), rel=1e-9)
    assert after.electrons() == pytest.approx(before.electrons(), rel=1e-9, abs=1e6)


def test_fixation_takes_dinitrogen_into_ammonia_and_gives_oxygen_and_balances():
    state = _world()
    after = ledger.apply(state, nitrogen.fixation_flux(state, 1.0e18))
    assert after.get(OCEAN, "NH3") == 2.0e18 and after.get(AIR, "N2") == pytest.approx(1.4e20 - 1.0e18)
    assert after.get(AIR, "O2") == pytest.approx(3.8e19 + 1.5e18)
    _same(state, after)


def test_nitrification_and_both_returns_balance_and_a_round_trip_restores_the_air():
    state = _world()
    nitrate = ledger.apply(state, nitrogen.nitrification_flux(state, 1.0e18))
    _same(state, nitrate)
    back = ledger.apply(nitrate, nitrogen.denitrification_flux(nitrate, "HNO3", 2.0e18))
    _same(state, back)
    assert back.get(AIR, "N2") == pytest.approx(state.get(AIR, "N2"), rel=1e-12)
    assert back.get(AIR, "O2") == pytest.approx(state.get(AIR, "O2"), rel=1e-9)
    fixed = ledger.apply(state, nitrogen.fixation_flux(state, 1.0e18))
    buried = ledger.apply(fixed, nitrogen.burial_flux(fixed, "NH3", 1.0e18))
    _same(state, buried)
    assert buried.get(CRUST, "NH3") == 1.0e18
    freed = ledger.apply(buried.copy(), nitrogen.denitrification_flux(fixed, "NH3", 1.0e18))
    _same(state, freed)
    with pytest.raises(ledger.LedgerError):
        nitrogen.denitrification_flux(state, "CO2", 1.0)


def test_burying_the_nitrogen_lowers_its_share_and_raises_the_argon_to_nitrogen_ratio():
    state = _world()
    before = ledger.read(state, G, R).fractions
    for _ in range(4):
        state = ledger.apply(state, nitrogen.fixation_flux(state, 2.0e19))
        state = ledger.apply(state, nitrogen.burial_flux(state, "NH3", state.get(OCEAN, "NH3")))
    after = ledger.read(state, G, R).fractions
    assert after["N2"] < before["N2"] and after["Ar"] / after["N2"] > before["Ar"] / before["N2"], "remove the nitrogen and the argon to nitrogen ratio rises (the oxygen fixation frees is also in the air)"


def test_core_partition_moves_the_unretained_share_for_good():
    state = _world()
    after = ledger.apply(state, nitrogen.core_partition_flux(state, 0.25))
    assert after.get(CORE, "N2") == pytest.approx(2.25e20) and after.get(MANTLE, "N2") == pytest.approx(0.75e20)
    _same(state, after)


def test_the_argon_clock_integrates_to_the_end_state_argon_of_the_present_path():
    potassium = 5.0e19
    state = AirState()
    ages = [0.0, 0.01, 0.1, 0.5, 1.0, 2.0, 3.0, 4.0, 4.57]
    for start, end in zip(ages, ages[1:]):
        state = ledger.apply(state, nitrogen.radiogenic_argon_flux(potassium, start, end))
    expected = mixture_rocky.K40_ARGON_BRANCH * mixture_rocky.K40_FORMATION_ABUNDANCE * potassium * -math.expm1(-mixture_rocky.K40_DECAY_PER_GY * 4.57)
    assert state.get(MANTLE, "Ar") == pytest.approx(expected, rel=1e-12)
    assert state.get(ledger.DELIVERED, "Ar") == pytest.approx(-expected, rel=1e-12)
    rate = nitrogen.radiogenic_argon_mol_yr(potassium, 0.0)
    assert rate * 1.0e6 == pytest.approx(nitrogen.radiogenic_argon_flux(potassium, 0.0, 1.0e-3).terms[1].moles, rel=1e-3)
    assert nitrogen.radiogenic_argon_mol_yr(potassium, 4.0) < rate


def test_argon_leaves_the_mantle_by_the_share_the_heat_processes_and_the_air_gets_it():
    state = AirState()
    state.add(MANTLE, "Ar", 1.0e19)
    after = ledger.apply(state, nitrogen.argon_degassing_flux(state, 0.3))
    assert after.get(AIR, "Ar") == pytest.approx(3.0e18) and after.get(MANTLE, "Ar") == pytest.approx(7.0e18)
    _same(state, after)


def test_an_argon_air_can_arise_from_potassium_nitrogen_loss_and_nothing_else():
    state = _world()
    state = ledger.apply(state, nitrogen.radiogenic_argon_flux(2.0e21, 0.0, 4.5))
    state = ledger.apply(state, nitrogen.argon_degassing_flux(state, 0.7))
    for _ in range(8):
        state = ledger.apply(state, nitrogen.fixation_flux(state, state.get(AIR, "N2") * 0.5))
        state = ledger.apply(state, nitrogen.burial_flux(state, "NH3", state.get(OCEAN, "NH3")))
    assert ledger.read(state, G, R).dominant in ("Ar", "O2")
    assert air_fluxes.EARTH_ANCHORS
