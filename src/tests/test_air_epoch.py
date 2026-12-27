# tests/test_air_epoch.py

"""GEN.2243 (E7a): the formation state of a body's volatiles on the ledger (`physics/air_epoch.py`)."""

import pytest

from planetgen.physics import air_epoch, air_state as ledger
from planetgen.physics.air_state import AIR, DELIVERED, MANTLE

INVENTORY = {"H": 2.0e-2, "C": 1.0e-3, "N": 5.0e-5, "S": 3.0e-4, "Ar": 2.0e-8, "Cl": 4.0e-5}
MANTLE_KG = 4.0e24


def test_the_formation_state_holds_the_inventory_in_the_mantle_and_every_element_nets_to_zero():
    state, pulses, unmodeled = air_epoch.formation_state(MANTLE_KG, INVENTORY, {"C": 1.0e-4, "N": 5.0e-6})
    scale = MANTLE_KG * 10.0
    assert state.get(MANTLE, "H2O") == pytest.approx(0.5 * 2.0e-2 * scale)
    assert state.get(MANTLE, "CO2") == pytest.approx(1.0e-3 * scale) and state.get(MANTLE, "N2") == pytest.approx(0.5 * 5.0e-5 * scale)
    assert state.get(DELIVERED, "CO2") == pytest.approx(-1.0e-3 * scale)
    assert all(abs(value) < 1.0e-9 * MANTLE_KG for value in state.elements().values()), "everything was delivered from outside: the totals are zero"
    assert unmodeled == {"Cl": pytest.approx(4.0e-5 * scale)}
    assert dict(pulses)["CO2"] == pytest.approx(1.0e-4 * scale) and dict(pulses)["N2"] == pytest.approx(0.5 * 5.0e-6 * scale)


def test_the_late_accretion_is_an_event_that_lands_in_the_air_at_its_age():
    state, pulses, _ = air_epoch.formation_state(MANTLE_KG, INVENTORY, {"C": 1.0e-4})
    age, flux = air_epoch.late_event(pulses, 0.1)
    after = ledger.apply(state, flux)
    assert age == 0.1 and after.get(AIR, "CO2") == pytest.approx(dict(pulses)["CO2"])
    assert after.elements() == pytest.approx(state.elements(), abs=1.0e-9 * MANTLE_KG)


def test_no_inventory_gives_an_empty_state():
    state, pulses, unmodeled = air_epoch.formation_state(MANTLE_KG, {}, None)
    assert state.moles == {} and pulses == [] and unmodeled == {}
