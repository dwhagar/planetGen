# tests/test_air_epoch.py

"""GEN.2243 (E7a): the formation state of a body's volatiles on the ledger (`physics/air_epoch.py`)."""

import pytest

from planetgen.physics import air_epoch, air_state as ledger
from planetgen.physics.air_state import AIR, DELIVERED, MANTLE, AirState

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


def test_the_outgassing_law_gives_the_air_its_volatiles_as_the_heat_is_released_and_conserves_everything():
    import math
    from planetgen.physics import air_integrator, surface_pressure
    state, _, _ = air_epoch.formation_state(MANTLE_KG, INVENTORY, None)
    scale = surface_pressure.PROCESSING_ENERGY_J_PER_KG * MANTLE_KG
    released = lambda age: 3.0 * scale * (1.0 - math.exp(-age / 1.5))
    law = air_epoch.outgassing_law(released, MANTLE_KG, {"H": 0.3, "C": 0.5, "N": 0.2, "Ar": 0.6})
    records = air_integrator.run(state, [law], [0.0, 0.1, 1.0, 4.5])
    final = records[-1].state
    shares = 1.0 - math.exp(-3.0 * (1.0 - math.exp(-4.5 / 1.5)))
    assert final.get(AIR, "CO2") / state.get(MANTLE, "CO2") == pytest.approx(0.5 * shares, rel=0.02)
    assert final.get(AIR, "H2O") / state.get(MANTLE, "H2O") == pytest.approx(0.3 * shares, rel=0.02)
    assert records[1].state.get(AIR, "CO2") < records[2].state.get(AIR, "CO2") < final.get(AIR, "CO2"), "the air fills as the heat comes out"
    assert final.elements() == pytest.approx(state.elements(), abs=1.0e-9 * MANTLE_KG)
    assert final.get(MANTLE, "S") == state.get(MANTLE, "S"), "sulfur stays until its gases are carried"


def _air_world():
    state = AirState()
    for species, moles in (("N2", 1.4e20), ("O2", 3.8e19), ("CO2", 2.0e18), ("H2O", 1.0e19)):
        state.add(AIR, species, moles)
    state.add(ledger.OCEAN, "H2O", 7.0e22)
    return air_epoch.seed_crust_silicate(state, 1.0e21)


def test_the_weathering_law_buries_air_carbon_as_carbonate_faster_when_warm_and_conserves_everything():
    from planetgen.physics import air_integrator
    def run(temperature):
        law = air_epoch.weathering_law(lambda age: temperature, lambda age: 238.0, 1.5e14, 9.8, 6.371e6)
        records = air_integrator.run(_air_world(), [law], [0.0, 1.0e-6, 3.0e-6])
        return records[-1].state
    warm, cold = run(300.0), run(270.0)
    assert warm.get(AIR, "CO2") < cold.get(AIR, "CO2") < 2.0e18
    assert warm.get(ledger.CRUST, "CaCO3") == pytest.approx(2.0e18 - warm.get(AIR, "CO2"), rel=1e-6)
    start = _air_world()
    assert warm.elements() == pytest.approx(start.elements(), abs=1.0e-9 * 1.0e23)


def test_the_seafloor_law_takes_carbon_dioxide_from_a_world_with_no_land_when_warm_and_nothing_when_sealed():
    from planetgen.physics import air_integrator, waterworld_carbon
    law = waterworld_carbon.SeafloorLaw(activation_j_mol=7.0e4, ph_exponent=0.25, spreading_exponent=0.5)
    def run(temperature, sealed):
        step = air_epoch.seafloor_law(lambda age: temperature, lambda age: 0.08, 3.6e14, law, sealed, 9.8, 6.371e6)
        return air_integrator.run(_air_world(), [step], [0.0, 1.0e-6, 3.0e-6])[-1].state
    warm, cool, sealed = run(300.0, False), run(275.0, False), run(300.0, True)
    assert warm.get(AIR, "CO2") < cool.get(AIR, "CO2") < sealed.get(AIR, "CO2") == _air_world().get(AIR, "CO2")
    assert warm.get(ledger.CRUST, "CaCO3") == pytest.approx(2.0e18 - warm.get(AIR, "CO2"), rel=1e-6)
    assert warm.elements() == pytest.approx(_air_world().elements(), abs=1.0e-9 * 1.0e23)


def test_the_saturation_settle_holds_water_vapor_at_its_saturation_pressure_over_a_warm_and_over_a_cold_surface():
    from planetgen.physics import surface_air
    for temperature in (280.0, 330.0):
        settle = air_epoch.saturation_settle(lambda age: temperature, 9.8, 6.371e6)
        state = settle(_air_world())
        held = air_epoch.column_pa(state.get(AIR, "H2O"), 9.8, 6.371e6, "H2O")
        assert held == pytest.approx(surface_air.saturation_limit_pa("H2O", temperature), rel=1e-6)
        assert state.elements() == pytest.approx(_air_world().elements(), abs=1.0e-9 * 1.0e23)
    cold = air_epoch.saturation_settle(lambda age: 230.0, 9.8, 6.371e6)(_air_world())
    assert cold.get(AIR, "H2O") < 1.0e19 * 0.05, "a cold air condenses nearly all its water"


def test_the_saturation_settle_freezes_the_carbon_dioxide_and_nitrogen_of_a_cold_air_out_and_gives_them_back_when_it_warms():
    from planetgen.physics import surface_air
    state = _air_world()
    state.add(AIR, "CO2", 5.0e19)
    state.add(AIR, "N2", 5.0e19)
    cold = air_epoch.saturation_settle(lambda age: 60.0, 9.8, 6.371e6)(state)
    for gas in ("CO2", "N2"):
        held = air_epoch.column_pa(cold.get(AIR, gas), 9.8, 6.371e6, gas)
        assert held == pytest.approx(surface_air.saturation_limit_pa(gas, 60.0), rel=1e-6)
        assert cold.get(ledger.CRUST, gas) > 0.0
    assert cold.elements() == pytest.approx(state.elements(), abs=1.0e-9 * 1.0e23)
    warm = air_epoch.saturation_settle(lambda age: 300.0, 9.8, 6.371e6)(cold)
    assert warm.get(ledger.CRUST, "CO2") == 0.0 and warm.get(ledger.CRUST, "N2") == 0.0


def test_the_escape_law_takes_hydrogen_from_a_hot_air_far_faster_than_nitrogen_and_conserves_everything():
    from planetgen.physics import air_integrator, air_loss
    body = air_loss.Body(mass_kg=5.97e24, xuv_radius_m=6.9e6, exobase_radius_m=6.9e6, host_mass_kg=2.0e30, semi_major_axis_m=1.5e11)
    law = air_epoch.escape_law(body, 9.8, 6.371e6, lambda age: 0.5 / (1.0 + age) ** 1.2, lambda age: 250.0)
    state = _air_world()
    state.add(AIR, "H2", 1.0e19)
    records = air_integrator.run(state, [law], [0.0, 0.01, 0.5])
    final = records[-1].state
    lost = final.in_place(ledger.LOST)
    assert lost.get("H2", 0.0) > 0.0
    assert lost.get("H2", 0.0) / 1.0e19 > lost.get("N2", 0.0) / 1.4e20
    assert final.elements() == pytest.approx(state.elements(), abs=1.0e-9 * 1.0e23)
    assert air_epoch.exobase_density_m3(AirState(), 9.8, 6.371e6, 6.9e6, 1000.0) == 0.0
