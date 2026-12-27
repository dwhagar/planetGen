# tests/test_air_loss.py

"""GEN.2213 and GEN.2204 (slice E7d of the epoch-stepped air): the one per-species air-loss law of `physics/air_loss.py`."""

import math

import pytest

from planetgen.physics import air_loss as loss, air_state as ledger, constants

EARTH_M, EARTH_R = constants.EARTH_MASS_TO_KG, constants.EARTH_RADIUS_M
SUN_KG = constants.SOLAR_MASS_TO_KG
AU = constants.AU_TO_M
JUPITER_KG = 1.898e27


def _earth(host=SUN_KG, a=AU):
    return loss.Body(EARTH_M, EARTH_R + 1.0e5, EARTH_R + 5.0e5, host, a)


def _hot_giant(mass_kg=JUPITER_KG, a_au=0.03, radius=1.0e8):
    return loss.Body(mass_kg, radius, radius, SUN_KG, a_au * AU)


def _giant_step(years=1.0e8, xuv=1.0e3, temperature=8000.0, density=1.0e13):
    return loss.Step(years, xuv, temperature, 1500.0, density)


def _giant_air(mass_kg=JUPITER_KG, envelope=0.8):
    return {"H2": envelope * 0.73 * mass_kg / 0.002016, "He": envelope * 0.27 * mass_kg / 0.004003}


def _warm_giant():
    """A Neptune-mass giant at 0.03 AU with an XUV-heated, puffed envelope: its hydrogen is nearly unbound (escape parameter about 4)."""
    mass = 17.0 * EARTH_M
    return loss.Body(mass, 5.0e7, 5.0e7, SUN_KG, 0.03 * AU), mass


def test_star_pull_factor_is_one_far_away_and_zero_at_the_lobe():
    assert loss.tidal_factor(math.inf) == 1.0
    assert loss.tidal_factor(1.0) == pytest.approx(0.0, abs=1e-12)
    assert 0.0 < loss.tidal_factor(3.0) < 1.0
    assert loss.tidal_factor(10.0) > loss.tidal_factor(3.0)


def test_a_planet_closer_to_its_star_loses_more_for_the_same_xuv():
    body, mass = _warm_giant()
    near = loss.Body(mass, 5.0e7, 5.0e7, SUN_KG, 0.02 * AU)
    air = _giant_air(mass, 0.1)
    low = loss.loss_step(body, _giant_step(), air)
    high = loss.loss_step(near, _giant_step(), air)
    assert high.tidal_factor < low.tidal_factor
    assert high.budget_kg > low.budget_kg
    assert sum(high.mol.values()) >= sum(low.mol.values())


def test_hydrogen_leaves_before_helium_and_helium_share_rises():
    body, mass = _warm_giant()
    air = _giant_air(mass, 0.1)
    result = loss.loss_step(body, _giant_step(temperature=10000.0), air)
    assert result.mol["H2"] > 0.0
    assert result.mol["H2"] / air["H2"] > result.mol.get("He", 0.0) / air["He"]
    kept, _ = loss.integrate(body, [_giant_step(years=3.0e9, xuv=1.0, temperature=10000.0)], air)
    assert 0.0 < kept["H2"] < air["H2"]
    assert kept["He"] / (kept["He"] + kept["H2"]) > air["He"] / (air["He"] + air["H2"])


def test_a_giant_above_twenty_earth_masses_loses_gas():
    mass = 100.0 * EARTH_M
    body = loss.Body(mass, 5.0e7, 5.0e7, SUN_KG, 0.04 * AU)
    result = loss.loss_step(body, _giant_step(xuv=500.0, temperature=2.0e4), _giant_air(mass, 0.1))
    assert sum(result.mol.values()) > 0.0
    assert result.used_kg <= result.budget_kg * (1.0 + 1e-9)


def test_the_mass_that_leaves_never_exceeds_the_energy_budget():
    body, mass = _warm_giant()
    for density in (1.0e9, 1.0e13, 1.0e17):
        result = loss.loss_step(body, _giant_step(density=density), _giant_air(mass, 0.1))
        assert result.used_kg <= result.budget_kg * (1.0 + 1e-9)


def test_a_cold_world_with_no_xuv_keeps_a_heavy_air_and_loses_only_light_gas_by_jeans():
    air = {"N2": 1.4e20, "O2": 3.8e19, "H2": 1.0e15}
    step = loss.Step(1.0e9, 0.0, 1000.0, 200.0, 1.0e13)
    result = loss.loss_step(_earth(host=0.0, a=0.0), step, air)
    assert result.hydrodynamic == {}
    assert result.mol.get("N2", 0.0) / air["N2"] < 1.0e-9
    assert result.mol.get("H2", 0.0) / air["H2"] > 1.0e3 * result.mol.get("N2", 0.0) / air["N2"]


def test_a_rogue_planet_has_no_star_pull_and_no_xuv():
    result = loss.loss_step(loss.Body(EARTH_M, EARTH_R, EARTH_R + 3.0e5), loss.Step(1.0e8, 0.0, 300.0, 150.0, 1.0e12), {"N2": 1.0e20})
    assert result.tidal_factor == 1.0
    assert result.budget_kg == 0.0 and result.lobe_filled is False


def test_a_filled_lobe_sends_the_gas_over_it_on_the_dynamical_time():
    body = loss.Body(EARTH_M, 4.0e8, 4.0e8, SUN_KG, 0.003 * AU)
    assert loss.tidal_factor(loss.roche_filling(body.xuv_radius_m, loss.hill_radius_m(body.mass_kg, body.host_mass_kg, body.semi_major_axis_m))) == 0.0
    air = {"H2": 1.0e25, "He": 1.0e24}
    result = loss.loss_step(body, _giant_step(years=1.0), air)
    assert result.lobe_filled
    assert result.mol["H2"] == pytest.approx(air["H2"] * (1.0 - math.exp(-3.1557e7 / loss.dynamical_time_s(body.mass_kg, body.xuv_radius_m))), rel=1e-3)


def test_bulk_outflow_takes_every_species_in_proportion_to_its_share():
    body = loss.Body(0.05 * EARTH_M, 0.6 * EARTH_R, 0.6 * EARTH_R, SUN_KG, 0.05 * AU)
    air = {"N2": 1.0e22, "CO2": 3.0e22}
    result = loss.loss_step(body, loss.Step(1.0e3, 5.0e3, 5.0e4, 800.0, 1.0e16), air)
    assert result.bulk
    assert result.hydrodynamic["N2"] / air["N2"] == pytest.approx(result.hydrodynamic["CO2"] / air["CO2"], rel=1e-9)
    assert result.used_kg <= result.budget_kg * (1.0 + 1e-9)


def test_kept_plus_lost_is_the_starting_inventory():
    body, mass = _warm_giant()
    air = _giant_air(mass, 0.1)
    kept, lost = loss.integrate(body, [_giant_step(years=5.0e8, temperature=10000.0), _giant_step(years=5.0e8, xuv=100.0, temperature=10000.0)], air)
    for species, moles in air.items():
        assert kept[species] + lost[species] == pytest.approx(moles, rel=1e-12)
        assert 0.0 <= kept[species] <= moles


def test_escape_flux_moves_the_loss_to_the_ledger_and_balances_it():
    state = ledger.AirState()
    body, mass = _warm_giant()
    for species, moles in _giant_air(mass, 0.1).items():
        state.add(ledger.AIR, species, moles)
    before = state.elements()
    flux = loss.escape(state, body, _giant_step(temperature=10000.0))
    after = ledger.apply(state, flux)
    assert after.held(ledger.LOST, "H2") > 0.0
    assert after.elements() == pytest.approx(before, rel=1e-9)


def _rocky(mass_earth, radius_earth):
    radius = radius_earth * EARTH_R
    return loss.Body(mass_earth * EARTH_M, radius + 1.0e5, radius + 4.0e5, SUN_KG, 1.0 * AU)


def _history(xuv_now=4.6e-3):
    return [loss.Step(1.0e9, 50.0 * xuv_now, 4000.0, 200.0, 1.0e13), loss.Step(3.5e9, xuv_now, 1100.0, 200.0, 1.0e13)]


def test_a_small_body_keeps_less_of_the_same_air_than_a_big_one():
    air = {"N2": 1.4e20, "CO2": 1.0e19, "H2": 1.0e16}
    shares = {}
    for name, mass, radius in (("mars", 0.107, 0.532), ("earth", 1.0, 1.0), ("super", 5.0, 1.5)):
        kept, _ = loss.integrate(_rocky(mass, radius), _history(), air)
        shares[name] = kept["N2"] / air["N2"]
    assert shares["mars"] < shares["earth"] <= shares["super"] <= 1.0
    assert shares["earth"] > 0.99


def test_more_xuv_takes_more_and_no_species_is_lost_twice():
    air = {"N2": 1.4e20, "H2": 1.0e19}
    kept_low, lost_low = loss.integrate(_rocky(0.3, 0.7), _history(1.0e-3), air)
    kept_high, lost_high = loss.integrate(_rocky(0.3, 0.7), _history(1.0e-1), air)
    assert kept_high["H2"] <= kept_low["H2"]
    for kept, lost in ((kept_low, lost_low), (kept_high, lost_high)):
        for species, moles in air.items():
            assert kept[species] + lost[species] == pytest.approx(moles, rel=1e-12)


def test_a_cold_far_giant_keeps_its_gas_and_a_hot_near_one_does_not():
    air = _giant_air()
    cold = loss.integrate(_hot_giant(a_au=5.0, radius=7.0e7), [loss.Step(4.5e9, 1.0e-2, 900.0, 100.0, 1.0e11)], air)[0]
    assert cold["H2"] / air["H2"] > 1.0 - 1.0e-9
    body, mass = _warm_giant()
    warm = _giant_air(mass, 0.1)
    hot = loss.integrate(body, [loss.Step(4.5e9, 300.0, 10000.0, 1500.0, 1.0e13)], warm)[0]
    assert hot["H2"] / warm["H2"] < 0.9
