# tests/test_nitrogen_ice.py

"""Nitrogen ice from the disk model (GEN.1218a, GEN.1225, `physics/nitrogen_ice.py`) and the ethane an icy body can draw on (`ice_species.ethane_share_of_other`)."""

import math
from types import SimpleNamespace

import pytest

from planetgen.physics import bulk_draw, comet_ice_budget, comet_ice_formation, ice_species, nitrogen_ice, surface_liquid_world as slw
from planetgen.util import draw


def _icy(temperature_k, snow_line_au=2.7):
    """An icy body whose formation zone is at `temperature_k` (the water line, 182 K, at the snow line)."""
    distance = snow_line_au * (182.0 / temperature_k) ** (1.0 / comet_ice_budget.OUTER_INDEX)      # GEN.1911: the one disk law, d^-0.77 beyond the snow line
    return SimpleNamespace(radius=1000.0, mass=None, star=SimpleNamespace(snow_line_au=snow_line_au), is_moon=False, distance=distance)


def test_nitrogen_condenses_at_about_29_k_in_the_disk():
    assert nitrogen_ice.condensation_temperature_k() == pytest.approx(28.7, abs=0.5)
    assert nitrogen_ice.DISK_N2_PER_H2 == pytest.approx(6.76e-5, rel=0.01)


def test_only_a_zone_colder_than_the_line_is_cold():
    assert nitrogen_ice.zone_is_cold(20.0) and not nitrogen_ice.zone_is_cold(45.0)


def test_a_cold_zone_adds_nitrogen_ice_from_the_comets_n2_per_co_and_a_warm_one_adds_none():
    """GEN.1912: N2 per CO is the comets' one number scaled by the host's nitrogen per carbon, over the body's own CO, with the comets' spread in dex; no 67P range."""
    base = {"CO": 1.4, "CO2": 16.5}
    draw.set_run_seed(3)
    assert bulk_draw._with_nitrogen_ice(_icy(45.0), base) == base
    center = 100.0 * comet_ice_formation.N2_PER_CO * 1.4 / 100.0
    spread = comet_ice_formation.residual_dex("N2")
    values = []
    for seed in range(60):
        draw.set_run_seed(seed)
        cold = bulk_draw._with_nitrogen_ice(_icy(20.0), base)
        assert cold["CO"] == 1.4 and cold["CO2"] == 16.5
        values.append(math.log10(cold["N2"] / center))
    mean = sum(values) / len(values)
    deviation = math.sqrt(sum((value - mean) ** 2 for value in values) / (len(values) - 1))
    assert abs(mean) < 3.0 * spread / math.sqrt(len(values)) and deviation == pytest.approx(spread, rel=0.3)


def test_the_nitrogen_ice_follows_the_bodys_co_and_the_hosts_nitrogen_per_carbon():
    draw.set_run_seed(5)
    low = bulk_draw._with_nitrogen_ice(_icy(20.0), {"CO": 1.0})["N2"]
    draw.set_run_seed(5)
    high = bulk_draw._with_nitrogen_ice(_icy(20.0), {"CO": 4.0})["N2"]
    assert high == pytest.approx(4.0 * low)
    assert bulk_draw.host_n_over_c(SimpleNamespace(snow_line_au=2.7)) == 1.0


def test_nitrogen_percent_becomes_a_nitrogen_share_of_the_ice():
    shares = ice_species.shares_of_percent({"CO2": 16.5, "N2": 0.05})
    assert shares["N2"] == pytest.approx(0.05 / 16.55)


def test_a_share_of_the_unlisted_ices_is_ethane():
    assert 0.05 < ice_species.ethane_share_of_other() < 0.3


def test_ethane_in_the_unlisted_ices_supplies_an_ethane_reservoir():
    body = SimpleNamespace(ice_other_mass_fraction=0.02, water_mass_fraction=0.3)
    reservoir = slw._reservoir(body)
    assert reservoir[slw.ETHANE_LIQUID] == pytest.approx(0.02 * ice_species.ethane_share_of_other())
    assert slw.ETHANE_LIQUID not in slw._reservoir(SimpleNamespace(ice_other_mass_fraction=0.0))


def test_the_noble_gases_of_an_icy_body_follow_the_clathrate_law_at_its_formation_temperature():
    """GEN.1915: argon, krypton and xenon of an icy body are `noble_percent` at the zone's temperature, with the comets' spread; the other volatiles stay."""
    base = {"CO": 1.4, "CO2": 16.5}
    for temperature in (20.0, 45.0, 80.0):
        body = _icy(temperature)
        center = comet_ice_formation.noble_percent(0.014, bulk_draw.formation_temperature_k(body), [0.0, 0.0, 0.0])
        draw.set_run_seed(7)
        drawn = bulk_draw._with_noble_ice(body, base)
        assert drawn["CO"] == 1.4 and drawn["CO2"] == 16.5 and set(drawn) == {"CO", "CO2", "Ar", "Kr", "Xe"}
        for species in comet_ice_formation.NOBLE_GASES:
            assert abs(math.log10(drawn[species] / center[species])) < 5.0 * comet_ice_formation.residual_dex(species)
    cold, warm = (comet_ice_formation.noble_percent(0.014, k, [0.0] * 3) for k in (20.0, 80.0))
    assert all(cold[s] > warm[s] for s in comet_ice_formation.NOBLE_GASES)


def test_a_body_with_no_co_holds_no_noble_gas_and_the_noble_percent_wants_three_normals():
    assert bulk_draw._with_noble_ice(_icy(20.0), {"H2S": 1.0}) == {"H2S": 1.0}
    with pytest.raises(ValueError):
        comet_ice_formation.noble_percent(0.014, 20.0, [0.0])


def test_the_formation_distance_is_where_the_carbon_oxides_were_drawn():
    snow = 2.7
    assert comet_ice_budget.formation_distance_au(snow, 50.0, 0.0) == pytest.approx(snow)
    assert comet_ice_budget.formation_distance_au(snow, snow / 2, 0.7) == snow
    assert comet_ice_budget.formation_distance_au(snow, 270.0, 0.5) == pytest.approx(27.0)
    assert comet_ice_budget.formation_ratios(snow, 50.0, 1.0, 1.0, 0.3) == comet_ice_budget.ice_ratios(comet_ice_budget.formation_distance_au(snow, 50.0, 0.3), snow, 1.0, 1.0)
