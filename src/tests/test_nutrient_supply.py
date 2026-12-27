# tests/test_nutrient_supply.py

"""The phosphorus supply law (stand-ins PSP1 to PSP18): limits, monotonic directions, the emergent flux peak against erosion, gravity, and the modern Earth as a band, not an anchor."""

import math

import pytest

from planetgen.physics import nutrient_supply as ns

YEAR = ns.SECONDS_PER_YEAR
EARTH_LAND_M2 = 1.5e14
CRUST_P = 6.5e-4
RUNOFF = 0.3 / YEAR


def reactive(mm_per_yr, temperature=288.0, pco2=4.0e-4, runoff=RUNOFF):
    return ns.reactive_phosphorus_mol_yr(mm_per_yr * 1e-3 / YEAR, EARTH_LAND_M2, CRUST_P, temperature, runoff, pco2_bar=pco2)


def test_rate_follows_arrhenius_and_acid_order():
    cold = ns.apatite_rate_mol_m2_s(280.0, 1e-3)
    warm = ns.apatite_rate_mol_m2_s(300.0, 1e-3)
    assert warm / cold == pytest.approx(math.exp(ns.APATITE_ACTIVATION_J_MOL / ns.GAS_CONSTANT_J_MOL_K * (1 / 280.0 - 1 / 300.0)))
    ratio = ns.apatite_rate_mol_m2_s(288.0, 1.0) / ns.apatite_rate_mol_m2_s(288.0, 1e-2)
    assert ratio == pytest.approx(10 ** (ns.APATITE_H_ORDER), rel=1e-6)  # [H+] ~ sqrt(p): 100x in p is 10x in [H+]


def test_no_acid_or_no_temperature_gives_no_rate_and_no_release():
    assert ns.apatite_rate_mol_m2_s(288.0) == 0.0
    assert ns.apatite_rate_mol_m2_s(288.0, 0.0) == 0.0
    assert ns.apatite_rate_mol_m2_s(0.0, 1.0) == 0.0
    assert math.isinf(ns.grain_dissolution_time_s(0.0))
    assert ns.released_fraction(1e-12, math.inf) == 0.0


def test_gravity_lowers_the_tallest_relief():
    assert ns.max_relief_m(3.7) > ns.max_relief_m(9.8) > ns.max_relief_m(25.0)


def test_capacity_is_zero_without_water_and_rises_with_gravity_and_runoff():
    args = dict(catchment_area_m2=1e10, relief_m=1000.0, channel_length_m=2e5)
    assert ns.stream_power_capacity_m_s(9.8, 0.0, **args) == 0.0
    assert ns.stream_power_capacity_m_s(20.0, 1e-8, **args) > ns.stream_power_capacity_m_s(5.0, 1e-8, **args)
    assert ns.stream_power_capacity_m_s(9.8, 2e-8, **args) > ns.stream_power_capacity_m_s(9.8, 1e-8, **args)


def test_slope_is_held_under_the_friction_angle():
    steep = ns.stream_power_capacity_m_s(9.8, 1e-8, 1e10, 1e6, 1e3)
    limit = ns.stream_power_capacity_m_s(9.8, 1e-8, 1e10, math.tan(math.radians(ns.FRICTION_ANGLE_DEG)) * 1e3, 1e3)
    assert steep == pytest.approx(limit)


def test_denudation_is_the_smaller_of_uplift_and_capacity_and_never_negative():
    assert ns.denudation_m_s(1e-12, 1e-9) == 1e-12
    assert ns.denudation_m_s(1e-9, 1e-12) == 1e-12
    assert ns.denudation_m_s(-1.0, 1.0) == 0.0


def test_plate_uplift_rises_with_heat_flow():
    assert ns.mobile_lid_uplift_m_s(0.2) > ns.mobile_lid_uplift_m_s(0.087) > ns.mobile_lid_uplift_m_s(0.03) > 0.0


def test_regolith_thins_as_denudation_rises_to_bare_rock():
    assert ns.regolith_depth_m(1e-3 / YEAR) < ns.regolith_depth_m(1e-5 / YEAR)
    assert ns.regolith_depth_m(1.0) == ns.MINIMUM_REGOLITH_M


def test_the_freed_phosphorus_flux_peaks_between_slow_and_fast_erosion():
    """The supply-limited and kinetic-limited regimes arise from the law: the flux freed per area is small at the slow end and falls again past the peak (the grains dissolve fast at this rate, so the fall is mild) (no runoff cap in this check)."""
    tau = ns.grain_dissolution_time_s(ns.apatite_rate_mol_m2_s(288.0, 4e-4))
    freed = []
    for mm in (1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0):
        d = mm * 1e-3 / YEAR
        freed.append(ns.rock_phosphorus_mol_yr(d, EARTH_LAND_M2, CRUST_P) * ns.released_fraction(d, tau))
    top = max(range(len(freed)), key=freed.__getitem__)
    assert 0 < top < len(freed) - 1
    assert freed[top] > 5 * freed[0] and freed[-1] < freed[top]


def test_runoff_caps_the_dissolved_phosphorus():
    dry = reactive(0.1, runoff=1e-3 / YEAR)
    wet = reactive(0.1)
    assert dry < wet
    assert ns.dissolved_cap_mol_yr(0.0, EARTH_LAND_M2) == 0.0


def test_no_land_or_no_phosphorus_gives_nothing():
    assert ns.reactive_phosphorus_mol_yr(1e-12, 0.0, CRUST_P, 288.0, RUNOFF, pco2_bar=4e-4) == 0.0
    assert ns.reactive_phosphorus_mol_yr(1e-12, EARTH_LAND_M2, 0.0, 288.0, RUNOFF, pco2_bar=4e-4) == 0.0


def test_organic_share_falls_with_depth_and_is_bounded():
    assert ns.organic_burial_share(0.0) == 0.0
    assert ns.organic_burial_share(200.0) >= ns.organic_burial_share(4000.0) > 0.0
    assert ns.organic_burial_share(100.0) <= ns.MAXIMUM_ORGANIC_SHARE


def test_oxygen_source_scales_with_phosphorus_and_ratio():
    base = ns.oxygen_source_mol_yr(1e11, 4000.0)
    assert ns.oxygen_source_mol_yr(2e11, 4000.0) == pytest.approx(2 * base)
    assert ns.oxygen_source_mol_yr(1e11, 4000.0, c_to_p=500.0) == pytest.approx(2 * base)


def test_meteoritic_floor_exists_without_land():
    assert ns.meteoritic_p_mol_yr(3.0e7) == pytest.approx(3.0e7 * 1e-3 / ns.PHOSPHORUS_MOLAR_MASS_KG_MOL)
    assert ns.meteoritic_p_mol_yr(-1.0) == 0.0


def test_the_modern_earth_analog_lands_in_the_published_band():
    """Validation, not an anchor: the reactive phosphorus of modern Earth inputs is inside 50 to 250 Gmol a year (Watson et al.: 92 weathering input; Hao et al.: bioavailable 100 to 155), and the oxygen source inside 2 to 20 Tmol a year."""
    uplift = ns.mobile_lid_uplift_m_s(0.087)
    flux = ns.reactive_phosphorus_mol_yr(uplift, EARTH_LAND_M2, CRUST_P, 288.0, RUNOFF, pco2_bar=4e-4)
    assert 50e9 < flux < 250e9
    assert 2e12 < ns.oxygen_source_mol_yr(flux, 4000.0) < 20e12
