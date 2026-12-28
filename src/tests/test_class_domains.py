"""GEN.1221: the class-by-domain matrix and the quantities a body gives it."""

import types

import pytest

from planetgen.physics import class_domains as domains, class_fit, planet_classes


def _values(**fields):
    base = {"surface_temperature_k": 288.0, "atmospheric_pressure_pa": 101325.0, "hydrosphere": "surface ocean", "relative_humidity": 0.6, "groundwater": "none"}
    for number, mean in enumerate((250.0, 270.0, 285.0, 295.0, 285.0, 270.0, 250.0), start=1):
        base[f"band{number}_mean_k"], base[f"band{number}_swing_k"] = mean, 10.0
    base.update(fields)
    return base


def test_regional_day_and_night_temperatures_come_from_the_seven_bands():
    found = domains.derived(_values())
    assert found["hottest_region_k"] == 295.0 and found["coldest_region_k"] == 250.0
    assert found["day_temperature_k"] == 300.0 and found["night_temperature_k"] == 245.0


def test_a_body_without_bands_has_no_regional_temperature():
    values = _values()
    values["band3_mean_k"] = None
    found = domains.derived(values)
    assert found["hottest_region_k"] is None and found["wet_bulb_c"] is None


def test_the_wet_bulb_is_below_the_hottest_day_and_follows_the_humidity():
    dry = domains.derived(_values(relative_humidity=0.1))["wet_bulb_c"]
    wet = domains.derived(_values(relative_humidity=0.95))["wet_bulb_c"]
    assert dry < wet < 300.0 - 273.15 + 0.5


def test_groundwater_and_the_phase_gates_are_one_or_zero():
    found = domains.derived(_values(groundwater="reachable"))
    assert found["groundwater_present"] == 1.0 and domains.derived(_values())["groundwater_present"] == 0.0
    assert found["phase_water"] == 1.0 and found["phase_co2"] == 0.0 and found["phase_methane_ethane"] == 0.0
    sea = domains.derived(_values(ocean_fraction=0.1))      # GEN.1638: liquid at the surface means a water table under the land
    assert sea["groundwater_present"] == 1.0
    assert domains.derived(_values(ocean_fraction=0.0, hydrosphere="dry"))["groundwater_present"] == 0.0


def test_every_quantity_of_the_fit_table_has_a_domain_and_every_class_a_cell_in_each():
    for cls in class_fit.CLASSES:
        cells = domains.matrix(cls)
        assert set(cells) == set(domains.ALL_DOMAINS)
        assert sum(len(conditions) for conditions in cells.values()) == len(cls.when)


def test_the_oxygen_water_family_has_the_ranges_of_the_design():
    by_letter = {cls.letter: cls for cls in class_fit.CLASSES if cls.kind == "t"}
    for letter in "MZUY":
        assert letter in by_letter, letter
    assert not set("HP") & set(by_letter) and "R" in by_letter and "O" in by_letter      # GEN.2084: retired into M; GEN.2195: the hothouse class is R again; GEN.2288: O is the molten class
    thermal = [c for c in domains.matrix(by_letter["M"])["thermal"]]
    assert {"quantity": "temperature_k", "min": 275.0} in thermal and {"quantity": "temperature_k", "lt": 305.0} in thermal
    alternatives = by_letter["M"].alternatives      # the old P, H and O, in that order
    assert len(alternatives) == 3
    assert {"quantity": "temperature_k", "min": 312.0} in by_letter["R"].when and {"quantity": "wet_bulb_c", "min": 31.0} in by_letter["R"].when


def test_an_earth_like_body_scores_one_in_every_domain_of_m():
    values = _values()
    values.update(body_type="t", mass_kg=5.97e24, gravity_g=1.0, ocean_fraction=0.7, water_mass_fraction=2e-4)
    values["gas_partials_pa"] = {"N2": 78000.0, "O2": 21000.0, "Ar": 900.0, "CO2": 40.0}
    found = class_fit._found(values)
    scores = domains.domain_scores(next(c for c in class_fit.CLASSES if c.letter == "M" and c.kind == "t"), found, class_fit.membership)
    assert all(score == pytest.approx(1.0, abs=0.01) for score in scores.values()), scores
    assert class_fit.best_class(values)[0] == "M"


def test_overall_is_the_weighted_geometric_mean_and_zero_when_a_domain_is_zero():
    weights = {domain: 1.0 for domain in domains.DOMAINS}
    scores = {domain: 0.5 for domain in domains.ALL_DOMAINS}
    assert domains.overall(scores, weights) == pytest.approx(0.5)
    scores["water"] = 0.0
    assert domains.overall(scores, weights) == 0.0


def _icy_moon(**changes):
    from tests.test_planet_classes import airless
    values = airless(mass_earth=0.02, gravity_g=0.13, surface_temperature_k=215.0, water_mass_fraction=0.4, ice_mass_fraction=0.1,
                     relative_humidity=0.05, groundwater="none")
    values.update(hydrosphere="ice-covered ocean", ocean_fraction=1.0)
    values.update(changes)
    return values


def test_an_icy_body_with_ammonia_in_its_water_is_class_x():
    """GEN.1258: the ammonia of the water is already stored (the percent of the liquid, else the ice and the water), so class X reads it."""
    stored = _icy_moon(surface_liquid_ammonia_wt=25.0)
    assert domains.derived(stored)["ammonia_water_mass_fraction"] == pytest.approx(25.0 / 75.0)
    letter, fit, _runner, _runner_fit = class_fit.best_class(stored)
    assert letter == "X" and fit == pytest.approx(1.0)
    worked_out = _icy_moon(ice_mass_fraction=0.5)
    assert domains.derived(worked_out)["ammonia_water_mass_fraction"] > 0.1


def test_a_body_without_the_ammonia_is_not_class_x_and_the_surface_temperature_does_not_matter():
    dry = _icy_moon(surface_liquid_ammonia_wt=0.0)
    assert class_fit.scores(dry).get("X", 0.0) == 0.0
    # GEN.1737: the ocean lies under its lid at the freezing point of its own solution, so the surface temperature is no test of it
    cold = _icy_moon(surface_liquid_ammonia_wt=25.0, surface_temperature_k=150.0)
    assert class_fit.scores(cold).get("X", 0.0) == 1.0
    hot = _icy_moon(surface_liquid_ammonia_wt=25.0, surface_temperature_k=300.0)
    assert class_fit.scores(hot).get("X", 0.0) == 1.0


def _envelope(**changes):
    """GEN.1910: the stored values of a steam-dominated air at the 1,000 bar level of a supercritical water envelope (the rock under it holds no ground to stand on)."""
    values = _values(surface_temperature_k=1500.0, atmospheric_pressure_pa=1.0e8, hydrosphere="dry", ocean_fraction=0.0, relative_humidity=0.0)
    values.update(body_type="t", mass_kg=3.0e24, gravity_g=0.95, water_mass_fraction=0.05)
    values["gas_partials_pa"] = {"H2O": 0.97e8, "CO2": 0.03e8}
    values.update(changes)
    return values


def test_a_steam_envelope_world_is_class_x_whatever_its_ammonia():
    """GEN.1910: the envelope worlds are X with the ammonia-water worlds (Boss, the GEN.1868 card); the rule reads the stored air and its temperature, no column of its own."""
    values = _envelope()
    assert domains.water_envelope(values) and domains.derived(values)["water_envelope"] == 1.0
    letter, fit, _runner, _runner_fit = class_fit.best_class(values)
    assert letter == "X" and fit == pytest.approx(1.0)
    assert class_fit.classify(values).letter == "X"


def test_a_deep_air_that_is_not_a_hot_steam_envelope_is_not_class_x():
    """The air must stand at the 1,000 bar level, be mostly steam and be over the critical temperature of water; the ammonia-water row is unchanged beside it."""
    for changes in ({"atmospheric_pressure_pa": 5.0e7}, {"surface_temperature_k": 600.0}, {"gas_partials_pa": {"CO2": 0.9e8, "H2O": 0.1e8}}):
        values = _envelope(**changes)
        assert not domains.water_envelope(values), changes
        assert class_fit.best_class(values)[0] != "X", changes
    assert class_fit.best_class(_icy_moon(surface_liquid_ammonia_wt=25.0))[0] == "X"
    assert not domains.water_envelope(_icy_moon(surface_liquid_ammonia_wt=25.0))
