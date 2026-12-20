# tests/test_atmosphere_mixture_lava.py

"""The vapor over a molten surface (GEN.499, GEN.456, GEN.479) against [R2380]'s vapor pressure of a BSE melt and the
[R3059] sequence of dominant gases."""

import math

import pytest

from planetgen.generation.possibility_table import Subject
from planetgen.physics import gases, mixture_draw as md, mixture_lava as ml, species_thermo
from planetgen.util import draw

HOT = dict(mass_earth=2.0, ts_k=2200.0, tp_k=2200.0, pressure_bar=1e-3, age_gy=4.5, long_lived_geology=False, ocean_present=False,
           snow_ratio=0.5, zone="h", host_type="G", is_moon=False, insolation=1000.0, luminosity_solar=1.0, water_lost=False,
           runaway_ratio=2.0, teq_k=1800.0, xuv_index=1.0, v_esc_kms=15.0, radius_km=8000.0, host_mass_solar=1.0)


def vapor(temperature, redox, seed=1, gamma=1e-8):
    with draw.bound(seed):
        constants = {}
        fractions = ml.melt_composition(constants)
    activities = {oxide: value * (gamma if oxide in ("Na2O", "K2O") else 1.0) for oxide, value in fractions.items()}
    return ml.vapor_pressures(ml.element_potentials(activities, temperature, redox), temperature)


def mean_molar_mass(pressures):
    return sum(species_thermo.SPECIES[name].molar_mass * 1e3 * value for name, value in pressures.items()) / sum(pressures.values())


def test_the_vapor_pressure_over_the_melt_is_kites_within_a_factor_of_four_from_2000_to_2500_k():
    for temperature in (2000.0, 2500.0):
        kite = 10.0 ** (-34.7 * math.exp(-0.00112 * temperature))
        assert sum(vapor(temperature, 0.5).values()) == pytest.approx(kite, rel=3.0)


def test_sodium_and_potassium_lead_the_cool_vapor_and_silicon_monoxide_the_hot_one():
    cool, hot = vapor(1800.0, 0.0), vapor(3200.0, 0.0)
    assert max(cool, key=cool.get) in ("Na", "K")
    assert max(hot, key=hot.get) == "SiO"
    assert hot["SiO"] > hot["O2"]                           # type IV of Miguel et al.: SiO above O2
    assert hot["Mg"] > hot["Fe"] > 0.0


def test_a_more_oxidized_melt_has_more_oxygen_in_its_vapor_and_less_iron_and_magnesium():
    reduced, oxidized = vapor(2800.0, -2.0), vapor(2800.0, 2.0)
    assert oxidized["O2"] / sum(oxidized.values()) > reduced["O2"] / sum(reduced.values())
    assert oxidized["Fe"] < reduced["Fe"] and oxidized["Mg"] < reduced["Mg"]


def test_the_vapor_obeys_the_equilibria_of_its_own_species():
    # SiO2(L) = SiO + 1/2 O2 at the held oxygen fugacity: p(SiO) fO2^(1/2) = a(SiO2) K.
    temperature, redox = 2500.0, 0.0
    with draw.bound(4):
        fractions = ml.melt_composition({})
    pressures = vapor(temperature, redox, seed=4)
    log_k = species_thermo.log10_k({"SiO": 1.0, "O2": 0.5, "SiO2(L)": -1.0}, temperature)
    from planetgen.physics import oxygen_fugacity as fo2
    left = math.log10(pressures["SiO"]) + 0.5 * fo2.log_fo2(redox, temperature)
    assert left == pytest.approx(log_k + math.log10(fractions["SiO2"]), abs=1e-6)


def test_the_mole_fractions_name_gas_table_species_and_sum_to_one_for_a_lava_world():
    subject = Subject("terrestrial", HOT)
    seen = set()
    for seed in range(30):
        with draw.bound(seed):
            result = md.draw_mixture(subject)
        seen.add(result.family)
        if result.family == "lava":
            assert sum(result.mole_fractions.values()) == pytest.approx(1.0, abs=1e-12)
            assert all(gases.has(formula) for formula in result.mole_fractions)
            assert result.constants["vapor_pressure_bar"] > 0.0
    assert "lava" in seen


def test_the_volatile_bearing_branch_adds_carbon_dioxide_and_monoxide_at_the_surface_pressure():
    subject = Subject("terrestrial", {**HOT, "pressure_bar": 10.0})
    bearing = []
    for seed in range(60):
        with draw.bound(seed):
            result = md.draw_mixture(subject)
        if result.family == "lava" and result.constants.get("volatile_bearing"):
            bearing.append(result)
    assert bearing
    for result in bearing:
        assert result.mole_fractions["CO2"] + result.mole_fractions["CO"] > 0.5


def test_a_white_dwarf_planet_with_a_vapor_exosphere_is_a_lava_mixture_over_the_debris_redox():
    subject = Subject("terrestrial", {**HOT, "host_type": "WD", "ts_k": 2000.0, "tp_k": 2000.0})
    families = {}
    for seed in range(40):
        with draw.bound(seed):
            result = md.draw_mixture(subject)
        families[result.family] = families.get(result.family, 0) + 1
        if result.drawn.get("l") == "l1":
            assert result.family == "lava" and result.redox_diw == pytest.approx(-1.0, abs=2.5)        # a4: N(-1, 0.5)
    assert "lava" in families


def test_a_surface_that_is_not_molten_is_refused():
    with draw.bound(1):
        with pytest.raises(ml.MixtureError):
            ml.vapor_mixture(Subject("terrestrial", {**HOT, "tp_k": 900.0}), md.RECIPES.draw_all(Subject("terrestrial", HOT), categories=md.CATEGORIES))


def test_a_stored_melt_composition_replaces_the_drawn_one():
    constants = {}
    fractions = ml.melt_composition(constants, {"SiO2": 50.0, "MgO": 30.0, "FeO": 20.0})
    assert sum(fractions.values()) == pytest.approx(1.0)
    assert fractions["Na2O"] < 1e-9 and fractions["FeO"] > fractions["Al2O3"]
    # no draw was made for it: the same call twice agrees without a seed
    assert ml.melt_composition({}, {"SiO2": 50.0, "MgO": 30.0, "FeO": 20.0}) == fractions


@pytest.mark.parametrize("temperature", [2000.0, 2500.0])
def test_the_alkali_oxides_and_monoxide_of_the_vapor_are_in_the_gas_table(temperature):
    """GEN.751: K2, KO, K2O and Na2O were species the gas table lacked, so a draw dropped them as `unlisted`; they are listed now."""
    pressures = vapor(temperature, 0.0)
    for name in ("K2", "KO", "K2O", "Na2O"):
        assert pressures[name] > 0.0, name
    subject = Subject("terrestrial", {**HOT, "ts_k": temperature, "tp_k": temperature})
    with draw.bound(draw.Stream("gen751")):
        recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
        result = ml.vapor_mixture(subject, recipe, temperature_name="tp_k")
    assert result.unlisted == {}
    for formula in ("K2", "KO", "K2O", "Na2O"):
        assert gases.has(formula)
    assert result.mole_fractions.get("KO", 0.0) > 0.0 and result.mole_fractions.get("Na2O", 0.0) > 0.0


def test_aluminium_is_in_the_vapor_over_the_melt_in_the_proportion_of_its_activity():
    """GEN.818: Al2O3 has an activity (its mole fraction), so the vapor lists Al, AlO, Al2O, AlO2 and Al2O2."""
    assert "Al" in ml.ELEMENTS and ml.ALUMINA_ACTIVITY_COEFFICIENT == 1.0
    pressures = vapor(2500.0, 0.0)
    aluminium = {name: pressures[name] for name in ("AL", "ALO", "AL2O", "ALO2", "AL2O2")}
    assert all(value > 0.0 for value in aluminium.values())
    share = sum(aluminium.values()) / sum(pressures.values())
    assert 1e-9 < share < 1e-4                                  # a refractory element: far below Mg and SiO
    assert aluminium["ALO"] > aluminium["AL"] > aluminium["AL2O"]
    assert sum(aluminium.values()) < pressures["Mg"] * 1e-3


def test_the_aluminium_vapor_obeys_the_equilibrium_of_its_own_species():
    # 1/2 Al2O3(L) = AlO + 1/4 O2 at the held oxygen fugacity: p(AlO) fO2^(1/4) = a(Al2O3)^(1/2) K.
    temperature, redox = 2500.0, 0.0
    with draw.bound(4):
        fractions = ml.melt_composition({})
    pressures = vapor(temperature, redox, seed=4)
    log_k = species_thermo.log10_k({"ALO": 1.0, "O2": 0.25, "AL2O3(L)": -0.5}, temperature)
    from planetgen.physics import oxygen_fugacity as fo2
    left = math.log10(pressures["ALO"]) + 0.25 * fo2.log_fo2(redox, temperature)
    assert left == pytest.approx(log_k + 0.5 * math.log10(fractions["Al2O3"]), abs=1e-6)


def test_a_more_aluminous_melt_has_more_aluminium_in_its_vapor():
    """The Al2O3 share of a stored melt composition moves the aluminium vapor with the square root of the activity."""
    low = ml.vapor_pressures(ml.element_potentials({"SiO2": 0.5, "MgO": 0.4, "FeO": 0.08, "Al2O3": 0.01, "CaO": 0.01, "Na2O": 1e-9, "TiO2": 0.001, "K2O": 1e-9}, 2500.0, 0.0), 2500.0)
    high = ml.vapor_pressures(ml.element_potentials({"SiO2": 0.5, "MgO": 0.4, "FeO": 0.08, "Al2O3": 0.04, "CaO": 0.01, "Na2O": 1e-9, "TiO2": 0.001, "K2O": 1e-9}, 2500.0, 0.0), 2500.0)
    assert high["ALO"] / low["ALO"] == pytest.approx(2.0, rel=1e-6)


def test_a_surface_hotter_than_the_fits_has_its_vapor_worked_out_at_their_top():
    """GEN.1294: a build died with `SiO2(L): no thermodynamic fit at 6881 K` for a rock whose dayside was hotter than the 6000 K top of NASA
    Glenn's fits. The vapor is worked out at `MELT_MAX_K` (row AM95) and the mixture reports the surface's own temperature; nothing under the
    top changes, and the error itself is still raised by `species_thermo` for anything that asks it for a temperature outside its fits."""
    assert ml.MELT_MAX_K == species_thermo.SPECIES["SiO2(L)"].range_k[1]
    for name in ml.LIQUID.values():
        assert species_thermo.SPECIES[name].range_k[1] >= ml.MELT_MAX_K
    with pytest.raises(ValueError):
        species_thermo.SPECIES["SiO2(L)"].g_over_rt(ml.MELT_MAX_K + 1.0)

    def mixture(temperature, group, seed, pressure=10.0):
        subject = Subject("terrestrial", {**HOT, "ts_k": temperature, "tp_k": temperature, "pressure_bar": pressure})
        with draw.bound(seed):
            recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
            if recipe.binaries.get("i6", (False, None))[0]:
                return None         # the volatile-bearing branch's carbon solve does not converge this hot (a separate item, GEN.1295)
            return ml.vapor_mixture(subject, recipe, temperature_name=group)

    for group in ("tp_k", "ts_k"):
        checked = 0
        for seed in range(12):
            top, hot = mixture(ml.MELT_MAX_K, group, seed), mixture(6881.0, group, seed)
            if top is None:
                continue
            checked += 1
            assert hot.family == "lava" and hot.temperature_k == 6881.0 and top.temperature_k == ml.MELT_MAX_K
            assert hot.mole_fractions == top.mole_fractions and hot.constants["vapor_pressure_bar"] == top.constants["vapor_pressure_bar"]
            assert sum(hot.mole_fractions.values()) == pytest.approx(1.0, abs=1e-12)
        assert checked >= 3
    seed = next(seed for seed in range(12) if mixture(5000.0, "tp_k", seed) is not None)
    cooler = mixture(5000.0, "tp_k", seed)
    assert cooler.temperature_k == 5000.0 and cooler.mole_fractions != mixture(6881.0, "tp_k", seed).mole_fractions


def test_a_surface_pressure_the_buffered_oxygen_fills_is_raised_and_the_carbon_solve_converges():
    """GEN.1296: the volatile-bearing branch held the oxygen at the redox buffer's fugacity at the surface pressure, and from about 2600 K at a
    millibar (or 4000 K at a bar) the buffered O2 and O alone fill that pressure, so `gas_equilibrium.solve` had no room for carbon and raised
    "no convergence" for 282 of 1200 draws of a sweep (row AM96). Where the oxygen takes under `OXYGEN_SHARE_MAX` of the surface pressure the gas
    is the same as before; where it does not, the gas pressure is what holds the oxygen with a hundredth to spare."""
    def volatile_bearing(temperature, pressure):
        subject = Subject("terrestrial", {**HOT, "ts_k": temperature, "tp_k": temperature, "pressure_bar": pressure})
        for seed in range(60):
            with draw.bound(seed):
                recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
                if recipe.binaries.get("i6", (False, None))[0]:
                    return subject, recipe, seed
        raise AssertionError("no volatile-bearing draw in 60 seeds")

    for temperature, pressure in ((4000.0, 1e-3), (3000.0, 1e-3), (6000.0, 1.0), (6881.0, 100.0)):
        subject, recipe, seed = volatile_bearing(temperature, pressure)
        with draw.bound(seed):
            recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
            result = ml.vapor_mixture(subject, recipe, temperature_name="tp_k")
        assert result.constants["volatile_bearing"] and sum(result.mole_fractions.values()) == pytest.approx(1.0, abs=1e-12)
        assert result.mole_fractions["CO"] > 0.0 and result.mole_fractions["CO2"] > 0.0
    # a feasible case keeps the surface pressure it had: the carbon gas is the solve at that pressure
    subject, recipe, seed = volatile_bearing(2200.0, 10.0)
    with draw.bound(seed):
        recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
        result = ml.vapor_mixture(subject, recipe, temperature_name="tp_k")
    redox = recipe.values.get("a4", recipe.values.get("a1"))
    from planetgen.physics import gas_equilibrium, oxygen_fugacity
    alone = gas_equilibrium.solve({"C": ml.VOLATILE_BEARING_PER_CARBON}, 2200.0, 10.0, fixed_o2_log_fugacity=oxygen_fugacity.log_fo2(redox, 2200.0))
    assert alone.mole_fractions["CO2"] / alone.mole_fractions["CO"] == pytest.approx(result.mole_fractions["CO2"] / result.mole_fractions["CO"], rel=1e-6)


def test_the_carbon_gas_rises_in_pressure_when_the_held_oxygen_fills_it():
    """GEN.1513: at 6000 K and 143 kbar a held oxygen of 10^5.13 bar (94 percent of the gas) left no room for the carbon and the solve did not converge, which
    failed the generation of the zeta Ophiuchi example."""
    from planetgen.physics import gas_equilibrium, mixture_lava
    with pytest.raises(gas_equilibrium.EquilibriumError, match="no convergence"):
        gas_equilibrium.solve({"C": mixture_lava.VOLATILE_BEARING_PER_CARBON}, 6000.0, 143497.17, fixed_o2_log_fugacity=5.1298)
    gas, pressure = mixture_lava.carbon_gas(6000.0, 143497.17, 5.1298)
    assert pressure > 143497.17 and gas.mole_fractions["CO2"] > 0.0
    same, same_pressure = mixture_lava.carbon_gas(6000.0, 143497.17, 3.0)      # a gas that converges is left at its pressure
    assert same_pressure == 143497.17
    with pytest.raises(mixture_lava.MixtureError):
        mixture_lava.carbon_gas(6000.0, 10.0, 12.0)


def test_the_draw_gives_the_lava_vapor_over_the_bodys_own_rock_and_not_the_earths_scattered_melt():
    """GEN.1986: `mixture_draw` passes the stored rock of a body (`rock_oxides_wt_percent`), so a sodium-poor rock has the vapor of its own melt (what `vapor_mixture` gives with that rock
    from the same place in the stream), and not the Earth's mantle melt with its scatter, which has 8 more draws and a potassium-richer vapor."""
    rock = {"SiO2": 48.0, "MgO": 30.0, "FeO": 18.0, "Al2O3": 3.0, "CaO": 0.9, "Na2O": 0.01, "K2O": 0.001}
    subject = Subject("terrestrial", {**HOT, "ts_k": 1900.0, "tp_k": 1900.0, "rock_oxides_wt_percent": tuple(sorted(rock.items()))})
    with draw.bound(draw.Stream("gen1986")):
        recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
        entry = draw.getstate()
        through_the_draw = md._draw_family(subject, recipe, "lava", None, {}).mole_fractions
        after_the_draw = draw.getstate()
        draw.setstate(entry)
        own = ml.vapor_mixture(subject, recipe, temperature_name="ts_k" if "l" in recipe.groups else "tp_k", oxides_wt_percent=rock)
        assert draw.getstate() == after_the_draw
        draw.setstate(entry)
        earths = ml.vapor_mixture(subject, recipe, temperature_name="ts_k" if "l" in recipe.groups else "tp_k")
    assert through_the_draw == own.mole_fractions
    assert earths.mole_fractions["K"] > 1.3 * through_the_draw["K"]      # potassium 51 against 34 percent of the vapor: a rock with a thousandth of its weight in K2O is not the Earth's mantle


def test_the_lava_vapor_of_a_body_that_is_not_locked_is_read_at_the_surface_the_family_was_chosen_by():
    """GEN.1958: `family_of` calls a body that is not tidally locked lava by its surface temperature `ts_k`, so the vapor is read at it too, and not at the cooler `tp_k` (the mixture then
    raised "a surface at 334 K is not molten" for a body whose mean surface is at 1900 K)."""
    subject = Subject("terrestrial", {**HOT, "ts_k": 1900.0, "tp_k": 900.0})
    with draw.bound(draw.Stream("gen1958")):
        recipe = md.RECIPES.draw_all(subject, categories=md.CATEGORIES)
        if "l" in recipe.groups or "i" not in recipe.groups:
            pytest.skip("the draw is not a hot-zone lava row")
        assert md.family_of(recipe, subject) == "lava"
        result = md._draw_family(subject, recipe, "lava", None, {})
    assert result.temperature_k == pytest.approx(1900.0)
