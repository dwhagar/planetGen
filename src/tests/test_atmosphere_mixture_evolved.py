# tests/test_atmosphere_mixture_evolved.py

"""The evolved, cold-body and comet mixtures (GEN.479): Venus-like, Mars-like, abiotic oxygen, Titan-like, Pluto-like, coma."""

import pytest

from planetgen.generation.possibility_table import Subject
from planetgen.physics import gases, mixture_draw as md, mixture_evolved as evolved, tidal_heating
from planetgen.physics.atmosphere_recipes import RECIPES
from planetgen.util import draw

BASE = dict(mass_earth=1.0, ts_k=288.0, pressure_bar=1.0, age_gy=4.5, long_lived_geology=True, ocean_present=True,
            snow_ratio=0.5, zone="e", host_type="G", is_moon=False, insolation=1.0, luminosity_solar=1.0, water_lost=False,
            runaway_ratio=0.5, teq_k=255.0, xuv_index=1.0, v_esc_kms=11.2, radius_km=6371.0, host_mass_solar=1.0)

MARS = dict(mass_earth=0.1, ts_k=215.0, pressure_bar=0.006, v_esc_kms=5.0, radius_km=3400.0, ocean_present=False, long_lived_geology=False)
TITAN = dict(mass_earth=0.0225, ts_k=94.0, pressure_bar=1.5, is_moon=True, radius_km=2575.0, insolation=0.001, zone="c", v_esc_kms=2.6)
# the shoreline gives the retention rows d4 and d5 that j3 and j4 are gated on only to a body with an escape speed this high
PLUTO = dict(mass_earth=0.002, ts_k=40.0, pressure_bar=1e-5, radius_km=1188.0, zone="c", v_esc_kms=3.0, insolation=0.0006)
ABIOTIC = dict(host_type="M", age_gy=5.0, ts_k=290.0)


def draws(body_class, changes, family, count=60):
    found = []
    for seed in range(count):
        with draw.bound(seed):
            result = md.draw_mixture(Subject(body_class, {**BASE, **changes}))
        if result.family == family:
            found.append(result)
    return found


def test_a_mars_like_body_has_a_thin_carbon_dioxide_nitrogen_air_without_water():
    found = draws("terrestrial", MARS, "mars")
    assert found
    for result in found:
        x = result.mole_fractions
        assert x["CO2"] > 0.85 and 0.0 < x["N2"] < 0.12 and x.get("H2O", 0.0) < 1e-3       # GEN.1584: the delivered nitrogen per carbon is higher (no melt share is applied here: that is the supply's), so the nitrogen share is up to 0.12
        assert x.get("CO", 0.0) < 0.1 * x["CO2"]


def test_a_venus_like_body_is_carbon_dioxide_with_a_few_percent_nitrogen():
    changes = dict(water_lost=True, runaway_ratio=1.2, ts_k=735.0, pressure_bar=90.0, mass_earth=0.8, ocean_present=False)
    found = draws("terrestrial", changes, "venus", count=120)
    assert found
    for result in found:
        assert result.mole_fractions["CO2"] > 0.6 and result.mole_fractions.get("H2O", 0.0) < 0.05       # GEN.1670: the water of a hydrogen-rich gas, held in an oxidized air, is water (Venus: 2 to 3e-5)
    water = sorted(result.mole_fractions.get("H2O", 0.0) for result in found)
    assert water[len(water) // 2] < 3e-4


def test_a_warm_venus_like_air_holds_the_crust_buffer_and_keeps_sulfur_dioxide():
    """GEN.1670 (AM100): at Venus's 735 K the air is held at the crust's magnetite-hematite buffer [R5251], IW+9.1 to IW+10.8, which keeps
    sulfur dioxide, the species the old hold at the mantle's redox lost to S2 (Venus: 150 ppm of SO2 in CO2)."""
    changes = dict(water_lost=True, runaway_ratio=1.2, ts_k=735.0, pressure_bar=90.0, mass_earth=0.8, ocean_present=False)
    found = draws("terrestrial", changes, "venus", count=120)
    assert found
    low, high = evolved.AIR_BUFFER_DIW[:2]
    for result in found:
        assert low <= result.constants["air_buffer_diw"] <= high
        assert result.constants["air_held_diw"] == max(result.redox_diw, result.constants["air_buffer_diw"])      # GEN.1936: a solid crust holds the air as before
    shares = sorted(result.mole_fractions.get("SO2", 0.0) for result in found)
    assert shares[len(shares) // 2] > 1e-5       # the median keeps SO2 at tens of ppm or more (it was 1e-10)
    assert max(shares) < 0.03                    # Venus's air stays carbon dioxide, not a sulfur-dioxide air


def test_the_held_oxygen_goes_from_the_crusts_buffer_to_the_bodys_own_redox_as_the_surface_melts():
    """GEN.1936 (AM100): a crust's buffer needs a crust. Under the rock's solidus at the surface the crust holds the air (never under the mantle's own redox); from the liquidus the surface
    is melt and holds it at the body's own; between them the level follows the melt share, so nothing jumps where a surface starts to melt."""
    solidus, liquidus = tidal_heating.solidus_k(0.0), tidal_heating.liquidus_k(0.0)
    assert liquidus - solidus == pytest.approx(tidal_heating.MELT_RANGE_K, abs=1e-9) and 1300.0 < solidus < 1500.0        # the melting curves the tide reads (registry TH6, TH13), not a number of theirs
    redox, crust = 4.4, 9.8
    for cold in (40.0, 288.0, 735.0, 1300.0, solidus):
        assert evolved.held_diw(redox, crust, cold) == crust
    for molten in (liquidus, 2500.0, 3268.0, 5000.0, 1.0e5):
        assert evolved.held_diw(redox, crust, molten) == pytest.approx(redox, abs=1e-12)
    middle = evolved.held_diw(redox, crust, 0.5 * (solidus + liquidus))
    assert middle == pytest.approx(0.5 * (redox + crust), abs=1e-9)                # half melt: half way
    levels = [evolved.held_diw(redox, crust, solidus + step * (liquidus - solidus) / 50.0) for step in range(51)]
    assert all(later <= earlier for earlier, later in zip(levels, levels[1:]))    # it only falls as the rock melts
    assert max(earlier - later for earlier, later in zip(levels, levels[1:])) < 0.2      # and in steps as small as the temperature's: no jump at either end
    # a mantle more oxidized than the crust's buffer is the level at any temperature (the hold was never under the mantle's redox)
    for temperature in (735.0, 1600.0, 3000.0):
        assert evolved.held_diw(11.5, crust, temperature) == 11.5
    with pytest.raises(TypeError):
        evolved.held_diw(redox, crust, None)        # a body with no surface temperature has no air to hold


def test_a_molten_surface_holds_its_air_at_the_bodys_own_redox_not_at_the_crusts_buffer():
    """GEN.1936: the crust's magnetite-hematite level was held at any temperature. At 2,500 K it asks for more oxygen than the whole air's pressure, the solve was held at nine tenths of the
    pressure, and every such body stored an air that was 90 percent oxygen, set by a crust a surface of melt cannot have. Held at the body's own redox the air is carbon dioxide."""
    hot = dict(water_lost=True, runaway_ratio=1.2, ts_k=2500.0, pressure_bar=5000.0, mass_earth=4.0, ocean_present=False, v_esc_kms=16.0)
    found = draws("terrestrial", hot, "venus", count=40)
    assert len(found) >= 10
    for result in found:
        assert result.constants["air_held_diw"] == pytest.approx(result.redox_diw, abs=1e-12)
        assert result.constants["air_buffer_diw"] > result.redox_diw          # the crust's level is still drawn (the draws of a cooler body do not move); it is not what is held
        x = result.mole_fractions
        assert x.get("O2", 0.0) < 0.01 and x["CO2"] > 0.8                     # 4e-5 to 0.6 percent of oxygen on these draws; it was 0.9 on every one
    # the same bodies with a solid crust (1,300 K, under the solidus) are held by the crust, as they were
    for result in draws("terrestrial", {**hot, "ts_k": 1300.0}, "venus", count=40):
        assert result.constants["air_held_diw"] == max(result.redox_diw, result.constants["air_buffer_diw"])


def test_a_carbon_rock_body_holds_its_air_at_the_graphite_buffer_not_the_crust_buffer():
    """GEN.1920: the hot carbon rock of GEN.1919 (1,590 K, 166 MPa) kept 25 kPa of free oxygen from the silicate crust's buffer; with silicon carbide and graphite for a crust the gas is carbon monoxide and dioxide with no oxygen."""
    changes = dict(water_lost=True, runaway_ratio=1.2, ts_k=1590.3, pressure_bar=1661.0, mass_earth=3.0, ocean_present=False, v_esc_kms=15.0)
    silicate = draws("terrestrial", changes, "venus", count=40)
    carbon = draws("terrestrial", {**changes, "carbon_rock": 1.0}, "venus", count=40)
    assert silicate and carbon
    # the crust's buffer on its way to the melt's own (GEN.1936: 1,590 K is over the surface solidus, the rock is a third to half melt): oxygen at the 1e-6 level (1e-4 while the crust's level was held alone)
    assert min(result.mole_fractions.get("O2", 0.0) for result in silicate) > 1e-8      # still over the carbon rock's ceiling below (1e-8): 8e-8 to 1e-6 on these draws at the melting curves the tide reads (a third to half melt)
    for result in carbon:
        x = result.mole_fractions
        assert x.get("O2", 0.0) < 1e-8
        assert x["CO"] > 0.5 and x["CO"] + x["CO2"] > 0.85        # graphite and carbon dioxide make monoxide until the pressure stops them (about 72 percent here)
        assert result.constants["graphite_buffer_diw"] < 1.0


def test_a_carbon_rock_body_of_the_abiotic_oxygen_family_keeps_no_free_oxygen():
    found = draws("terrestrial", {**ABIOTIC, "carbon_rock": 1.0}, "abiotic-oxygen")
    assert found
    assert max(result.mole_fractions.get("O2", 0.0) for result in found) < 1e-8


def test_an_abiotic_oxygen_world_keeps_oxygen_in_its_air():
    found = draws("terrestrial", ABIOTIC, "abiotic-oxygen")
    assert found
    # GEN.1769 slice 2: the draw is the hot gas before its water condenses (a share of a steam air), so the oxygen is read on the dry air the surface keeps
    dry = [result.mole_fractions.get("O2", 0.0) / (1.0 - result.mole_fractions.get("H2O", 0.0)) for result in found]
    assert max(dry) > 0.1
    assert max(result.mole_fractions.get("O2", 0.0) for result in found) < 0.5      # the gas the draw leaves is mostly the water's own: no draw is oxygen over half of the raw gas


def test_a_titan_like_air_is_nitrogen_with_methane_at_the_saturation_and_a_hydrogen_trace():
    found = draws("terrestrial", TITAN, "titan")
    assert found
    for result in found:
        x = result.mole_fractions
        assert x["N2"] > 0.85 and 0.02 < x["CH4"] < 0.12 and 1e-4 < x["H2"] < 5e-3
        assert x["CH4"] <= result.constants["methane_saturation_bar"] / TITAN["pressure_bar"] + 1e-12


def test_a_pluto_like_air_follows_raoults_law_over_the_ice():
    found = draws("terrestrial", PLUTO, "frost")
    assert found
    for result in found:
        x = result.mole_fractions
        assert x["N2"] > 0.9
        assert result.pressure_bar == pytest.approx(sum(
            result.inventory[formula] * __import__("planetgen.physics.saturation", fromlist=["x"]).saturation(formula, 40.0).pressure_pa / 1e5
            for formula in ("N2", "CH4", "CO")), rel=1e-6)


def test_a_coma_is_water_with_the_drawn_ratios_and_the_class_ordering_of_carbon_dioxide_and_monoxide():
    subject = Subject("comet", {name: 1.0 for name in md.required_inputs("comet")})
    seen = set()
    for seed in range(40):
        with draw.bound(seed):
            result = md.draw_mixture(subject)
        x = result.mole_fractions
        assert result.family == "coma" and sum(x.values()) == pytest.approx(1.0, abs=1e-12)
        assert all(gases.has(formula) for formula in x)
        row = result.drawn["k"]
        seen.add(row)
        if row == "k1":
            assert x["CO2"] >= x["CO"]
        elif row == "k2":
            assert x["CO"] >= x["CO2"]
        else:
            assert x["CO"] == pytest.approx(x["CO2"])
        assert x["H2O"] > 0.25
    assert seen == {"k1", "k2", "k3"}


def test_a_white_dwarf_planet_without_a_vapor_exosphere_has_no_gas():
    subject = Subject("terrestrial", {**BASE, "host_type": "WD", "ts_k": 400.0, "tp_k": 400.0, "zone": "h"})
    kinds = set()
    for seed in range(30):
        with draw.bound(seed):
            result = md.draw_mixture(subject)
        kinds.add(result.family)
        if result.family == "airless":
            assert result.mole_fractions == {}
    assert "airless" in kinds


def test_every_evolved_draw_is_reproducible():
    for body_class, changes in (("terrestrial", MARS), ("terrestrial", TITAN), ("terrestrial", PLUTO), ("terrestrial", ABIOTIC)):
        for seed in (3, 4):
            with draw.bound(seed):
                a = md.draw_mixture(Subject(body_class, {**BASE, **changes}))
            with draw.bound(seed):
                b = md.draw_mixture(Subject(body_class, {**BASE, **changes}))
            assert a.mole_fractions == b.mole_fractions


def test_the_trace_gases_follow_the_rows_drawn_after_the_life_stage():
    from planetgen.physics import mixture_trace as mt
    life = dict(o2_pal=1.0, life_chemical=True, sep_reducing=False, lightning=True, co2_rich=False, h2_poor=True,
                has_solid_ground=True, h2o_present=True, carbon_bearing=True, gas_has_co_h2s=False, t_layer_k=280.0)
    needed = mt.required_trace_inputs("terrestrial")
    assert {"life_chemical", "lightning", "sep_reducing", "has_solid_ground"} <= set(needed)
    seen = set()
    for seed in range(40):
        subject = Subject("terrestrial", {**BASE, **life})
        with draw.bound(seed):
            first = md.draw_mixture(subject)
            added, _, trace_recipe = mt.draw_trace_amounts(subject, drawn=first.recipe.subject.quantities)
        assert all(gases.has(formula) for formula in added)
        assert set(added) <= {"N2O", "PH3", "NO2", "CH3Cl"}
        seen |= set(added) - set(first.mole_fractions)
        assert "m1" not in trace_recipe.binaries and "m2" not in trace_recipe.binaries       # the ozone rows are retired: `physics.ozone` is the column
    assert {"N2O", "PH3"} & seen


TITAN_MASS_KG = 0.0225 * 5.972e24
ICY = dict(water_mass_fraction=0.3, rock_mass_fraction=0.55)


def _titan_n2_kg(result, rock_fraction=ICY["rock_mass_fraction"]):
    """The N2 of a titan-family draw in kg for a body of Titan's mass: its moles per 100 g of mantle times the mantle."""
    return result.moles * rock_fraction * TITAN_MASS_KG / 0.1 * 0.028


def test_a_titan_like_air_takes_the_nitrogen_of_the_ammonia_ice_and_comes_out_of_the_order_of_titans():
    """GEN.821 ([R1282], section 4.2): the nitrogen is the share epsilon of the ammonia that is outgassed times the share xi that
    ends as N2; with the ammonia 0.2 to 1.5 percent of the water of a Titan-sized ice moon the air holds 1e17 to 1e20 kg of N2 (Titan's 1.5 bar is
    about 9e18 kg)."""
    found = draws("terrestrial", {**TITAN, **ICY}, "titan", count=80)
    assert len(found) > 20
    masses = sorted(_titan_n2_kg(result) for result in found)
    assert masses[0] > 3e16 and masses[-1] < 3e20
    assert 1e17 < masses[len(masses) // 2] < 3e19


def test_the_ammonia_nitrogen_is_the_drawn_shares_of_the_ammonia_added_to_the_nitrogen_of_the_rock():
    seen = 0
    for seed in range(40):
        with draw.bound(seed):
            with_ice = md.draw_mixture(Subject("terrestrial", {**BASE, **TITAN, **ICY}))
        with draw.bound(seed):
            without = md.draw_mixture(Subject("terrestrial", {**BASE, **TITAN}))
        if with_ice.family != "titan" or without.family != "titan":
            continue
        seen += 1
        constants = with_ice.constants
        ammonia = constants["ammonia_per_water"] * ICY["water_mass_fraction"] * 17.03052 / 18.01528      # grams per gram of body
        nitrogen_atoms = 100.0 * constants["ammonia_outgassed"] * constants["ammonia_to_n2"] * ammonia / (17.03052 * ICY["rock_mass_fraction"])
        n2_with = with_ice.moles * with_ice.mole_fractions["N2"]
        n2_without = without.moles * without.mole_fractions["N2"]
        assert n2_with - n2_without == pytest.approx(0.5 * nitrogen_atoms, rel=1e-6)
    assert seen > 10


def test_a_stored_ammonia_ice_is_used_as_it_is_and_the_ratio_to_the_water_is_not_drawn():
    found = draws("terrestrial", {**TITAN, **ICY, "nh3_mass_fraction": 0.004}, "titan", count=30)
    assert found
    for result in found:
        assert "ammonia_per_water" not in result.constants and "ammonia_outgassed" in result.constants


def test_an_abiotic_oxygen_air_takes_its_sulfur_and_nitrogen_from_the_share_the_surface_holds():
    """GEN.1813: the sulfur and nitrogen per carbon of the ocean's carbon come from the share of the delivered inventory that the surface holds
    (`supply`, which carries the sulfate and sulfide sinks), not from the delivered inventory: a body whose sulfur the crust took has none in its air."""
    sulfur = ("H2S", "SO2", "S2", "OCS", "SO", "S")

    def share(result):
        return sum(result.mole_fractions.get(gas, 0.0) for gas in sulfur)

    compared = 0
    for seed in range(40):
        subject = Subject("terrestrial", {**BASE, **ABIOTIC})
        with draw.bound(seed):
            free = md.draw_mixture(subject)
        if free.family != "abiotic-oxygen" or share(free) <= 1e-6:
            continue
        with draw.bound(seed):
            sunk = md.draw_mixture(subject, supply=lambda inventory: {"S": 1e-4})
        assert sunk.family == "abiotic-oxygen"
        assert share(sunk) < 0.01 * share(free)
        compared += 1
    assert compared


def test_the_oxygen_a_gas_holds_beyond_its_water_and_oxides_goes_to_the_element_that_lacks_it():
    """GEN.2016: the part of a reduced gas's lack of oxygen that belongs to its carbon (carbon monoxide), its sulfur (hydrogen sulfide) and its hydrogen (molecular hydrogen) is each its own, and the three
    add to the gas's `O - H/2 - 2 C - 2 S`; the carbon sink that empties the old gas of carbon no longer scales the hydrogen's part by the ratio of new carbon to old."""
    import types

    from planetgen.physics import mixture_base, mixture_evolved

    gas = types.SimpleNamespace(moles={"H2O": 5.0, "CO2": 2.0, "SO2": 0.5, "H2": 3.0, "CO": 0.5, "H2S": 0.25, "CH4": 1.0})
    hydrogen, carbon, sulfur = mixture_evolved._redox_oxygen_by_element(gas)
    atoms = mixture_base.atoms_of(gas)
    assert hydrogen + carbon + sulfur == pytest.approx(atoms["O"] - atoms["H"] / 2.0 - 2.0 * atoms["C"] - 2.0 * atoms["S"])
    assert carbon == pytest.approx(-0.5 - 2.0)       # carbon monoxide lacks one oxygen per molecule (0.5), methane two (2)
    assert sulfur == pytest.approx(-0.5)                   # hydrogen sulfide lacks two oxygen per molecule
    assert hydrogen == pytest.approx(-3.0 - 0.25 - 2.0)      # molecular hydrogen's 3, hydrogen sulfide's half atom of hydrogen per hydrogen, methane's 2
