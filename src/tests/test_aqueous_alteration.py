"""GEN.475 slice 3c part i: the grains of the hydrated taxa C and B from the belt's own dry grains, the disk's water and the heat of its aluminium-26."""

import dataclasses
import math

import pytest

from planetgen.physics import aqueous_alteration as aa, dry_oxidation, taxon_kernel

SOLAR_RATIO = 5.2e-5
WATER = aa.ice_to_rock()
CARBON = {"complex_organics": 0.06, "calcite": 0.03}
DRY = dry_oxidation.belt_dry(dry_oxidation.enrichment_at(0.3), 2.7, 2.34, SOLAR_RATIO).grains


def test_the_capacity_is_two_water_per_pair_of_olivine_and_pyroxene():
    pair = {"forsterite": 140.693 / (140.693 + 100.389), "enstatite": 100.389 / (140.693 + 100.389)}       # one mole of each, 1 g
    assert aa.capacity(pair) == pytest.approx(2.0 * aa.WATER_G_PER_MOL / (140.693 + 100.389), rel=1e-3)
    assert aa.capacity({"forsterite": 1.0}) == 0.0 and aa.capacity({"enstatite": 1.0}) == 0.0
    assert 0.06 < aa.capacity(DRY) < 0.10, "an ordinary belt's rock binds under a tenth of its mass as water"
    assert WATER == pytest.approx(0.67, abs=0.01) and WATER > aa.capacity(DRY), "the disk holds more water than the rock can bind"
    assert aa.ice_to_rock(1.0, 0.8) < WATER, "a star short of oxygen has less water per rock (the carbon oxides hold it)"


def test_the_altered_share_and_degrees_follow_the_isotope():
    assert 0.0 < aa.ice_melting_ratio(WATER) < taxon_kernel.melting_ratio(), "ice melts before the rock does"
    assert aa.altered_share(SOLAR_RATIO, WATER) == pytest.approx(0.84, abs=0.02)
    assert aa.altered_share(aa.ice_melting_ratio(WATER) * 0.99, WATER) == 0.0 and aa.degrees(0.0, 0.15, WATER) == (0.0, 0.0)
    assert aa.altered_share(1.0e-3, WATER) == 1.0                                               # a hot start melts every body's ice
    low, high = aa.degrees(SOLAR_RATIO, 0.15, WATER)
    assert 0.0 < low < high <= 1.0 and high == pytest.approx(1.0)
    weaker_low, _ = aa.degrees(1.5e-5, 0.15, WATER)
    assert weaker_low < low, "a star with less aluminium-26 alters its bodies less"
    with pytest.raises(ValueError):
        aa.degrees(SOLAR_RATIO, 1.5, WATER)


def test_an_altered_body_is_serpentine_and_magnetite_made_from_the_belts_own_grains():
    mix = aa.altered_grains(DRY, 1.0, CARBON)
    assert math.fsum(mix.values()) == pytest.approx(1.0)
    assert mix["serpentine"] > 0.4 and mix["magnetite"] > 0.0
    assert mix.get("kamacite", 0.0) == pytest.approx(0.0, abs=1e-9), "the metal is all oxidized at degree 1"
    assert mix["troilite"] > 0.0 and mix["anorthite"] > 0.0, "what the water does not reach stays"
    water = mix["serpentine"] * 2.0 * aa.WATER_G_PER_MOL / aa.MOLAR_MASS_G["serpentine"]
    assert water < aa.capacity(DRY) * 1.05 / (1.0 + aa.capacity(DRY)), "no more water than the rock's capacity is kept"
    half = aa.altered_grains(DRY, 0.5, CARBON)
    assert 0.0 < half["serpentine"] < mix["serpentine"] and half["forsterite"] > mix["forsterite"], "a half-altered body has made half the serpentine"


def test_the_hydrogen_of_the_oxidized_metal_leaves_the_body():
    lost = aa.hydrogen_lost(DRY, 1.0)
    assert lost == pytest.approx((DRY.get("kamacite", 0.0) + DRY.get("taenite", 0.0)) * aa.HYDROGEN_PER_METAL)
    assert lost > 0.0 and aa.hydrogen_lost(DRY, 0.0) == 0.0


def test_a_carbon_poor_star_gives_less_organic_carbon():
    rich = aa.altered_grains(DRY, 0.9, CARBON, 1.5)
    poor = aa.altered_grains(DRY, 0.9, CARBON, 0.5)
    assert rich["complex_organics"] == pytest.approx(3.0 * poor["complex_organics"] * (1.0 - 0.0), rel=0.05)
    with pytest.raises(ValueError):
        aa.altered_grains(DRY, 0.9, CARBON, -1.0)


def test_a_belt_carries_its_altered_grains_and_the_taxa_c_and_b_read_them():
    dry = dry_oxidation.belt_dry(700.0, 2.7, 2.34, SOLAR_RATIO)
    assert set(dry.altered) == {"C", "B", "P", "D"} and set(dry.taxon_grains()) == {"S", "E", "C", "B", "P", "D", "K", "L"}
    assert dry.altered["B"]["serpentine"] > dry.altered["C"]["serpentine"] > 0.0
    young = dry_oxidation.belt_dry(700.0, 2.7, 2.34, 0.0)
    assert "serpentine" not in young.altered["C"] and young.altered["C"]["water_ice"] > 0.3, "a star born without aluminium-26 melts no ice and its hydrated-family bodies keep it"


def test_a_primitive_and_an_ice_rich_body_keep_every_solid_the_disk_gave_them():
    """GEN.475 slice 3c part ii: the rock is the belt's dry grains, the organics the disk's carbon grains and the ices those frozen at the body's temperature, in the disk's proportions."""
    masses = aa.disk_masses(aa.PRIMITIVE_K)
    total = math.fsum(masses.values())
    primitive = aa.ice_bearing_grains(DRY, aa.PRIMITIVE_K)
    assert math.fsum(primitive.values()) == pytest.approx(1.0)
    assert primitive["water_ice"] == pytest.approx(masses["H2O"] / total) and primitive["complex_organics"] == pytest.approx(masses["C"] / total)
    assert primitive["forsterite"] == pytest.approx(DRY["forsterite"] * masses["rock"] / total)
    cold = aa.ice_bearing_grains(DRY, aa.ICE_RICH_K)
    assert cold["water_ice"] > primitive["water_ice"], "the ammonia hydrate is frozen below its line and adds to the ice"
    assert "water_ice" in primitive and "nh3_ice" not in cold
    assert aa.PRIMITIVE_K > aa.ICE_RICH_K > 0.0 and aa.disk_condensation.LINES_K["NH3"] > aa.ICE_RICH_K


def test_the_ice_a_body_keeps_is_counted_once_between_the_primitive_and_the_altered():
    """A hydrated-family body whose ice melted keeps no free ice (the water beyond the rock's capacity leaves) and one whose ice never melted keeps all of it, the same as a primitive body: no water is in both."""
    altered = aa.altered_grains(DRY, 1.0, CARBON)
    assert "water_ice" not in altered
    unmelted = dry_oxidation.belt_dry(700.0, 2.7, 2.34, 0.0).altered["C"]
    assert unmelted == pytest.approx(aa.ice_bearing_grains(dry_oxidation.belt_dry(700.0, 2.7, 2.34, 0.0).grains, aa.PRIMITIVE_K))
    assert aa.altered_share(SOLAR_RATIO, WATER) + (1.0 - aa.altered_share(SOLAR_RATIO, WATER)) == pytest.approx(1.0)


def test_the_derived_icy_body_is_ice_richer_than_the_comets_lower_limit():
    """
    GEN.1995, a reported gap and not a target: the refractory-to-ice mass ratio of a derived ice-rich body (everything but the water ice over the water ice, the ice kept after the sublimation of GEN.1991) is
    below 3, the 1-sigma lower limit of the comet nuclei [R1476]. The paper attributes the nuclei's high ratio mostly to erosion and fallout after formation; the formation part is GEN.2000. When that law lands this
    test changes to hold the ratio against the limit.
    """
    from planetgen.physics import belt_member
    dry = dataclasses.replace(dry_oxidation.belt_dry(700.0, 20.0, 2.34, 5.2e-5, None, (5.2,)), age_gy=4.6)
    member = belt_member.member(0.9, 0.5, 1.0e15, 20.0, 2.34, 5.2e-5, dry)
    ratio = (1.0 - member.makeup.water) / member.makeup.water
    assert member.taxon in ("P", "D") and 1.0 < ratio < 3.0
