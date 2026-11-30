"""GEN.475 slice 3c part i: the grains of the hydrated taxa C and B from the belt's own dry grains, the disk's water and the heat of its aluminium-26."""

import math

import pytest

from planetgen.physics import aqueous_alteration as aa, dry_oxidation, taxon_kernel

SOLAR_RATIO = 5.2e-5
CARBON = {"complex_organics": 0.06, "calcite": 0.03}
DRY = dry_oxidation.belt_dry(dry_oxidation.enrichment_at(0.3), 2.7, 2.34, SOLAR_RATIO).grains


def test_the_capacity_is_two_water_per_pair_of_olivine_and_pyroxene():
    pair = {"forsterite": 140.693 / (140.693 + 100.389), "enstatite": 100.389 / (140.693 + 100.389)}       # one mole of each, 1 g
    assert aa.capacity(pair) == pytest.approx(2.0 * aa.WATER_G_PER_MOL / (140.693 + 100.389), rel=1e-3)
    assert aa.capacity({"forsterite": 1.0}) == 0.0 and aa.capacity({"enstatite": 1.0}) == 0.0
    assert 0.06 < aa.capacity(DRY) < 0.10, "an ordinary belt's rock binds under a tenth of its mass as water"
    assert aa.ice_to_rock() == pytest.approx(1.17, abs=0.01), "the disk holds more water than the rock can bind"


def test_the_altered_share_and_degrees_follow_the_isotope():
    assert 0.0 < aa.ice_melting_ratio() < taxon_kernel.melting_ratio(), "ice melts before the rock does"
    assert aa.altered_share(SOLAR_RATIO) == pytest.approx(0.68, abs=0.02)
    assert aa.altered_share(aa.ice_melting_ratio() * 0.99) == 0.0 and aa.degrees(0.0, 0.15) == (0.0, 0.0)
    assert aa.altered_share(1.0e-3) == 1.0                                               # a hot start melts every body's ice
    low, high = aa.degrees(SOLAR_RATIO, 0.15)
    assert 0.0 < low < high <= 1.0 and high == pytest.approx(1.0)
    weaker_low, _ = aa.degrees(1.5e-5, 0.15)
    assert weaker_low < low, "a star with less aluminium-26 alters its bodies less"
    with pytest.raises(ValueError):
        aa.degrees(SOLAR_RATIO, 1.5)


def test_an_altered_body_is_serpentine_and_magnetite_made_from_the_belts_own_grains():
    mix = aa.altered_grains(DRY, 1.0, CARBON)
    assert math.fsum(mix.values()) == pytest.approx(1.0)
    assert mix["serpentine"] > 0.4 and mix["magnetite"] > 0.0
    assert mix.get("kamacite", 0.0) == pytest.approx(0.0, abs=1e-9), "the metal is all oxidised at degree 1"
    assert mix["troilite"] > 0.0 and mix["anorthite"] > 0.0, "what the water does not reach stays"
    water = mix["serpentine"] * 2.0 * aa.WATER_G_PER_MOL / aa.MOLAR_MASS_G["serpentine"]
    assert water < aa.capacity(DRY) * 1.05 / (1.0 + aa.capacity(DRY)), "no more water than the rock's capacity is kept"
    none = aa.altered_grains(DRY, 0.0, {})
    ice = aa.ice_to_rock() / (1.0 + aa.ice_to_rock())
    assert none["water_ice"] == pytest.approx(ice) and none["forsterite"] == pytest.approx(DRY["forsterite"] * (1.0 - ice)), "a body whose ice never melted keeps it"
    half = aa.altered_grains(DRY, 0.5, CARBON)
    assert 0.0 < half["serpentine"] < mix["serpentine"] and half["forsterite"] > mix["forsterite"], "a half-altered body has made half the serpentine"


def test_the_hydrogen_of_the_oxidised_metal_leaves_the_body():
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
    assert set(dry.altered) == {"C", "B"} and set(dry.taxon_grains()) == {"S", "E", "C", "B"}
    assert dry.altered["B"]["serpentine"] > dry.altered["C"]["serpentine"] > 0.0
    young = dry_oxidation.belt_dry(700.0, 2.7, 2.34, 0.0)
    assert "serpentine" not in young.altered["C"] and young.altered["C"]["water_ice"] > 0.3, "a star born without aluminium-26 melts no ice and its hydrated-family bodies keep it"
