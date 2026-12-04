# tests/test_dry_oxidation.py

"""GEN.475 slice 1: how oxidized a belt's dry material formed, from the dust it condensed in (`physics/dry_oxidation.py`)."""

import collections
import dataclasses
import math

import pytest

from planetgen.physics import bulk_draw, comet_ice_budget, condensate_shares, dry_oxidation as do, meteorite_groups, small_body_composition as sb, taxon_kernel as tk
from planetgen.util import draw

SUN_W = 3.828e26
SNOW_AU = condensate_shares.ice_line_au(SUN_W)
INNER_AU = 0.7 * SNOW_AU
AL26 = 5.2e-5
ZONE_CUT_K = 800.0         # the cut of a zone at 2.7 AU round the Sun (`volatile_depletion.cut_temperature_k`)


def test_the_law_gives_the_three_cases_of_the_paper_within_a_tenth_of_each():
    """[R5386]: fayalite 0.019, 0.088 and 0.164 at 100, 500 and 1000 times the solar dust (the power law is a fit through them)."""
    for enrichment, printed in ((100.0, 0.019), (500.0, 0.088), (1000.0, 0.164)):
        assert do.fayalite_fraction(enrichment) == pytest.approx(printed, rel=0.1)
    assert do.fayalite_fraction(100.0) == do.FAYALITE_AT_REFERENCE


def test_more_dust_is_more_oxidized_and_the_fraction_is_a_fraction():
    values = [do.fayalite_fraction(e) for e in (10.0, 50.0, 100.0, 300.0, 1000.0, 3000.0)]
    assert values == sorted(values) and 0.0 < values[0] < values[-1] < 1.0
    assert do.fayalite_fraction(1e12) <= 1.0
    for bad in (0.0, -1.0):
        with pytest.raises(ValueError):
            do.fayalite_fraction(bad)


def test_the_rock_feo_is_the_iron_the_fayalite_asks_for():
    """Per Mg atom the olivine and pyroxene hold Fa / (1 - Fa) FeO: the FeO mass fraction of the rock rises with Fa and is the planets' own range at the Earth's."""
    ratios = do.reference_ratios()
    values = [do.rock_feo(fa, ratios) for fa in (0.004, 0.1, 0.2, 0.3)]
    assert values == sorted(values) and values[0] < 0.01
    assert 0.07 < do.rock_feo(0.1, ratios) < 0.10         # the Earth's mantle (0.081 FeO, Mg# 0.89) is Fa 0.11 by the same count


def test_the_metal_falls_as_the_iron_oxidizes_and_the_reduced_end_is_the_enstatite_one():
    """Urey and Craig: the iron that is not in the olivine is metal. Metal runs from the enstatite chondrites' 10 volume percent down through the ordinary groups'."""
    metals = [do.oxidation(e, None, ZONE_CUT_K).metal_vol_percent for e in (20.0, 300.0, 600.0, 1000.0, 1500.0, 2000.0)]
    assert metals == sorted(metals, reverse=True) and 6.0 < metals[0] < 13.0
    assert do.oxidation(20.0, None, ZONE_CUT_K).group in do.REDUCED_GROUPS and do.oxidation(20.0, None, ZONE_CUT_K).reduced
    assert do.oxidation(1000.0, None, ZONE_CUT_K).group == "H" and not do.oxidation(1000.0, None, ZONE_CUT_K).reduced
    assert do.oxidation(2000.0, None, ZONE_CUT_K).group in ("L", "LL") and not do.oxidation(2000.0, None, ZONE_CUT_K).reduced


def test_the_groups_the_law_reaches_are_the_enstatite_and_the_ordinary_ones():
    low, high = do.ENRICHMENT_RANGE
    groups = {do.oxidation(math.exp(math.log(low) + (math.log(high) - math.log(low)) * i / 99.0), None, ZONE_CUT_K).group for i in range(100)}
    assert groups <= {"EH", "EL", "H", "L", "LL"} and {"H", "L", "LL"} <= groups


def test_a_carbon_rich_star_makes_a_reduced_belt_whatever_the_dust():
    carbon = dataclasses.replace(do.reference_ratios(), c_over_o=bulk_draw.CARBON_OVER_OXYGEN)
    result = do.oxidation(1500.0, carbon, ZONE_CUT_K)
    assert result.reduced and result.fayalite_mol_percent == 0.0 and result.metal_vol_percent is None and result.group == meteorite_groups.NONE


def test_the_enrichment_is_one_draw_inside_its_range_and_the_same_for_the_same_seed():
    with draw.bound(11):
        first = [do.draw_enrichment() for _ in range(50)]
    with draw.bound(11):
        again = [do.draw_enrichment() for _ in range(50)]
    assert first == again and all(do.ENRICHMENT_RANGE[0] <= value <= do.ENRICHMENT_RANGE[1] for value in first)
    assert len(set(first)) == 50


def test_the_kernel_gives_the_dry_share_to_the_belts_dry_taxon_and_still_adds_to_one():
    ordinary = tk.kernel(250.0, AL26)
    for taxon in ("E", "K", "L"):
        other = tk.kernel(250.0, AL26, dry_taxon=taxon)
        assert other[taxon] == pytest.approx(ordinary["S"]) and other["S"] == 0.0 and ordinary[taxon] == 0.0
        assert math.fsum(other.values()) == pytest.approx(1.0)
        assert {t: w for t, w in other.items() if t not in (taxon, "S")} == {t: w for t, w in ordinary.items() if t not in (taxon, "S")}
    assert tk.kernel_at_distance(INNER_AU, SNOW_AU, AL26, dry_taxon="E") == tk.kernel(comet_ice_budget.disk_temperature_k(INNER_AU, SNOW_AU), AL26, dry_taxon="E")
    with pytest.raises(ValueError):
        tk.kernel(250.0, AL26, dry_taxon="Q")


def test_a_drawn_inner_belt_carries_its_dust_and_is_mostly_ordinary_with_a_few_enstatite_belts():
    belts = []
    for seed in range(120):
        with draw.bound(seed):
            belts.append(sb.draw_belt(INNER_AU, condensate_shares.ice_line_au(SUN_W, "H2O"), 1e-7, giants_au=(5.2,)))       # no aluminium-26: the dry belt stays undifferentiated, S or E (inside a Jupiter's gap, so without inclusions)
    for belt in belts:
        detail = belt.detail
        assert do.ENRICHMENT_RANGE[0] <= detail["dust_enrichment"] <= do.ENRICHMENT_RANGE[1]
        assert detail["dry_reduced"] == (detail["dry_group"] in do.REDUCED_GROUPS)
        shares = detail["taxon_shares"]
        assert math.fsum(shares.values()) == pytest.approx(1.0)
    reduced = [b for b in belts if b.detail["dry_reduced"]]
    ordinary = [b for b in belts if not b.detail["dry_reduced"]]
    assert len(ordinary) > 0.85 * len(belts)
    assert all(b.detail["taxon_shares"]["E"] > b.detail["taxon_shares"]["S"] for b in reduced)
    assert all(b.detail["taxon_shares"]["S"] > b.detail["taxon_shares"]["E"] for b in ordinary)
    assert collections.Counter(b.detail["dry_group"] for b in ordinary).most_common(1)[0][0] in ("H", "L")


def test_the_reduced_share_of_the_dry_belts_is_the_enstatite_share_of_the_dry_falls():
    """DO2's check: 2 of 82 dry falls are enstatite chondrites (recalled), so 1 to 5 percent of the dry belts of a Sun-like star are reduced."""
    count = 0
    for seed in range(1500):
        with draw.bound(seed):
            count += sb.draw_belt(INNER_AU, condensate_shares.ice_line_au(SUN_W, "H2O"), 1e-7).detail["dry_reduced"]
    assert 0.01 <= count / 1500 <= 0.05


# --- slice 2: the grains of the dry bodies from the belt's own bulk -----------------------------------------------------

def _grains(enrichment, host=None, cut_k=ZONE_CUT_K):
    result = do.oxidation(enrichment, host, cut_k)
    return result, do.grains(result, host, cut_k)


def test_the_belt_s_grains_are_its_own_rock_metal_and_troilite():
    """DO4: at the ordinary chondrites' oxidation the grains are an olivine-pyroxene rock with metal and troilite, near the analogue's table (H chondrite, [R0544] part D 2.2) and made of the belt's own bulk."""
    from planetgen.physics import compaction, materials
    result, grains = _grains(1000.0)
    assert result.group == "H" and math.fsum(grains.values()) == pytest.approx(1.0)
    assert all(materials.has(row) for row in grains)
    olivine = grains["forsterite"] + grains["fayalite"]
    assert 0.25 < olivine < 0.50 and 0.08 < grains["kamacite"] < 0.25 and 0.02 < grains["troilite"] < 0.15
    assert grains["fayalite"] / olivine == pytest.approx(0.22, abs=0.03)        # Fa 16 mol percent as a mass share of the olivine (the norm shares one Fe/(Fe+Mg) between its mafic minerals)
    analogue = sb.TAXON_DATA["S"].fractions
    assert abs(grains["kamacite"] + grains.get("taenite", 0.0) - (analogue["kamacite"] + analogue["taenite"])) < 0.12
    assert 3000.0 < compaction.grain_density_kg_m3(grains) < 4000.0
    assert grains["chlorapatite"] > 0.0 and "apatite" not in grains and "olivine" not in grains


def test_a_more_oxidized_belt_holds_less_metal_and_more_fayalite_in_its_grains():
    metals, fayalites = [], []
    for enrichment in (600.0, 1000.0, 1500.0, 2000.0):
        _, grains = _grains(enrichment)
        metals.append(grains["kamacite"] + grains.get("taenite", 0.0))
        fayalites.append(grains["fayalite"] / (grains["fayalite"] + grains["forsterite"]))
    assert metals == sorted(metals, reverse=True) and fayalites == sorted(fayalites)


def test_the_grains_follow_the_star_and_the_zone():
    """More aluminium and calcium in the star, more plagioclase and diopside; a hotter zone loses more sulfur (a higher cut), so less troilite."""
    reference = do.reference_ratios()
    rich = dataclasses.replace(reference, ca=1.5 * reference.ca, al=1.5 * reference.al)
    _, base = _grains(1000.0, reference)
    _, more = _grains(1000.0, rich)
    assert more["anorthite"] > base["anorthite"] and more["diopside"] > base["diopside"]
    _, cool = _grains(1000.0, None, 600.0)
    _, hot = _grains(1000.0, None, 1300.0)
    assert hot["troilite"] < cool["troilite"]


def test_a_carbon_rich_star_has_no_norm_grains_and_keeps_the_analogue():
    carbon = dataclasses.replace(do.reference_ratios(), c_over_o=bulk_draw.CARBON_OVER_OXYGEN)
    assert do.grains(do.oxidation(1500.0, carbon, ZONE_CUT_K), carbon, ZONE_CUT_K) is None


def test_the_norm_accessories_are_left_out_of_a_derived_mix_and_the_rest_stay():
    from planetgen.physics import accessory_minerals as am
    kept = am.accessories("S", None, am.NORM_ELEMENTS)
    assert not {"chromite", "merrillite", "chlorapatite"} & set(kept) and {"pentlandite", "carbon_diamond"} <= set(kept)
    assert set(am.accessories("S")) == {"chromite", "merrillite", "chlorapatite", "pentlandite", "carbon_diamond", "moissanite"}
    mixed = am.mix("S", {"forsterite": 1.0}, None, am.NORM_ELEMENTS)
    assert "chromite" not in mixed and math.fsum(mixed.values()) == pytest.approx(1.0)


def test_a_drawn_belt_s_taxon_is_made_of_its_own_grains():
    """Round a star with no aluminium-26 a belt's dry share is S (or E): its mix is the derived one (no analogue-only rows such as the S table's ferrosilite at 0.06)."""
    with draw.bound(21):
        belt = sb.draw_belt(INNER_AU, condensate_shares.ice_line_au(SUN_W, "H2O"), 1e-7, giants_au=(5.2,))
    assert belt.detail["taxon_shares"]["S"] + belt.detail["taxon_shares"]["E"] > 0.3
    assert belt.components["kamacite"] > 0.03 and belt.components["troilite"] > 0.0
    assert math.fsum(belt.components.values()) == pytest.approx(1.0)


def test_the_belt_s_dry_material_can_be_made_again_from_what_its_makeup_records():
    """GEN.475: the belt page, the belt's members and what is captured from it read the belt's dry material from the dust enrichment and the distance its makeup stored."""
    snow = condensate_shares.ice_line_au(SUN_W, "H2O")
    with draw.bound(21):
        belt = sb.draw_belt(INNER_AU, snow, 1e-7)
    detail = belt.detail
    again = do.belt_dry(detail["dust_enrichment"], detail["dry_distance_au"], snow, detail["al26_ratio"], None, detail["cai_giants_au"])
    assert detail["dry_distance_au"] == INNER_AU
    assert again.oxidation.reduced == detail["dry_reduced"] and again.oxidation.group == detail["dry_group"]
    assert again.oxidation.fayalite_mol_percent == pytest.approx(detail["dry_fayalite_mol_percent"])
    assert again.grains is not None and math.fsum(again.grains.values()) == pytest.approx(1.0)
    assert again.dry_taxon == detail["dry_taxon"] and again.cai_share == detail["cai_share"]


def test_a_capture_s_own_enrichment_is_the_belt_s_law_from_one_uniform_number():
    low, high = do.ENRICHMENT_RANGE
    assert do.enrichment_at(0.0) == pytest.approx(low) and do.enrichment_at(1.0) == pytest.approx(high)
    assert do.enrichment_at(0.5) == pytest.approx(math.sqrt(low * high))
