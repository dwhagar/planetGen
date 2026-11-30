# tests/test_dry_oxidation.py

"""GEN.475 slice 1: how oxidized a belt's dry material formed, from the dust it condensed in (`physics/dry_oxidation.py`)."""

import collections
import dataclasses
import math

import pytest

from planetgen.physics import bulk_draw, condensate_shares, dry_oxidation as do, meteorite_groups, small_body_composition as sb, taxon_kernel as tk
from planetgen.util import draw

SUN_W = 3.828e26
INNER_AU = 0.7 * condensate_shares.ice_line_au(SUN_W)
AL26 = 5.2e-5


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
    metals = [do.oxidation(e).metal_vol_percent for e in (20.0, 300.0, 600.0, 1000.0, 1500.0, 2000.0)]
    assert metals == sorted(metals, reverse=True) and 6.0 < metals[0] < 11.0
    assert do.oxidation(20.0).group in do.REDUCED_GROUPS and do.oxidation(20.0).reduced
    assert do.oxidation(1000.0).group == "H" and not do.oxidation(1000.0).reduced
    assert do.oxidation(2000.0).group in ("L", "LL") and not do.oxidation(2000.0).reduced


def test_the_groups_the_law_reaches_are_the_enstatite_and_the_ordinary_ones():
    low, high = do.ENRICHMENT_RANGE
    groups = {do.oxidation(math.exp(math.log(low) + (math.log(high) - math.log(low)) * i / 99.0)).group for i in range(100)}
    assert groups <= {"EH", "EL", "H", "L", "LL"} and {"H", "L", "LL"} <= groups


def test_a_carbon_rich_star_makes_a_reduced_belt_whatever_the_dust():
    carbon = dataclasses.replace(do.reference_ratios(), c_over_o=bulk_draw.CARBON_OVER_OXYGEN)
    result = do.oxidation(1500.0, carbon)
    assert result.reduced and result.fayalite_mol_percent == 0.0 and result.metal_vol_percent is None and result.group == meteorite_groups.NONE


def test_the_enrichment_is_one_draw_inside_its_range_and_the_same_for_the_same_seed():
    with draw.bound(11):
        first = [do.draw_enrichment() for _ in range(50)]
    with draw.bound(11):
        again = [do.draw_enrichment() for _ in range(50)]
    assert first == again and all(do.ENRICHMENT_RANGE[0] <= value <= do.ENRICHMENT_RANGE[1] for value in first)
    assert len(set(first)) == 50


def test_the_kernel_gives_the_s_share_to_e_in_a_reduced_belt_and_still_adds_to_one():
    ordinary = tk.kernel(250.0, AL26)
    reduced = tk.kernel(250.0, AL26, reduced=True)
    assert reduced["E"] == pytest.approx(ordinary["S"]) and reduced["S"] == 0.0 and ordinary["E"] == 0.0
    assert math.fsum(reduced.values()) == pytest.approx(1.0)
    assert {t: w for t, w in reduced.items() if t not in ("E", "S")} == {t: w for t, w in ordinary.items() if t not in ("E", "S")}
    assert tk.kernel_at_distance(INNER_AU, SUN_W, AL26, reduced=True) == tk.kernel(condensate_shares.disk_temperature_k(INNER_AU, SUN_W), AL26, reduced=True)


def test_a_drawn_inner_belt_carries_its_dust_and_is_mostly_ordinary_with_a_few_enstatite_belts():
    belts = []
    for seed in range(120):
        with draw.bound(seed):
            belts.append(sb.draw_belt(INNER_AU, SUN_W, 1e-7))       # no aluminium-26: the dry belt stays undifferentiated, S or E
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
            count += sb.draw_belt(INNER_AU, SUN_W, 1e-7).detail["dry_reduced"]
    assert 0.01 <= count / 1500 <= 0.05
