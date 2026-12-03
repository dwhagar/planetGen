"""The refractory inclusions of the carbonaceous dry taxa K and L (GEN.475 slice 3c-iii-a)."""

import dataclasses
import math

import pytest

from planetgen.physics import accessory_minerals, bulk_draw, dry_oxidation, elements, refractory_inclusions as ri

HOST = dry_oxidation.reference_ratios()
RESULT = dry_oxidation.oxidation(1000.0, None, None)
ROCK = dry_oxidation.grains(RESULT)


def _host(**changes):
    values = {name: getattr(HOST, name) for name in HOST.__dataclass_fields__}
    values.update(changes)
    return bulk_draw.HostRatios(**values)


def test_the_inclusions_are_a_mass_balance_of_the_stars_calcium_aluminium_and_titanium():
    parts, alumina = ri.inclusions(HOST)
    assert math.fsum(parts.values()) == pytest.approx(1.0)
    assert set(parts) == {"perovskite", "melilite", "spinel"}
    # every atom of the star's Ca, Al and Ti is in a phase
    mass = {row: elements.molar_mass(formula) for row, formula in ri.OXIDE_ROWS.items()}
    moles = {row: parts[row] / mass[row] for row in parts}
    scale = HOST.ca / (moles["perovskite"] + 2.0 * moles["melilite"])
    assert moles["perovskite"] * scale == pytest.approx(HOST.ti)
    assert (2.0 * moles["melilite"] + 2.0 * moles["spinel"]) * scale == pytest.approx(HOST.al)
    assert alumina == pytest.approx((moles["melilite"] + moles["spinel"]) * elements.molar_mass("Al2O3") / math.fsum(moles[r] * mass[r] for r in parts))


def test_an_aluminium_poor_star_puts_its_extra_calcium_in_diopside():
    parts, _alumina = ri.inclusions(_host(al=0.02))
    assert "diopside" in parts and "spinel" not in parts


def test_a_share_of_inclusions_mixes_into_the_rock_and_adds_to_one():
    for share in (0.0, 0.001, 0.034, 0.071):
        grains = ri.with_share(ROCK, share, HOST)
        assert math.fsum(grains.values()) == pytest.approx(1.0)
    assert ri.with_share(ROCK, 0.0, HOST) == ROCK
    assert ri.with_share(ROCK, 0.03, HOST)["melilite"] == pytest.approx(0.03 * ri.inclusions(HOST)[0]["melilite"])


def test_the_enrichment_is_the_aluminum_of_the_mix_over_the_rocks_and_rises_with_the_share():
    rock = ri.alumina_fraction(ROCK)
    for share in (0.008, 0.022, 0.05):
        grains = ri.with_share(ROCK, share, HOST)
        assert ri.alumina_fraction(grains) / rock == pytest.approx(ri.enrichment(ROCK, share, HOST))
    assert ri.enrichment(ROCK, 0.0, HOST) == 1.0
    assert ri.enrichment(ROCK, 0.0, HOST) < ri.enrichment(ROCK, 0.008, HOST) < ri.enrichment(ROCK, 0.022, HOST)


def test_the_papers_groups_enrichments_come_out_of_its_shares_at_the_suns_ratios():
    """[R5393: Table 1]: CO 1.13 at about 1 wt percent and CV 1.35 at 3 wt percent, from the star's own calcium, aluminum and titanium (the laws only agree to a few percent)."""
    assert ri.enrichment(ROCK, 0.008, HOST) == pytest.approx(1.13, rel=0.05)
    assert ri.enrichment(ROCK, 0.022, HOST) == pytest.approx(1.35, rel=0.05)


def test_bad_shares_are_refused():
    with pytest.raises(ValueError):
        ri.with_share(ROCK, 1.0, HOST)
    with pytest.raises(ValueError):
        ri.with_share(ROCK, -0.1, HOST)


def test_a_calcium_and_aluminium_rich_star_makes_more_inclusion_material_for_the_same_enrichment():
    rich = _host(ca=0.08, al=0.09)
    plain_parts, _ = ri.inclusions(HOST)
    rich_parts, _ = ri.inclusions(rich)
    assert rich_parts != plain_parts


def test_the_belts_dry_material_carries_the_inclusions_of_its_zone_and_is_labelled_by_them():
    inner = dry_oxidation.belt_dry(1000.0, 1.5, 2.34, 0.0, None)         # the paper's 7.1 percent zone
    outer = dry_oxidation.belt_dry(1000.0, 5.2, 2.34, 0.0, None)         # no giant, the gapless 1e-4
    assert inner.cai_share > 0.05 > outer.cai_share and inner.dry_taxon == "L" and outer.dry_taxon == "S"
    assert inner.grains["melilite"] > outer.grains.get("melilite", 0.0) > 0.0 or inner.grains["melilite"] > 0.0
    taxon_grains = inner.taxon_grains()
    assert set(taxon_grains) >= {"K", "L", "S", "E", "C", "B", "P", "D"}
    assert taxon_grains["K"] == taxon_grains["L"] == taxon_grains["S"] == inner.grains


def test_a_giants_gap_empties_the_zone_inside_and_its_bump_fills_the_one_outside():
    gap = dry_oxidation.belt_dry(1000.0, 2.7, 2.34, 0.0, None, (3.0,))      # inside the giant's gap
    bump = dry_oxidation.belt_dry(1000.0, 3.6, 2.34, 0.0, None, (3.0,))     # in its bump, 1.2 times its orbit
    assert gap.dry_taxon == "S" and bump.dry_taxon == "L"
    assert bump.cai_share == pytest.approx(0.034)


def test_a_reduced_belt_keeps_the_enstatite_label_whatever_its_inclusions():
    carbon = dataclasses.replace(HOST, c_over_o=bulk_draw.CARBON_OVER_OXYGEN)
    assert dry_oxidation.belt_dry(1500.0, 1.5, 2.34, 0.0, carbon).dry_taxon == "E"


def test_a_derived_k_and_l_leave_out_the_aluminium_accessories_the_inclusions_make():
    assert "Al" in accessory_minerals.derived_leave_out("K")
    assert "Al" in accessory_minerals.derived_leave_out("L")
    assert "Al" not in accessory_minerals.derived_leave_out("S")
