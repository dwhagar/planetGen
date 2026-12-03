"""The refractory inclusions of the carbonaceous dry taxa K and L (GEN.475 slice 3c-iii-a)."""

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


def test_the_share_of_inclusions_gives_the_bulk_its_enrichment():
    parts, alumina = ri.inclusions(HOST)
    rock = ri.alumina_fraction(ROCK)
    for taxon, enrichment in ri.REFRACTORY_ENRICHMENT.items():
        grains = ri.with_inclusions(taxon, ROCK, HOST)
        assert math.fsum(grains.values()) == pytest.approx(1.0)
        assert ri.alumina_fraction(grains) / rock == pytest.approx(enrichment)
    assert alumina > rock


def test_l_holds_more_inclusions_than_k_and_both_a_few_percent_at_most():
    _parts, alumina = ri.inclusions(HOST)
    rock = ri.alumina_fraction(ROCK)
    k, l = (ri.share(ri.REFRACTORY_ENRICHMENT[t], alumina, rock) for t in "KL")
    assert 0.0 < k < l < 0.05


def test_no_enrichment_means_no_inclusions():
    assert ri.share(1.0, 0.4, 0.02) == 0.0


def test_inclusions_that_are_poorer_in_aluminium_than_the_rock_are_refused():
    with pytest.raises(ValueError):
        ri.share(1.3, 0.01, 0.02)


def test_a_calcium_and_aluminium_rich_star_makes_more_inclusion_material_for_the_same_enrichment():
    rich = _host(ca=0.08, al=0.09)
    plain_parts, _ = ri.inclusions(HOST)
    rich_parts, _ = ri.inclusions(rich)
    assert rich_parts != plain_parts


def test_the_belts_dry_material_gives_k_and_l_their_own_grains():
    dry = dry_oxidation.belt_dry(1000.0, 2.7, 2.7, 0.0, None)
    taxon_grains = dry.taxon_grains()
    assert set(taxon_grains) >= {"K", "L", "S", "C", "B", "P", "D"}
    assert taxon_grains["K"] != taxon_grains["S"]
    assert taxon_grains["L"]["melilite"] > taxon_grains["K"]["melilite"] > 0.0
    assert "melilite" not in taxon_grains["S"]


def test_a_derived_k_and_l_leave_out_the_aluminium_accessories_the_inclusions_make():
    assert "Al" in accessory_minerals.derived_leave_out("K")
    assert "Al" in accessory_minerals.derived_leave_out("L")
    assert "Al" not in accessory_minerals.derived_leave_out("S")
