# tests/test_giant_composition.py

"""GEN.2218 to GEN.2221: a giant's class by its composition, one heavy-element share and one line (the pure module `giant_composition`)."""

import pytest

from planetgen.physics import bulk_composition, giant_composition, giant_draw, giant_interior, planet_type


def _bulk(metal=0.0, rock=0.0, water=0.0, ice=0.0, envelope=0.0, envelope_z=0.0):
    return bulk_composition.BulkFractions(metal=metal, rock=rock, water=water, ice=ice, envelope=envelope, envelope_z=envelope_z)


def test_the_line_is_the_one_the_code_already_held():
    assert giant_composition.HEAVY_LINE == pytest.approx(1.0 - giant_interior.ICE_GIANT_ENVELOPE_LIMIT)
    assert giant_composition.HEAVY_LINE == pytest.approx(1.0 - planet_type.GAS_MIN_ENVELOPE)


def test_heavy_elements_are_the_core_the_ices_and_the_envelopes_own():
    bulk = _bulk(metal=0.1, rock=0.2, water=0.1, ice=0.05, envelope=0.55, envelope_z=0.2)
    assert giant_composition.heavy_element_fraction(bulk) == pytest.approx(0.1 + 0.2 + 0.1 + 0.05 + 0.55 * 0.2)


def test_an_envelope_with_no_z_adds_no_heavy_elements():
    assert giant_composition.heavy_element_fraction(_bulk(rock=0.1, envelope=0.9, envelope_z=None)) == pytest.approx(0.1)


@pytest.mark.parametrize("share,regime", [(0.1, "gas"), (0.49, "gas"), (0.5, "ice"), (0.9, "ice")])
def test_the_regime_is_read_from_the_heavy_element_share(share, regime):
    assert giant_composition.regime_of_share(share) == regime


def test_an_ice_giant_has_no_metallic_layer_and_a_gas_giant_may():
    assert not giant_composition.metallic_layer_allowed(giant_composition.ICE)
    assert giant_composition.metallic_layer_allowed(giant_composition.GAS)


def test_the_ice_share_separates_neptune_from_a_mega_earth():
    neptune = _bulk(metal=0.05, rock=0.2, water=0.35, ice=0.15, envelope=0.25, envelope_z=0.1)
    mega_earth = _bulk(metal=0.3, rock=0.6, water=0.01, envelope=0.09, envelope_z=0.1)
    assert giant_composition.ice_share_of_heavy(neptune) > giant_composition.ROCKY_ICE_SHARE
    assert giant_composition.ice_share_of_heavy(mega_earth) < giant_composition.ROCKY_ICE_SHARE


def test_a_body_with_no_heavy_elements_has_no_ice_share():
    assert giant_composition.ice_share_of_heavy(_bulk(envelope=1.0)) is None


def test_eighty_times_the_suns_z_is_the_conversion_the_design_works():
    assert giant_composition.envelope_z_of(80.0, 0.019) == pytest.approx(0.607, abs=0.002)


def test_no_enrichment_is_no_heavy_elements_and_a_great_one_nearly_all():
    assert giant_composition.envelope_z_of(0.0, 0.019) == 0.0
    assert giant_composition.envelope_z_of(1e6, 0.019) > 0.99


def test_enrichment_raises_the_mass_fraction_monotonically():
    shares = [giant_composition.envelope_z_of(e, 0.019) for e in (1.0, 3.0, 10.0, 20.0, 100.0)]
    assert shares == sorted(shares) and len(set(shares)) == len(shares)


def test_jupiter_and_saturn_land_in_the_gas_range_and_uranus_in_the_ice_one():
    low, high = giant_composition.ENRICHMENT[giant_composition.GAS]
    assert low <= 4.0 and 9.0 <= high
    low, high = giant_composition.ENRICHMENT[giant_composition.ICE]
    assert low <= 80.0 <= high


def test_the_draw_reads_its_heavy_share_from_the_module():
    assert giant_draw.ICE == giant_composition.ICE and giant_draw.GAS == giant_composition.GAS


def test_the_class_rows_carry_the_same_lines_as_the_module():
    import json
    from planetgen.physics import class_fit
    rows = {cls.letter: cls for cls in class_fit.CLASSES if cls.kind == "g"}
    edge = lambda cls, quantity, key: next(c[key] for c in cls.when if c["quantity"] == quantity and key in c)
    assert edge(rows["J"], "heavy_element_fraction", "lt") == giant_composition.HEAVY_LINE
    assert edge(rows["I"], "heavy_element_fraction", "min") == edge(rows["T"], "heavy_element_fraction", "min") == giant_composition.HEAVY_LINE
    assert edge(rows["I"], "ice_share_of_heavy", "min") == edge(rows["T"], "ice_share_of_heavy", "lt") == giant_composition.ROCKY_ICE_SHARE
    assert not any(c["quantity"] == "mass_earth" for letter in "TIJ" for c in rows[letter].when)


@pytest.mark.parametrize("fractions,letter", [
    (dict(metal=0.05, rock=0.2, water=0.35, ice=0.15, envelope=0.25, envelope_z=0.1), "I"),
    (dict(metal=0.3, rock=0.6, water=0.01, ice=0.0, envelope=0.09, envelope_z=0.1), "T"),
    (dict(metal=0.02, rock=0.03, water=0.02, ice=0.0, envelope=0.93, envelope_z=0.05), "J"),
])
def test_a_giant_is_named_by_its_composition_whatever_its_mass(fractions, letter):
    from planetgen.physics import planet_classes
    for mass_earth in (6.0, 25.0, 60.0, 300.0):
        values = {"body_type": "g", "mass_kg": mass_earth * 5.972e24, "atmospheric_pressure_pa": 0.0, "gravity_g": 1.0, "surface_temperature_k": 100.0,
                  "metal_mass_fraction": fractions["metal"], "rock_mass_fraction": fractions["rock"], "water_mass_fraction": fractions["water"],
                  "ice_mass_fraction": fractions["ice"], "envelope_mass_fraction": fractions["envelope"], "envelope_z_fraction": fractions["envelope_z"]}
        assert planet_classes.classify(values) == letter

@pytest.mark.parametrize("enrichment,star_z", [(-1.0, 0.019), (float("nan"), 0.019), (10.0, 1.5), (10.0, -0.1), (10.0, float("nan"))])
def test_an_extreme_input_to_the_envelope_conversion_raises(enrichment, star_z):
    with pytest.raises(ValueError):
        giant_composition.envelope_z_of(enrichment, star_z)


def test_a_star_of_all_heavy_elements_makes_an_all_heavy_envelope():
    assert giant_composition.envelope_z_of(10.0, 1.0) == 1.0
