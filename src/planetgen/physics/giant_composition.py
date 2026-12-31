# planetgen/physics/giant_composition.py

"""
What a giant is made of, and the class that follows (GEN.2218 to GEN.2221; docs/design/composition/giant-classes-by-composition.md)
=================================================================================================================================

A giant's class is named by its composition, not its mass. One number does it, the **heavy-element share** `Z_p` of the whole body (every
element heavier than helium, core and envelope, over the whole mass; `heavy_element_fraction`):

* at `HEAVY_LINE` or more (hydrogen and helium at most half the mass) the body is an **ice giant** (class I, or the rocky giant T where its
  heavy elements hold few ices, `ice_share_of_heavy`): a rock and ice core under a thin, molecular envelope with no metallic hydrogen
  (`metallic_layer_allowed`, GCL4);
* under it, a **gas giant** (class J): mostly hydrogen and helium over a layer of metallic hydrogen.

The line is the one the code already held in three places (`giant_interior.ICE_GIANT_ENVELOPE_LIMIT`, `planet_type.GAS_MIN_ENVELOPE` and
`bulk_structure.GIANT_ENVELOPE_FRACTION`); here it is read from the first, so there is one constant, not a fourth. It sits in the gap the
Solar System leaves between Saturn (heavy elements about 0.2 to 0.3 of the mass) and Uranus (about 0.8 to 0.9).

The envelope's heavy elements are given by the template of the regime (`ENRICHMENT`): a multiple of the star's own, as the measured
carbon-to-hydrogen of Jupiter and Saturn (3 to 10 times protosolar) and of Uranus and Neptune (about 80). `envelope_z_of` turns that
multiple into the envelope's heavy-element mass fraction (a computed conversion, not a tuned one).

Pure: no draw and no database. The class rows read `heavy_element_fraction` and `ice_share_of_heavy` through `class_domains`.
"""

from planetgen.physics import giant_interior

ICE, GAS = "ice", "gas"
"""str: The two regimes of a giant: an ice giant (heavy elements at `HEAVY_LINE` or more of the mass) and a gas giant."""

HEAVY_LINE = 1.0 - giant_interior.ICE_GIANT_ENVELOPE_LIMIT
"""float: STAND-IN GCL1 (T6, L0): the heavy-element share of the whole body at which a giant turns from a gas giant (class J) to an ice giant (class I
or T): hydrogen and helium over half the mass is J. The same line as `giant_interior.ICE_GIANT_ENVELOPE_LIMIT`, `planet_type.GAS_MIN_ENVELOPE`
(registry row PT2) and `bulk_structure.GIANT_ENVELOPE_FRACTION`."""

ROCKY_ICE_SHARE = 0.1
"""float: STAND-IN GCL6 (T6, L3: set from the census, GEN.2223): a giant whose ices (water and the other ices) are under this share of its
heavy-element mass is a rocky giant (class T), a mega-Earth or a hot Neptune that formed inside the snow line; at or over it the giant is an ice giant
(class I). Uranus and Neptune hold about a half."""

ENRICHMENT = {GAS: (3.0, 10.0), ICE: (20.0, 100.0)}
"""dict: STAND-INS GCL2 and GCL3 (L1): the heavy elements of an envelope as a multiple of the star's own, log-uniform, by regime. A gas giant
3 to 10 (Jupiter 4.0 +- 1.0 and Saturn 9.0 +- 0.3 in carbon over hydrogen against the Sun, Galileo probe and Cassini, READ in the design's section 3); an ice
giant 20 to 100 (Uranus and Neptune 80 +- 20 in carbon, READ; the lower end kept at the old stand-in's 20 for a lighter hot Neptune: the widest range wins)."""


def heavy_share(metal, rock, water, ice, envelope, envelope_z):
    """The heavy-element share `Z_p` of a body's whole mass from its stored fractions: the metal, rock, water and ice and the envelope's own heavy
    elements (`envelope_z`, a share of the envelope; `None` for none). Between 0 and 1."""
    return metal + rock + water + ice + envelope * (envelope_z or 0.0)


def ice_share(metal, rock, water, ice, envelope, envelope_z):
    """
    The share of a body's heavy-element mass that is ice: its water and its other ices over `heavy_share`. The envelope's own heavy elements are in the
    denominator only: they are the gases of the air, set by the envelope's template (`ENRICHMENT`), not ices of the interior.

    Returns:
        float or None: Between 0 and 1; `None` for a body with no heavy elements stored.
    """
    heavy = heavy_share(metal, rock, water, ice, envelope, envelope_z)
    return None if heavy <= 0.0 else (water + ice) / heavy


def heavy_element_fraction(bulk):
    """The heavy-element share `Z_p` of a giant's whole mass (`heavy_share`) from its stored composition `bulk` (a `BulkFractions`)."""
    return heavy_share(bulk.metal, bulk.rock, bulk.water, bulk.ice, bulk.envelope, bulk.envelope_z)


def ice_share_of_heavy(bulk):
    """The share of a giant's heavy-element mass that is ice (`ice_share`) from its stored composition `bulk`; `None` with no heavy elements."""
    return ice_share(bulk.metal, bulk.rock, bulk.water, bulk.ice, bulk.envelope, bulk.envelope_z)


def regime_of_share(heavy_share):
    """`ICE` for a body whose heavy elements are `HEAVY_LINE` or more of its mass, else `GAS`."""
    return ICE if heavy_share >= HEAVY_LINE else GAS


def metallic_layer_allowed(regime):
    """
    Whether a giant of the regime may have a layer of metallic hydrogen (GCL4, T7, L0): a gas giant must, an ice giant never does. An ice giant's
    hydrogen is too little and too mixed with ices to reach the pressure (a shell estimate puts Neptune's envelope base near 25 GPa, under the
    40 GPa where the metallization range of `giant_interior.METALLIZATION_PRESSURE_RANGE_GPA` begins).
    """
    return regime == GAS


def envelope_z_of(enrichment, star_z):
    """
    The heavy-element mass fraction of an envelope enriched `enrichment` times the star's own.

    The ratio of heavy elements to hydrogen and helium is `enrichment` times the star's, `star_z / (1 - star_z)`; the envelope's heavy-element share is that ratio over
    one plus itself. At 80 times a Sun-like Z of 0.019 this is 0.61, above `giant_draw.MAX_ENVELOPE_Z`, which the draw applies.

    Args:
        enrichment (float): A multiple of the star's heavy-element share.
        star_z (float): The star's heavy-element mass fraction, under 1.

    Returns:
        float: Between 0 and 1.

    Raises:
        ValueError: A star Z outside [0, 1] or a negative or NaN enrichment (an extreme input is refused, never clamped).
    """
    if not 0.0 <= star_z <= 1.0 or not enrichment >= 0.0:
        raise ValueError(f"an envelope needs a star Z in [0, 1] and an enrichment of 0 or more, got Z {star_z} and {enrichment} times")
    if star_z == 1.0:
        return 1.0       # a compact remnant's disk is all heavy elements (`bulk_draw.REMNANT_DISK_RATIOS`): whatever the enrichment, so is the envelope
    ratio = enrichment * star_z / (1.0 - star_z)
    return ratio / (1.0 + ratio)
