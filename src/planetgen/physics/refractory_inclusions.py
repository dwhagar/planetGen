# planetgen/physics/refractory_inclusions.py

"""
The refractory inclusions of a belt's dry rock, from the star's own Ca, Al and Ti (GEN.475 slice 3c-iii-a, GEN.1992 slice b; docs/design/composition/small-bodies-composition.md section 15).

The calcium-aluminum-rich inclusions are the first condensates, formed above about 1400 K in the hot inner disk and carried out into the zone. How many of them a zone holds is the law of `cai_zone`
(`cai_zone.share`, [R5393]); this module is what they are made of and the mix with the rock:

1. **`inclusions(host)`** is what the inclusions are made of, from the star's Ca, Al and Ti per Mg by stoichiometry, in the order of the condensation sequence [R2726]: the titanium and an
   equal amount of calcium make perovskite (CaTiO3), the rest of the calcium and aluminum make melilite (gehlenite, Ca2Al2SiO7), the aluminum left makes spinel (MgAl2O4) and the calcium left (an aluminum-poor star)
   makes diopside (CaMgSi2O6). Hibonite, the first aluminum phase, is the stage melilite and spinel form from and is not a row of the end state. No mass is tuned: the mix is a mass balance.
2. **`with_share(grains, share, host)`** mixes them into the rock's grains at the zone's share, and **`enrichment`** gives the bulk aluminum that mix has over the rock's, which is the check against the carbonaceous
   chondrites' 1.13 (CO) and 1.35 (CV) times CI ([R5393: Table 1]): about 0.8 and 2.2 percent of inclusions give those at the Sun's ratios.

The inclusions are added to the rock, not taken out of it: the enrichment of the carbonaceous bulk is the point (the dust was sorted).
"""

import math

from planetgen.physics import elements, materials
from planetgen.util.checks import finite_domain

OXIDE_ROWS = {"perovskite": "CaTiO3", "melilite": "Ca2Al2SiO7", "spinel": "MgAl2O4", "diopside": "CaMgSi2O6"}
"""dict: The rows of the inclusions and the formula whose mass is used (the materials table's `melilite` is a solid solution with no single formula; the end member is gehlenite)."""


def _moles(host):
    """The moles of each phase per mole of Mg of the star's refractory Ca, Al and Ti."""
    perovskite = min(host.ti, host.ca)
    calcium = host.ca - perovskite
    melilite = min(calcium, host.al) / 2.0
    spinel = (host.al - 2.0 * melilite) / 2.0
    diopside = calcium - 2.0 * melilite
    return {"perovskite": perovskite, "melilite": melilite, "spinel": spinel, "diopside": diopside}


@finite_domain()
def inclusions(host):
    """
    The mass fractions of the refractory inclusions of a star's belt, `{row of the materials table: mass fraction}` adding to 1, and the share of their mass that is aluminum oxide.

    Args:
        host (bulk_draw.HostRatios): The star's atoms per Mg atom (its Ca, Al and Ti).

    Returns:
        tuple: The mass fractions and the aluminum oxide mass fraction.
    """
    moles = _moles(host)
    masses = {row: moles[row] * elements.molar_mass(formula) for row, formula in OXIDE_ROWS.items() if moles[row] > 0.0}
    total = math.fsum(masses.values())
    if not total > 0.0:
        raise ValueError("the star has no calcium or aluminum to make inclusions of")
    alumina = (moles["melilite"] + moles["spinel"]) * elements.molar_mass("Al2O3")
    return {row: mass / total for row, mass in masses.items()}, alumina / total


def alumina_fraction(grains):
    """The mass fraction of aluminum oxide the grains hold (the aluminum of every row with a formula, as Al2O3; melilite at its gehlenite end member)."""
    alumina = elements.molar_mass("Al2O3")
    total = 0.0
    for row, fraction in grains.items():
        formula = OXIDE_ROWS.get(row) or materials.material(row).formula
        if not formula:
            continue
        atoms = elements.parse_formula(formula).get("Al", 0)
        total += fraction * atoms / 2.0 * alumina / elements.molar_mass(formula)
    return total


@finite_domain()
def with_share(grains, share, host):
    """
    The grains of a belt's dry rock (the S norm, `{row: mass fraction}` adding to 1) with the star's refractory inclusions mixed in at `share` of the mass, which the zone's inclusion share gives (`cai_zone.share`,
    GEN.1992). Adds to 1; a share of 0 is the rock itself.
    """
    if not 0.0 <= share < 1.0:
        raise ValueError("the share of inclusions must be from 0 up to but not including 1")
    if share == 0.0:
        return dict(grains)
    parts, _alumina = inclusions(host)
    mixed = {row: (1.0 - share) * fraction for row, fraction in grains.items()}
    for row, fraction in parts.items():
        mixed[row] = mixed.get(row, 0.0) + share * fraction
    return mixed


@finite_domain()
def enrichment(grains, share, host):
    """The bulk aluminum of the rock with `share` of inclusions over the rock's own (`with_share`): the refractory-lithophile enrichment the mix has, to set against the chondrite groups' ([R5393: Table 1], a check)."""
    _parts, alumina = inclusions(host)
    rock = alumina_fraction(grains)
    if not rock > 0.0:
        raise ValueError("the rock holds no aluminum")
    return 1.0 + share * (alumina / rock - 1.0)
