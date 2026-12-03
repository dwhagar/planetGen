# planetgen/physics/refractory_inclusions.py

"""
The refractory inclusions of the carbonaceous dry taxa K and L, from the belt's own Ca, Al and Ti (GEN.475, slice 3c-iii-a; docs/design/composition/small-bodies-composition.md section 15).

`small_body_composition.TAXON_DATA["K"]` and `["L"]` were the CO and CV analogues' mixes, the same at every star. What sets them apart from the ordinary dry taxon S is that they hold a
share of the first condensates, the calcium-aluminum-rich inclusions, which formed above about 1400 K and were carried out to the zone: the bulk of a CV chondrite holds about 1.35 times the
refractory lithophiles (Ca, Al, Ti) of CI and a CO chondrite about 1.13 times ([R5393: Table 1]). Two steps:

1. **`inclusions(host)`** is what the inclusions are made of, from the star's Ca, Al and Ti per Mg by stoichiometry, in the order of the condensation sequence [R2726]: the titanium and an
   equal amount of calcium make perovskite (CaTiO3), the rest of the calcium and aluminum make melilite (gehlenite, Ca2Al2SiO7), the aluminum left makes spinel (MgAl2O4) and the calcium left (an aluminum-poor star)
   makes diopside (CaMgSi2O6). Hibonite, the first aluminum phase, is the stage melilite and spinel form from and is not a row of the end state. No mass is tuned: the mix is a mass balance.
2. **`share(enrichment, ...)`** is how much of the grains the inclusions are: a body of inclusions and the matrix of the norm of the belt's own rock mixed so that the bulk's aluminum is `enrichment` times
   the matrix's: `x = (E - 1) / (a_inclusions / a_rock - 1)`. About 2.9 percent for CV and 1 percent for CO at the Sun's ratios, against the 3 and 1 percent of CV and CO chondrites ([R5393: Table 1], checks, not inputs).

The inclusions are added to the rock, not taken out of it: the enrichment of the carbonaceous bulk is the point (the dust was sorted, `GEN.1992` takes the law of how much reached each zone).
"""

import math

from planetgen.physics import elements, materials
from planetgen.util.checks import finite_domain

REFRACTORY_ENRICHMENT = {"K": 1.13, "L": 1.35}
"""dict: The bulk refractory-lithophile content of the taxon over CI's: the CO chondrites' 1.13 for K and the CV chondrites' 1.35 for L ([R5393: Table 1], (X/Mg) over CI of the refractory lithophiles: CO 1.13 and 1.11, CV 1.35 and 1.35 in its two compilations).
Given as the taxon's own number until the transport law (GEN.1992) makes it an output. [Stand-in 6.342 DO10, tier T2, tweak L0.]"""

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
def share(enrichment, alumina_in_inclusions, alumina_in_rock):
    """
    The mass share of the grains that is inclusions, for a bulk aluminum `enrichment` times the rock's: `(E - 1) / (a_i / a_r - 1)`; 0 for an enrichment of 1 or less.
    """
    if enrichment <= 1.0:
        return 0.0
    if not alumina_in_rock > 0.0 or alumina_in_inclusions <= alumina_in_rock:
        raise ValueError("the inclusions must be richer in aluminum than the rock")
    return min((enrichment - 1.0) / (alumina_in_inclusions / alumina_in_rock - 1.0), 1.0)


def with_inclusions(taxon, grains, host):
    """
    The grains of taxon K or L: the belt's rock `grains` (the S norm) and the star's refractory inclusions mixed at the share the taxon's enrichment sets. Adds to 1.
    """
    parts, alumina = inclusions(host)
    x = share(REFRACTORY_ENRICHMENT[taxon], alumina, alumina_fraction(grains))
    mixed = {row: (1.0 - x) * fraction for row, fraction in grains.items()}
    for row, fraction in parts.items():
        mixed[row] = mixed.get(row, 0.0) + x * fraction
    return mixed
