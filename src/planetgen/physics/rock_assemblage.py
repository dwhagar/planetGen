# planetgen/physics/rock_assemblage.py

"""
The mineral assemblage of a rock from its own oxides (GEN.474, part 2; docs/design/composition/surface-composition.md, "Rock types from the oxides")
=======================================================================================================================================================

`rock_types` gives a melt of a body's mantle its ground type; the assemblage of that ground (the minerals the surface rows and the albedo read) is still a fixed recipe per type
(`surface_composition.GROUND_TYPES`, the Earth's and the Moon's crusts of [R2024: Table 2]). This module is what replaces the recipe: the assemblage of a rock is the **CIPW norm of its
oxides** (`rock_types.cipw_norm`), each normative mineral on the row of the materials table that has its name, as a share of the norm's mass.

* Albite, anorthite, orthoclase, nepheline, leucite, quartz, corundum, diopside, wollastonite, olivine, periclase, magnetite, hematite, ilmenite, chromite, rutile and apatite
  are rows of the materials table of the same names.
* The norm's hypersthene is the orthopyroxene `(Mg, Fe)SiO3`: it is split into `enstatite` and `ferrosilite` by the iron of the divalent pool (`rock_types.divalent_pool`).
* The two metasilicates (the alkali the alumina cannot take, GEN.1362) and eskolaite have no row; their share is returned as `unmapped` and the rest is scaled to 1.

Nothing in it is a number measured on a rock: the shares follow from the oxides by mass balance. The limits are those of the norm and of the staged melt (`rock_types`): an ideal
mineral set, not the minerals a rock crystallises, and a melt that is a stage mix and not a phase-equilibrium liquid (the melt of a tenth of a mantle comes out as plagioclase and
diopside with no orthopyroxene). Mica, amphibole and every hydrous mineral are outside the norm (the biotite of the `felsic` and `intermediate` recipes is not reached). The surface draw reads it for the volcanic crust (the norm of the melt of the stored mantle) and for the primary crusts of a magma ocean (`plagioclase_cumulate` floats, `mafic_cumulate` sinks and overturns); only the felsic and
oxidized grounds are still recipes (`surface_composition.GROUND_TYPES`).

Use:

    shares, unmapped = rock_assemblage.assemblage(oxides)      # {materials row: share of the norm's mass}, the share the rows could not take
"""

from planetgen.physics import elements, rock_types
from planetgen.util.checks import finite_domain

DIRECT_ROWS = ("quartz", "orthoclase", "albite", "anorthite", "nepheline", "leucite", "corundum", "diopside", "wollastonite", "olivine", "periclase",
               "magnetite", "hematite", "ilmenite", "chromite", "rutile", "apatite")
"""tuple: The normative minerals whose names are rows of the materials table."""

PYROXENE_ROWS = ("enstatite", "ferrosilite")
"""tuple: The rows of the orthopyroxene of the norm (`hypersthene`), magnesian and ferrous ends."""


def magnesian_mass_share(oxides):
    """
    The share of the mass of a norm's orthopyroxene that is the magnesian end-member: the pool's magnesium as `MgSiO3` against all of the pool (iron, manganese and nickel
    as their metasilicates), by the formula mass of each. 1 for a rock with no iron in the pool, and for a rock with no pool.
    """
    pool = rock_types.divalent_pool(oxides)
    silica = elements.molar_mass("SiO2")
    masses = {oxide: share * (elements.molar_mass(oxide) + silica) for oxide, share in pool.items()}
    total = sum(masses.values())
    return masses.get("MgO", 0.0) / total if total > 0.0 else 1.0


@finite_domain()
def assemblage(oxides):
    """
    The mineral assemblage of a rock of these oxides: `({row of the materials table: share of the norm's mass}, unmapped)`, the shares adding to 1 and `unmapped` the share of the norm's
    mass that has no row (the metasilicates and eskolaite), 0 to 1. Raises `ValueError` where the norm refuses the oxides (`rock_types.cipw_norm`).
    """
    norm = rock_types.cipw_norm(oxides)
    total = sum(norm.values())
    if total <= 0.0:
        raise ValueError("a rock with no norm has no assemblage")
    shares = {}
    for name, mass in norm.items():
        if name in DIRECT_ROWS:
            shares[name] = shares.get(name, 0.0) + mass
        elif name == "hypersthene":
            magnesian = magnesian_mass_share(oxides)
            shares["enstatite"] = shares.get("enstatite", 0.0) + mass * magnesian
            shares["ferrosilite"] = shares.get("ferrosilite", 0.0) + mass * (1.0 - magnesian)
    mapped = sum(shares.values())
    if mapped <= 0.0:
        raise ValueError("no mineral of the norm has a row")
    return {name: value / mapped for name, value in shares.items() if value > 0.0}, max(1.0 - mapped / total, 0.0)


def plagioclase_cumulate(oxides):
    """
    The assemblage of the primary flotation crust of a magma ocean of this rock: the plagioclase of its norm (albite and anorthite) alone, as shares adding to 1. The plagioclase crystallises
    in the ocean and floats, every grain of it, with no melt trapped among the crystals (an ideal separation: Hu's lunar anorthosite holds 3 percent diopside, stand-in 6.45 AS1). A rock with no
    plagioclase in its norm (no alumina) has no flotation crust to make; its assemblage is the whole norm's.
    """
    shares, _unmapped = assemblage(oxides)
    plagioclase = {name: shares[name] for name in rock_types.PLAGIOCLASE if name in shares}
    total = sum(plagioclase.values())
    return {name: value / total for name, value in plagioclase.items()} if total > 0.0 else shares


def mafic_cumulate(oxides):
    """
    The assemblage of the primary crust a magma ocean's overturn brings up: the norm of the rock less the plagioclase that floated away (`plagioclase_cumulate`), as shares adding to 1. The
    dense cumulates, olivine and the pyroxenes, sink, overturn and surface; the same ideal separation as the flotation crust (stand-in 6.45 AS1). A norm that is all plagioclase is returned whole.
    """
    shares, _unmapped = assemblage(oxides)
    rest = {name: value for name, value in shares.items() if name not in rock_types.PLAGIOCLASE}
    total = sum(rest.values())
    return {name: value / total for name, value in rest.items()} if total > 0.0 else shares


HAPLOGRANITE_QUARTZ = 0.35
"""float: The mass share of quartz in the minimum of the quartz-albite-orthoclase system, where every fractionation of a silicate liquid ends (the haplogranite minimum, about 35 percent quartz
at the crustal pressures of 0.1 to 0.5 GPa; [R5383], the shift with water activity and pressure [R5384], both second-hand). The rest of the liquid is alkali feldspar.
[Stand-in 6.45 HG1, tier T3, tweak L0.]"""

ALKALI_BULK_D = {"Na2O": 0.4, "K2O": 0.0}
"""dict: The bulk solid-liquid partition coefficient of each alkali oxide over the course of the fractionation of a basalt to a granitic liquid: potassium is incompatible in every phase
that crystallises (0), sodium is held in part by the plagioclase and pyroxene (0.4). The only numbers between the body's alkalis and its felsic liquid's albite to orthoclase ratio, and the line
of descent they stand for needs the liquidus phase equilibria of the whole system, which are not here. [Stand-in 6.45 HG2, tier T7, tweak L3.]"""


@finite_domain()
def haplogranite(oxides):
    """
    The assemblage of the felsic ground a body's own rock makes: `{quartz, albite, orthoclase: share of the mass}` adding to 1, and the liquid fraction `F` of the rock that fractionation left (GEN.1900).

    Every fractionation of a silicate liquid ends at the quartz-albite-orthoclase minimum (`HAPLOGRANITE_QUARTZ` of quartz, the rest alkali feldspar), so the felsic liquid is that minimum. The
    alkalis fix how much of the rock is left: the sodium and potassium of the rock concentrate in the liquid by the Rayleigh law `C / C0 = F ** (D - 1)` (`ALKALI_BULK_D`), and F is the liquid
    fraction at which they fill the feldspar share of the minimum. The albite to orthoclase ratio is then the body's own Na2O to K2O, enriched in potassium as the fractionation goes
    on, so a rock with more potassium makes a more potassic granite. A rock with no alkalis has no feldspar to make and its felsic ground is quartz alone. Calcium is not carried (the calcic
    plagioclase and the mafic minerals of a real granitoid stay in the cumulate and the residue; the line of descent that places them needs the phase equilibria).
    """
    total = sum(oxides.values())
    na2o, k2o = 100.0 * oxides.get("Na2O", 0.0) / total, 100.0 * oxides.get("K2O", 0.0) / total
    to_albite = rock_types._mass("albite", {}) / elements.molar_mass("Na2O") / 1000.0
    to_orthoclase = rock_types._mass("orthoclase", {}) / elements.molar_mass("K2O") / 1000.0
    feldspar = 100.0 * (1.0 - HAPLOGRANITE_QUARTZ)

    def albite_orthoclase(fraction):
        return (na2o * fraction ** (ALKALI_BULK_D["Na2O"] - 1.0) * to_albite, k2o * fraction ** (ALKALI_BULK_D["K2O"] - 1.0) * to_orthoclase)

    if na2o + k2o <= 0.0:
        return {"quartz": 1.0}, 0.0
    low, high = 1.0e-9, 1.0
    if sum(albite_orthoclase(high)) >= feldspar:
        fraction = 1.0
    else:
        for _step in range(200):
            fraction = (low * high) ** 0.5
            low, high = (fraction, high) if sum(albite_orthoclase(fraction)) >= feldspar else (low, fraction)
        fraction = (low * high) ** 0.5
    albite, orthoclase = albite_orthoclase(fraction)
    scale = min(1.0, feldspar / (albite + orthoclase))
    albite, orthoclase = albite * scale / 100.0, orthoclase * scale / 100.0
    shares = {"quartz": 1.0 - albite - orthoclase, "albite": albite, "orthoclase": orthoclase}
    return {name: value for name, value in shares.items() if value > 0.0}, fraction


OXIDISED_LAYER_KG_M2 = 3000.0
"""float: The mass per area of the layer of crust that the air's free oxygen oxidizes, kg/m2: a metre of rock at 3000 kg/m3 (the regolith the surface draw colours). The oxygen of the air above it, its column
mass `p / g`, oxidizes the iron of that layer until it is spent. [Stand-in 6.45 OX1, tier T7, tweak L3.]"""

O2_PER_FEO = 0.25 * elements.molar_mass("O2") / elements.molar_mass("FeO")
"""float: The mass of oxygen that turns a mass of FeO into hematite, `2 FeO + 1/2 O2 -> Fe2O3` (a quarter mole of O2 per mole of FeO), kg per kg."""


@finite_domain()
def oxidation_fraction(oxides, o2_column_kg_m2):
    """
    The share of the iron of a rock's layer (`OXIDISED_LAYER_KG_M2`) that an oxygen column `o2_column_kg_m2` (kg/m2, the partial pressure over the gravity) can turn to ferric iron: the column over the oxygen the
    layer's iron asks for (`O2_PER_FEO`), at most 1; 0 for a rock with no iron (GEN.1901).
    """
    total = sum(oxides.values())
    demand = OXIDISED_LAYER_KG_M2 * oxides.get("FeO", 0.0) / total * O2_PER_FEO
    return min(1.0, max(o2_column_kg_m2, 0.0) / demand) if demand > 0.0 else 0.0


@finite_domain()
def oxidized(oxides, o2_column_kg_m2):
    """
    The assemblage of the ground the air's oxygen makes of a rock (GEN.1901): the oxides with `oxidation_fraction` of their FeO turned to Fe2O3 by mass balance (`2 FeO + 1/2 O2 -> Fe2O3`), as the
    norm (`assemblage`): hematite and magnetite where the ferric iron is, the silicates of the iron that is left. Returns the shares, adding to 1. The norm is an ideal mineral set: nanophase hematite
    and the clays of a weathered crust are not in it.
    """
    fraction = oxidation_fraction(oxides, o2_column_kg_m2)
    moved = oxides.get("FeO", 0.0) * fraction
    ferric = moved * (rock_types._MASS["Fe2O3"] / (2.0 * rock_types._MASS["FeO"]))
    rock = dict(oxides)
    rock["FeO"] = oxides.get("FeO", 0.0) - moved
    rock["Fe2O3"] = oxides.get("Fe2O3", 0.0) + ferric
    return assemblage(rock)[0]
