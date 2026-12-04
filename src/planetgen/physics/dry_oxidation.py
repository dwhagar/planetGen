# planetgen/physics/dry_oxidation.py

"""
How oxidized the dry material of a belt formed, from the dust it condensed in, so the ordinary and the enstatite taxa are outputs and not a fixed split (GEN.475,
slice 1; also the TK6 part of GEN.473; docs/design/composition/small-bodies-composition.md section 15).

The undifferentiated dry bodies of a belt were once 85 percent S, 10 percent K, 5 percent L and none E, a table of analogues (stand-in TK6, tier T9, tweak L4: retired, GEN.1992 slice b). The
meteorites say the two are one family at two oxidation states: the ordinary chondrites hold their iron in the olivine (fayalite 19 to 31 mol percent) and little as metal,
the enstatite chondrites hold almost none (0.4 mol percent) and 10 volume percent metal. What sets the state is the oxygen the grains condensed with, and Ebel and Grossman
[R5386] worked it out for a gas of solar composition with dust added: the more the dust is enriched over solar (`E`), the higher the oxygen fugacity and the more iron the
condensing olivine holds. This module is that law and what follows from it:

1. **`fayalite_fraction(E)`** is the law: the olivine's fayalite mole fraction at the end of direct condensation, 0.019 at `E` 100, 0.088 at 500 and 0.164 at 1000
   (log of the oxygen fugacity -3.1, -1.7 and -1.2 over the iron-wustite buffer), a power law through the three. Fedkin and Grossman [R5387] agree in kind and say an
   enrichment of several hundred is a plume or a transient, so `E` is the oxidation of the place the grains formed, not a nebula average.
2. **`draw_enrichment()`** draws the belt's `E` (log-uniform over `ENRICHMENT_RANGE`); a belt shares one, as the bodies of a family formed in one place.
3. **`oxidation(E, host)`** gives the belt's oxidation: the fayalite, the metal that is left of the star's iron once the olivine and pyroxene have taken their share
   (`bulk_draw.dry_partition`, the planets' own mass balance), and the nearest chondrite group (`meteorite_groups.nearest_group`). A belt whose group is an enstatite one is
   `reduced`: its undifferentiated dry bodies are taxon E, not S (`taxon_kernel.kernel`). A star with C/O of 0.8 or more makes carbide rock (`bulk_draw.ROCK_KIND_TABLE`,
   [R0455]), which holds no FeO: its belt is reduced whatever the draw.

4. **`grains(oxidation, host, cut_k)`** (slice 2) is what the belt's undifferentiated dry bodies are made of, from the belt's own bulk and not the ordinary or aubrite analogue's table: the rock is
   the CIPW norm of the oxides of the star's Mg, Si, Ca, Al, Na and the rest at that fayalite (`rock_assemblage.assemblage`, GEN.474), the metal is the iron the olivine and pyroxene did not take
   (kamacite and taenite by its nickel) and the troilite is the sulfur the zone keeps (`volatile_depletion`: the cut of the zone, `cut_k`).

Limits. The paper was read in part (the abstract and the section of the three cases above); the solar-gas end (`E` of 1 to 10) is not in what was read, so the reduced end
rests on the enstatite chondrites' 0.4 mol percent. The minor oxides of the rock are left out of the iron balance (`rock_feo` is found from the Mg, Si, Ca and Al oxides alone,
a few percent too high in FeO). Metal here is iron-nickel metal and the troilite takes the iron of the sulfur `volatile_depletion` keeps at the zone's cut, which is about twice the ordinary chondrites' (0.6 against 0.3 of the Sun's at 2.7 AU). The norm shares one iron fraction between its olivine and pyroxene; a carbon-rich star's belt keeps the analogue's grains. 

The belt's dry material (`Dry`, from `belt_dry`) is what the belt's own makeup records and everything after it reads: the members (`belt_member`), the belt page and what is captured from the belt
(`captured_composition`). A body caught from a zone that is no stored belt draws its own enrichment (`enrichment_at`, registry DO5). The hydrated, primitive and carbonaceous dry taxa are made from the same grains (`aqueous_alteration`, `cai_zone`, GEN.475 and GEN.1992); the fields still keep the analogue tables.
"""

import dataclasses
import math

from planetgen import tuning
from planetgen.physics import cai_zone, compaction, elements, meteorite_groups, volatile_depletion
from planetgen.util import draw
from planetgen.util.checks import finite_domain

REFERENCE_ENRICHMENT = 100.0
"""float: The dust enrichment over solar at which `FAYALITE_AT_REFERENCE` is read (the first of the paper's three cases). [Stand-in 6.342 DO1, tier T2, tweak L0.]"""

FAYALITE_AT_REFERENCE = 0.019
"""float: The mole fraction of fayalite in the olivine at the end of direct condensation at `REFERENCE_ENRICHMENT`, 0.019 ([R5386]; 0.088 at 500 and 0.164 at 1000). [Stand-in 6.342 DO1, tier T2, tweak L0.]"""

FAYALITE_EXPONENT = 0.93
"""float: The exponent of the power law through the paper's three cases (0.95 between 100 and 500, 0.90 between 500 and 1000). [Stand-in 6.342 DO1, tier T2, tweak L0 for 100 to 1000, L1 beyond.]"""

ENRICHMENT_RANGE = (580.0, 2000.0)
"""tuple: The range a belt's dust enrichment is drawn from, log-uniform: the oxidation of the places the dry bodies formed. Fayalite 9.7 to 31 mol percent (the ordinary chondrites' H 19, L 25 and LL 31, and a thin tail at the enstatite end); the lower end is where the enstatite chondrites are 2 or 3 percent of the dry belts, their share of the meteorite falls against the
ordinary chondrites' 80 (recalled, falls of the collections). Open: no source gives the spread of the oxidation of the places that made dry bodies. [Stand-in 6.342 DO2, tier T9, tweak L2.]"""

DRY_MATRIX_VOL_PERCENT = 10.5
"""float: The matrix volume percent a dry body is placed at on the group map, the middle of the enstatite chondrites' 8.5 and the ordinary chondrites' 12.5 ([R4658: Table 1]), so the
matrix axis does not choose between them. [Stand-in 6.342 DO3, tier T9, tweak L1.]"""

REDUCED_GROUPS = ("EH", "EL")
"""tuple: The groups of the map that make a belt reduced: its undifferentiated dry bodies are taxon E (the enstatite chondrites and the aubrites made of them)."""

REFERENCE_C_OVER_O = 0.55
"""float: The carbon over oxygen of the reference disk a belt with no host star is read at (the Sun's, 0.55). [Stand-in 6.342 DO3, tier T9, tweak L1.]"""

SOLAR_SULFUR_OVER_SILICON = 10.0 ** (tuning.STELLAR_SOLAR_LOG_EPS["S"] - tuning.STELLAR_SOLAR_LOG_EPS["Si"])
"""float: The sulfur atoms per silicon atom of the Sun's reference mix (0.41, `tuning.STELLAR_SOLAR_LOG_EPS`), which a belt's iron meets as troilite whatever the star's own sulfur: the star has no sulfur ratio of its own in
`bulk_draw.HostRatios`, so its sulfur is taken in the Sun's proportion to its silicon. [Stand-in 6.342 DO3, tier T9, tweak L1.]"""


KAMACITE_NICKEL = 0.06
"""float: The nickel mass fraction of kamacite (5 to 7 percent in the metal of the ordinary chondrites, recalled). [Stand-in 6.342 DO4, tier T5, tweak L0.]"""

TAENITE_NICKEL = 0.35
"""float: The nickel mass fraction of taenite (25 to 50 percent, the middle taken, recalled). [Stand-in 6.342 DO4, tier T5, tweak L0.]"""


def reference_ratios():
    """
    The `bulk_draw.HostRatios` of a belt with no host star: the refractories in the Sun's proportions (as `bulk_draw.REMNANT_DISK_RATIOS` has them) and a silicate disk (C/O `REFERENCE_C_OVER_O`).
    `bulk_draw` is imported here, not at the top: it reaches `small_body_composition`, which calls this module.
    """
    from planetgen.physics import bulk_draw
    return dataclasses.replace(bulk_draw.REMNANT_DISK_RATIOS, c_over_o=REFERENCE_C_OVER_O)



@dataclasses.dataclass(frozen=True)
class Oxidation:
    """
    The oxidation of a belt's dry material (`oxidation`).

    Attributes:
        enrichment (float): The dust enrichment over solar the grains formed in.
        fayalite_mol_percent (float): The olivine's mol percent fayalite (0 for carbide rock).
        metal_vol_percent (float or None): The iron-nickel metal's volume percent of the dry grains (None for carbide rock, which the group map does not read).
        group (str): The nearest chondrite group of the map (`meteorite_groups.NONE` for carbide rock or a body far from every group).
        reduced (bool): Whether the undifferentiated dry bodies are the enstatite taxon E (a reduced group or carbide rock) and not the ordinary taxon S.
    """

    enrichment: float
    fayalite_mol_percent: float
    metal_vol_percent: float | None
    group: str
    reduced: bool


@finite_domain()
def fayalite_fraction(enrichment):
    """The mole fraction of fayalite in the olivine of grains that condensed in dust enriched `enrichment` times over solar: `0.019 (E / 100)^0.93` [R5386], at most 1."""
    if not enrichment > 0.0:
        raise ValueError("the enrichment must be positive")
    return min(FAYALITE_AT_REFERENCE * (enrichment / REFERENCE_ENRICHMENT) ** FAYALITE_EXPONENT, 1.0)


def enrichment_at(u):
    """The dust enrichment a uniform number `u` (0 to 1) picks, log-uniform over `ENRICHMENT_RANGE`."""
    low, high = ENRICHMENT_RANGE
    return math.exp(math.log(low) + u * (math.log(high) - math.log(low)))


def draw_enrichment():
    """A belt's dust enrichment, log-uniform over `ENRICHMENT_RANGE` (one draw)."""
    low, high = ENRICHMENT_RANGE
    return math.exp(draw.uniform(math.log(low), math.log(high)))


def _grams(formula):
    return elements.molar_mass(formula) * 1000.0


def rock_feo(fayalite, ratios):
    """
    FeO as a mass fraction of the rock for olivine and pyroxene of this fayalite mole fraction, per Mg atom: `Fa / (1 - Fa)` FeO for each MgO, over the rock of the Mg, Si, Ca and
    Al oxides (`bulk_draw.dry_partition` takes this and adds the minor oxides itself).
    """
    shell = _grams("MgO") + ratios.si * _grams("SiO2") + ratios.ca * _grams("CaO") + 0.5 * ratios.al * _grams("Al2O3")
    feo = fayalite / (1.0 - fayalite) * _grams("FeO") / shell
    return feo / (1.0 + feo)


@dataclasses.dataclass(frozen=True)
class Masses:
    """
    What a dry body holds per magnesium atom of the star, grams (`dry_masses`).

    Attributes:
        rock_g (float): The silicate rock (the Mg, Si, Ca and Al oxides and the FeO of the fayalite, less the minor oxides).
        metal_g (float): The iron-nickel metal the troilite has not taken.
        troilite_g (float): The iron sulfide, from the sulfur the cut of the zone keeps.
        part (bulk_draw.DryPartition): The partition `dry_partition` gave, which holds the rock's Al2O3, the minor oxides and the metal's nickel.
    """

    rock_g: float
    metal_g: float
    troilite_g: float
    part: object


def _sulfur_per_silicon(cut_k):
    """The sulfur atoms per silicon atom a body formed under the cut `cut_k` K keeps: the Sun's `SOLAR_SULFUR_OVER_SILICON` times the share the volatility law keeps (`volatile_depletion`, sulfur's T50)."""
    return SOLAR_SULFUR_OVER_SILICON * volatile_depletion.retained_fraction(volatile_depletion.t50_k("S"), volatile_depletion.CUT_K if cut_k is None else cut_k)


def dry_masses(fayalite, ratios, cut_k=None):
    """
    The rock, metal and troilite of a dry body whose olivine and pyroxene hold the mole fraction `fayalite` of iron, per Mg atom: the planets' own partition (`bulk_draw.dry_partition`) at the
    FeO that fayalite asks for, less the iron the sulfur takes as troilite. `cut_k` is the cut of the zone (`volatile_depletion.cut_temperature_k`; None is the Earth's).
    """
    from planetgen.physics import bulk_draw         # here, not at the top (see `reference_ratios`)
    feo = rock_feo(fayalite, ratios)
    part = bulk_draw.dry_partition(ratios, feo, 0.0, False)
    shell = _grams("MgO") + ratios.si * _grams("SiO2") + ratios.ca * _grams("CaO") + 0.5 * ratios.al * _grams("Al2O3")
    rock_g = shell / (1.0 - feo)
    metal_g = part.metal / part.rock * rock_g
    troilite_iron_g = min(_sulfur_per_silicon(cut_k) * ratios.si * _grams("Fe"), metal_g)
    return Masses(rock_g, metal_g - troilite_iron_g, troilite_iron_g / _grams("Fe") * _grams("FeS"), part)


def _fayalite_mass_share(fayalite):
    """The mass share of fayalite in an olivine of the mole fraction `fayalite`."""
    return fayalite * _grams("Fe2SiO4") / (fayalite * _grams("Fe2SiO4") + (1.0 - fayalite) * _grams("Mg2SiO4"))


def _metal_vol_percent(masses, fayalite):
    """The kamacite and taenite's volume percent of the dry grains, over the grain densities of metal, troilite and an olivine of this fayalite."""
    fayalite_mass = _fayalite_mass_share(fayalite)
    rock_density = compaction.grain_density_kg_m3({"fayalite": fayalite_mass, "forsterite": 1.0 - fayalite_mass})
    metal = masses.metal_g / compaction.grain_density_kg_m3({"kamacite": 1.0})
    troilite = masses.troilite_g / compaction.grain_density_kg_m3({"troilite": 1.0})
    return 100.0 * metal / (metal + troilite + masses.rock_g / rock_density)


def oxidation(enrichment, host=None, cut_k=None):
    """
    The oxidation of dry material that condensed in dust enriched `enrichment` times over solar round a star with the ratios `host` (`bulk_draw.HostRatios`; None is the reference
    disk of `reference_ratios`), in a zone of the cut `cut_k` K (`volatile_depletion.cut_temperature_k`; None is the Earth's): `Oxidation`.
    """
    from planetgen.physics import bulk_draw         # here, not at the top (see `reference_ratios`)
    ratios = reference_ratios() if host is None else host
    if ratios.c_over_o >= bulk_draw.CARBON_OVER_OXYGEN:
        return Oxidation(enrichment, 0.0, None, meteorite_groups.NONE, True)
    fayalite = fayalite_fraction(enrichment)
    metal = _metal_vol_percent(dry_masses(fayalite, ratios, cut_k), fayalite)
    group, _distance = meteorite_groups.nearest_group(100.0 * fayalite, metal, 0.0, DRY_MATRIX_VOL_PERCENT)
    return Oxidation(enrichment, 100.0 * fayalite, metal, group, group in REDUCED_GROUPS)


def grains(result, host=None, cut_k=None):
    """
    The grains of the belt's undifferentiated dry bodies from its own bulk, `{row of the materials table: mass fraction}` adding to 1, in place of the ordinary or enstatite analogue's table
    (`small_body_composition.TAXON_DATA`): the rock is the CIPW norm of the oxides of the star's Mg, Si, Ca, Al, Na, K and the rest at the fayalite of `result`
    (`rock_assemblage.assemblage`, with the olivine split into forsterite and fayalite by the pool's iron), the metal is kamacite and taenite by its nickel (`bulk_draw.dry_partition`'s
    `core_ni` against `KAMACITE_NICKEL` and `TAENITE_NICKEL`) and the troilite is the sulfur the zone keeps. None for a carbon-rich star (carbide rock has no norm here: the taxon keeps its
    analogue). `host` and `cut_k` are those of `oxidation`.
    """
    if result.metal_vol_percent is None:
        return None
    from planetgen.physics import rock_assemblage, rock_types           # here, not at the top (see `reference_ratios`)
    ratios = reference_ratios() if host is None else host
    fayalite = result.fayalite_mol_percent / 100.0
    masses = dry_masses(fayalite, ratios, cut_k)
    part = masses.part
    oxides = rock_types.rock_oxides(part.rock_feo, part.rock_al2o3, part.rock_mg_si, ratios.ca, part.oxides)
    shares, _unmapped = rock_assemblage.assemblage(oxides)
    pool = rock_types.divalent_pool(oxides)
    iron_moles = pool.get("FeO", 0.0) + pool.get("MnO", 0.0) + pool.get("NiO", 0.0)
    fayalite_share = _fayalite_mass_share(iron_moles)
    parts = {}
    for row, share in shares.items():
        if row == "apatite":                     # the generic row has no grain density; a dry chondrite's phosphate is chlorapatite (and merrillite)
            parts["chlorapatite"] = share
        elif row == "olivine":
            parts["fayalite"] = share * fayalite_share
            parts["forsterite"] = share * (1.0 - fayalite_share)
        else:
            parts[row] = share
    total = masses.rock_g + masses.metal_g + masses.troilite_g
    parts = {row: share * masses.rock_g / total for row, share in parts.items()}
    taenite = min(max((part.core_ni - KAMACITE_NICKEL) / (TAENITE_NICKEL - KAMACITE_NICKEL), 0.0), 1.0)
    parts["kamacite"] = masses.metal_g * (1.0 - taenite) / total
    if taenite > 0.0:
        parts["taenite"] = masses.metal_g * taenite / total
    parts["troilite"] = masses.troilite_g / total
    return {row: value for row, value in parts.items() if value > 0.0}


@dataclasses.dataclass(frozen=True)
class Dry:
    """
    The undifferentiated dry material of one belt, from its dust enrichment (`belt_dry`), and the hydrated bodies made from it.

    Attributes:
        oxidation (Oxidation): Its oxidation: whether its bodies are the ordinary taxon S or the reduced one E (`Oxidation.reduced`).
        grains (dict or None): The grains of those bodies from the belt's own bulk (`grains`), None for a carbon-rich star (the taxon keeps its analogue).
        altered (dict or None): The grains of the taxa the belt's water makes from `grains`, `{"C", "B", "P", "D": grains}`: C and B altered by the water its disk gave the belt and the heat of its aluminium-26, P and D
            with every ice the disk froze (`aqueous_alteration`, GEN.475 slice 3c); None where `grains` is None.
        cai_share (float): The share of the belt's solids that is refractory inclusions, from the zone (`cai_zone.share`, GEN.1992): `grains` has them mixed in.
        dry_taxon (str): The taxon of its undifferentiated dry bodies (`cai_zone.label`): E for a reduced belt, else S, K or L by the inclusion share.
        age_gy (float or None): The age of the star the belt is round, Gy: how long its bodies have had to lose their ice (`ice_retention`); None for a disk with no star of its own (its bodies keep all of it).
    """

    oxidation: Oxidation
    grains: dict | None
    altered: dict | None = None
    cai_share: float = 0.0
    dry_taxon: str = "S"
    age_gy: float | None = None

    def taxon_grains(self):
        """The grains of each taxon this belt's material makes, `{taxon: {row: mass fraction}}`: the undifferentiated dry taxa (S, E, K and L: one grain set, the label is `dry_taxon`) from `grains`, C, B, P and D from `altered`; empty where the star has none (the taxa keep their analogues)."""
        if self.grains is None:
            return {}
        return {taxon: self.grains for taxon in cai_zone.DRY_TAXA} | self.altered


def belt_dry(enrichment, distance_au, snow_line_au, al26_ratio, host=None, giants_au=()):
    """
    The `Dry` of a belt (or of one captured body's source zone) at `distance_au` from a star whose disk has its snow line at `snow_line_au`, its aluminium-26 over aluminium-27 at `al26_ratio` and the ratios `host`
    (`bulk_draw.HostRatios`; None is the reference disk), for the dust enrichment `enrichment`: the zone's cut is the one disk law's (`volatile_depletion.cut_temperature_k`, GEN.1911).
    `giants_au` are the orbits the gap-opening giants of the system had when they opened their gaps (`cai_zone.giants_of`): they set the refractory inclusions the zone holds (`cai_zone.share`, GEN.1992).
    The one path of a belt's making (`small_body_composition.draw_belt`) and of everything that reads the belt later (its members, its page, what is captured from it).
    """
    from planetgen.physics import aqueous_alteration, refractory_inclusions, small_body_composition, taxon_kernel       # here, not at the top (see `reference_ratios`)
    cut_k = volatile_depletion.cut_temperature_k(distance_au, snow_line_au)
    result = oxidation(enrichment, host, cut_k)
    dry = grains(result, host, cut_k)
    if dry is None:
        return Dry(result, None, dry_taxon=cai_zone.label(0.0, result.reduced))
    ratios = reference_ratios() if host is None else host
    cai_share = cai_zone.share(distance_au, snow_line_au, giants_au)
    dry = refractory_inclusions.with_share(dry, cai_share, ratios)
    scale = ratios.c_over_o / reference_ratios().c_over_o
    water = aqueous_alteration.ice_to_rock(ratios.carbon, ratios.oxygen)
    c_degree, b_degree = aqueous_alteration.degrees(al26_ratio, taxon_kernel.HYDRATED_SPLIT["B"], water)
    altered = {}
    for taxon, degree in (("C", c_degree), ("B", b_degree)):
        if degree == 0.0:                       # the isotope never melted the ice: the body of the hydrated family keeps it, as the primitive body does
            altered[taxon] = aqueous_alteration.ice_bearing_grains(dry, aqueous_alteration.PRIMITIVE_K, ratios.carbon, ratios.oxygen)
            continue
        carbon = {row: small_body_composition.TAXON_DATA[taxon].fractions.get(row, 0.0) for row in aqueous_alteration.ORGANIC_ROWS}
        altered[taxon] = aqueous_alteration.altered_grains(dry, degree, carbon, scale)
    for taxon, temperature_k in (("P", aqueous_alteration.PRIMITIVE_K), ("D", aqueous_alteration.ICE_RICH_K)):
        altered[taxon] = aqueous_alteration.ice_bearing_grains(dry, temperature_k, ratios.carbon, ratios.oxygen)
    return Dry(result, dry, altered, cai_share, cai_zone.label(cai_share, result.reduced), ratios.age_gy)
