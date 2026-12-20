# planetgen/physics/aqueous_alteration.py

"""
The grains of the taxa that hold the water of the disk (C, B, P and D) from the belt's own dry grains, the disk's masses and the heat of its aluminium-26 (GEN.475 slice 3c, parts i and ii;
docs/design/composition/small-bodies-composition.md section 13).

The taxa C and B were two fixed tables, a CI/CM chondrite's modal mix at every star and every distance. They are now the two ends of one scale, the degree to which a body's rock was altered by
water, read from the belt's own material:

1. **What the rock can hold.** Olivine and pyroxene turn to serpentine and no more: `Mg2SiO4 + MgSiO3 + 2 H2O -> Mg3Si2O5(OH)4` (and the iron end the same), one mole of olivine and one of pyroxene
   for two of water, so the water a body can bind is `2 H2O` per mole of the scarcer of the two (`capacity`; about 0.075 to 0.08 g per g of an ordinary or reduced belt's dry grains, 0.013 for the most
   oxidized). The disk beyond its snow line holds 0.67 g of water per g of rock for the Sun's carbon and oxygen ([R2726: Table 11] with the oxygen the carbon oxides hold taken out, [R3322: Table 1]; `disk_condensation`), so the rock and not the water limits it. The Ca, Al and Na silicates
   (saponite, the smectites) bind a further 0.01 or so and are left out (a limit, below). A metal grain that the water oxidises to magnetite, `3 Fe + 4 H2O -> Fe3O4 + 4 H2`, takes its oxygen
   from the water and gives the hydrogen off: **that hydrogen leaves the solid body** (it is not booked to any volatile of the body, which a belt member does not keep) and the mix is renormalised
   without it.
2. **How far it went.** The heat of the isotope melts the accreted ice only where the body held enough of it: `ice_melting_ratio` is the aluminium-26 ratio at which the heat per kg of rock
   (`taxon_kernel`'s heat law) melts the ice the disk gave it, and `taxon_kernel.melting_ratio` is the one at which the rock itself reaches its solidus. A body accreted at `t` after the isotope formed has the
   ratio decayed by `exp(-t / tau)`, over the same spread of accretion times as the dry family's melting (`taxon_kernel.ACCRETION_SPREAD_MYR`). Its degree of alteration is the share of the way
   from the first to the second ratio, `ln(R / R_ice) / ln(R_melt / R_ice)`, from 0 (the ice is not melted) to 1 (as warm as the rock's solidus allows). The bodies whose ice melted are the altered share
   (`altered_share`); among them the B taxon is the most altered `HYDRATED_SPLIT["B"]` of the hydrated bodies and C is the rest, so a taxon is a label on a part of one scale, and the mean degree
   of each part is what its grains are made at (`degrees`).
3. **What stays.** A body whose ice never melted (degree 0) keeps it, as ice. The serpentine, the magnetite and the water they bind are made from the grains; the water beyond what the rock can bind leaves the body (melted and drained, or frozen and
   lost with the later heat: a hydrated body carries no free ice). The organic carbon and the calcite are the analogue's, scaled by the star's carbon over oxygen against the reference disk's
   (`bulk_draw.HostRatios.c_over_o`); a carbon-poor star gives bodies with less of both.

4. **The bodies that kept their ice (P and D, part ii).** A body that formed at `PRIMITIVE_K` (between the water and ammonia lines) or `ICE_RICH_K` (just under the ammonia line) kept every solid the disk gave it: the belt's dry grains for the rock, the disk's carbon grains
   as organics and each frozen ice in the proportion of `disk_condensation.masses_percent` ([R2726: Table 11], [R3322: Table 1]; the Sun's: 0.34 water and 0.15 organics of the solids). A hydrated-family body whose ice the isotope never melted is the same body as P, so the ice of a body is counted
   once: it either melted (and what the rock could not bind left) or it is still ice here.

Limits. The saponite of the Ca and Al silicates is not made; the rock's Ni stays in the oxidized metal's magnetite (no awaruite); the hydrated bodies that were not warmed enough to alter
(1 minus `altered_share`) are not given the taxon P here: the family shares of `taxon_kernel` are those of the disk temperature; the carbon oxides, methane, nitrogen and the noble gases a cold body may hold are the exosphere's (as `draw_icy_body` says); ammonia hydrate is water ice's row; the share of the carbon and the calcite that is organic is the
analogue's. Where this gives less water than a CI chondrite holds (about 0.17 to 0.19 against 0.08 of the rock's capacity) the gap is reported, not tuned. [Stand-in 6.342 DO6 to DO8.]
"""

import math

from planetgen.physics import disk_condensation, elements, taxon_kernel
from planetgen.util.checks import finite_domain

WATER_G_PER_MOL = 2.0 * elements.element("H").molar_mass * 1.0e3 + elements.element("O").molar_mass * 1.0e3
"""float: The molar mass of water, g/mol."""

MOLAR_MASS_G = {"forsterite": 140.693, "fayalite": 203.777, "enstatite": 100.389, "ferrosilite": 131.931, "serpentine": 277.11}
"""dict: The molar masses of the olivine and pyroxene grains and of serpentine `Mg3Si2O5(OH)4` (the iron end follows the same rule), g/mol."""

OLIVINE = ("forsterite", "fayalite")
PYROXENE = ("enstatite", "ferrosilite")
FUSION_J_PER_KG = 3.34e5
"""float: The latent heat of fusion of water ice, J/kg (textbook). [Stand-in 6.342 DO6, tier T1, tweak L0.]"""
ICE_HEAT_J_PER_KG_K = 2100.0
"""float: The specific heat of water ice, J/kg/K (textbook). [Stand-in 6.342 DO6, tier T1, tweak L0.]"""
ROCK_HEAT_J_PER_KG_K = 900.0
"""float: The specific heat of a chondritic rock, J/kg/K (the 900 of `taxon_kernel.MELT_ENERGY_J_PER_KG`). [Stand-in 6.41 TK4, tier T5, tweak L0.]"""
START_K = 150.0
"""float: The temperature a body starts from before its isotope warms it, K (the 150 K of `taxon_kernel.MELT_ENERGY_J_PER_KG`)."""
MELTING_K = 273.15
"""float: The temperature at which the ice melts, K."""
MAGNETITE_PER_METAL = 231.533 / (3.0 * 55.845)
"""float: The mass of magnetite made per mass of iron `3 Fe + 4 H2O -> Fe3O4 + 4 H2`. Derived from the stoichiometry: `M(Fe3O4) / (3 M(Fe))` with M(Fe3O4) 231.533 and M(Fe) 55.845 g/mol."""
HYDROGEN_PER_METAL = 4.0 * 2.016 / (3.0 * 55.845)
"""float: The mass of hydrogen that leaves per mass of iron the water oxidizes (it is lost from the body). Derived from the stoichiometry: `4 M(H2) / (3 M(Fe))` with M(H2) 2.016 and M(Fe) 55.845 g/mol."""
ORGANIC_ROWS = ("complex_organics", "calcite")
"""tuple: The rows of the carbon of an altered body."""


ICE_ROWS = {"H2O": "water_ice", "NH3": "water_ice", "NH4": "nh4cl", "H2S": "h2s_ice"}
"""dict: The row of the materials table of each ice of `disk_condensation.masses_percent` a primitive or ice-rich body keeps: water, ammonia hydrate (as water ice: the table has no grain density for the hydrate's own row, and a hydrate of ammonia is within a tenth of ice's), the ammonium salts (as ammonium chloride, the one salt row with a density) and
hydrogen sulfide. The carbon oxides, methane, nitrogen and the noble gases a cold body may keep are the exosphere's business (as `small_body_composition.draw_icy_body` says), so they are not in the mix."""

PRIMITIVE_K = disk_condensation.SNOW_LINE_SOLID_JUMP_K
"""float: The temperature a primitive body (the taxon P) is made at, K: between the water and the ammonia line, where the water is frozen and the ammonia is not (`disk_condensation.SNOW_LINE_SOLID_JUMP_K`; the masses are the same at every temperature of the band)."""

ICE_RICH_K = math.nextafter(disk_condensation.LINES_K["NH3"], 0.0)
"""float: The temperature an ice-rich body (the taxon D) is made at, K: just under the ammonia line, where ammonia hydrate and the ammonium salts are frozen as well (the hydrogen sulfide and the noble gases freeze much colder)."""


@finite_domain()
def disk_masses(temperature_k, carbon=1.0, oxygen=1.0):
    """The mass each solid of the disk makes at `temperature_k` for a star of these (carbon, oxygen) ratios over the Sun's, in percent of the nebula (`disk_condensation.masses_percent`; the rock, the carbon grains `C` and each ice)."""
    return disk_condensation.masses_percent(temperature_k, carbon, oxygen)


@finite_domain()
def ice_to_rock(carbon=1.0, oxygen=1.0):
    """The water the disk holds per mass of rock beyond its snow line, for a star of these (carbon, oxygen) ratios over the Sun's (`disk_condensation`: the oxygen the carbon oxides hold is out of the water; 0.67 for the Sun)."""
    masses = disk_masses(PRIMITIVE_K, carbon, oxygen)
    return masses.get("H2O", 0.0) / masses[disk_condensation.condensate_shares.ROCK]


@finite_domain()
def capacity(grains):
    """The water, g per g of `grains`, that the olivine and pyroxene of `grains` can bind as serpentine (two water per mole of the scarcer of the two)."""
    olivine = math.fsum(grains.get(row, 0.0) / MOLAR_MASS_G[row] for row in OLIVINE)
    pyroxene = math.fsum(grains.get(row, 0.0) / MOLAR_MASS_G[row] for row in PYROXENE)
    return 2.0 * WATER_G_PER_MOL * min(olivine, pyroxene)


@finite_domain()
def ice_melting_ratio(water_to_rock):
    """The aluminium-26 over aluminium-27 ratio at which a body's heat melts the water it accreted (`water_to_rock`, `ice_to_rock`): the heat per kg of rock that warms the rock and the ice from 150 K to 273 K and melts the ice."""
    heat = water_to_rock * (ICE_HEAT_J_PER_KG_K * (MELTING_K - START_K) + FUSION_J_PER_KG) + ROCK_HEAT_J_PER_KG_K * (MELTING_K - START_K)
    return heat * taxon_kernel.melting_ratio() / taxon_kernel.MELT_ENERGY_J_PER_KG


def _mean_degree(t0, t1, full_until, scale):
    """The mean of the degree over accretion times `t0` to `t1` (in the isotope's mean lives): 1 up to `full_until` (which may be below 0: the line then starts below 1), then falling linearly in the time to 0 at `full_until + scale`."""
    if t1 <= t0:
        return 1.0
    part_full = max(min(t1, full_until) - t0, 0.0)
    start = max(t0, full_until)
    if t1 > start:
        a = (full_until + scale - start) / scale
        b = (full_until + scale - t1) / scale
        part_slope = (a + b) / 2.0 * (t1 - start)
    else:
        part_slope = 0.0
    return (part_full + part_slope) / (t1 - t0)


@finite_domain()
def altered_share(aluminium_26_ratio, water_to_rock):
    """The share of the water-bearing bodies whose ice the isotope's heat melted: the time an accreted body can wait and still melt its ice, over the spread of accretion times."""
    threshold = ice_melting_ratio(water_to_rock)
    if aluminium_26_ratio <= threshold:
        return 0.0
    latest = taxon_kernel.ALUMINIUM_26_MEAN_LIFE_MYR * math.log(aluminium_26_ratio / threshold)
    return min(latest / taxon_kernel.ACCRETION_SPREAD_MYR, 1.0)


@finite_domain()
def degrees(aluminium_26_ratio, upper_share, water_to_rock):
    """
    The mean degree of alteration of the two taxa of the hydrated family, `(C, B)`: of the bodies whose ice melted, B is the most altered `upper_share` and C the rest. A degree is 0 where the heat only
    just melts the ice and 1 where it reaches the rock's solidus. A star that melts no ice gives `(0.0, 0.0)`.
    """
    if not 0.0 <= upper_share <= 1.0:
        raise ValueError("upper_share must be from 0 to 1")
    mean_life = taxon_kernel.ALUMINIUM_26_MEAN_LIFE_MYR
    threshold = ice_melting_ratio(water_to_rock)
    if aluminium_26_ratio <= threshold:
        return 0.0, 0.0
    first = math.log(aluminium_26_ratio / threshold)                                  # ln(R0 / R_ice), in e-folds
    width = math.log(taxon_kernel.melting_ratio() / threshold)
    span = min(taxon_kernel.ACCRETION_SPREAD_MYR / mean_life, first)                  # the accretion times, in mean lives, of the bodies whose ice melted
    full_until = first - width                                                        # up to here the rock itself reached its solidus: degree 1; below 0 the star is between the ice and the rock melting ratios and no body reaches 1
    split = upper_share * span
    most = _mean_degree(0.0, split, full_until, width) if split > 0.0 else 1.0
    rest = _mean_degree(split, span, full_until, width) if span > split else most
    return rest, most


def _moles(grains, rows):
    return {row: grains.get(row, 0.0) / MOLAR_MASS_G[row] for row in rows}


@finite_domain()
def altered_grains(dry_grains, degree, organics, carbon_scale=1.0):
    """
    The grains of a body made from `dry_grains` (`{row: mass fraction}` adding to 1) altered to `degree` (0 to 1): that share of the olivine and pyroxene the rock can bind goes to serpentine with
    its water, that share of the metal goes to magnetite (the hydrogen leaving), and the carbon rows `organics` (`{row: mass fraction}` of an unaltered analogue) scaled by `carbon_scale` are added. The
    fractions add to 1. A body whose ice never melted is not altered: it is `ice_bearing_grains`.
    """
    if not 0.0 <= degree <= 1.0:
        raise ValueError("degree must be from 0 to 1")
    if not carbon_scale >= 0.0:
        raise ValueError("carbon_scale must be zero or more")
    parts = dict(dry_grains)
    olivine, pyroxene = _moles(parts, OLIVINE), _moles(parts, PYROXENE)
    used = degree * min(math.fsum(olivine.values()), math.fsum(pyroxene.values()))     # moles of serpentine made
    serpentine = 0.0
    for rows, moles in ((OLIVINE, olivine), (PYROXENE, pyroxene)):
        total = math.fsum(moles.values())
        for row in rows:
            if total > 0.0 and moles[row] > 0.0:
                taken = used * moles[row] / total * MOLAR_MASS_G[row]
                parts[row] -= taken
                serpentine += taken
    water_in_serpentine = 2.0 * WATER_G_PER_MOL * used
    parts["serpentine"] = parts.get("serpentine", 0.0) + serpentine + water_in_serpentine
    metal = parts.get("kamacite", 0.0) + parts.get("taenite", 0.0)
    oxidized = degree * metal
    for row in ("kamacite", "taenite"):
        if row in parts:
            parts[row] -= degree * parts[row]
    parts["magnetite"] = parts.get("magnetite", 0.0) + oxidized * MAGNETITE_PER_METAL
    total = math.fsum(parts.values())
    return _with_carbon({row: value / total for row, value in parts.items() if value > 1.0e-12}, organics, carbon_scale)


def _with_carbon(rock, organics, carbon_scale):
    """`rock` (adding to 1) with the carbon rows `organics` scaled by `carbon_scale` added: the fractions add to 1."""
    carbon = {row: share * carbon_scale for row, share in organics.items()}
    keep = 1.0 - math.fsum(carbon.values())
    if not keep > 0.0:
        raise ValueError("the carbon rows leave no rock")
    mix = {row: value * keep for row, value in rock.items()}
    for row, share in carbon.items():
        mix[row] = mix.get(row, 0.0) + share
    return mix


@finite_domain()
def ice_bearing_grains(dry_grains, temperature_k, carbon=1.0, oxygen=1.0):
    """
    The grains of a body that formed at `temperature_k` in the disk of a star of these (carbon, oxygen) ratios over the Sun's and kept every solid the disk gave it: the belt's dry grains for the rock,
    the carbon grains as `complex_organics`, and the ices of `ICE_ROWS` that are frozen at that temperature, each in the proportion the disk's masses are in (`disk_condensation.masses_percent`). The taxon P is made at
    `PRIMITIVE_K`, the taxon D at `ICE_RICH_K`, and a hydrated-family body whose ice the isotope never melted is made at `PRIMITIVE_K`. The fractions add to 1.
    """
    masses = disk_masses(temperature_k, carbon, oxygen)
    rock = masses[disk_condensation.condensate_shares.ROCK]
    total = math.fsum(masses.values())
    mix = {row: value * rock / total for row, value in dry_grains.items()}
    mix["complex_organics"] = masses.get("C", 0.0) / total
    for species, row in ICE_ROWS.items():
        if species in masses:
            mix[row] = mix.get(row, 0.0) + masses[species] / total
    return mix


@finite_domain()
def hydrogen_lost(dry_grains, degree):
    """The hydrogen, g per g of rock before alteration, that leaves a body whose metal was oxidized to `degree` (`HYDROGEN_PER_METAL` of the iron oxidized)."""
    metal = dry_grains.get("kamacite", 0.0) + dry_grains.get("taenite", 0.0)
    return degree * metal * HYDROGEN_PER_METAL
