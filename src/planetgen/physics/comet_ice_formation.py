# planetgen/physics/comet_ice_formation.py

"""
The temperature the ice of a comet formed at drives its argon, krypton and xenon, and (through the CO/H2O row k5 drew) its N2 (GEN.1022, GEN.1904; docs/design/composition/comet-species-model.md section 5).

GEN.1904 replaced a law through Halley's anchor with the two ends of the comets measured (67P, Hale-Bopp, C/2016 R2) by one in which no comet is an input; the comets are tests.

1. **Argon, krypton and xenon are clathrate-trapped.** A water ice that forms below the clathrate line of a noble gas (`disk_condensation.LINES_K`: Xe 69, Kr 53, Ar 48 K, [R2726: Table 8]) holds it in the cages
   of the hydrate, as many as the cages can take: `cage_share` of the nebular amount, the cages per water (`CAGE_PER_WATER`, structure I, 8 of 46) over the guests the nebular gas offers (CO, N2 and the noble gases,
   `nebular_over_h2o`). Above the line the held share falls with the Clausius-Clapeyron slope of the dissociation pressure (`HYDRATE_SLOPE_K`, the hydrate's enthalpy over the gas constant), and below `PURE_NOBLE_LINE_K`
   the pure ice holds all of it (`noble_share`).
2. **CO is trapped in amorphous ice.** No clathrate holds it at the temperature comets formed at (its line is 20 K). Between the CO2 and water lines `comet_ice_budget.TRAPPED_FRACTION` of it is trapped
   as [R1336] has it; colder, the share rises with Bar-Nun's slope (six decades between 25 and 100 K, `AMORPHOUS_SLOPE_K`) to the whole at CO's line (`co_share`). A caller that gives no temperature has the temperature read
   from the comet's CO/H2O by inverting this law (`formation_temperature_k`).
3. **N2 per CO is one number for the population** (`N2_PER_CO`, the geometric mean of the comets that measured it, a statistic with a spread, not a comet): no sourced law gives the depletion of N2 against CO, which is
   amorphous-ice trapping too.
4. **What the temperature does not drive** stays an independent range of the comets measured (`comet_species.bracket_over_h2o`): OCS and SO2 (less volatile than the CO, trapped whatever the temperature) and O2 (the comets agree).

The temperature a caller gives is the disk's at the comet's formation distance (`comet_ice_budget.disk_temperature_k`, colder round a dimmer star). 67P, Hale-Bopp, C/2016 R2 and Halley are tests (`tests/test_comet_ice_formation.py`
prints how far each lands; the table is in the design note): nothing here is taken from them. The slopes are stand-ins (CY1 to CY3), the cage count and N2 per CO are registered (CY5, CY6): Ciesla and others 2018 show the
trapping depends on the deposition rate and the partial pressure as well, which is why the temperature is a latent and not a measured quantity.

Wired in row k7 (GEN.1022, GEN.1904) and, for the bodies the generator makes, in `noble_percent` (GEN.1915: the comets of `generation/comet` and the icy bodies of `bulk_draw`): row k5 stores its draw as `co_over_h2o`, and k7 draws each of N2, argon, krypton and xenon log-normal about `latent_log10` with the width `residual_dex`. A caller that gives
`formation_temperature_k` has the noble gases read it; one that does not has them read the temperature of the CO / H2O.
"""

import math

from planetgen.physics import comet_ice_budget, comet_species, disk_condensation

CAGE_PER_WATER = 8.0 / 46.0
"""float: The guests a structure I clathrate hydrate takes per water at full occupancy: 8 cages in a cell of 46 waters (the standard hydrate crystal; recalled, not opened). Shared among the guests the gas offers
(`cage_share`). [Stand-in 6.59 CY5, tier T3, tweak L0.]"""

HYDRATE_SLOPE_K = 2300.0
"""float: The enthalpy of dissociation of a noble-gas hydrate over the gas constant (K): the held share above a clathrate line falls as `exp(-slope (1/T_line - 1/T))`, 19 kJ/mol (recalled from the hydrate tables, not
opened; 15 to 35 kJ/mol for Ar, Kr and Xe). Not taken from any comet. [Stand-in 6.59 CY3, tier T6, tweak L1.]"""

AMORPHOUS_SLOPE_K = math.log(1e6) / (1.0 / 25.0 - 1.0 / 100.0)
"""float: Bar-Nun's trapping in amorphous ice, six decades between 25 and 100 K ([R0267], NTRS N90-16610, second-hand), as a slope in 1/T (about 460 K). [Stand-in 6.59 CY1, tier T3, tweak L1.]"""

PURE_NOBLE_LINE_K = 22.5
"""float: The temperature below which argon, krypton and xenon freeze as pure ice and nothing is left in the gas: 20 to 25 K ([R5385] Sections 2 and 3, second-hand), the middle of it. The CO and N2 lines are
`disk_condensation.LINES_K`. [Stand-in 6.59 CY4, tier T3, tweak L1.]"""

N2_PER_CO = math.sqrt(0.0287 * 0.09)
"""float: N2 per CO of a comet of the population, the geometric mean of the comets that measured it, 67P (0.0287, [R0109]) and C/2016 R2 (0.09, [R0836]), about 0.051, for a host with the proto-solar nitrogen per carbon. A statistic of
the comets measured with a spread (`RESIDUAL_DEX`), no comet's value. [Stand-in 6.59 CY6, tier T3, tweak L2.]"""

RESIDUAL_DEX = {"N2": 0.15, "Ar": 0.4, "Kr": 0.15, "Xe": 0.15}
"""dict: The width, in decades, of what the temperature does not explain: N2 per CO between the two comets measured (0.5 dex over the square root of 12), argon over 67P's season (1.4 decades over the square root of 12), krypton and xenon the
laboratory's fractionation of at most 40 percent. [Stand-ins CY2, tier T6, tweak L1.]"""

LATENT_SPECIES = ("N2", "Ar", "Kr", "Xe")
"""tuple: The species the temperature (and the CO) drive."""

INDEPENDENT_SPECIES = ("OCS", "SO2", "O2")
"""tuple: The species it does not."""

NOBLE_GASES = ("Ar", "Kr", "Xe")
"""tuple: The clathrate-trapped species."""


def nebular_over_h2o(species, n_over_c=1.0, ar_over_c=1.0):
    """
    The molecules of `species` per water that the nebula of a host holds, before the ice takes its share: CO is the carriers of [R3322: Table 1] (`comet_ice_budget.NEBULA_PER_1E4_H`), N2 and Ar are their amounts per CO
    (`comet_species.nebular_per_co`) times that, and krypton and xenon are the argon times their solar ratios to it (`disk_condensation.solar_per_1e4_h`, scaled with the argon).
    """
    co = comet_ice_budget.NEBULA_PER_1E4_H["CO"] / comet_ice_budget.NEBULA_PER_1E4_H["H2O"]
    if species == "CO":
        return co
    if species == "N2":
        return comet_species.nebular_per_co("N2", n_over_c=n_over_c) * co
    argon = comet_species.nebular_per_co("Ar", ar_over_c=ar_over_c) * co
    if species == "Ar":
        return argon
    if species in ("Kr", "Xe"):
        return argon * disk_condensation.solar_per_1e4_h(species) / disk_condensation.solar_per_1e4_h("Ar")
    raise ValueError(f"{species} is none of CO, N2, Ar, Kr, Xe")


def cage_share(n_over_c=1.0, ar_over_c=1.0):
    """The share of its nebular amount that the cages of the hydrate hold of each guest when all the cages are full: the cages per water over the guests the gas offers per water (CO, N2 and the noble gases), at most 1."""
    guests = sum(nebular_over_h2o(species, n_over_c, ar_over_c) for species in ("CO", "N2", "Ar", "Kr", "Xe"))
    return min(1.0, CAGE_PER_WATER / guests)


def _check_temperature(temperature_k):
    if not temperature_k > 0.0 or not math.isfinite(temperature_k):
        raise ValueError(f"the temperature is above zero, not {temperature_k}")


def noble_share(species, temperature_k, n_over_c=1.0, ar_over_c=1.0):
    """
    The share of its nebular amount that ice formed at `temperature_k` holds of argon, krypton or xenon: the whole below the pure line, the cages' share (`cage_share`) from there to the species' clathrate line
    (`disk_condensation.LINES_K`), falling with `HYDRATE_SLOPE_K` above it.
    """
    if species not in NOBLE_GASES:
        raise ValueError(f"{species} is none of {', '.join(NOBLE_GASES)}")
    _check_temperature(temperature_k)
    if temperature_k <= PURE_NOBLE_LINE_K:
        return 1.0
    line = disk_condensation.LINES_K[species]
    cages = cage_share(n_over_c, ar_over_c)
    if temperature_k <= line:
        return cages
    return cages * math.exp(-HYDRATE_SLOPE_K * (1.0 / line - 1.0 / temperature_k))


def co_share(temperature_k):
    """
    The share of its nebular amount that ice formed at `temperature_k` holds of CO: `comet_ice_budget.TRAPPED_FRACTION` at the CO2 line (`comet_ice_budget.ICE_LINES_K`), rising with `AMORPHOUS_SLOPE_K` as the
    ice forms colder, to the whole at CO's line, and falling the same way above (never below the water-ice trapping of 1 part in 10^6).
    """
    _check_temperature(temperature_k)
    if temperature_k <= comet_ice_budget.ICE_LINES_K["CO"]:
        return 1.0
    reference = comet_ice_budget.ICE_LINES_K["CO2"]
    return min(1.0, comet_ice_budget.TRAPPED_FRACTION * math.exp(AMORPHOUS_SLOPE_K * (1.0 / temperature_k - 1.0 / reference)))


def disk_formation_temperature_k(distance_au, snow_line_au):
    """The temperature of the disk of a star with this snow line at the distance a comet formed (`comet_ice_budget.disk_temperature_k`): what a caller that knows the place gives row k7."""
    return comet_ice_budget.disk_temperature_k(distance_au, snow_line_au)


def formation_temperature_k(co_over_h2o):
    """The formation temperature, in kelvin, of the ice of a comet with this CO / H2O: `co_share` inverted (between CO's own line and the water line, above which there is no ice to hold anything)."""
    if not co_over_h2o > 0.0 or not math.isfinite(co_over_h2o):
        raise ValueError(f"CO / H2O is above zero, not {co_over_h2o}")
    share = co_over_h2o / nebular_over_h2o("CO")
    coldest = comet_ice_budget.ICE_LINES_K["CO"]
    if share >= 1.0:
        return coldest
    inverse = 1.0 / comet_ice_budget.ICE_LINES_K["CO2"] + math.log(share / comet_ice_budget.TRAPPED_FRACTION) / AMORPHOUS_SLOPE_K
    warmest = disk_condensation.LINES_K["H2O"]
    temperature = warmest if inverse <= 1.0 / warmest else 1.0 / inverse
    return max(temperature, coldest)


def latent_log10(species, co_over_h2o, formation_temperature=None, n_over_c=1.0, ar_over_c=1.0, s_over_c=1.0):
    """
    The log10 of N2, Ar, Kr or Xe per H2O that the comet's ice gives, before the residual of the species (the center of its draw in row k7). N2 is `N2_PER_CO` (scaled by the host's nitrogen per carbon) times
    the comet's own CO/H2O; a noble gas is the nebular amount per water times `noble_share` at `formation_temperature` when the caller gives it and at the temperature the comet's `co_over_h2o` implies when not.
    """
    if species not in LATENT_SPECIES:
        raise ValueError(f"{species} is not driven by the ice; the species are {', '.join(LATENT_SPECIES)}")
    if not co_over_h2o > 0.0 or not math.isfinite(co_over_h2o):
        raise ValueError(f"CO / H2O is above zero, not {co_over_h2o}")
    if species == "N2":
        if not n_over_c > 0.0:
            raise ValueError(f"a host ratio over the proto-solar one is above zero, not {n_over_c}")
        return math.log10(N2_PER_CO * n_over_c * co_over_h2o)
    temperature = formation_temperature_k(co_over_h2o) if formation_temperature is None else formation_temperature
    return math.log10(nebular_over_h2o(species, n_over_c, ar_over_c) * noble_share(species, temperature, n_over_c, ar_over_c))


def noble_percent(co_over_h2o, formation_temperature, normals, n_over_c=1.0, ar_over_c=1.0):
    """
    The argon, krypton and xenon of a generated comet or icy body, as percent of its water by number (GEN.1915, row k7's draw for a body the generator makes): each is `latent_log10` at the temperature the ice
    formed at (`formation_temperature`, the disk's at the body's distance, `disk_formation_temperature_k`) plus the species' `residual_dex` times its own standard normal of `normals` (one for each of `NOBLE_GASES`, drawn by the caller).
    """
    if len(normals) != len(NOBLE_GASES):
        raise ValueError(f"one standard normal for each of {', '.join(NOBLE_GASES)} is needed, not {len(normals)}")
    return {species: 100.0 * 10.0 ** (latent_log10(species, co_over_h2o, formation_temperature, n_over_c, ar_over_c) + residual_dex(species) * normal)
            for species, normal in zip(NOBLE_GASES, normals)}


def residual_dex(species):
    """The width, in decades, of what the ice does not explain for `species` (N2, Ar, Kr, Xe)."""
    if species in RESIDUAL_DEX:
        return RESIDUAL_DEX[species]
    raise ValueError(f"{species} is none of {', '.join(LATENT_SPECIES)}")
