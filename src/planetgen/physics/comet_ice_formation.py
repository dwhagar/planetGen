# planetgen/physics/comet_ice_formation.py

"""
The ice formation temperature of a comet drives its CO / H2O, N2, Ar, Kr and Xe together (GEN.1022, GEN.1904; docs/design/composition/comet-species-model.md section 5).

The comets measured say the species are correlated: the two CO-rich comets (Hale-Bopp, C/2016 R2) are also argon-rich and nitrogen-rich per CO, and 67P is poor in all of
them. What they share is the temperature the ice formed at: a gas is held in amorphous and clathrated water ice by a share that falls steeply as the ice forms warmer (Bar-Nun:
six decades between 25 and 100 K), and at the temperature of the gas's own pure ice (its line, `PURE_LINE_K`) the whole of it freezes. GEN.1904 replaced the first law (a
laboratory law through Halley's CO, 48 K at 3.5 percent, with the two ends of the comets measured as the brackets) with this one, in which nothing but one reference comet is an input:

1. **The share.** Each species `s` holds the share `share_s(T)` of its nebular amount (`nebular_over_h2o`, from the host's own abundances): the logarithm of the share is linear in `1 / T`
   between the reference comet's share at `REFERENCE_TEMPERATURE_K` and 1 at the species' pure line `L_s` (`held_share`), `ln share = ln share_ref x (1/T - 1/L) / (1/T_ref - 1/L)`, and
   never above 1 below the line. The reference comet is 67P (`REFERENCE_OVER_H2O`: its CO, N2 per CO, Ar, and the Kr and Xe ratios of its noble gases), formed where the ices of 67P match a
   clathrate of the nebula at 44 to 50 K ([R5385] Mousis and others 2016, second-hand), which is also where the disk is 48 K, 10 AU from a Sun-like star.
2. **The temperature.** A caller that knows where the comet formed gives the disk's temperature there (`comet_ice_budget.disk_temperature_k` at the formation distance, which is
   colder round a dimmer star). A caller that knows only the CO / H2O row k5 drew has the temperature that CO share implies (`formation_temperature_k`, the share law of CO inverted).
3. **The species** (`latent_log10`, `tie_log10`, `residual_dex`, read by row k7 of the atmosphere possibility table). N2 is per CO (the nebular N2 per CO times the ratio of the N2 and CO
   shares at that temperature), so per water it also follows the comet's CO / H2O; Ar, Kr and Xe are the nebular amount per water times their share. Each has a residual of its own, the
   part of a species that the temperature does not explain (a species varies within one comet: 67P's argon changes by 1.4 decades over its season). Krypton follows the argon the comet
   drew and xenon its krypton (their residuals carry on), each with the lab's fractionation (at most 40 percent) as its own.
4. **What the temperature does not drive** stays an independent bracket of the comets measured (`comet_species.bracket_over_h2o`): OCS and SO2 (less volatile than the CO, trapped whatever the
   temperature) and O2 (the comets agree).

The Halley anchor of the first law is gone. What stays an input is the reference comet (one comet, 67P, registered CY1) and the pure lines of argon, krypton and xenon (20 to 25 K,
registered CY4); the CO and N2 lines are those of `disk_condensation.LINES_K`. Hale-Bopp's argon, Hale-Bopp's CO and C/2016 R2's N2 per CO are tests (`tests/test_comet_ice_formation.py`), never inputs.
The residual widths are stand-ins (CY2). The slope is the share law's, not a lab table: Ciesla and others 2018 show the trapping depends on the deposition rate and the partial pressure as well, which
is why the temperature is a latent, not a measured quantity, and Mousis's clathrate model gives ratios of the guests, not their amounts per water.

Wired in row k7 (GEN.1022): row k5 stores its draw as `co_over_h2o`, and k7 draws N2 and Ar log-normal about `latent_log10` with their residual, then krypton about the argon just drawn and xenon about the
krypton (`tie_log10`; a row's species may read the ones before it as `draw_<name>`). A caller that gives `formation_temperature_k` (GEN.1904) has every species read it; one that does not has them read the
temperature of the CO / H2O.

Tests against measurement (never inputs): Hale-Bopp's argon per water and CO / H2O, and C/2016 R2's N2 per CO, fall within their measured ranges; the species are correlated across comets the way the data say (a
CO-poor, argon-rich comet is unlikely); the CO / H2O of every comet drawn is the k5 draw (the latent does not change its spread); a dimmer star's comet at the same distance is colder and richer in N2 and Ar.
"""

import functools
import math

from planetgen.physics import comet_ice_budget, comet_species, disk_condensation

REFERENCE_TEMPERATURE_K = 47.5
"""float: The temperature the ice of the reference comet (67P) formed at: the middle of the 44 to 50 K at which a clathrate of the nebula matches its N2 per CO and Ar per CO ([R5385] Mousis and others 2016,
second-hand), which is the disk at 10 AU round a Sun-like star (48 K, `comet_ice_budget.disk_temperature_k`). [Stand-in 6.59 CY1, tier T3, tweak L0.]"""

REFERENCE_OVER_H2O = {"CO": 0.031, "N2": 0.0287 * 0.031, "Ar": 5.8e-6,
                      "Kr": 5.8e-6 * comet_species.KR_OVER_AR, "Xe": 5.8e-6 * comet_species.KR_OVER_AR * comet_species.XE_OVER_KR}
"""dict: What the reference comet, 67P, holds per water (number): the CO of [R3835: Table 2] 3.1 percent, the N2 per CO of Rubin and others 2020 (0.0287), the argon per water of [R3835] and the krypton and
xenon of [R3834] (`comet_species.KR_OVER_AR`, `XE_OVER_KR`). One comet, so the species' shares at `REFERENCE_TEMPERATURE_K` are one comet's. [Stand-in 6.59 CY1, tier T2, tweak L1.]"""

PURE_NOBLE_LINE_K = 22.5
"""float: The temperature below which argon, krypton and xenon freeze as pure ice and nothing is left in the gas: 20 to 25 K ([R5385] Sections 2 and 3, second-hand), the middle of it. The CO and N2 lines are
`disk_condensation.LINES_K` (20 and 22 K). [Stand-in 6.59 CY4, tier T3, tweak L1.]"""

RESIDUAL_DEX = {"N2": 0.05, "Ar": 0.4}
"""dict: The width, in decades, of what the temperature does not explain: N2 per CO of C/2016 R2 (0.06 to 0.09, a range of 0.18 dex, over the square root of 12) and the argon of 67P over its season
(1.4 decades, over the square root of 12). [Stand-ins CY2, tier T2, tweak L1.]"""

NOBLE_TIE_DEX = 0.15
"""float: The width, in decades, of krypton and xenon about argon: the laboratory's fractionation of at most 40 percent (Ligterink and others 2024). [Stand-in 6.59 CY2, tier T6, tweak L1.]"""

LATENT_SPECIES = ("N2", "Ar", "Kr", "Xe")
"""tuple: The species the temperature drives."""

INDEPENDENT_SPECIES = ("OCS", "SO2", "O2")
"""tuple: The species it does not."""


def pure_line_k(species):
    """The temperature (K) below which `species` freezes whole: CO and N2 from `disk_condensation.LINES_K`, argon, krypton and xenon `PURE_NOBLE_LINE_K`."""
    if species in ("CO", "N2"):
        return disk_condensation.LINES_K[species]
    if species in ("Ar", "Kr", "Xe"):
        return PURE_NOBLE_LINE_K
    raise ValueError(f"{species} has no pure line here; CO, N2, Ar, Kr and Xe have")


def nebular_over_h2o(species, n_over_c=1.0, ar_over_c=1.0, s_over_c=1.0):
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


@functools.lru_cache(maxsize=None)
def _reference_share(species):
    """The share of its nebular amount the reference comet holds of `species` (a solar host)."""
    return REFERENCE_OVER_H2O[species] / nebular_over_h2o(species)


def held_share(species, temperature_k):
    """
    The share of its nebular amount a comet whose ice formed at `temperature_k` holds of `species` (CO, N2, Ar, Kr, Xe): the reference comet's at `REFERENCE_TEMPERATURE_K`, rising as the
    logarithm of the share is linear in `1 / T` to 1 at the species' pure line, and 1 below it.
    """
    if not temperature_k > 0.0 or not math.isfinite(temperature_k):
        raise ValueError(f"the temperature is above zero, not {temperature_k}")
    line = pure_line_k(species)
    if temperature_k <= line:
        return 1.0
    reference = _reference_share(species)
    along = (1.0 / temperature_k - 1.0 / line) / (1.0 / REFERENCE_TEMPERATURE_K - 1.0 / line)
    return min(1.0, math.exp(math.log(reference) * along))


def disk_formation_temperature_k(distance_au, luminosity_w):
    """The temperature of the disk of a star of this luminosity at the distance a comet formed (`comet_ice_budget.disk_temperature_k`): what a caller that knows the place gives row k7."""
    return comet_ice_budget.disk_temperature_k(distance_au, luminosity_w)


def formation_temperature_k(co_over_h2o):
    """The formation temperature, in kelvin, of the ice of a comet with this CO / H2O: the share law of CO inverted (between CO's own line, 20 K, and the water line, above which there is no ice to hold anything)."""
    if not co_over_h2o > 0.0 or not math.isfinite(co_over_h2o):
        raise ValueError(f"CO / H2O is above zero, not {co_over_h2o}")
    share = co_over_h2o / nebular_over_h2o("CO")
    line = pure_line_k("CO")
    if share >= 1.0:
        return line
    inverse = 1.0 / line + math.log(share) / math.log(_reference_share("CO")) * (1.0 / REFERENCE_TEMPERATURE_K - 1.0 / line)
    warmest = disk_condensation.LINES_K["H2O"]
    return warmest if inverse <= 1.0 / warmest else 1.0 / inverse


def _temperature(co_over_h2o, formation_temperature):
    """The temperature a species reads: the one the caller gave, or the one the CO / H2O implies."""
    return formation_temperature_k(co_over_h2o) if formation_temperature is None else formation_temperature


def latent_log10(species, co_over_h2o, formation_temperature=None, n_over_c=1.0, ar_over_c=1.0, s_over_c=1.0):
    """
    The log10 of N2, Ar, Kr or Xe per H2O that the formation temperature of the comet gives, before the residual of the species (the center of its draw in row k7). The temperature is
    `formation_temperature` when the caller gives it and the one the comet's `co_over_h2o` implies when not.

    N2 is the nebular N2 per CO times the ratio of the N2 and CO shares, so per water it also follows the comet's own CO / H2O.
    """
    if species not in LATENT_SPECIES:
        raise ValueError(f"{species} is not driven by the temperature; the species are {', '.join(LATENT_SPECIES)}")
    temperature = _temperature(co_over_h2o, formation_temperature)
    if species == "N2":
        per_co = (nebular_over_h2o("N2", n_over_c, ar_over_c, s_over_c) / nebular_over_h2o("CO")) * held_share("N2", temperature) / held_share("CO", temperature)
        return math.log10(per_co * co_over_h2o)
    return math.log10(nebular_over_h2o(species, n_over_c, ar_over_c, s_over_c) * held_share(species, temperature))


def tie_log10(species, parent_over_h2o, co_over_h2o, formation_temperature=None, n_over_c=1.0, ar_over_c=1.0, s_over_c=1.0):
    """
    The log10 of Kr (following argon) or Xe (following krypton) per H2O: the value the temperature gives it, moved by how far the parent species' draw lay from the temperature's value for the parent
    (so the residual of the argon carries to the krypton and the xenon), before the tie's own residual.
    """
    parent = {"Kr": "Ar", "Xe": "Kr"}.get(species)
    if parent is None:
        raise ValueError(f"{species} follows no other species; Kr follows argon and Xe follows krypton")
    if not parent_over_h2o > 0.0:
        raise ValueError(f"{parent} per H2O is above zero, not {parent_over_h2o}")
    return (latent_log10(species, co_over_h2o, formation_temperature, n_over_c, ar_over_c, s_over_c)
            + math.log10(parent_over_h2o) - latent_log10(parent, co_over_h2o, formation_temperature, n_over_c, ar_over_c, s_over_c))


def residual_dex(species):
    """The width, in decades, of what the temperature does not explain for `species` (N2, Ar), or of the tie of Kr and Xe."""
    if species in RESIDUAL_DEX:
        return RESIDUAL_DEX[species]
    if species in ("Kr", "Xe"):
        return NOBLE_TIE_DEX
    raise ValueError(f"{species} is none of {', '.join(LATENT_SPECIES)}")
