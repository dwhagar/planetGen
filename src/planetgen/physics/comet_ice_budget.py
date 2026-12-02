# planetgen/physics/comet_ice_budget.py

"""
The ices a comet can hold, from where in the disk it formed (GEN.595, part 1; docs/design/composition/comet-composition-tuning.md section 5).

`comet_population` draws a comet's CO and CO2 from the Solar System's measured comets (a log-normal about the population's median) and, for an interstellar comet,
from the wider ranges its two objects force (CO/H2O to 2, CO2/H2O to 10). Those are the Solar System's shape with a per-system offset knob (GEN.520 D6). This module
derives the shape from the disk instead, from the snow lines and the carbon and oxygen budget of [R3322] (ApJL 743, L16, [R3322: Table 1] and section 2, READ):

1. **Where the ices freeze (GEN.1911).** One disk temperature law serves every reader (`disk_temperature_k`): it passes through the star's own stored snow line (`Star.snow_line_au`, the
   0.2 dex scatter kept) at the water condensation temperature of `condensate_shares` (182 K), falls as `d^-1/2` inside it (the blackbody disk the snow line itself is built on) and beyond
   it with `OUTER_INDEX`, the slope that reaches the CO line of the average disk of a large sample, T0 200 K and q 0.62 ([R0115], as Oberg et al. use it), which puts that
   line at 41 AU round the Sun. The evaporation temperatures at disk densities are 47 K (CO2) and 20 K (CO) ([R3322: Table 1]); the water line is the star's snow line, so a Sun-like star's
   lines lie at 2.3, 14 and 41 AU (`ice_line_au`). A star with a wider snow line has every line moved out with it, and a star of another luminosity has them where its own snow line puts them.
2. **What is there to freeze.** Table 1 gives the O and C in each carrier per 10^4 hydrogen: H2O 0.9, CO2 0.3 and CO 1.5 ([R3574], from the ice and gas of one
   disk, as Oberg et al. take them). So a body formed beyond the CO2 line has CO2/H2O 0.33 and beyond the CO line CO/H2O 1.67, in the star's own carbon and oxygen: the CO and
   CO2 scale with the star's carbon and the H2O with its oxygen after the rock has taken its fixed share (`condensate_shares.ROCK_OXYGEN_SHARE`).
3. **What a warm body keeps.** Above its line a molecule is not frozen but can be trapped in water ice: Oberg et al. cite [R1336] that it is hard to trap more than
   5 to 10 percent of the CO (`TRAPPED_FRACTION`); the same fraction is taken for CO2, which sublimes warmer.
4. **Where bodies formed.** A solids surface density that goes as `1 / r` puts equal masses of planetesimals in equal intervals of `ln r`, and `zone_shares` gives the share
   of a formation range in each of the four zones on that rule (the rule is a choice: [Stand-in 6.46 CI5, tier T6, tweak L1]).

Tests against measurement (never inputs): 2I/Borisov had CO/H2O of 130 to 155 percent ([R0439], READ), which is the CO zone's 167 percent for a
Sun-like carbon and oxygen to within 30 percent; the Solar System's median comet (CO2/H2O 10.9, CO/H2O 2.5 percent, `comet_population`) falls between the CO2 zone and the
warm zone, 0.5 dex under the CO2 zone's 33 percent in CO2 and 0.7 dex under its trapped CO (the model's absolute level for comets of the Solar System is the stand-in that stays); and
3I/ATLAS, CO2/H2O 7.6 ([R0890], READ), is 23 times the most a disk of this budget gives, an excess no zone explains here (the interstellar bracket of
`comet_population` stays a registered stand-in).

Limits. The temperature profile is the average of a sample of disks, one for all stars ([R3322] also use it); the lines do not move as the disk cools or the
snow line walks out; transport (drift and diffusion of icy grains) and processing by cosmic rays and radiation are not in it; the trapped fraction is a bound, not a measurement
of comets; the H2O line here (135 K) is the disk-density value and `condensate_shares` has Lodders's 182 K at 10^-4 bar, which the wiring leaves be (comets form beyond the star's own snow line, `formation_ratios`). Wired (train 7): a comet of a star's system forms at a distance drawn between the star's snow line and the edge of its disk (`formation_ratios`), and
`comet_population.draw_volatiles` takes its median CO and CO2 from the zone (the scatter stays the population's). The interstellar bracket stays a registered stand-in.
"""

import math

from planetgen.physics import condensate_shares, constants
from planetgen.util.checks import finite_domain

ICE_LINES_K = {"H2O": condensate_shares.ICE_CONDENSATION_K["H2O"], "CO2": 47.0, "CO": 20.0}
"""dict: The temperature each ice evaporates at: water is the condensation temperature the snow line is the place of (`condensate_shares.ICE_CONDENSATION_K`, 182 K), the CO2 and CO the midplane-density
values ([R3322: Table 1], the adopted values; the ranges are 42-52 and 18-22 K). [Stand-in 6.46 CI1, tier T2, tweak L0.]"""

DISK_T0_K = 200.0
DISK_INDEX = 0.62
"""float: The temperature at 1 AU and the power-law index of the average protoplanetary disk round a Sun-like star ([R0115], as Oberg et al. use them). Their one use here is the place of the
CO line of the Sun (`SUN_CO_LINE_AU`), the far end of the law's outer slope. [Stand-in 6.46 CI1, tier T2, tweak L0.]"""

SUN_CO_LINE_AU = (DISK_T0_K / ICE_LINES_K["CO"]) ** (1.0 / DISK_INDEX)
"""float: Where the average disk is at the CO evaporation temperature round the Sun, 41 AU. Derived from the two rows above; no new number."""

SUN_SNOW_LINE_AU = condensate_shares.ice_line_au(constants.SOLAR_LUMINOSITY, "H2O")
"""float: The snow line of the Sun's blackbody disk, 2.34 AU (the center of the scatter a star draws its own line from, `formation.snow_line_au`). Derived from `condensate_shares`; no new number."""

INNER_INDEX = 0.5
"""float: The slope of the disk's temperature inside the snow line: the blackbody disk (T goes as the square root of the distance), the law of `condensate_shares` the snow line is found with [R1854]. [Stand-in 6.46 CI2, tier T3, tweak L2.]"""

OUTER_INDEX = math.log(ICE_LINES_K["H2O"] / ICE_LINES_K["CO"]) / math.log(SUN_CO_LINE_AU / SUN_SNOW_LINE_AU)
"""float: The slope of the disk's temperature beyond the snow line: the power law from the snow line (182 K) to the CO line of the average disk (20 K at 41 AU), 0.77 for every star (the line moves with the star's snow line
and not with its luminosity). The sources give the average disk's own slope (0.62) over tens of AU, not a slope from the water line outward; this one is derived from it and from the snow line,
so it is the one number of the law that no paper states. [Stand-in 6.46 CI2, tier T3, tweak L2.]"""

NEBULA_PER_1E4_H = {"H2O": 0.9, "CO2": 0.3, "CO": 1.5}
"""dict: The molecules of each carrier per 10^4 hydrogen atoms in the midplane of a typical disk ([R3322: Table 1]: nO of H2O 0.9, of CO2 0.6 (two atoms: 0.3 molecules), of CO 1.5; from
[R3574]). [Stand-in 6.46 CI3, tier T2, tweak L0.]"""

TRAPPED_FRACTION = 0.075
"""float: The share of the CO (and CO2) above its snow line that is trapped in water ice and so in the body ([R1336]: at most 5 to 10 percent of the CO, as Oberg et al. cite it;
2ND-HAND). The CO2 value is the same by assumption. [Stand-in 6.46 CI4, tier T2, tweak L1.]"""

ZONES = ("dry", "water", "carbon dioxide", "carbon monoxide")


@finite_domain()
def disk_temperature_k(distance_au, snow_line_au):
    """
    The midplane temperature at a distance, K, round a star whose own snow line is at `snow_line_au` (GEN.1911): the water condensation temperature there, `d^-1/2` inside it (`INNER_INDEX`) and
    `d^-OUTER_INDEX` beyond it. Every reader of the disk's temperature takes it from here.
    """
    if not (distance_au > 0.0 and snow_line_au > 0.0):
        raise ValueError("the distance and the snow line must be positive")
    ratio = distance_au / snow_line_au
    return ICE_LINES_K["H2O"] * ratio ** -(INNER_INDEX if ratio <= 1.0 else OUTER_INDEX)


@finite_domain()
def ice_line_au(ice, snow_line_au):
    """The distance, AU, inside which an ice is not frozen round a star with this snow line: where the disk is at its evaporation temperature (2.3, 14 and 41 AU for H2O, CO2 and CO round the Sun's blackbody line)."""
    if ice not in ICE_LINES_K:
        raise ValueError(f"no ice line for {ice!r}")
    if not snow_line_au > 0.0:
        raise ValueError("the snow line must be positive")
    return snow_line_au * (ICE_LINES_K["H2O"] / ICE_LINES_K[ice]) ** (1.0 / OUTER_INDEX)


@finite_domain()
def nebular_ratios(carbon=1.0, oxygen=1.0):
    """
    The CO2 and the CO over the H2O when every one of them is frozen (the budget of a body formed beyond the CO line), as `(co2, co)`.

    Args:
        carbon (float): The star's C over rock-forming metal, over the Sun's.
        oxygen (float): The star's O over rock-forming metal, over the Sun's; below `ROCK_OXYGEN_SHARE` all of it is in rock and the water is zero.
    """
    if not (carbon >= 0.0 and oxygen >= 0.0):
        raise ValueError("the carbon and oxygen ratios must be zero or more")
    rock = condensate_shares.ROCK_OXYGEN_SHARE
    water = NEBULA_PER_1E4_H["H2O"] * max(oxygen - rock, 0.0) / (1.0 - rock)
    if water <= 0.0:
        raise ValueError("no oxygen is left for water")
    return NEBULA_PER_1E4_H["CO2"] * carbon / water, NEBULA_PER_1E4_H["CO"] * carbon / water


@finite_domain()
def zone_of(distance_au, snow_line_au):
    """The zone a body formed in: `dry` inside the water line, `water` to the CO2 line, `carbon dioxide` to the CO line, `carbon monoxide` beyond it."""
    if not distance_au > 0.0:
        raise ValueError("the distance must be positive")
    if distance_au < snow_line_au:
        return "dry"
    if distance_au < ice_line_au("CO2", snow_line_au):
        return "water"
    return "carbon dioxide" if distance_au < ice_line_au("CO", snow_line_au) else "carbon monoxide"


@finite_domain()
def ice_ratios(distance_au, snow_line_au, carbon=1.0, oxygen=1.0, trapped=TRAPPED_FRACTION):
    """
    The CO2/H2O and CO/H2O of the ice of a body formed at a distance, as `(co2, co)`, or None for a body inside the water line (no water ice to hold them).

    Beyond the CO line both are frozen whole; between the CO2 and CO lines the CO2 is whole and `trapped` of the CO is held in the water ice; between the water and CO2 lines
    `trapped` of each is.
    """
    if not 0.0 <= trapped <= 1.0:
        raise ValueError("the trapped fraction must be in [0, 1]")
    zone = zone_of(distance_au, snow_line_au)
    if zone == "dry":
        return None
    co2, co = nebular_ratios(carbon, oxygen)
    if zone == "carbon monoxide":
        return co2, co
    if zone == "carbon dioxide":
        return co2, trapped * co
    return trapped * co2, trapped * co


@finite_domain()
def formation_ratios(snow_line_au, outer_au, carbon, oxygen, u):
    """
    The CO2/H2O and CO/H2O of the ice of one comet, as `(co2, co)`: formed at a distance drawn log-uniformly (the equal masses in equal intervals of ln r of
    `zone_shares`, by the uniform `u` in [0, 1)) between the star's snow line and `outer_au`, the edge of the disk.

    Args:
        snow_line_au (float): The star's own snow line (`Star.snow_line_au`): comets form beyond it, and the disk's temperature is the one through it (`disk_temperature_k`).
        outer_au (float): The outer edge of the disk.
        carbon, oxygen (float): As `nebular_ratios`.
        u (float): The uniform draw that places the comet.
    """
    return ice_ratios(formation_distance_au(snow_line_au, outer_au, u), snow_line_au, carbon, oxygen)


def formation_distance_au(snow_line_au, outer_au, u):
    """The distance a comet formed at, AU: log-uniform between the star's snow line and `outer_au` by the uniform `u` in [0, 1) (the snow line itself where the disk ends inside it). The one place a comet's zone is placed, for its carbon oxides (`formation_ratios`) and its noble gases (GEN.1915)."""
    if not 0.0 <= u < 1.0:
        raise ValueError("u must be in [0, 1)")
    if not outer_au > snow_line_au:
        return snow_line_au
    return snow_line_au * (outer_au / snow_line_au) ** u


@finite_domain()
def zone_shares(inner_au, outer_au, snow_line_au):
    """The share of the planetesimals formed between two distances in each zone, as a dict over `ZONES` adding to 1: equal masses form in equal intervals of ln r (a solids surface density as 1 / r)."""
    if not 0.0 < inner_au < outer_au:
        raise ValueError("the formation range needs 0 < inner < outer")
    edges = [0.0, *(ice_line_au(ice, snow_line_au) for ice in ("H2O", "CO2", "CO")), math.inf]
    total = math.log(outer_au / inner_au)
    shares = {}
    for zone, low, high in zip(ZONES, edges[:-1], edges[1:]):
        lo, hi = max(inner_au, low), min(outer_au, high)
        shares[zone] = math.log(hi / lo) / total if hi > lo else 0.0
    return shares
