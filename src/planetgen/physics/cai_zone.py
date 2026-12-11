# planetgen/physics/cai_zone.py

"""
How much of a zone's solids are refractory inclusions (GEN.1992 slice a; docs/design/composition/small-bodies-composition.md section 15).

`refractory_inclusions` (GEN.475 slice 3c-iii-a) mixes the inclusions into the belt's rock at the taxon's own enrichment, given as a stand-in (K 1.13, L 1.35). This module is the law that
replaces it: the mean inclusion mass fraction `x` of the solids at a place in the disk, from Desch, Kalyaan and Alexander [R5393], whose disk model makes the inclusions in the hot inner disk (the zone over
1400 K inside about 1 AU), carries them out with the gas and the drag of the grains, and holds them back at a giant planet's gap:

* **Without a giant gap** (`gapless_share`, section 4.1 of the paper, at 0.5 Myr, in the Sun's disk): 7.1 percent of the solids at 1.5 AU, 1.9 percent at 3 AU, 0.2 percent at 4 AU and under 1e-4 at 5 AU.
  The values are read in units of the star's snow line (`volatile_depletion.REFERENCE_SNOW_LINE_AU` for the Sun's), so a star with another disk takes the same profile scaled; the profile is a straight line in the
  logarithm of the share against the logarithm of the distance between the paper's points, the first value held inward and the last (1e-4) outward.
* **With a giant** whose mass opened a gap (`MIN_GIANT_MASS_EARTH`), in the same units: the inclusions inside the gap spiral into the Sun and the zone is left with `DEPLETED_SHARE`
  (0.02 percent at 2 AU at 1.25 Myr, and under 2e-6 Earth masses left inside by 2 Myr); the pressure maximum just outside the gap, from 1.17 to 1.25 times the giant's orbit (3.5 to 3.75 AU for a giant at 3 AU),
  holds them, at `BUMP_SHARE_AT_3_AU` (3.4 percent at 3 Myr for a giant forming at 3 AU), an order of magnitude lower for each AU farther out the giant forms (`BUMP_DECADES_PER_AU`: 0.4 percent at 4 AU and 0.01
  percent at 5.2 AU); beyond the bump the profile is the gapless one. `share` returns the value of the place from the star's giants.

The chondrite contrast is a check, not a target: the carbonaceous chondrites carry 1 to 3 percent of inclusions and 1.13 to 1.35 times CI's refractory lithophiles, the ordinary and enstatite ones under 0.1
percent and 0.83 to 0.97 ([R5393: Table 1]), and the paper reads that as the carbonaceous ones forming in the bump and the others inside the gap.

Limits (those of the paper unless noted). One disk model (the Sun's, with its own opacity and temperature, not the repo's disk law), one inclusion size (2.5 mm), a Jupiter that grows from 30 Earth masses and opens
its gap by 0.6 Myr (the gap must open before about 0.7 Myr, and the peak is 4.8, 3.0, 2.2 and 1.7 percent for openings at 0.4, 0.6, 0.8 and 0.9 Myr); the paper's own values for the peak at 3 Myr differ (4.7
percent in section 4.1, 3.4 percent in section 4.3: the second, at the peak's position, is used). The giant orbits tested are 3 to 5.2 AU: a giant nearer than 3 AU (in the Sun's units) is held at the 3 AU value
(`BUMP_SHARE_AT_3_AU`). The gap's width is not given in AU: the paper's gap is a Gaussian in the giant's Hill radius, so the zone between 0.8 and 1.17 times the giant's orbit takes the depleted value.
"""

import math

from planetgen.physics import unit_registry as units, volatile_depletion
from planetgen.util.checks import finite_domain

GAPLESS_POINTS = ((1.5, 0.071), (3.0, 0.019), (4.0, 0.002), (5.0, 1.0e-4))
"""tuple: The inclusion mass fraction of the solids at 1.5, 3, 4 and 5 AU (the last an upper bound, "under 1e-4") of the Sun's disk before a giant opens a gap ([R5393: section 4.1], at 0.5 Myr).
[Stand-in 6.342 DO13, tier T2, tweak L0.]"""

DEPLETED_SHARE = 2.0e-4
"""float: The inclusion mass fraction left inside a giant's gap: 0.02 percent at 2 AU 1.25 Myr after the gap opened ([R5393: section 4.1]); the ordinary and enstatite chondrites have under 0.1 percent
([R5393: Table 1]). [Stand-in 6.342 DO13, tier T2, tweak L0.]"""

BUMP_SHARE_AT_3_AU = 0.034
"""float: The inclusion mass fraction of the pressure maximum of a giant that formed at 3 AU, 3 Myr into the disk: 3.4 weight percent at about 3.6 AU ([R5393: section 4.3]; section 4.1 gives 4.7 percent at 3.0 Myr).
[Stand-in 6.342 DO13, tier T2, tweak L0.]"""

BUMP_DECADES_PER_AU = 1.0
"""float: The orders of magnitude the bump's share falls for each AU (in the Sun's units) farther out the giant forms: "about an order of magnitude for each AU" ([R5393: section 4.3]: 0.4 percent for a
giant at 4 AU, 0.01 percent at 5.2 AU). [Stand-in 6.342 DO13, tier T2, tweak L0.]"""

BUMP_FROM_GIANT = 1.17
BUMP_TO_GIANT = 1.25
"""float: The bump lies from 1.17 to 1.25 times the giant's orbit: 3.5 to 3.75 AU for a giant at 3 AU ([R5393: figure 8 caption]); the density maxima of a gap are at about 0.8 and 1.2 times the orbit ([R5393] after
Lambrechts et al.). [Stand-in 6.342 DO14, tier T3, tweak L1.]"""

GAP_INNER_EDGE = 0.8
"""float: The inside edge of the gap, in units of the giant's orbit (the density maximum inside it is at about 0.8): a zone between this and the bump takes the depleted value. [Stand-in 6.342 DO14, tier T3, tweak L1.]"""

MIN_GIANT_MASS_EARTH = 30.0
"""float: The mass from which a giant opens a gap that holds the inclusions: the 30 Earth masses the paper's Jupiter starts at when its gap opens ([R5393: section 3.1]); a lighter planet is no gap. [Stand-in 6.342 DO14, tier T3, tweak L1.]"""

_earth_to_kg = units.converter("Mearth", "kg")

NEAREST_GIANT_AU = 3.0
"""float: The nearest giant orbit, in the Sun's AU, the bump law was run for (3 to 5.2 AU, [R5393: section 4.3]): a nearer one has the bump of one at this orbit. [Stand-in 6.342 DO14, tier T3, tweak L1.]"""


DRY_TAXA = ("S", "E", "K", "L")
"""tuple: The undifferentiated dry taxa: one grain set (the belt's dry rock with its inclusions) under the label `label` gives."""

ORDINARY_SHARE = 1.0e-3
"""float: The inclusion mass fraction at the top of the ordinary and enstatite chondrites, under 0.1 percent ([R5393: Table 1]). [Stand-in 6.342 DO13, tier T2, tweak L0.]"""

CARBONACEOUS_O_SHARE = 0.01
"""float: The inclusion mass fraction of the CO chondrites, 1 percent (the paper's adopted value, [R5393: Table 1]). [Stand-in 6.342 DO13, tier T2, tweak L0.]"""

CARBONACEOUS_V_SHARE = 0.03
"""float: The inclusion mass fraction of the CV chondrites, 3 percent (the paper's adopted value, [R5393: Table 1]). [Stand-in 6.342 DO13, tier T2, tweak L0.]"""

K_LINE = math.sqrt(ORDINARY_SHARE * CARBONACEOUS_O_SHARE)
L_LINE = math.sqrt(CARBONACEOUS_O_SHARE * CARBONACEOUS_V_SHARE)
"""float: The inclusion shares from which a dry body is K (about 0.32 percent) and L (about 1.7 percent): the geometric middles of the ordinary, CO and CV values above. [Derived: geometric means of the sourced group values.]"""


def label(share, reduced=False):
    """
    The taxon of the undifferentiated dry bodies of a zone with this inclusion share: E for a belt whose dry material formed reduced, else S below `K_LINE`, K from it and L from `L_LINE`. The taxa are labels of
    the grains (the carbonaceous chondrites' inclusions against the ordinary ones'), not draws.
    """
    if not share >= 0.0:
        raise ValueError("the share must be zero or more")
    if reduced:
        return "E"
    return "L" if share >= L_LINE else "K" if share >= K_LINE else "S"


def giants_of(bodies):
    """
    The orbits, AU, that the gap-opening giants among `bodies` (`body_type == 'g'`, `MIN_GIANT_MASS_EARTH` and over) had when they opened their gaps: where each formed (`formation_distance_au`, its present orbit if
    that is not recorded), nearest the star first. The gap's place is where the giant was when the inclusions were held back, not where it ended.
    """
    found = []
    for body in bodies:
        if getattr(body, "body_type", None) != 'g' or not getattr(body, "mass", 0.0) >= _earth_to_kg(MIN_GIANT_MASS_EARTH):
            continue
        found.append(getattr(body, "formation_distance_au", None) or body.distance)
    return tuple(sorted(found))


def _reference_au(distance_au, snow_line_au):
    """The distance in the Sun's units: scaled by the star's snow line over the Sun's."""
    return distance_au * volatile_depletion.REFERENCE_SNOW_LINE_AU / snow_line_au


@finite_domain()
def gapless_share(distance_au, snow_line_au):
    """The inclusion mass fraction of the solids at `distance_au` round a star with its snow line at `snow_line_au` before any giant opened a gap: log-log between the paper's points of `GAPLESS_POINTS`."""
    if not (distance_au > 0.0 and snow_line_au > 0.0):
        raise ValueError("the distance and the snow line must be positive")
    d = _reference_au(distance_au, snow_line_au)
    points = GAPLESS_POINTS
    if d <= points[0][0]:
        return points[0][1]
    if d >= points[-1][0]:
        return points[-1][1]
    for (d0, x0), (d1, x1) in zip(points, points[1:]):
        if d <= d1:
            t = (math.log(d) - math.log(d0)) / (math.log(d1) - math.log(d0))
            return math.exp(math.log(x0) + t * (math.log(x1) - math.log(x0)))
    return points[-1][1]


@finite_domain()
def bump_share(giant_au, snow_line_au):
    """The inclusion mass fraction of the pressure maximum outside a giant at `giant_au`: `BUMP_SHARE_AT_3_AU` for one at the nearest orbit of the law, a decade lower for each AU (the Sun's units) farther out."""
    if not (giant_au > 0.0 and snow_line_au > 0.0):
        raise ValueError("the giant's orbit and the snow line must be positive")
    reference = max(_reference_au(giant_au, snow_line_au), NEAREST_GIANT_AU)
    return max(BUMP_SHARE_AT_3_AU * 10.0 ** (-BUMP_DECADES_PER_AU * (reference - NEAREST_GIANT_AU)), GAPLESS_POINTS[-1][1])


@finite_domain()
def share(distance_au, snow_line_au, giants_au=()):
    """
    The inclusion mass fraction of the solids at `distance_au` round a star whose snow line is `snow_line_au` and whose gap-opening giants (`MIN_GIANT_MASS_EARTH` and over) orbit at `giants_au`.

    A zone inside a giant's gap (from `GAP_INNER_EDGE` of its orbit in to the bump) or in the disk inside it has `DEPLETED_SHARE`; one in a giant's bump (`BUMP_FROM_GIANT` to `BUMP_TO_GIANT` times its orbit) has
    the bump's (the highest of several); any other has the gapless profile. A zone inside a giant's orbit and not in another's bump is the depleted one.
    """
    if not (distance_au > 0.0 and snow_line_au > 0.0):
        raise ValueError("the distance and the snow line must be positive")
    giants = tuple(giants_au)
    if any(not a > 0.0 for a in giants):
        raise ValueError("a giant's orbit must be positive")
    bumps = [bump_share(a, snow_line_au) for a in giants if BUMP_FROM_GIANT * a <= distance_au <= BUMP_TO_GIANT * a]
    if bumps:
        return max(bumps)
    if any(distance_au < BUMP_FROM_GIANT * a for a in giants):
        return DEPLETED_SHARE
    return gapless_share(distance_au, snow_line_au)
