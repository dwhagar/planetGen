# planetgen/physics/small_body_pairs.py

"""
Pairs of small bodies of near-equal size: the laws of a cold classical pair (GEN.2004, slice a)
==============================================================================================

About a fifth of the cold classical bodies of the Kuiper belt are binaries (22 percent, [R4207] via [R3304]; "about 20 percent" for the bodies of absolute magnitude over 6.15, [R5398]), and the two members of
those binaries are alike in size: the brightness difference of the members of the cold classical binaries of the survey runs from 0 to 1.2 magnitudes, which at one albedo is a ratio of diameters of 1 down to 0.575, and 20
of 24 binaries are over 0.7. They are not a body with a small moon. Boss's answers (12:19 PM EST on 12-03, then 4:46 PM EST on 12-04) build them as a pair, two equal bodies on a shared center,
neither the other's satellite.

**What this module gives.** The laws of such a pair, as pure functions of the draws a caller makes (the caller owns the random streams, as `rogue_pairs` leaves them to its caller), and no wiring:

* `makes_pairs(population)`: which populations of the hosting gate (`hosting_gate.SATELLITE_SHARE_CLASSES`) get a pair for the binary they draw. Only `trans-neptunian-cold` does; the others keep the one small satellite
  of `planets.generate_moons` (GEN.1996), until the fission law of GEN.2002 adds the pairs of the inner and belt populations to this module.
* `diameter_ratio` and `mass_ratio`: the lighter member over the heavier, by diameter and by mass at one density.
* `separation_m`: the distance between the two members, log-uniform between `SEPARATION_HILL_RANGE` of the pair's Hill radius about the star, held outside contact and inside the stable zone (the Domingos limit,
  `clearance_ledger.moon_hill_fraction`).
* `period_s` (Kepler's third law with both masses, `relations.orbital_period`) and `barycenter_offsets_m` (each member's distance from the center they go round).
* `draw_pair`: all of it for one heavier member, as a `Pair`.

**The companion's mass.** The heavier member is the body the caller already has (a belt member of the ledger, or a promoted planet); the lighter one is made from it by `mass_ratio`, at the heavier one's density: the cold
classicals of a binary have the same colour, so the same makeup [R5398], and the caller's planet generator then gives the lighter member its own interior, surface and spin from that mass and density.

**The orbit.** Circular (`ECCENTRICITY`): the observed ones of the large systems are near circular (0.0009 to 0.021) and the wide ones have no read distribution [R5398]; the tide settles a tight pair on its own
(`orbit_elements.settled_eccentricity`), which the caller runs.

Stand-ins are the rows PR1 to PR4 of `docs/design/research/gap-filling-plan.md` section 6.345.
"""

from dataclasses import dataclass

from planetgen.physics import clearance_ledger, relations
from planetgen.util.checks import finite_domain

PAIR_POPULATIONS = ("trans-neptunian-cold",)
"""tuple: The populations of the hosting gate whose binary is a pair of near-equal members. Source tier T3, tweak level L1 (row PR1)."""
COLD_DIAMETER_RATIO_RANGE = (0.575, 1.0)
"""tuple: The ratio of the lighter member's diameter to the heavier one's of a cold classical pair, drawn uniformly between the two: the brightness difference of the 24 cold classical binaries of the survey is 0 to 1.2
magnitudes ([R4207] via [R3304]), a diameter ratio of 1 to 0.575 at one albedo; 71 percent of the draws are over 0.7 against 20 of the 24 observed, inside the error of 24 binaries. Source tier T3, tweak level L1 (row PR1)."""
SEPARATION_HILL_RANGE = (0.001, 0.1)
"""tuple: The range of the distance between the two members, in Hill radii of the pair about the star, drawn log-uniform: the close binaries are under 0.1, the widest over about 0.05, and the satellites of the large systems at
0.002 to 0.005 [R5398]; the survey gives no debiased distribution. Source tier T7, tweak level L2 (row PR2)."""
ECCENTRICITY = 0.0
"""float: The eccentricity of the pair's mutual orbit when it is made (the tide settles it after): the large systems are near circular (0.0009 to 0.021) and the wide binaries have no read distribution [R5398]. Source tier T7, tweak level L3 (row PR3)."""
DENSITY_RATIO = 1.0
"""float: The density of the lighter member over the heavier one's when the lighter member's mass is made (same colour, so the same makeup [R5398]). Source tier T7, tweak level L0 (row PR4)."""


class PairError(ValueError):
    """An input the model cannot use."""


@dataclass(frozen=True)
class Pair:
    """
    One pair of near-equal members, the heavier first.

    Attributes:
        heavier_kg, lighter_kg (float): The masses, kg.
        diameter_ratio, mass_ratio (float): The lighter member over the heavier one, by diameter and by mass.
        heavier_radius_m, lighter_radius_m (float): The radii, m (the lighter at the heavier one's density times `DENSITY_RATIO`).
        separation_m (float): The distance between the two, m (the semi-major axis of the mutual orbit).
        period_s (float): The period of the mutual orbit, s.
        heavier_offset_m, lighter_offset_m (float): Each member's distance from the center they go round, m.
        hill_fraction (float): The separation over the pair's Hill radius about the star.
        eccentricity (float): The mutual orbit's eccentricity when made.
    """

    heavier_kg: float
    lighter_kg: float
    diameter_ratio: float
    mass_ratio: float
    heavier_radius_m: float
    lighter_radius_m: float
    separation_m: float
    period_s: float
    heavier_offset_m: float
    lighter_offset_m: float
    hill_fraction: float
    eccentricity: float


def makes_pairs(population):
    """Whether the binary of a body of this hosting-gate `population` is a pair of near-equal members (`PAIR_POPULATIONS`)."""
    return population in PAIR_POPULATIONS


def _unit(draw, name):
    if not 0.0 <= draw < 1.0:
        raise PairError(f"the {name} draw must be in [0, 1)")


@finite_domain()
def diameter_ratio(draw):
    """The lighter member's diameter over the heavier one's of a cold classical pair at the uniform `draw`: uniform in `COLD_DIAMETER_RATIO_RANGE`."""
    _unit(draw, "ratio")
    low, high = COLD_DIAMETER_RATIO_RANGE
    return low + (high - low) * draw


@finite_domain()
def mass_ratio(diameter_ratio_):
    """The lighter member's mass over the heavier one's for a ratio of diameters at one density (`DENSITY_RATIO`): the cube of the ratio of diameters, times the density ratio."""
    if not 0.0 < diameter_ratio_ <= 1.0:
        raise PairError("the diameter ratio must be over 0 and at most 1")
    return diameter_ratio_ ** 3 * DENSITY_RATIO


@finite_domain()
def separation_m(draw, heavier_radius_m, lighter_radius_m, total_mass_kg, star_mass_kg, orbit_radius_m, orbit_eccentricity=0.0):
    """
    The distance between the two members, m: log-uniform in `SEPARATION_HILL_RANGE` of the pair's Hill radius about the star at the uniform `draw`, never under contact (the two radii) and never over the
    stable limit (`clearance_ledger.moon_hill_fraction` of the Hill radius).

    Args:
        draw (float): A uniform number in [0, 1).
        heavier_radius_m, lighter_radius_m (float): The radii, m.
        total_mass_kg (float): The pair's mass, kg.
        star_mass_kg (float): The mass the pair goes round, kg.
        orbit_radius_m (float): The pair's semi-major axis about the star, m.
        orbit_eccentricity (float): The pair's eccentricity about the star (the Hill radius is at its pericenter, as `hosting_gate.hill_radius_m` takes it).

    Returns:
        float: The separation, or `None` when the stable zone holds no orbit outside contact (no pair is made).
    """
    _unit(draw, "separation")
    if not (heavier_radius_m > 0.0 and lighter_radius_m > 0.0 and total_mass_kg > 0.0 and star_mass_kg > 0.0 and orbit_radius_m > 0.0):
        raise PairError("the radii, masses and orbit must be positive")
    hill = relations.hill_radius(orbit_radius_m * (1.0 - orbit_eccentricity), total_mass_kg, star_mass_kg)
    fraction, _extrapolated = clearance_ledger.moon_hill_fraction(orbit_eccentricity)
    contact = heavier_radius_m + lighter_radius_m
    low_hill, high_hill = SEPARATION_HILL_RANGE
    ceiling = min(high_hill * hill, fraction * hill)
    floor = max(low_hill * hill, contact)
    if not floor < ceiling:
        return None
    return floor * (ceiling / floor) ** draw


@finite_domain()
def period_s(separation_m_, heavier_kg, lighter_kg):
    """The period of the two members round their center, s: Kepler's third law with both masses (`relations.orbital_period`)."""
    if not (separation_m_ > 0.0 and heavier_kg > 0.0 and lighter_kg > 0.0):
        raise PairError("the separation and the masses must be positive")
    return relations.orbital_period(separation_m_, heavier_kg + lighter_kg)


@finite_domain()
def barycenter_offsets_m(separation_m_, heavier_kg, lighter_kg):
    """Each member's distance from the center the two go round, m: `(heavier, lighter)`, the heavier one nearer by the lighter one's share of the pair's mass."""
    if not (separation_m_ > 0.0 and heavier_kg > 0.0 and lighter_kg > 0.0):
        raise PairError("the separation and the masses must be positive")
    total = heavier_kg + lighter_kg
    return separation_m_ * lighter_kg / total, separation_m_ * heavier_kg / total


def pair_of(heavier_kg, heavier_radius_m, lighter_kg, lighter_radius_m, star_mass_kg, orbit_radius_m, draw_separation, orbit_eccentricity=0.0):
    """
    The pair of two bodies the caller already has (two stored members of a belt, GEN.2004 slice b): the ratios are the bodies' own, the separation from the separation law, the period and the
    offsets from both masses.

    Args:
        heavier_kg, heavier_radius_m, lighter_kg, lighter_radius_m (float): The two bodies, kg and m, the heavier first.
        star_mass_kg, orbit_radius_m, orbit_eccentricity (float): The orbit of the pair's center about the star.
        draw_separation (float): A uniform number in [0, 1) from the caller's own stream.

    Returns:
        Pair: The pair, or `None` when no orbit fits (a pair too close to the star's Hill limit for its size).
    """
    if not (heavier_kg >= lighter_kg > 0.0 and heavier_radius_m >= lighter_radius_m > 0.0):
        raise PairError("the heavier body comes first, and both have a positive mass and radius")
    total = heavier_kg + lighter_kg
    separation = separation_m(draw_separation, heavier_radius_m, lighter_radius_m, total, star_mass_kg, orbit_radius_m, orbit_eccentricity)
    if separation is None:
        return None
    heavier_offset, lighter_offset = barycenter_offsets_m(separation, heavier_kg, lighter_kg)
    hill = relations.hill_radius(orbit_radius_m * (1.0 - orbit_eccentricity), total, star_mass_kg)
    return Pair(heavier_kg, lighter_kg, lighter_radius_m / heavier_radius_m, lighter_kg / heavier_kg, heavier_radius_m, lighter_radius_m, separation,
                period_s(separation, heavier_kg, lighter_kg), heavier_offset, lighter_offset, separation / hill, ECCENTRICITY)


def draw_pair(heavier_kg, heavier_radius_m, star_mass_kg, orbit_radius_m, draw_ratio, draw_separation, orbit_eccentricity=0.0):
    """
    The pair a cold classical binary is, for the heavier member the caller has: the lighter member from the ratio law, the separation from the separation law, the period and the offsets from both masses.

    Args:
        heavier_kg, heavier_radius_m (float): The member the caller has, kg and m.
        star_mass_kg, orbit_radius_m, orbit_eccentricity (float): The orbit of the pair about the star.
        draw_ratio, draw_separation (float): Two uniform numbers in [0, 1) from the caller's own stream.

    Returns:
        Pair: The pair, or `None` when no orbit fits (a pair too close to the star's Hill limit for its size).
    """
    ratio = diameter_ratio(draw_ratio)
    q = mass_ratio(ratio)
    return pair_of(heavier_kg, heavier_radius_m, heavier_kg * q, heavier_radius_m * ratio, star_mass_kg, orbit_radius_m, draw_separation, orbit_eccentricity)
