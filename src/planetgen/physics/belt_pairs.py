# planetgen/physics/belt_pairs.py

"""
The pairs of near-equal bodies among the stored members of a belt (GEN.2004, slice b; Boss, 3:16 PM EST on 2026-12-09: "Yes, belt members too")
===============================================================================================================================================

About a fifth of the cold classical bodies of the Kuiper belt are binaries whose two members are alike in size (`small_body_pairs`, [R4207] via [R3304]). A belt stores its heaviest bodies as rows
(`AsteroidBelt.members`, the ledger's cut); this module says which pairs of those rows are such binaries. A pair here is two rows the belt already holds, not a row and a new body: the belt's ledger
fixes the masses, and a body made on top of it would add mass the ledger does not hold.

1. **The pass** goes down the rows heaviest first. Each row not yet claimed whose population (`hosting_gate.population_of`) makes pairs (`small_body_pairs.makes_pairs`) is the heavier member of a
   pair with the chance the gate gives its population (`hosting_gate.satellite_share`, 0.22 for a cold trans-neptunian body over its size cut). A claimed row leaves the pass, so about that share of
   the objects still standing (a pair counts as one) is a pair: about a fifth of the cold objects, and about a third of the cold bodies.
2. **The partner** is drawn from the ratio law (`small_body_pairs.diameter_ratio`): the unclaimed lighter row of the same population whose ratio of radii is nearest the drawn one, within the law's
   range. A row with no partner in range stays single (the share of the bodies in pairs falls a little under the gate's share, and a census says by how much).
3. **The orbit** the pair keeps in the belt is the heavier row's: the two rows carry the one orbit of the center they go round (distance, eccentricity, inclination, node, periapsis, anomaly), so the
   lighter row's own draw of those is replaced. The two stay `separation_m` apart (`small_body_pairs.separation_m`), go round in `period_s`, and each is `offset_m` from the center.
4. **The draws** come from a stream of their own (the belt's pair stream), three numbers for every row in rank order, claimed or not, so the pass does not move any other draw of the belt and the
   numbers a row uses do not depend on which rows were claimed before it.

Each row of a pair gets `pair_rank` (the rank of the other), `pair_separation_m`, `pair_period_s`, `pair_eccentricity` and `pair_offset_m`; every other row gets `None` for all five.

Use:

    rows = pair_members(rows, star_mass_kg, snow_line_au, stream.random)
"""

from planetgen.physics import hosting_gate, small_body_pairs
from planetgen.physics import unit_registry as units
from planetgen.util.checks import finite_domain

PAIR_KEYS = ("pair_rank", "pair_separation_m", "pair_period_s", "pair_eccentricity", "pair_offset_m")
"""tuple: The keys a member row carries for its pair, `None` when it has none."""

ORBIT_KEYS = ("distance_au", "eccentricity", "inclination_deg", "node_deg", "periapsis_deg", "anomaly_deg")
"""tuple: The orbit elements of a member row; the lighter row of a pair takes the heavier row's."""

DRAWS_PER_ROW = 3
"""int: The uniform numbers the pair stream gives each row: whether it is the heavier of a pair, the ratio, the separation (numerical, derived from the pass). [Tier T9, tweak L0.]"""

_au_to_m = units.converter("au", "m")
_km_to_m = units.converter("km", "m")


class BeltPairError(ValueError):
    """Rows or a star the pass cannot be run on."""


def no_pair():
    """The pair fields of a row that has no pair."""
    return {key: None for key in PAIR_KEYS}


def population_of_row(row, snow_line_au):
    """What the hosting gate calls the stored member `row` of a belt round a star with `snow_line_au` (`hosting_gate.population_of`): a body at or past the snow line is in the cold zone."""
    return hosting_gate.population_of(row["radius_km"], row["distance_au"] >= snow_line_au, row["distance_au"], snow_line_au, row["inclination_deg"])


def _host_of(row, population, star_mass_kg):
    return hosting_gate.Host(population, 2.0 * _km_to_m(row["radius_km"]), row["mass_kg"], parent_mass_kg=star_mass_kg, orbit_radius_m=_au_to_m(row["distance_au"]),
                             eccentricity=row["eccentricity"])


def _partner(rows, i, populations, claimed, target):
    """The index of the unclaimed row after `i` of the same population whose ratio of radii to row `i` is in the ratio law's range and nearest `target`, or `None`."""
    low, high = small_body_pairs.COLD_DIAMETER_RATIO_RANGE
    best, best_gap = None, None
    for j in range(i + 1, len(rows)):
        if j in claimed or populations[j] != populations[i]:
            continue
        ratio = rows[j]["radius_km"] / rows[i]["radius_km"]
        if not low <= ratio <= high:
            continue
        gap = abs(ratio - target)
        if best_gap is None or gap < best_gap:
            best, best_gap = j, gap
    return best


@finite_domain()
def pair_members(rows, star_mass_kg, snow_line_au, uniform):
    """
    The member rows `rows` (heaviest first, as `AsteroidBelt.members` has them) with the pairs of their cold bodies made (see the module text).

    Args:
        rows (list): The member dicts of a belt, heaviest first, each with `mass_kg`, `radius_km` and the orbit elements of `ORBIT_KEYS`; none is changed.
        star_mass_kg (float): The mass of the star the belt orbits, kg.
        snow_line_au (float): The star's snow line, AU.
        uniform (callable): The belt's pair stream: a call gives the next uniform number in [0, 1).

    Returns:
        list: New dicts in the same order, each with the five `PAIR_KEYS`; a pair's two rows share the heavier row's orbit and each other's `pair_rank`.
    """
    if not (star_mass_kg > 0.0 and snow_line_au > 0.0):
        raise BeltPairError("the star's mass and snow line must be positive")
    rows = [dict(row, **no_pair()) for row in rows]
    draws = [tuple(uniform() for _ in range(DRAWS_PER_ROW)) for _ in rows]
    populations = [population_of_row(row, snow_line_au) for row in rows]
    claimed = set()
    for i, row in enumerate(rows):
        population = populations[i]
        if i in claimed or not small_body_pairs.makes_pairs(population):
            continue
        share = hosting_gate.satellite_share(_host_of(row, population, star_mass_kg))
        chance, u_ratio, u_separation = draws[i]
        if not share or chance >= share:
            continue
        j = _partner(rows, i, populations, claimed, small_body_pairs.diameter_ratio(u_ratio))
        if j is None:
            continue
        other = rows[j]
        pair = small_body_pairs.pair_of(row["mass_kg"], _km_to_m(row["radius_km"]), other["mass_kg"], _km_to_m(other["radius_km"]), star_mass_kg, _au_to_m(row["distance_au"]),
                                        u_separation, row["eccentricity"])
        if pair is None:
            continue
        claimed.add(j)
        for key in ORBIT_KEYS:
            other[key] = row[key]
        row.update(pair_rank=other["rank"], pair_separation_m=pair.separation_m, pair_period_s=pair.period_s, pair_eccentricity=pair.eccentricity, pair_offset_m=pair.heavier_offset_m)
        other.update(pair_rank=row["rank"], pair_separation_m=pair.separation_m, pair_period_s=pair.period_s, pair_eccentricity=pair.eccentricity, pair_offset_m=pair.lighter_offset_m)
    return rows
