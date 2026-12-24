# planetgen/generation/belt_planets.py

"""
The heaviest round members of a belt become planets (GEN.1510; Boss, 2026-11-09, 6:08 PM EST and his answers of 2026-11-10; the design is `reports/belt-bodies-as-planets-2026-11-09.md`)
=====================================================================================================================================================================================

A belt stores the bodies of its ledger as members (`AsteroidBelt.members`, GEN.1070), each with its mass, orbit, composition and a status (`body_status`: `minor body`, `dwarf planet`, `planet`). A body that is round has the
conditions of a planet of Class D at least, and Boss's rule is that it is made the way a planet is made, not a second way. The generator cannot make every round member of a belt (a belt stores up to 300, and a
planet takes a tenth of a second), so each belt promotes its `tuning.BELT_PLANETS_PER_BELT` heaviest round members (ten); the others stay members.

What a promoted member is:

* **A planet of its star** (`Planet`), made by the planet generator with the member's mass, orbit (eccentricity, plane, node, periapsis, place on the orbit) and shares of rock, metal, water and ice given and everything
  else drawn as for any planet: the air it holds (none, mostly), its interior, surface, spin, ring, field, moons, class and life. The planet draws from a stream of its own, keyed on the belt and the member's rank, so
  a promoted body never moves the draws of the system round it. It keeps the pair `belt_order` and `belt_rank`, the belt's place among its star's belts and the member's rank in it, which is how a body caught from a belt is
  named too (`irregular_moons`), so the member's designation and page still resolve.
* **In distance order among its star's planets.** The planets and belts of a star are one list in order of distance; the promoted bodies are put in by their semi-major axes, so the planets after them are numbered after them
  (their names, and the order they are stored in, move; `names.bodies.name_bodies` numbers them in the order they stand). They are exempt from the spacing of the slots (`validation.slot_planets`): they orbit inside the
  belt, on the orbits the belt gave them.
* **Out of the belt.** The member leaves the belt's members (its rank is not used again) and its mass leaves the belt's (`mass_kg`), so the belt and the planets made of it add up to the belt that was drawn. The belt's
  largest body (`largest_body_km`) is the largest member it still holds (GEN.1561: it was the drawn body's, a planet now), for every belt with members, promoted from or not (GEN.1605: the size
  law's figure is the heaviest body at the law's density, the member's is at its own taxon's, up to 15 percent apart); its other numbers are as they were drawn.
* **No member is over the oligarch mass** (GEN.1561, changed 2026-12-23). The belt's ledger holds no body heavier than the isolation mass of its stretch (`belt_ledger.max_body_kg`): a body of that mass would have cleared the stretch, and a real belt holds none near it (the main belt and the Kuiper belt with its largest objects hold 4.0e-4 and 2.0e-2 Earth masses, R3539). The mass the size law put above it stays in the belt's remainder. (Before, such members were all made planets: a metal-poor star's thin disk has a tiny isolation mass and its belt was drawn heavy, so one system held 194 planets of a fifth of Ceres' mass.)

It runs once, when the planets, belts and ages of the system are final and before the irregular moons are given (`StarSystem._add_irregular_moons`), so a promoted planet can catch moons by the same rule as any planet, and
no body that a planet caught from the belt (status `moon`) is promoted. The first settle pass (`StarSystem._settle_to_final_age`) is over by then, so a promoted planet is given its own (`StarSystem._settle_promoted`, GEN.1668): the tides of its orbit, its envelope and end stages, then the tilt range and chaotic-tilt check (`settle_obliquity`) and the locked moons' Cassini states (`settle_moon_tilts`) against the modes of all its star's planets. The secular exchange and the Kozai pumping are not run again. A belt that was read back from a store holds the members it was saved with, minus the promoted ones; promoting is only done by generation.
"""

from planetgen import tuning
from planetgen.generation import irregular_moons, late_accretion, validation
from planetgen.generation.planet import Planet
from planetgen.physics import belt_ledger, body_status, orbits
from planetgen.util import draw, log

TRIES_PER_PLANET = 2
"""int: How many members a belt tries, at most, for each planet it may promote (`promote`). A stand-in search bound (it limits the work, it is not a physical quantity)."""

ROUND_STATUSES = (body_status.DWARF_PLANET, body_status.PLANET)
"""tuple: The statuses of a member that is round (`body_status`): the ones that can be promoted."""


def in_ring(belt, member):
    """
    True when the whole orbit of `member` lies between the limits of `belt`: its closest and farthest points, `a (1 - e)` and `a (1 + e)` AU, are inside `lower_limit` and `upper_limit`. A member on a long ellipse that leaves the ring crosses the planets
    and belts beside it, and the ring is what the system generator has cleared of them, so it stays a member of the belt (a population that crosses what is round it) and is not made a planet.
    """
    distance, eccentricity = member["distance_au"], member.get("eccentricity") or 0.0
    return distance * (1.0 - eccentricity) >= belt.lower_limit and distance * (1.0 + eccentricity) <= belt.upper_limit


def clear_of_planets(star, member, order, planets):
    """
    True when `member` stands `tuning.MUTUAL_HILL_RADII_SEPARATION` mutual Hill radii ([R1583], `orbits.mutual_hill_radius_au`) from every planet of `planets` that did not come from the belt `order`, as the planets of the star stand from each other
    (`validation.min_distance_after_au`): a body of the ring keeps that room from the planets beside it, and one that is closer stays a member. The planets of its own belt are the ring and are not asked.
    """
    for planet in planets:
        if planet.body_type == 'a' or planet.belt_order == order:
            continue
        hill = orbits.mutual_hill_radius_au(member["mass_kg"], planet.mass, member["distance_au"], planet.distance, star.mass)
        if abs(member["distance_au"] - planet.distance) < tuning.MUTUAL_HILL_RADII_SEPARATION * hill:
            return False
    return True


def chosen(belt, limit=None):
    """
    The members of `belt` to promote: the `limit` (default `tuning.BELT_PLANETS_PER_BELT`) heaviest that are round and whose whole orbit lies inside the belt's ring, heaviest first. A member a planet caught (status `moon`) is a moon and is not one.
    """
    limit = tuning.BELT_PLANETS_PER_BELT if limit is None else limit
    round_ones = [member for member in belt.members if member["status"] in ROUND_STATUSES and in_ring(belt, member)]
    return sorted(round_ones, key=lambda member: (-member["mass_kg"], member["rank"]))[:max(limit, 0)]


def largest_left_km(belt):
    """The diameter in km of the largest member `belt` still holds (a member a planet caught, status `moon`, is not one), 0.0 for a belt with none left."""
    return max((2.0 * member["radius_km"] for member in belt.members if member["status"] != body_status.MOON), default=0.0)


def _stream_of(star, belt, member):
    """The stream of one member's planet: keyed on the belt and the member's rank, so a promoted body never moves the draws of the system round it."""
    return draw.Stream(f"belt-planet:{belt.distance!r}:{belt.lower_limit!r}:{star.mass!r}:{member['rank']}")


def planet_of(system, star, belt, order, member):
    """
    The planet the member `member` of `belt` (the `order`-th of the belts of its star) becomes: made by the planet generator from a stream of its own, with the member's mass, orbit and makeup.
    """
    with draw.bound(_stream_of(star, belt, member)):
        return Planet(system.system_config, star, star.habitable_zone, member["distance_au"], mass=member["mass_kg"], belt_member=member, belt_order=order)


def planet_of_deferred(system, star, belt, order, member):
    """
    The same planet as `planet_of`, built as every planet of the system is (`defer_climate`, GEN.1282): its mass and orbit only, with no air, class or moons yet. `finish_planet` makes them, from the same stream,
    once the late accretion the system gives it is known (PERF.290).
    """
    with draw.bound(_stream_of(star, belt, member)):
        return Planet(system.system_config, star, star.habitable_zone, member["distance_au"], mass=member["mass_kg"], belt_member=member, belt_order=order, defer_climate=True)


def finish_planet(system, star, belt, member, planet, made):
    """
    The air, the class and the moons of a planet `planet_of_deferred` made, from the stream of its member: the way the planets of the system are finished (`StarSystem._settle_to_final_age`, PERF.271), the air made
    once with the late accretion the system gives the body now (`late_accretion.percent_in`, over the planets of the system, those promoted already and the planet itself) instead of the law's draw and again at
    `late_accretion.apply`. A planet whose system bars habitable worlds was built whole (`Planet.__init__`), and this does nothing for it.
    """
    if planet.build.deferred_climate is None:
        return
    with draw.bound(_stream_of(star, belt, member)):
        planet.build.late_accreted_percent = late_accretion.percent_in(planet, [*system.all_planets, *made, planet], system.lost_reservoirs)
        planet.finish_climate(bare_moons=False)


def _mass_after(belt, member):
    """
    The belt's mass once `member` has left it (GEN.1924). A member is part of the belt's mass, so one heavier than what the belt holds (past the ledger's own tolerance, `belt_ledger.SOLVE_TOLERANCE`
    of the member) means the belt's mass and its members were settled for different places: a fault to raise, not to clamp to 0. Rounding under that tolerance leaves 0.
    """
    left = belt.mass_kg - member["mass_kg"]
    if left < -belt_ledger.SOLVE_TOLERANCE * member["mass_kg"]:
        raise ValueError(f"belt at {belt.distance:.6g} AU holds {belt.mass_kg:.6g} kg but its member of rank {member['rank']} has {member['mass_kg']:.6g} kg: mass and members are not of the same belt")
    return max(left, 0.0)


def promote(system, star, bodies):
    """
    Promotes the round members of every belt in `bodies` (one star's planets and belts, in orbital order): makes their planets, takes them out of their belts' members and masses and puts them in `bodies` by distance.
    A member whose planet the planet generator does not call round (it has no class: its own roundness ratio under 1, as for a member only just over the round mass, or its orbit reaches beyond the farthest orbit the star keeps, `StarSystem._orbit_ceiling_au` (the star's stable limit and the place's survival limit, GEN.325), as a member on a long ellipse at the belt's edge can) stays a member, and the next heaviest is tried,
    to at most twice the limit of tries a belt, so every promoted body is a planet with a class.

    Returns:
        list: The new planets, in the order they were made (belt by belt, heaviest first).
    """
    made = []
    ceiling = system._orbit_ceiling_au(star)        # the star's own ceiling and the place's survival limit (GEN.325), the one the slots keep
    for order, belt in irregular_moons.belts_of(bodies).items():
        taken = 0
        limit = max(tuning.BELT_PLANETS_PER_BELT, 0)
        for member in chosen(belt, limit * TRIES_PER_PLANET):
            if taken >= limit:
                break
            if not clear_of_planets(star, member, order, [*bodies, *made]):
                continue
            planet = planet_of_deferred(system, star, belt, order, member)
            finish_planet(system, star, belt, member, planet, made)
            if planet.planet_class is None or validation.reach_au(planet) > ceiling * (1 + validation.RELATIVE_TOLERANCE):
                continue
            taken += 1
            made.append(planet)
            belt.members.remove(member)
            belt.mass_kg = _mass_after(belt, member)
            log.choice("Belt member made a planet", f"rank {member['rank']} of the belt at {belt.distance:.4g} AU",
                       f"{member['mass_kg']:.3g} kg at {member['distance_au']:.4g} AU, {member['status']}, class {planet.planet_class}")
        largest = largest_left_km(belt)
        if largest > 0.0:
            belt.largest_body_km = largest       # GEN.1561, GEN.1605: the belt's largest body is the largest member it holds, the figure its members list shows
    if made:
        bodies[:] = sorted([*bodies, *made], key=lambda body: body.distance)
    return made
