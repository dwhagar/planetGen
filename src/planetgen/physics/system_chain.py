# planetgen/physics/system_chain.py

"""
The pure core of the mass chain's system step: the heaviest first, the barycentre sums, and the state-preserving change of a body's parent (GEN.581, GEN.583, GEN.576 pure half)
==========================================================================================================================================================================

Every body with mass is a point (GEN.565) whose state is held relative to its parent (`docs/design/architecture/unified-system-barycentre.md` sections 10 and 11). Three operations on those points
belong to no one object, so they are functions of plain states here, the one place every caller reads them from (the pair builder of GEN.555, `populate(host)` of GEN.556, the scatter tree's `place`,
the ejection of GEN.291, a capture and a merger):

* **`primary_first(bodies)`** (GEN.581): the heaviest branch is the primary and the others follow it, by mass and then by identifier, so the answer does not depend on the order the bodies are listed in
  and a second call on its own answer changes nothing. Four copies of the swap (the tree's `place`, `system.py`, `wide_binary.py`, `binary.py`) retire to it.
* **`barycentre(bodies)` and `offsets(bodies)`** (GEN.576, the pure half of `system(host)`): the mass-weighted centre of a group, and each body's state about it; the central object's offset is
  `-sum(m_i rel_i) / M` and the mass-weighted offsets of a group sum to zero. The sums are exact (`math.fsum`) and taken in identifier order, so the same bodies in any order give the same bits.
* **`reparent(body, old_parent, new_parent)`** (GEN.583): the state-preserving change of a body's parent. No body moves: the body's state relative to the new parent is its state relative to the old one less
  the new parent's, so its absolute position and velocity are the same before and after. `orbits_about` hands the result to `orbit_value.Orbit` (the central parameter G (M + m) of the pair) for each body.

Nothing here draws a random number. Units are metres, seconds and kilograms; a state is a `Body`: the identifier, the mass and the position and velocity in one common frame (relative to any one origin; the
functions only take differences and mass-weighted sums, so which origin does not matter).
"""

import dataclasses
import math

from planetgen.physics import constants, orbit_value


class ChainError(ValueError):
    """A group that cannot be ordered, summed or moved to a new parent."""


@dataclasses.dataclass(frozen=True)
class Body:
    """A body of a group: its `uid` (printed form), its `mass_kg` and its `position_m` and `velocity_m_s` in the group's common frame."""

    uid: str
    mass_kg: float
    position_m: tuple
    velocity_m_s: tuple

    def __post_init__(self):
        if not self.mass_kg > 0.0 or not math.isfinite(self.mass_kg):
            raise ChainError(f"a body has a positive finite mass, got {self.mass_kg!r}")
        if len(self.position_m) != 3 or len(self.velocity_m_s) != 3 or not all(math.isfinite(v) for v in (*self.position_m, *self.velocity_m_s)):
            raise ChainError("a body's state is three finite numbers each for position and velocity")


def primary_first(bodies):
    """The `bodies` heaviest first, equal masses by `uid` (GEN.581): the same answer in whatever order they are listed, and the same again when it is asked of its own answer."""
    bodies = tuple(bodies)
    if len({body.uid for body in bodies}) != len(bodies):
        raise ChainError("the bodies of a group have distinct identifiers")
    return tuple(sorted(bodies, key=lambda body: (-body.mass_kg, body.uid)))


def _weighted(bodies, pick):
    """The mass-weighted mean of `pick(body)` (a triple) over `bodies`, exact sums taken in identifier order."""
    ordered = sorted(bodies, key=lambda body: body.uid)
    total = math.fsum(body.mass_kg for body in ordered)
    return tuple(math.fsum(body.mass_kg * pick(body)[axis] for body in ordered) / total for axis in range(3)), total


def barycentre(bodies):
    """`(position_m, velocity_m_s, mass_kg)` of the centre of mass of `bodies` (GEN.576)."""
    if not bodies:
        raise ChainError("a group has at least one body")
    position, mass = _weighted(bodies, lambda body: body.position_m)
    velocity, _ = _weighted(bodies, lambda body: body.velocity_m_s)
    return position, velocity, mass


def offsets(bodies):
    """Each body's state about the group's barycentre, heaviest first: a tuple of `Body` with the position and velocity less the barycentre's (GEN.576). The first is the central object, whose
    offset is `-sum(m_i rel_i) / M`; the mass-weighted offsets of the whole sum to zero."""
    position, velocity, _ = barycentre(bodies)
    return tuple(dataclasses.replace(body, position_m=tuple(a - b for a, b in zip(body.position_m, position)),
                                     velocity_m_s=tuple(a - b for a, b in zip(body.velocity_m_s, velocity))) for body in primary_first(bodies))


def reparent(body, old_parent, new_parent):
    """
    `body`'s state about `new_parent` when it was held about `old_parent` (GEN.583): both are `Body`s whose states are about the same origin (`old_parent` may be `None` for a body held in the
    frame itself), so nothing moves and the absolute position and velocity are the same. The new parent is not the body.
    """
    if body.uid == new_parent.uid:
        raise ChainError("a body cannot become its own parent")
    return dataclasses.replace(body, position_m=tuple(a - b for a, b in zip(body.position_m, new_parent.position_m)),
                               velocity_m_s=tuple(a - b for a, b in zip(body.velocity_m_s, new_parent.velocity_m_s)))


def re_primary(bodies, central_uid=None):
    """
    The group about a new central object (GEN.583, re-primary at an event): each other body's state about `central_uid` (the heaviest by `primary_first` when `None`), in `primary_first` order after the
    central object, which is first with a zero state. Nobody moves: `reparent` of each.
    """
    ordered = primary_first(bodies)
    central = ordered[0] if central_uid is None else next((body for body in ordered if body.uid == central_uid), None)
    if central is None:
        raise ChainError(f"{central_uid!r} is not in the group")
    return (dataclasses.replace(central, position_m=(0.0, 0.0, 0.0), velocity_m_s=(0.0, 0.0, 0.0)),
            *(reparent(body, None, central) for body in ordered if body.uid != central.uid))


def orbits_about(bodies, central_uid=None, epoch_s=0.0):
    """`{uid: Orbit}` of every body but the central one, about the central object (the heaviest when `central_uid` is `None`), the central parameter `G (M + m)` of each pair, the frame the host's."""
    group = re_primary(bodies, central_uid)
    central_mass = next(body.mass_kg for body in primary_first(bodies) if body.uid == (central_uid or primary_first(bodies)[0].uid))
    return {body.uid: orbit_value.Orbit(group[0].uid, "host", constants.G * (central_mass + body.mass_kg), epoch_s, body.position_m, body.velocity_m_s, mass_kg=body.mass_kg)
            for body in group[1:]}


def check(bodies, tolerance=1.0e-9):
    """The problems of a group read as a system (the pure half of the valid-system check of GEN.576), as a list of text; empty when it holds together: the heaviest is first and the mass-weighted offsets
    sum to zero to `tolerance` of the scale of the group."""
    problems = []
    ordered = offsets(bodies)
    scale = max(math.sqrt(math.fsum(a * a for a in body.position_m)) for body in ordered) or 1.0
    for axis in range(3):
        if abs(math.fsum(body.mass_kg * body.position_m[axis] for body in ordered)) > tolerance * scale * math.fsum(body.mass_kg for body in ordered):
            problems.append(f"the mass-weighted offsets do not sum to zero along axis {axis}")
    if any(later.mass_kg > ordered[0].mass_kg for later in ordered[1:]):
        problems.append("the first body is not the heaviest")
    return problems
