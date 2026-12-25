# planetgen/physics/gravity_sources.py

"""
One recursive rule for what pulls on a body: `sources(host, scale)` (GEN.2210, the gravity library of GEN.2209)
================================================================================================================

A body is pulled by the bodies of its own system, by the other systems of the groups above it and by the galaxy, and the same rule gives each of them at every level, big to tiny (`docs/design/orbits/gravity-library.md`):

* the body's **own host's other members** enter one by one, each a point of mass at its barycentre (a member with members of its own, a planet with its moons, is one point of the summed mass to the level above);
* the host's **parent's other members** enter one by one the same way, and so on up the chain to the top of the tree;
* **neighbouring systems and cells** are given as `CellSummary` points (`gravity_tree`), added as they are (a cell is already one point of its content), and the smooth galaxy is the caller's (`gravity_field.evaluate`'s `smooth`).

The mass is counted once: every body of the tree is in exactly one source or is the target itself or inside it (the target's own members move with it and pull on it only in its own system's step, not here). A
`Group` is a body and the bodies it holds; its state is the absolute position of its barycentre (the position at the time asked, from `MassObject.position_at` or the Orbit): this module sums, it does not move anything. `pull` is the
acceleration at the target by the exact point-mass sum of `gravity_field`.

Units are metres and kilograms; `mu` is G M in m^3/s^2.
"""

import dataclasses

import numpy as np

from planetgen.physics import constants, gravity_field, gravity_tree


class SourcesError(ValueError):
    """A tree that cannot be read: a repeated or an unknown identifier."""


@dataclasses.dataclass(frozen=True)
class Group:
    """A body of the tree and the bodies it holds (`members`): `uid`, its own `mass_kg` (not counting its members) and `position_m`, the absolute position of the body itself (its members are at their own positions)."""

    uid: str
    mass_kg: float
    position_m: tuple
    members: tuple = ()


@dataclasses.dataclass(frozen=True)
class Source:
    """One point of mass that pulls on the target: `uid` of the body (or subsystem) it stands for, `level` (0 the target's own host, 1 its parent's, and so on), `mu` and `position_m`."""

    uid: str
    level: int
    mu: float
    position_m: tuple


def _leaves(group):
    yield group
    for member in group.members:
        yield from _leaves(member)


def point_of(group):
    """`(mu, position_m)` of `group` and everything it holds as one point of mass at their barycentre."""
    bodies = list(_leaves(group))
    positions = np.array([b.position_m for b in bodies], dtype=float)
    masses = np.array([b.mass_kg for b in bodies], dtype=float)
    centre = (masses[:, None] * positions).sum(axis=0) / masses.sum()
    return constants.G * float(masses.sum()), tuple(float(c) for c in centre)


def _path(group, uid):
    """The chain of groups from `group` down to the one named `uid`, or `None`."""
    if group.uid == uid:
        return [group]
    for member in group.members:
        found = _path(member, uid)
        if found is not None:
            return [group, *found]
    return None


def sources(root, target_uid, extra=()):
    """
    The `Source`s that pull on the body `target_uid` of the tree `root`, nearest level first (GEN.2210), then the `extra` cells (`CellSummary`, level `-1`). Within a level the sources are in identifier order, so
    the same tree in any listing order gives the same list. The host's own body is the first source of its level; a member that holds members of its own is one point.
    """
    ids = [group.uid for group in _leaves(root)]
    if len(set(ids)) != len(ids):
        raise SourcesError("the bodies of a tree have distinct identifiers")
    chain = _path(root, target_uid)
    if chain is None:
        raise SourcesError(f"{target_uid!r} is not in the tree")
    found = []
    for level, index in enumerate(range(len(chain) - 2, -1, -1)):
        host, through = chain[index], chain[index + 1]
        found.append(Source(host.uid, level, constants.G * host.mass_kg, tuple(host.position_m)))        # the host's own body
        for member in sorted(host.members, key=lambda group: group.uid):
            if member.uid != through.uid:
                mu, position = point_of(member)                                                           # a member and all it holds, one point to this level
                found.append(Source(member.uid, level, mu, position))
    found += [Source(f"cell:{index}", -1, cell.mu, cell.centre_m) for index, cell in enumerate(extra) if cell is not None]
    return found


def pull(root, target_uid, extra=(), softening_m=0.0):
    """The acceleration (3 numbers, m/s^2) at the position of `target_uid` by `sources`, the exact point-mass sum (`gravity_field.point_mass_field`)."""
    target = next(group for group in _leaves(root) if group.uid == target_uid)
    found = sources(root, target_uid, extra)
    if not found:
        return np.zeros(3)
    acceleration, _, _ = gravity_field.point_mass_field(np.array(target.position_m, dtype=float), [s.position_m for s in found], [s.mu for s in found], softening_m)
    return acceleration
