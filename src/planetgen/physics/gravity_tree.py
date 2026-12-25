"""
The gravity of many masses by one rule at every scale: cell summaries and the recursive tree (GEN.198, the gravity library of the 8.1 plan)
==========================================================================================================================================

A cell of space that holds any mass is a **point mass**: its summed `mu = G M`, its center of mass and its edge (`summarize`). That is the record an unplanned cell stores for the pull of its contents, in the way a planned
sector's bodies are each a point; a parent cell is the same record made from its children (`merge`, `mu` summed and the center of mass weighted by `mu`, so a merge of summaries is the summary of the union). A **tree** is those records nested
(`build`: an octree halved from the whole set's cube down to `leaf_size` sources or `MAX_DEPTH`), and `field` reads it from big to tiny with one rule at every level: a node whose edge subtends less than `theta` from the point is one
point mass; any other is opened, down to the sources of a leaf, summed exactly. The galaxy's cells, a system's planets and a planet's moons are the same call with different sizes.

The pull, potential and tidal tensor are those of `gravity_field` (`_sum`: Plummer softening, plain NumPy), so a tree with `theta = 0` is its exact sum. The build sorts the sources by position first, so the same masses give the same
tree and the same bits in whatever order they are listed.

Units: metres, seconds, `mu` in m^3/s^2. (derived: the opening-angle test of a tree code, `gravity_field.THETA`.)
"""

import dataclasses

import numpy as np

from planetgen.physics import gravity_field

LEAF_SIZE = 8
"""int: A node of this many sources or fewer is summed source by source. (stand-in, tier T6, tweak L0: the usual tree-code choice; fewer opens deeper for no gain in accuracy.)"""

MAX_DEPTH = 48
"""int: The deepest the cube is halved, so two sources at the same point end in one leaf. (derived: 2^-48 of the whole set's edge is under the rounding of a double near the edge.)"""


@dataclasses.dataclass(frozen=True)
class CellSummary:
    """A cell as one point mass: its `count` of sources, summed `mu` (m^3/s^2), center of mass `center_m` (3 numbers, m) and `edge_m` (m; the cell's cube, or the extent of the sources)."""

    count: int
    mu: float
    center_m: tuple
    edge_m: float


@dataclasses.dataclass(frozen=True)
class Node:
    """A tree node: its summary and either its children (nodes) or, for a leaf, its sources."""

    summary: CellSummary
    children: tuple = ()
    positions: object = None
    mus: object = None


def _center(positions, mus):
    total = float(mus.sum())
    if total > 0.0:
        return (mus[:, None] * positions).sum(axis=0) / total
    return positions.mean(axis=0)


def summarize(positions, mus, edge_m=None):
    """The `CellSummary` of the sources `positions` (n, 3 m) with `mus` (n), or `None` for a cell with none. `edge_m` is the cell's own edge; without it, the largest extent of the sources."""
    point, positions, mus = gravity_field._check(np.zeros(3), positions, mus, 0.0)
    if len(mus) == 0:
        return None
    extent = float((positions.max(axis=0) - positions.min(axis=0)).max()) if edge_m is None else float(edge_m)
    return CellSummary(len(mus), float(mus.sum()), tuple(float(c) for c in _center(positions, mus)), extent)


def merge(summaries, edge_m=None):
    """The summary of the union of `summaries` (cells that are not `None`), or `None`: the sum of their `mu` at their centers of mass. Its edge is `edge_m`, else the box that holds the children's cubes."""
    found = [s for s in summaries if s is not None]
    if not found:
        return None
    centers = np.array([s.center_m for s in found], dtype=float)
    mus = np.array([s.mu for s in found], dtype=float)
    if edge_m is None:
        half = np.array([0.5 * s.edge_m for s in found])[:, None]
        edge_m = float((np.max(centers + half, axis=0) - np.min(centers - half, axis=0)).max())
    return CellSummary(sum(s.count for s in found), float(mus.sum()), tuple(float(c) for c in _center(centers, mus)), float(edge_m))


def _build(positions, mus, center, edge, depth, leaf_size, max_depth):
    summary = summarize(positions, mus, edge)
    if len(mus) <= leaf_size or depth >= max_depth:
        return Node(summary, positions=positions, mus=mus)
    octant = ((positions >= center).astype(int) * np.array([1, 2, 4])).sum(axis=1)
    children = []
    for index in range(8):
        chosen = octant == index
        if chosen.any():
            offset = np.array([(index & 1), ((index >> 1) & 1), ((index >> 2) & 1)]) * 2.0 - 1.0
            children.append(_build(positions[chosen], mus[chosen], center + offset * 0.25 * edge, 0.5 * edge, depth + 1, leaf_size, max_depth))
    return Node(summary, children=tuple(children))


def build(positions, mus, leaf_size=LEAF_SIZE, max_depth=MAX_DEPTH):
    """The tree of the sources `positions` (n, 3 m) with `mus` (n): `None` for none. The root is the cube round the whole set; the sources are put in a fixed order first (the same masses make the same tree)."""
    point, positions, mus = gravity_field._check(np.zeros(3), positions, mus, 0.0)
    if len(mus) == 0:
        return None
    if leaf_size < 1 or max_depth < 0:
        raise gravity_field.GravityFieldError("the leaf size must be at least 1 and the depth not negative")
    order = np.lexsort((mus, positions[:, 2], positions[:, 1], positions[:, 0]))
    positions, mus = positions[order], mus[order]
    low, high = positions.min(axis=0), positions.max(axis=0)
    edge = float((high - low).max())
    if edge <= 0.0:
        return Node(summarize(positions, mus, 0.0), positions=positions, mus=mus)
    return _build(positions, mus, 0.5 * (low + high), edge, 0, leaf_size, max_depth)


def field(point, tree, softening_m=0.0, theta=gravity_field.THETA):
    """`(acceleration (3,), potential, tidal (3, 3))` at `point` from `tree` (`build`), opened from the root down by the opening angle `theta` (0 sums every source)."""
    point, _, _ = gravity_field._check(point, np.zeros((0, 3)), np.zeros(0), softening_m)
    soft_sq = float(softening_m) ** 2
    pull, potential, tensor = np.zeros(3), 0.0, np.zeros((3, 3))
    if tree is None:
        return pull, potential, tensor
    stack = [tree]
    while stack:
        node = stack.pop()
        summary = node.summary
        center = np.array(summary.center_m)
        distance = float(np.linalg.norm(center - point))
        if theta > 0.0 and node.children and distance > 0.0 and summary.edge_m / distance < theta:
            p, u, t = gravity_field._sum(point, center.reshape(1, 3), np.array([summary.mu]), soft_sq)
        elif not node.children:
            p, u, t = gravity_field._sum(point, node.positions, node.mus, soft_sq)
        else:
            stack.extend(reversed(node.children))
            continue
        pull, potential, tensor = pull + p, potential + u, tensor + t
    return pull, potential, tensor


def cells_field(point, summaries, softening_m=0.0):
    """The field at `point` of cells stored as point masses (`summarize`, `None` skipped): each is one source at its center of mass."""
    found = [s for s in summaries if s is not None]
    if not found:
        return np.zeros(3), 0.0, np.zeros((3, 3))
    return gravity_field.point_mass_field(point, [s.center_m for s in found], [s.mu for s in found], softening_m)
