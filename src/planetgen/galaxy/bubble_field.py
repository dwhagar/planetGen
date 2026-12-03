# planetgen/galaxy/bubble_field.py

"""
The superbubble handle on the galaxy shape (GEN.392; docs/design/galaxy/superbubble-density.md)
================================================================================================

`galaxy.superbubble_field` (GEN.254) puts a seeded cavity set in every galaxy and stores nothing. This module is what a density
read holds to ask that set what a bubble does to the young stars: `GalaxyShape.bubbles` carries a `BubbleField`, the galaxy's seed
and nothing else, as `GalaxyShape.components` carries the clusters. It answers three things:

* **A box cut.** `BubbleField.bubbles_in_box` names the bubbles whose smooth edge reaches an axis-aligned box (a sector, a band's
  bin), so a build reads the few bubbles that touch it and not the field.
* **The factor.** `young_factor` is what a bubble does to the young population at a point, 1 far outside it (GEN.391, Boss
  2026-11-26): the stars that formed after the bubble opened are missing inside, so a young star is `interior_factor` as likely
  there as outside (0.6 for a bubble of the full 40 Myr), and the gas the bubble swept out is a shell the outer 0.3 of the
  radius thick (GEN.393, Boss 2026-11-29), in which young stars form faster by the shell's density to the Schmidt law's power. Overlaps multiply. The
  intermediate and old populations, the bulge, the halo and the components are not changed (Boss, 2026-10-16).
* **A certified maximum.** `max_young_factor` is the most the factor can be anywhere in a box: the product of the shell's peak for
  every bubble that reaches the box, so a scatter's bound is a bound.

The factor is smooth in the depth `d` (the distance from the center over the radius): `interior_factor` for `d` under the shell,
rising to the shell's peak across the inner edge of the shell, flat over its thickness, and falling to 1 across its outer edge. At
every depth it is a mix of 1, the interior factor and the peak, so it never goes beyond the peak: that is the certificate.

A bubble's age comes from its radius by Weaver's [R5374] expansion law at one driving power for all (Boss, 2026-11-26): the
law's radius `0.76 * (power * age ** 3 / density) ** (1 / 5)` solved for the age, no more than the 40 Myr the cluster's winds and
supernovae drive it for [R5373]. No real bubble is the anchor. The bubbles' own placement reads the
density with no bubbles in it (`galaxy.density.bubble_free`), so the factor never feeds back into where the
bubbles are.
"""

import functools
import math

import numpy as np

from planetgen import tuning
from planetgen.galaxy import density as galaxyDensity, superbubble_field
from planetgen.galaxy.nodecut import smoothstep
from planetgen.physics import constants as physical_constants
from planetgen.util import detmath


def age_myr(bubble):
    """
    A bubble's age, Myr, from its radius by Weaver's [R5374] law at the one driving power and ambient density of every bubble
    (`radius = coefficient * (power * age ** 3 / density) ** (1 / 5)`, solved for the age), no more than the driving power's lifetime.
    A small bubble is young: about 2 Myr at 75 pc, 40 Myr from about 400 pc.
    """
    density_g_cm3 = (tuning.SUPERBUBBLE_DRIVING_DENSITY_CM3 * tuning.SUPERBUBBLE_MEAN_MASS_PER_PARTICLE
                     * physical_constants.HYDROGEN_ATOM_MASS_KG * 1000.0)
    radius_cm = bubble.radius_pc * physical_constants.PARSEC_M * 100.0
    age_s = (radius_cm / tuning.SUPERBUBBLE_WEAVER_COEFFICIENT) ** (5.0 / 3.0) * (
        density_g_cm3 / tuning.SUPERBUBBLE_DRIVING_POWER_ERG_S) ** (1.0 / 3.0)
    return min(age_s / (physical_constants.SECONDS_PER_YEAR * 1.0e6), tuning.SUPERBUBBLE_EXPANSION_LIFETIME_MYR)


def new_star_floor(bubble):
    """
    How many stars form inside a cavity over how many form in the disk's gas: the Schmidt law (`tuning.SUPERBUBBLE_SCHMIDT_EXPONENT`)
    of the cavity's gas over the disk's (`tuning.DISK_ISM_DENSITY_CM3`), 0.0003 to 0.002 for the field's 0.001 to 0.01 atoms per cm3.
    """
    return (bubble.ambient_density_cm3 / tuning.DISK_ISM_DENSITY_CM3) ** tuning.SUPERBUBBLE_SCHMIDT_EXPONENT


def interior_factor(bubble):
    """
    How likely a young star is inside the cavity over outside it: the stars younger than the bubble formed in the gas it swept
    out, so a share `age / young window` of them is down to `new_star_floor` and the rest is as outside. 0.6 for a bubble of
    40 Myr (a young window of 100 Myr); nearly 1 for a small young one.
    """
    missing = bubble_missing_share(bubble)
    return 1.0 - missing * (1.0 - new_star_floor(bubble))


def bubble_missing_share(bubble):
    """The share of the young window's ages the bubble is older than: the share of its young stars that never formed inside."""
    return min(1.0, age_myr(bubble) / tuning.SUPERBUBBLE_YOUNG_AGE_WINDOW_MYR)


def shell_factor():
    """
    How much faster young stars form in the shell than in the disk, the same for every bubble: the gas of the ball piled into a
    shell of thickness `t` of the radius is `1 / (3 t)` times denser, and star formation goes as the gas density to the Schmidt
    law's power (`tuning.SUPERBUBBLE_SCHMIDT_EXPONENT`, the disk's own).
    """
    return (1.0 / (3.0 * tuning.SUPERBUBBLE_SHELL_THICKNESS)) ** tuning.SUPERBUBBLE_SCHMIDT_EXPONENT


def reach_depth():
    """How far from a bubble's center its factor differs from 1, in radii: the shell's outer edge, `1 + edge` (the edge's half-width is a share of the shell's thickness)."""
    return 1.0 + tuning.SUPERBUBBLE_SHELL_THICKNESS * tuning.SUPERBUBBLE_EDGE_SHARE


def young_factor(bubble, depth):
    """
    What `bubble` does to the young population at `depth` (distance from its center over its radius): `interior_factor` inside
    the shell, `shell_factor` over the shell, 1 beyond it, smooth across both edges (a smoothstep over twice the edge half-width).
    """
    half = tuning.SUPERBUBBLE_SHELL_THICKNESS * tuning.SUPERBUBBLE_EDGE_SHARE
    inner = 1.0 - tuning.SUPERBUBBLE_SHELL_THICKNESS
    rise = smoothstep((depth - (inner - half)) / (2.0 * half))
    fall = smoothstep((depth - (1.0 - half)) / (2.0 * half))
    inside = 1.0 - (1.0 - interior_factor(bubble)) * (1.0 - rise)
    on_shell = rise * (1.0 - fall)
    return (1.0 - on_shell) * inside + on_shell * shell_factor()


def young_factor_array(bubble, depth):
    """`young_factor` at an array of depths (the same terms in the same order, PERF.89); a test compares it with the one-point form."""
    depth = np.asarray(depth, dtype=float)
    half = tuning.SUPERBUBBLE_SHELL_THICKNESS * tuning.SUPERBUBBLE_EDGE_SHARE
    inner = 1.0 - tuning.SUPERBUBBLE_SHELL_THICKNESS
    rise = _smoothstep_array((depth - (inner - half)) / (2.0 * half))
    fall = _smoothstep_array((depth - (1.0 - half)) / (2.0 * half))
    inside = 1.0 - (1.0 - interior_factor(bubble)) * (1.0 - rise)
    on_shell = rise * (1.0 - fall)
    return (1.0 - on_shell) * inside + on_shell * shell_factor()


def _smoothstep_array(x):
    """`nodecut.smoothstep` on an array."""
    t = np.clip(x, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)



TREE_MIN_WORK = 50_000_000
"""int: A slice read against this many bubble-and-point pairs or more finds each bubble's points with a KD-tree (`_multiply_in_tree`) and not by the distance of every point to every bubble. Derived (TEST.892), and
measured: the plain loop costs about 25 ns a pair (443 bubbles over 640,000 points, the default shape's table, 7 s), the tree a build of about a second and a few milliseconds a bubble, so the tree repays itself from
about 50 million pairs; a hostile galaxy with 113,773 bubbles over the same points (7e10 pairs) took 615 s in the loop. The value picks which path reads a slice and changes no result."""

TREE_MARGIN = 1.0e-9
"""float: The relative margin on a bubble's reach in the tree's ball. Derived (TEST.892): the ball is the sphere of `reach` radii about the center, and a point is kept for the exact test (`depth < reach`, as the plain loop reads it)
when it is in the ball widened by this, so a point the float distance puts under `reach` is in the ball too (the two distances differ by rounding, a few parts in 1e16, seven orders under the margin). A wider ball costs
a few more points tested, never a point wrongly kept: the exact test decides."""


def _multiply_in_tree(bubbles, reach, x, y, z, factor):
    """
    `BubbleField._multiply_in`'s loop with each bubble's points found by a KD-tree: the same points are multiplied, each with the same factor, in the same order of bubbles, so `factor` is bit for bit what the plain loop leaves
    (the depth and the factor of a point are worked out by the same expressions over the same numbers, here over the points of the ball and not over all of them).
    """
    from scipy.spatial import cKDTree
    points = np.stack((x.ravel(), y.ravel(), z.ravel()), axis=1)
    tree = cKDTree(points)
    flat = np.array(factor, dtype=float, copy=True).ravel()
    for bubble in bubbles:
        cx, cy, cz = bubble.center_pc
        near = np.asarray(tree.query_ball_point((cx, cy, cz), bubble.radius_pc * reach * (1.0 + TREE_MARGIN)), dtype=np.intp)
        if near.size == 0:
            continue
        depth = np.sqrt((points[near, 0] - cx) ** 2 + (points[near, 1] - cy) ** 2 + (points[near, 2] - cz) ** 2) / bubble.radius_pc
        inside = depth < reach
        if inside.any():
            hit = near[inside]
            flat[hit] = flat[hit] * young_factor_array(bubble, depth[inside])
    factor[...] = flat.reshape(factor.shape)


class BubbleField:
    """
    The galaxy's superbubbles as a density modulation (GEN.392): the galaxy's seed, carried by `GalaxyShape.bubbles`. It holds no
    bubble: they come from the seed (`superbubble_field.cell_bubbles`), the same on every worker and every run. It compares and
    hashes by its seed, so two shapes of one galaxy are one cache key.

    Args:
        galaxy_seed (bytes or None): The galaxy's seed; `None` takes the field's fallback seed, as the cloud field does.
    """

    __slots__ = ("galaxy_seed",)

    def __init__(self, galaxy_seed):
        self.galaxy_seed = None if galaxy_seed is None else bytes(galaxy_seed)

    def __eq__(self, other):
        return isinstance(other, BubbleField) and self.galaxy_seed == other.galaxy_seed

    def __hash__(self):
        return hash((BubbleField, self.galaxy_seed))

    def __repr__(self):
        return f"BubbleField({'None' if self.galaxy_seed is None else self.galaxy_seed.hex()})"

    def bubbles_in_box(self, shape, low_pc, high_pc):
        """
        Every bubble whose smooth edge (`reach_depth` radii) comes within the axis-aligned box `low_pc`..`high_pc`, by column and
        draw order: the same list for the same galaxy and box on every run.
        """
        bare = galaxyDensity.bubble_free(shape)
        edge = _tile_edge()
        tile = tuple(math.floor(c / edge) for c in low_pc)
        if tile == tuple(math.floor(c / edge) for c in high_pc):
            # a point or a small cell: the bubbles of its tile (a cube a few dozen parsecs across) are a few, where the columns that
            # reach it hold hundreds, and the box test below keeps what the box itself reaches, in the same order
            reach = reach_depth()
            return [bubble for bubble in _tile_bubbles(self.galaxy_seed, bare, tile)
                    if _box_distance(bubble.center_pc, low_pc, high_pc) <= bubble.radius_pc * reach]
        return _bubbles_in(self.galaxy_seed, bare, low_pc, high_pc)

    def young_factor(self, shape, point_pc):
        """The product of every bubble's `young_factor` at `point_pc`: 1 where none reaches it, below 1 inside a cavity, above 1 on a shell."""
        factor = 1.0
        for bubble in self.bubbles_in_box(shape, point_pc, point_pc):
            factor *= young_factor(bubble, bubble.depth(point_pc))
        return factor

    def young_factor_array(self, shape, x, y, z):
        """
        `young_factor` at arrays of points `x`, `y` and a height `z` (one, or an array that broadcasts against them): the bubbles
        that reach the points' box are read once and each multiplies its factor in where the points are within its edge. A large array is
        worked in slices of its first axis (about two million points each, each with the bubbles that reach the slice), so the temporaries stay
        small whatever the array's size (a cube of 338 points a side would otherwise need several gigabytes of them).
        """
        x, y, z = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(z, dtype=float))
        factor = np.ones(x.shape)
        if not x.size:
            return factor
        rows = x.shape[0] if x.ndim else 1
        per_row = max(1, x.size // rows)
        step = max(1, 2_000_000 // per_row)
        for first in range(0, rows, step):
            if x.ndim:
                here = slice(first, first + step)
                self._multiply_in(shape, x[here], y[here], z[here], factor[here])
            else:
                self._multiply_in(shape, x, y, z, factor)
        return factor

    def _multiply_in(self, shape, x, y, z, factor):
        """Multiplies each bubble that reaches the points `x`, `y`, `z` (a slice of `young_factor_array`'s) into `factor`, in place."""
        low = (float(x.min()), float(y.min()), float(z.min()))
        high = (float(x.max()), float(y.max()), float(z.max()))
        reach = reach_depth()
        bubbles = self.bubbles_in_box(shape, low, high)
        if len(bubbles) * x.size >= TREE_MIN_WORK:
            _multiply_in_tree(bubbles, reach, x, y, z, factor)
            return
        for bubble in bubbles:
            cx, cy, cz = bubble.center_pc
            depth = np.sqrt((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2) / bubble.radius_pc
            inside = depth < reach
            if inside.any():
                factor[inside] = factor[inside] * young_factor_array(bubble, depth[inside])

    def cell_mean_young_factor(self, shape, center_pc, edge_pc):
        """
        The mean of the young factor over a cell about `edge_pc` across centered on `center_pc` (GEN.395): the 27 points of a
        midpoint rule, an edge's third apart, so a cell the shell cuts across is filled by the share of it the shell holds and not by
        what its center reads. 1 where no bubble reaches the cell.
        """
        half = edge_pc / 2.0
        if not self.bubbles_in_box(shape, tuple(c - half for c in center_pc), tuple(c + half for c in center_pc)):
            return 1.0
        offsets = np.array([-1.0, 0.0, 1.0]) * (edge_pc / 3.0)
        x, y, z = np.meshgrid(center_pc[0] + offsets, center_pc[1] + offsets, center_pc[2] + offsets, indexing="ij")
        return float(self.young_factor_array(shape, x, y, z).mean())

    def max_young_factor(self, shape, low_pc, high_pc):
        """
        A bound the young factor never exceeds anywhere in the box `low_pc`..`high_pc` (certified): the shell's peak for every
        bubble that reaches it, multiplied (the factor of one bubble never goes beyond its peak, and overlaps multiply); 1 where no
        bubble reaches the box. A scatter thins by the factor over this.
        """
        return shell_factor() ** len(self.bubbles_in_box(shape, low_pc, high_pc))

    def region_bounds(self, shape, inner_pc, z_near_pc, z_far_pc, outer_pc):
        """
        A bound the young factor never exceeds in each of many regions (certified, GEN.394): region `k` is the points whose cylindrical
        radius runs from `inner_pc[k]` to `outer_pc[k]` and whose `|z|` from `z_near_pc[k]` to `z_far_pc[k]` (a band of a shell is one),
        and the answer, one number per region (1 for a region no bubble reaches), is `max(1, peak)` to the power of the most bubbles
        that can hold a point of it at once. That count is at most the bubbles that reach the region, and at most one more than the
        most bubbles any one of them touches (the bubbles that hold one point all touch one another), so the bound stays near
        the peak where the bubbles are few and far between, which is what they are. A region is reached by a bubble when the
        bubble's sphere of reach (`reach_depth` radii) overlaps the region's intervals of radius and of `|z|` (a superset of
        the reach: the bound only loosens).
        """
        inner, z_near, z_far, outer = (np.asarray(a, dtype=float) for a in np.broadcast_arrays(inner_pc, z_near_pc, z_far_pc, outer_pc))
        bound = np.ones(inner.shape)
        if inner.size == 0:
            return bound
        reach = reach_depth()
        peak = max(1.0, shell_factor())
        if peak == 1.0:
            return bound
        span = float(np.max(outer))
        found = self.bubbles_in_box(shape, (-span, -span, -float(np.max(z_far))), (span, span, float(np.max(z_far))))
        if not found:
            return bound
        centers = np.array([bubble.center_pc for bubble in found], dtype=float)
        sphere = np.array([bubble.radius_pc for bubble in found], dtype=float) * reach
        rho = np.hypot(centers[:, 0], centers[:, 1])
        height = np.abs(centers[:, 2])
        # the bubbles that touch each bubble: the bubbles that hold one point of a region all touch one another
        gap = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        touching = (gap <= sphere[:, None] + sphere[None, :]).sum(axis=1)       # itself included
        active = np.flatnonzero(z_near <= np.max(height + sphere))
        if active.size == 0:
            return bound
        count = np.zeros(active.size)
        most = np.zeros(active.size)
        low_r, high_r, low_z, high_z = inner[active], outer[active], z_near[active], z_far[active]
        for k in range(len(found)):
            reached = ((rho[k] - sphere[k] <= high_r) & (rho[k] + sphere[k] >= low_r)
                       & (height[k] - sphere[k] <= high_z) & (height[k] + sphere[k] >= low_z))
            count += reached
            most = np.where(reached, np.maximum(most, touching[k]), most)
        bound[active] = peak ** np.minimum(count, most)
        return bound

    def density_without_bubbles(self, shape, position_pc):
        """
        The stellar density at `position_pc` by population with no bubble in it (`galaxy.density.population_densities` on
        `galaxyDensity.bubble_free(shape)`): the read the bubbles' placement and the factor's own bound are made against.
        """
        return galaxyDensity.population_densities(position_pc, galaxyDensity.bubble_free(shape))


def _tile_edge():
    """The edge of the cube a point's bubbles are looked up in (`_tile_bubbles`), 32 pc: a lookup, not a number the generated stars depend on, so a
    different edge lists the same bubbles in the same order."""
    return 32.0


def _bubbles_in(galaxy_seed, bare, low_pc, high_pc):
    """Every bubble whose smooth edge comes within the box `low_pc`..`high_pc`, by column and draw order (`BubbleField.bubbles_in_box`)."""
    reach = reach_depth()
    span = tuning.SUPERBUBBLE_RADIUS_RANGE_PC[1] * reach
    first = superbubble_field.cell_index((low_pc[0] - span, low_pc[1] - span))
    last = superbubble_field.cell_index((high_pc[0] + span, high_pc[1] + span))
    found = []
    empty = superbubble_field.empty_columns(galaxy_seed, bare, first, last)        # a box of the whole galaxy: the columns that draw nothing are found in one pass
    for i in range(first[0], last[0] + 1):
        for j in range(first[1], last[1] + 1):
            if empty is not None and empty[i - first[0], j - first[1]]:
                continue
            for bubble in superbubble_field.cell_bubbles(galaxy_seed, bare, (i, j)):
                if _box_distance(bubble.center_pc, low_pc, high_pc) <= bubble.radius_pc * reach:
                    found.append(bubble)
    return found


@functools.lru_cache(maxsize=65536)
def _tile_bubbles(galaxy_seed, bare, tile):
    """The bubbles whose smooth edge reaches one tile (the cube `tile` indexes, `_tile_edge()` across), in the order `bubbles_in_box` lists them."""
    edge = _tile_edge()
    return tuple(_bubbles_in(galaxy_seed, bare, tuple(i * edge for i in tile), tuple((i + 1) * edge for i in tile)))


def _box_distance(point_pc, low_pc, high_pc):
    """The distance from `point_pc` to the nearest point of the axis-aligned box `low_pc`..`high_pc` (0 inside it)."""
    return detmath.hypot(*(point_pc[a] - min(max(point_pc[a], low_pc[a]), high_pc[a]) for a in range(3)))
