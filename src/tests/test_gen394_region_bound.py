"""
The superbubbles' factor in the scatter's bound (GEN.394, `BubbleField.region_bounds` and `object_first.extent_majorants`): the bound over a
region never falls below the density the factor makes anywhere in it, stays the old bound where no bubble reaches, and a shape with no
handle is bounded exactly as before.
"""

import math

import numpy as np

from planetgen.galaxy import bubble_field, density, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape
from planetgen.generation import object_first

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
SEED = bytes(range(16))
FIELD = bubble_field.BubbleField(SEED)
SHAPE = BARE._replace(bubbles=FIELD)
FRACTIONS = {"bulge": 1.0, "nuclear_cluster": 1.0, "nuclear_disk": 1.0, "old": 1.0, "halo": 1.0, "young": 1.0, "intermediate": 1.0}
BUBBLES = superbubble_field.all_bubbles(SEED, BARE, 9000.0)
BIG = next(b for b in BUBBLES if b.radius_pc > 300.0 and abs(b.center_pc[2]) < 60.0)


def _region_around(bubble, margin=1.2):
    """A cylindrical region (inner and outer radius, |z| range) that holds the bubble's sphere."""
    rho = math.hypot(bubble.center_pc[0], bubble.center_pc[1])
    reach = bubble.radius_pc * bubble_field.reach_depth() * margin
    return max(rho - reach, 0.0), rho + reach, 0.0, abs(bubble.center_pc[2]) + reach


def _true_weighted(point, shape):
    """`sum_p density_p * fractions[p]` at a point, the way the scatter weighs a candidate."""
    return sum(density.population_densities(point, shape)[name] * FRACTIONS.get(name, 0.0) for name in density.population_densities(point, shape))


def test_a_shape_with_no_handle_is_bounded_as_before():
    inner, outer, z_near, z_far = _region_around(BIG)
    old = object_first.extent_majorants(BARE, np.array([inner]), np.array([z_near]), np.array([z_far]), FRACTIONS, np.array([outer]))
    again = object_first.extent_majorants(BARE._replace(bubbles=None), np.array([inner]), np.array([z_near]), np.array([z_far]), FRACTIONS, np.array([outer]))
    assert (old == again).all()


def test_a_region_no_bubble_reaches_keeps_the_old_bound():
    bound = FIELD.region_bounds(SHAPE, [0.0], [5000.0], [6000.0], [9000.0])      # far off the plane: no bubble that high
    assert (bound == 1.0).all()
    old = object_first.extent_majorants(BARE, np.array([0.0]), np.array([5000.0]), np.array([6000.0]), FRACTIONS, np.array([9000.0]))
    new = object_first.extent_majorants(SHAPE, np.array([0.0]), np.array([5000.0]), np.array([6000.0]), FRACTIONS, np.array([9000.0]))
    assert (old == new).all()


def test_the_bound_over_a_region_holds_the_density_the_factor_makes():
    inner, outer, z_near, z_far = _region_around(BIG)
    bound = object_first.extent_majorants(SHAPE, np.array([inner]), np.array([z_near]), np.array([z_far]), FRACTIONS, np.array([outer]))[0]
    plain = object_first.extent_majorants(BARE, np.array([inner]), np.array([z_near]), np.array([z_far]), FRACTIONS, np.array([outer]))[0]
    assert bound >= plain
    rng = np.random.default_rng(3)
    cx, cy, cz = BIG.center_pc
    worst = 0.0
    for _ in range(400):
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        depth = rng.uniform(0.6, bubble_field.reach_depth())
        point = (cx + direction[0] * depth * BIG.radius_pc, cy + direction[1] * depth * BIG.radius_pc, cz + direction[2] * depth * BIG.radius_pc)
        rho = math.hypot(point[0], point[1])
        if not (inner <= rho <= outer and z_near <= abs(point[2]) <= z_far):
            continue
        worst = max(worst, _true_weighted(point, SHAPE))
    assert worst > 0.0
    assert bound >= worst


def test_overlapping_bubbles_are_bounded_by_their_product():
    pair = None
    for first in BUBBLES:
        for second in BUBBLES:
            if first.index != second.index or first.n != second.n:
                gap = math.dist(first.center_pc, second.center_pc)
                if gap < 0.5 * (first.radius_pc + second.radius_pc) and first.radius_pc > 80.0 and second.radius_pc > 80.0:
                    pair = (first, second)
                    break
        if pair:
            break
    assert pair is not None
    middle = tuple((a + b) / 2.0 for a, b in zip(pair[0].center_pc, pair[1].center_pc))
    rho = math.hypot(middle[0], middle[1])
    bound = FIELD.region_bounds(SHAPE, [rho - 5.0], [max(abs(middle[2]) - 5.0, 0.0)], [abs(middle[2]) + 5.0], [rho + 5.0])[0]
    assert bound >= FIELD.young_factor(SHAPE, middle)
    assert bound <= max(1.0, bubble_field.shell_factor()) ** 8


def test_many_regions_at_once_are_never_bounded_tighter_than_one_at_a_time():
    """A call's bound reads the bubbles that reach the whole call, so a region bounded among many is bounded no tighter than alone (and the same call gives the same bounds)."""
    rng = np.random.default_rng(5)
    inner = rng.uniform(0.0, 7000.0, 40)
    outer = inner + rng.uniform(10.0, 800.0, 40)
    z_near = rng.uniform(0.0, 300.0, 40)
    z_far = z_near + rng.uniform(1.0, 600.0, 40)
    together = FIELD.region_bounds(SHAPE, inner, z_near, z_far, outer)
    assert (FIELD.region_bounds(SHAPE, inner, z_near, z_far, outer) == together).all()
    for k in range(40):
        alone = FIELD.region_bounds(SHAPE, inner[k:k + 1], z_near[k:k + 1], z_far[k:k + 1], outer[k:k + 1])
        assert alone[0] <= together[k] * (1.0 + 1e-12)
