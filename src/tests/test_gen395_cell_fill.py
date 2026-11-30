"""
The superbubbles' factor in the fill (GEN.395, `bright_stars._cell_means`, `_cell_young_bound`, `_young_point_in_cell`): a cell is filled by the
mean of the factor over it, a young star lies by the factor inside its cell, and a shape with no handle, a cell no bubble reaches and every
population but the young are read and placed exactly as before.
"""

import math

import numpy as np

from planetgen.galaxy import bubble_field, density_modulation, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape
from planetgen.galaxy.spherical import sector_address_at, sector_position_pc
from planetgen.generation import bright_stars
from planetgen.util import draw

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
SEED = bytes(range(16))
FIELD = bubble_field.BubbleField(SEED)
SHAPE = BARE._replace(bubbles=FIELD)
BIG = next(b for b in superbubble_field.all_bubbles(SEED, BARE, 9000.0) if b.radius_pc > 300.0 and abs(b.center_pc[2]) < 60.0)
EDGE = 100.0          # cells a hundred parsecs across, so one is cut by a bubble's edge


def _cell_at(depth, edge=EDGE):
    """The address, and center, of the cell holding the point `depth` radii out of the big bubble's center along x."""
    cx, cy, cz = BIG.center_pc
    address = sector_address_at((cx + depth * BIG.radius_pc, cy, cz), edge)
    return address, sector_position_pc(*address, edge)


def test_a_shape_with_no_handle_reads_the_center():
    address, center = _cell_at(0.8)
    assert bright_stars._cell_means(center, EDGE, BARE) == bright_stars._densities(center, BARE)
    assert density_modulation.cell_young_scale(BARE, center, EDGE) == 1.0


def test_a_cell_no_bubble_reaches_reads_the_center():
    far = (0.0, 0.0, 8000.0)
    assert bright_stars._cell_means(far, EDGE, SHAPE) == bright_stars._densities(far, SHAPE)


def test_a_cell_the_edge_cuts_is_filled_by_the_mean_of_the_factor():
    address, center = _cell_at(0.8)
    means = bright_stars._cell_means(center, EDGE, SHAPE)
    centered = bright_stars._densities(center, SHAPE)
    assert means["young"] != centered["young"]
    for population in means:
        if population != "young":
            assert means[population] == centered[population]
    grid = np.linspace(-EDGE / 2, EDGE / 2, 9)
    x, y, z = np.meshgrid(center[0] + grid, center[1] + grid, center[2] + grid, indexing="ij")
    dense = float(FIELD.young_factor_array(SHAPE, x, y, z).mean())
    scale = means["young"] / centered["young"] * FIELD.young_factor(SHAPE, center)
    assert abs(scale / dense - 1.0) < 0.1


def test_a_young_star_lies_thicker_where_the_factor_is_higher_and_stays_in_the_bound():
    address, _center = _cell_at(0.8)
    bound = bright_stars._cell_young_bound(SHAPE, *address, EDGE)
    assert bound > 1.0
    rng, plain = draw.Stream("gen395-placed"), draw.Stream("gen395-uniform")
    placed, uniform = [], []
    for _ in range(400):
        point = bright_stars._young_point_in_cell(rng, *address, EDGE, SHAPE, bound)
        if point is not None:
            placed.append(FIELD.young_factor(SHAPE, bright_stars._pc(point)))
        point = bright_stars._point_in_cell(plain, *address, EDGE)
        if point is not None:
            uniform.append(FIELD.young_factor(SHAPE, bright_stars._pc(point)))
    assert max(placed) <= bound
    assert np.mean(placed) > np.mean(uniform) + 0.01          # E[f^2] / E[f] over E[f]: the cell has a spread of factors


def test_no_bound_where_no_bubble_reaches_and_none_without_a_handle():
    address, _center = _cell_at(0.8)
    assert bright_stars._cell_young_bound(BARE, *address, EDGE) == 1.0
    far = sector_address_at((0.0, 0.0, 8000.0), EDGE)
    assert bright_stars._cell_young_bound(SHAPE, *far, EDGE) == 1.0


def test_a_point_or_a_cell_takes_the_bubbles_the_columns_would_give_in_the_same_order():
    """The tile lookup of a point (`bubble_field._tile_bubbles`) is a faster way to the list the column walk makes, not a different list."""
    cx, cy, cz = BIG.center_pc
    for depth in (0.0, 0.5, 0.95, 1.05, 3.0):
        point = (cx + depth * BIG.radius_pc, cy, cz)
        walked = bubble_field._bubbles_in(SEED, BARE, point, point)
        assert FIELD.bubbles_in_box(SHAPE, point, point) == walked
        low, high = tuple(c - 10.0 for c in point), tuple(c + 10.0 for c in point)
        assert FIELD.bubbles_in_box(SHAPE, low, high) == bubble_field._bubbles_in(SEED, BARE, low, high)
