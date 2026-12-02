"""
The screen of the superbubble columns (TEST.892, `superbubble_field.empty_columns`) leaves out the first uniform of a column whose bound is too small to matter, and the columns it calls empty are the ones
the per-column check (the formula the screen was made from, GEN.1926) calls empty: the same set over a wide box, whatever the galaxy.
"""

import math

import numpy as np

from planetgen import tuning
from planetgen.galaxy import nebula_field, seed as galaxySeed, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape
from planetgen.util import draw

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)


def _every_column_drawn(seed, shape, first, last):
    """The screen as it was before TEST.892: the first uniform of every column whose bound is under 1."""
    edge = tuning.SUPERBUBBLE_CELL_PC
    rows, columns = last[0] - first[0] + 1, last[1] - first[1] + 1
    x = ((np.arange(first[0], last[0] + 1) * edge + edge / 2)[:, None]) * np.ones((1, columns))
    y = ((np.arange(first[1], last[1] + 1) * edge + edge / 2)[None, :]) * np.ones((rows, 1))
    bound = superbubble_field.centers_per_pc2() * edge * edge * nebula_field.gas_factor_array(x, y, 0.0, shape) * (1.0 + superbubble_field.SCREEN_MARGIN)
    empty = ~(bound > 0.0)
    for a, b in np.argwhere(~empty & np.isfinite(bound) & (bound < 1.0)):
        stream = draw.Stream(galaxySeed.unit_seed(seed, "superbubble-cell", (int(a) + first[0], int(b) + first[1])))
        if stream.random() <= math.exp(-float(bound[a, b])):
            empty[a, b] = True
    return empty


def test_the_screen_calls_empty_the_columns_the_full_draw_does():
    seed = bytes(range(16))
    first, last = (-120, -90), (-20, 40)               # a corner of the table's box, mostly far from the gas
    assert (last[0] - first[0] + 1) * (last[1] - first[1] + 1) > superbubble_field.SCREEN_MIN_COLUMNS
    assert np.array_equal(superbubble_field.empty_columns(seed, BARE, first, last), _every_column_drawn(seed, BARE, first, last))


def test_a_bound_under_the_limit_makes_an_exponential_of_one():
    """The fact the limit rests on: `exp(-bound)` is exactly 1.0 there, and a uniform is never over it."""
    assert math.exp(-superbubble_field.SCREEN_NEVER_DRAWS * (1.0 + superbubble_field.SCREEN_MARGIN)) == 1.0
    assert 1.0 - 2.0 ** -53 <= 1.0


def test_the_tree_reads_the_same_points_and_factors_as_the_loop(monkeypatch):
    """`bubble_field._multiply_in_tree` (TEST.892): the factor over points among many bubbles is bit for bit what the plain loop leaves."""
    from planetgen.galaxy import bubble_field
    seed = bytes(range(16))
    field = bubble_field.BubbleField(seed)
    shape = BARE._replace(bubbles=field)
    rng = np.random.default_rng(5)
    x, y = rng.uniform(-3000.0, 3000.0, (2, 20_000))
    z = rng.uniform(-200.0, 200.0, 20_000)
    results = []
    for work in (10 ** 15, 0):
        monkeypatch.setattr(bubble_field, "TREE_MIN_WORK", work)
        results.append(field.young_factor_array(shape, x, y, z))
    assert (results[0] != 1.0).sum() > 100              # the points do meet bubbles
    assert np.array_equal(results[0], results[1])
