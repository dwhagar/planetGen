"""
The superbubbles' factor in the phenomena scatter (GEN.394, `phenomenon_scatter._band_rows`): a young-star class lies thinner in a bubble's cavity and
thicker on its shell than the same scatter with no bubble, its total count held, and a shape with no handle is scattered exactly as before.
"""

import math

import numpy as np

from planetgen.galaxy import bubble_field, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape
from planetgen.galaxy.spherical import sector_address_at
from planetgen.generation import phenomenon_scatter
from planetgen.generation.phenomenon_cuts import as_cuts

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
SEED = bytes(range(16))
SHAPE = BARE._replace(bubbles=bubble_field.BubbleField(SEED))
BIG = next(b for b in superbubble_field.all_bubbles(SEED, BARE, 9000.0) if b.radius_pc > 300.0 and abs(b.center_pc[2]) < 60.0)
EDGE = 100.0
SHELL = sector_address_at(BIG.center_pc, EDGE)[0]
YOUNG_CLASS = [("neutron-star", "magnetar", 5.0)]          # a class that follows the young stars, at a rate that puts thousands in a shell


def _depths(shape):
    """The depth in bubble radii of each object of the young class that the shell holds within two bands of the plane."""
    streams = lambda kind, subtype: phenomenon_scatter.class_stream("gen394-phenomena", kind, subtype)
    rows = phenomenon_scatter._band_rows(shape, SHELL, 2, EDGE, 20000.0, streams, YOUNG_CLASS, set(), as_cuts(None))
    return np.array([math.dist((row[5] / 1000.0, row[6] / 1000.0, row[7] / 1000.0), BIG.center_pc) / BIG.radius_pc for row in rows])


def test_a_shape_with_no_handle_has_no_bound():
    plane, z_mid = np.array([9000.0]), np.array([0.0])
    assert phenomenon_scatter._young_bound_of_bands(BARE, plane, z_mid, EDGE) is None
    assert phenomenon_scatter._young_bound_of_bands(SHAPE, np.array([0.0]), np.array([6000.0]), EDGE) is None     # no bubble that far off the plane


def test_a_young_class_is_thinner_in_a_cavity_and_thicker_on_a_shell_with_its_count_held():
    bare, bubbled = _depths(BARE), _depths(SHAPE)
    assert abs(len(bubbled) / len(bare) - 1.0) < 0.01
    assert (bubbled < 0.7).sum() < 0.9 * (bare < 0.7).sum()
    assert ((bubbled >= 0.7) & (bubbled < 1.0)).sum() > ((bare >= 0.7) & (bare < 1.0)).sum()


def test_a_class_that_does_not_follow_the_young_stars_is_scattered_exactly_as_with_no_bubble():
    """Boss (2026-10-16): a gas structure acts on the young stars only. The stellar-density classes (neutron stars, remnants, black holes, planetary nebulae) read the bubble-free density."""
    streams = lambda kind, subtype: phenomenon_scatter.class_stream("gen394-others", kind, subtype)
    classes = [("neutron-star", None, 0.05), ("planetary-nebula", None, 0.05), ("black-hole", "stellar", 0.05), ("supernova-remnant", None, 0.05)]
    rows = {name: list(phenomenon_scatter._band_rows(shape, SHELL, 2, EDGE, 20000.0, streams, classes, set(), as_cuts(None))) for name, shape in (("bare", BARE), ("bubbled", SHAPE))}
    assert len(rows["bare"]) > 1000
    assert rows["bubbled"] == rows["bare"]
