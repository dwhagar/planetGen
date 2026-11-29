"""
TEST.206, the superbubble chain end to end (GEN.391 to GEN.395): on a small galaxy with one large bubble, the young count of the shell exceeds and the interior falls below a bubble-free control by the factor the
design states within Poisson sigma; old, intermediate, bulge, halo, cluster and satellite densities equal the control; the bright-star scatter and the sector fill agree on the same cell; the same seed gives the same rows
twice; the phenomena counts of a young class follow the factor and the classes that do not follow the young stars equal the control.
"""

import math

import numpy as np
import pytest

from planetgen.galaxy import bubble_field, density, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape
from planetgen.galaxy.spherical import sector_address_at, sector_position_pc
from planetgen.generation import bright_stars, object_first, phenomenon_scatter
from planetgen.generation.phenomenon_cuts import as_cuts

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
SEED = bytes(range(16))
FIELD = bubble_field.BubbleField(SEED)
SHAPE = BARE._replace(bubbles=FIELD)
BIG = next(b for b in superbubble_field.all_bubbles(SEED, BARE, 9000.0) if b.radius_pc > 300.0 and abs(b.center_pc[2]) < 60.0)
EDGE = 100.0
SIGMAS = 4.0


def _line(depths, axis=0):
    """Points `depth` bubble radii from the center of the big bubble, along an axis."""
    cx, cy, cz = BIG.center_pc
    shift = np.array(depths) * BIG.radius_pc
    return (cx + shift if axis == 0 else np.full(len(shift), cx), cy + shift if axis == 1 else np.full(len(shift), cy), cz + shift if axis == 2 else np.full(len(shift), cz))


def test_the_young_density_is_the_control_times_the_factor_and_every_other_population_equals_the_control():
    depths = [0.0, 0.2, 0.5, 0.6, 0.8, 0.9, 1.0, 1.1, 1.5, 3.0]
    for axis in (0, 1, 2):
        x, y, z = _line(depths, axis)
        bubbled, control = density.population_densities_array(x, y, z, SHAPE), density.population_densities_array(x, y, z, BARE)
        factor = FIELD.young_factor_array(SHAPE, x, y, z)
        for population, values in control.items():
            if population == "young":
                assert np.allclose(bubbled[population], values * factor, rtol=1e-12, atol=0.0)
            else:
                assert np.array_equal(bubbled[population], values), population          # old, intermediate, bulge, halo, clusters, satellites: no change at all
        assert factor[depths.index(0.5)] < 1.0 < factor[depths.index(0.9)]               # thinner in the cavity, thicker on the shell
        assert factor[depths.index(3.0)] == 1.0 and factor[depths.index(1.5)] == 1.0      # none beyond the edge


def test_the_factor_is_the_one_the_design_states():
    """Cavity, shell and outside as docs/design/galaxy/superbubble-density.md section 8 gives them: 0.6 for a full-age bubble, 1.17 on the shell (0.3 thick), 1 outside."""
    interior, shell, outside = FIELD.young_factor(SHAPE, _point(0.3)), FIELD.young_factor(SHAPE, _point(0.85)), FIELD.young_factor(SHAPE, _point(1.4))
    assert 0.55 < interior < 0.9 and 1.1 < shell < 1.25 and outside == 1.0
    assert BIG.radius_pc > 300.0 and FIELD.max_young_factor(SHAPE, *_box(0.85)) >= shell


def _point(depth):
    return tuple(_line([depth])[i][0] for i in range(3))


def _box(depth, half=50.0):
    point = _point(depth)
    return tuple(c - half for c in point), tuple(c + half for c in point)


def _cells_at(depth_low, depth_high, count=60):
    """Addresses of cells whose centers lie between two depths (bubble radii) of the big bubble's center, on the plane."""
    addresses = []
    for i in range(-8, 9):
        for j in range(-8, 9):
            point = (BIG.center_pc[0] + i * EDGE, BIG.center_pc[1] + j * EDGE, BIG.center_pc[2])
            if depth_low <= math.dist(point, BIG.center_pc) / BIG.radius_pc < depth_high:
                addresses.append(sector_address_at(point, EDGE))
    return list(dict.fromkeys(addresses))[:count]


def test_a_cell_is_filled_at_the_mean_of_the_factor_so_the_expected_young_count_follows_the_design_within_poisson_sigma():
    """
    The sector fill draws each cell's young stars as a Poisson count about `expected x density x share` (`bright_stars._band_means`, from `_cell_densities`). Over the cavity's cells and the shell's the
    expected counts against the control's are the mean factor of the cells, and a Poisson draw about each lands inside four sigma of it.
    """
    e1 = 4000.0
    rng = np.random.default_rng(206)
    for low, high, direction in ((0.0, 0.55, -1), (0.8, 1.0, 1)):
        addresses = _cells_at(low, high)
        assert len(addresses) >= 4
        bubbled = np.array([bright_stars._cell_densities({}, SHAPE, a, EDGE)[0]["young"] * bright_stars._cell_densities({}, SHAPE, a, EDGE)[1] for a in addresses]) * e1
        control = np.array([bright_stars._cell_densities({}, BARE, a, EDGE)[0]["young"] * bright_stars._cell_densities({}, BARE, a, EDGE)[1] for a in addresses]) * e1
        ratio = bubbled.sum() / control.sum()
        assert (ratio - 1.0) * direction > 0.02, (low, high, ratio)                          # thinner in the cavity, thicker on the shell
        drawn_bubbled, drawn_control = rng.poisson(bubbled).sum(), rng.poisson(control).sum()
        expected = control.sum() * ratio
        sigma = math.sqrt(bubbled.sum() + control.sum() * ratio ** 2)
        assert abs((drawn_bubbled - drawn_control * ratio)) < SIGMAS * sigma, (low, high)
        assert abs(drawn_bubbled - expected) < SIGMAS * math.sqrt(expected)


def test_the_other_populations_of_a_cell_are_read_exactly_as_the_control_reads_them():
    for address in _cells_at(0.0, 1.2, 20):
        bubbled, _volume = bright_stars._cell_densities({}, SHAPE, address, EDGE)
        control, _volume = bright_stars._cell_densities({}, BARE, address, EDGE)
        for population, value in control.items():
            if population != "young":
                assert bubbled[population] == value, population


def test_the_scatter_and_the_fill_read_the_same_expected_count_in_the_same_cell():
    shares = {population: 0.01 for population in bright_stars.SCATTERED_POPULATIONS}
    e1 = 500.0
    for address in _cells_at(0.0, 1.2, 12):
        expected = bright_stars.cell_band_rate(SHAPE, address, EDGE, e1, shares)                       # the fill's Poisson mean
        assert bright_stars._capacity(SHAPE, address, shares, e1, EDGE) == object_first.sector_capacity(expected)   # the scatter's room for objects
        center = bright_stars._cell_means(sector_position_pc(*address, EDGE), EDGE, SHAPE)
        assert expected == pytest.approx(e1 * bright_stars.volume_ratio(*address[:2], EDGE) * sum(center[p] * shares[p] for p in bright_stars.SCATTERED_POPULATIONS))


def test_the_same_seed_gives_the_same_rows_twice():
    addresses = _cells_at(0.8, 1.0, 3)
    runs = [list(bright_stars.backfill_cells(SHAPE, addresses, EDGE, 1500.0, 1000.0, None, 206)) for _ in range(2)]
    assert runs[0] == runs[1]
    streams = lambda kind, subtype: phenomenon_scatter.class_stream("test206-phenomena", kind, subtype)
    shell = sector_address_at(BIG.center_pc, EDGE)[0]
    classes = [("neutron-star", "magnetar", 1.0)]
    first = list(phenomenon_scatter._band_rows(SHAPE, shell, 1, EDGE, 20000.0, streams, classes, set(), as_cuts(None)))
    second = list(phenomenon_scatter._band_rows(SHAPE, shell, 1, EDGE, 20000.0, streams, classes, set(), as_cuts(None)))
    assert first == second


def test_the_phenomena_counts_of_a_young_class_follow_the_factor_within_poisson_sigma():
    """A class that follows the young stars (the magnetars) has the control's count times the mean factor of where the control put them, to four Poisson sigma; its total is held."""
    shell = sector_address_at(BIG.center_pc, EDGE)[0]
    streams = lambda kind, subtype: phenomenon_scatter.class_stream("test206-phenomena-counts", kind, subtype)
    classes = [("neutron-star", "magnetar", 5.0)]
    rows = {name: list(phenomenon_scatter._band_rows(shape, shell, 2, EDGE, 20000.0, streams, classes, set(), as_cuts(None))) for name, shape in (("control", BARE), ("bubbled", SHAPE))}

    def depth(row):
        return math.dist((row[5] / 1000.0, row[6] / 1000.0, row[7] / 1000.0), BIG.center_pc) / BIG.radius_pc

    for low, high in ((0.0, 0.7), (0.7, 1.0)):
        control = [r for r in rows["control"] if low <= depth(r) < high]
        bubbled = [r for r in rows["bubbled"] if low <= depth(r) < high]
        mean_factor = np.mean(FIELD.young_factor_array(SHAPE, *(np.array([[r[5], r[6], r[7]] for r in control]).T / 1000.0)))
        expected = len(control) * mean_factor
        sigma = math.sqrt(len(bubbled) + len(control) * mean_factor ** 2)
        assert len(control) > 200
        assert abs(len(bubbled) - expected) < SIGMAS * sigma, (low, high, len(control), len(bubbled), mean_factor)
    assert abs(len(rows["bubbled"]) - len(rows["control"])) < SIGMAS * math.sqrt(len(rows["bubbled"]) + len(rows["control"]))


def test_the_phenomenon_classes_that_do_not_follow_the_young_stars_are_scattered_exactly_as_with_no_bubble():
    """Boss (2026-10-16): a gas structure acts on the young stars only. Neutron stars, planetary nebulae, stellar black holes and remnants read the bubble-free density: the rows equal the control's, row for row."""
    shell = sector_address_at(BIG.center_pc, EDGE)[0]
    streams = lambda kind, subtype: phenomenon_scatter.class_stream("test206-others", kind, subtype)
    classes = [("neutron-star", None, 0.05), ("planetary-nebula", None, 0.05), ("black-hole", "stellar", 0.05), ("supernova-remnant", None, 0.05)]
    rows = {name: list(phenomenon_scatter._band_rows(shape, shell, 2, EDGE, 20000.0, streams, classes, set(), as_cuts(None))) for name, shape in (("control", BARE), ("bubbled", SHAPE))}
    assert len(rows["control"]) > 1000
    assert rows["bubbled"] == rows["control"]
