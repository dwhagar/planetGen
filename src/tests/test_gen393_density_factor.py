"""
The superbubbles' factor in the density (GEN.393, `planetgen.galaxy.density_modulation`): the young population is multiplied by the
bubbles' factor in every form of the density, the others are not, a shape with no handle (or a point no bubble reaches) reads
exactly as before, and the forms agree with one another.
"""

import math

import numpy as np
import pytest

from planetgen.galaxy import bubble_field, density, density_modulation, nebula_field, superbubble_field
from planetgen.galaxy.density import build_galaxy_shape

BARE = build_galaxy_shape(
    disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
    bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
SEED = bytes(range(16))
FIELD = bubble_field.BubbleField(SEED)
SHAPE = BARE._replace(bubbles=FIELD)
BIG = next(b for b in superbubble_field.all_bubbles(SEED, BARE, 4000.0) if b.radius_pc > 300.0 and abs(b.center_pc[2]) < 60.0)
CENTER = BIG.center_pc
RIM = (CENTER[0] + BIG.radius_pc * 0.97, CENTER[1], CENTER[2])
INSIDE = (CENTER[0] + BIG.radius_pc * 0.3, CENTER[1], CENTER[2])


def _far_from_bubbles():
    """Points on the disk that no bubble reaches."""
    found = []
    for step in range(400):
        angle = 2.0 * math.pi * step / 400
        point = (7000.0 * math.cos(angle), 7000.0 * math.sin(angle), 20.0)
        if FIELD.young_factor(SHAPE, point) == 1.0 and not FIELD.bubbles_in_box(SHAPE, point, point):
            found.append(point)
    return found[:12]


def test_a_shape_with_no_handle_reads_as_before_and_the_modulation_says_one():
    assert density_modulation.young_factor(BARE, RIM) == 1.0
    assert (density_modulation.young_factor_array(BARE, [RIM[0], 1.0], [RIM[1], 1.0], 0.0) == 1.0).all()
    assert BARE.bubbles is None


def test_where_no_bubble_reaches_the_density_is_identical_with_the_handle():
    points = _far_from_bubbles()
    assert len(points) >= 4
    for point in points:
        assert density.population_densities(point, SHAPE) == density.population_densities(point, BARE)
        assert density.relative_density(point, SHAPE) == density.relative_density(point, BARE)
    x, y, z = (np.array([p[i] for p in points]) for i in range(3))
    assert all((density.population_densities_array(x, y, z, SHAPE)[name] == density.population_densities_array(x, y, z, BARE)[name]).all()
               for name in ("young", "intermediate", "old", "bulge", "halo"))
    assert (density.total_density_array(x, y, z, SHAPE) == density.total_density_array(x, y, z, BARE)).all()


@pytest.mark.parametrize("point", [INSIDE, RIM, CENTER])
def test_only_the_young_stars_change_and_by_the_factor(point):
    changed, bare = density.population_densities(point, SHAPE), density.population_densities(point, BARE)
    factor = FIELD.young_factor(SHAPE, point)
    assert factor != 1.0
    assert changed["young"] == pytest.approx(bare["young"] * factor, rel=1e-12)
    for name in changed:
        if name != "young":
            assert changed[name] == bare[name]


def test_a_cavity_has_fewer_young_stars_and_its_rim_more():
    bare = density.population_densities(INSIDE, BARE)["young"]
    assert density.population_densities(INSIDE, SHAPE)["young"] < bare
    assert density.population_densities(RIM, SHAPE)["young"] > density.population_densities(RIM, BARE)["young"]


@pytest.mark.parametrize("point", [INSIDE, RIM, CENTER])
def test_the_populations_still_sum_to_the_relative_density_and_the_array_forms_agree(point):
    changed = density.population_densities(point, SHAPE)
    assert sum(changed.values()) == pytest.approx(density.relative_density(point, SHAPE), rel=1e-9)
    x, y, z = (np.array([point[i]]) for i in range(3))
    array = density.population_densities_array(x, y, z, SHAPE)
    for name in ("young", "intermediate", "old", "bulge", "halo"):
        assert array[name][0] == pytest.approx(changed[name], rel=1e-9)
    assert density.total_density_array(x, y, z, SHAPE)[0] == pytest.approx(density.relative_density(point, SHAPE), rel=1e-9)


def test_the_factor_array_matches_the_one_point_form_on_a_grid_across_the_bubble():
    x = np.linspace(CENTER[0] - 1.2 * BIG.radius_pc, CENTER[0] + 1.2 * BIG.radius_pc, 61)
    y = np.full_like(x, CENTER[1])
    z = np.full_like(x, CENTER[2] + 0.1 * BIG.radius_pc)
    array = FIELD.young_factor_array(SHAPE, x, y, z)
    one = [FIELD.young_factor(SHAPE, (x[i], y[i], z[i])) for i in range(len(x))]
    assert array == pytest.approx(one, rel=1e-12)
    assert array.min() < 1.0 < array.max()


def test_the_gas_the_bubbles_clear_is_read_with_no_bubble_in_it():
    """The bubbles' own placement and the cloud field's gas read the bubble-free density, so the factor does not feed back."""
    for point in (INSIDE, RIM):
        assert nebula_field.gas_factor(point, SHAPE) == nebula_field.gas_factor(point, BARE)
    x, y, z = (np.array([INSIDE[i], RIM[i]]) for i in range(3))
    assert (nebula_field.gas_factor_array(x, y, z, SHAPE) == nebula_field.gas_factor_array(x, y, z, BARE)).all()
    assert superbubble_field.all_bubbles(SEED, SHAPE, 3000.0) == superbubble_field.all_bubbles(SEED, BARE, 3000.0)


def test_over_the_disk_the_bubbles_move_young_stars_to_shells_and_the_census_is_reported():
    """
    The galaxy-wide check of GEN.391 (a test target, never an input): the young stars on bubble shells, as a share of all the
    young stars, against the 14 to 30 percent of massive stars that form triggered ([R4347]); and the young stars' total against
    what it was with no bubble.
    """
    rng = np.random.default_rng(1)
    count = 60000
    radius, angle, height = rng.uniform(2000.0, 10000.0, count), rng.uniform(0.0, 2.0 * math.pi, count), rng.normal(0.0, 60.0, count)
    x, y = radius * np.cos(angle), radius * np.sin(angle)
    bare = density.population_densities_array(x, y, height, BARE)["young"] * radius
    changed = density.population_densities_array(x, y, height, SHAPE)["young"] * radius
    factor = FIELD.young_factor_array(SHAPE, x, y, height)
    assert changed.sum() == pytest.approx((bare * factor).sum())
    on_shell = factor > 1.0
    share = changed[on_shell].sum() / changed.sum()
    total = changed.sum() / bare.sum()
    assert 0.0 < share < 1.0 and 0.5 < total < 3.0
    print(f"young stars on a shell {share:.3f} of all, young total {total:.3f} of the bubble-free total")
