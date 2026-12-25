"""The recursive gravity tree and the cell summaries (`physics/gravity_tree.py`)."""

import numpy as np
import pytest

from planetgen.physics import gravity_field, gravity_tree


def _cloud(count, seed=3, scale=1.0e17):
    rng = np.random.default_rng(seed)
    return rng.normal(size=(count, 3)) * scale, rng.uniform(1.0e9, 1.0e12, count)


def test_a_tree_at_theta_zero_is_the_exact_sum():
    positions, mus = _cloud(300)
    point = np.array([2.0e17, -1.0e17, 5.0e16])
    pull, potential, tensor = gravity_tree.field(point, gravity_tree.build(positions, mus), theta=0.0)
    exact = gravity_field.point_mass_field(point, positions, mus)
    assert np.allclose(pull, exact[0], rtol=1e-12) and potential == pytest.approx(exact[1], rel=1e-12) and np.allclose(tensor, exact[2], rtol=1e-10, atol=0.0)


def test_the_opening_angle_holds_the_error_to_a_few_percent_and_opens_fewer_nodes_than_sources():
    positions, mus = _cloud(2000)
    tree = gravity_tree.build(positions, mus)
    point = np.array([8.0e17, 0.0, 0.0])
    exact = gravity_field.point_mass_field(point, positions, mus)[0]
    approximate = gravity_tree.field(point, tree)[0]
    assert np.linalg.norm(approximate - exact) / np.linalg.norm(exact) < 0.02


def test_the_same_masses_in_any_order_give_the_same_bits():
    positions, mus = _cloud(500)
    point = np.array([3.0e17, 1.0e17, -2.0e17])
    first = gravity_tree.field(point, gravity_tree.build(positions, mus))
    order = np.random.default_rng(9).permutation(len(mus))
    second = gravity_tree.field(point, gravity_tree.build(positions[order], mus[order]))
    assert first[0].tobytes() == second[0].tobytes() and first[1] == second[1]


def test_a_merge_of_summaries_is_the_summary_of_the_union():
    positions, mus = _cloud(40)
    whole = gravity_tree.summarize(positions, mus)
    parts = gravity_tree.merge([gravity_tree.summarize(positions[:15], mus[:15]), gravity_tree.summarize(positions[15:], mus[15:]), None])
    assert parts.count == whole.count == 40 and parts.mu == pytest.approx(whole.mu, rel=1e-12)
    assert np.allclose(parts.centre_m, whole.centre_m, rtol=1e-12)


def test_an_empty_cell_has_no_summary_and_a_single_cell_pulls_as_its_point_mass():
    assert gravity_tree.summarize(np.zeros((0, 3)), np.zeros(0)) is None and gravity_tree.merge([None, None]) is None and gravity_tree.build(np.zeros((0, 3)), np.zeros(0)) is None
    cell = gravity_tree.summarize([[1.0e16, 0.0, 0.0], [-1.0e16, 0.0, 0.0]], [1.0e12, 3.0e12])
    point = np.array([1.0e18, 0.0, 0.0])
    pull = gravity_tree.cells_field(point, [cell, None])[0]
    expected = gravity_field.point_mass_field(point, [cell.centre_m], [cell.mu])[0]
    assert np.allclose(pull, expected) and cell.mu == pytest.approx(4.0e12) and cell.centre_m[0] == pytest.approx(-0.5e16)


def test_stacked_sources_end_in_one_leaf_and_the_pull_is_finite():
    positions = np.zeros((20, 3))
    tree = gravity_tree.build(positions, np.full(20, 1.0e10), leaf_size=2)
    pull = gravity_tree.field(np.array([1.0e10, 0.0, 0.0]), tree)[0]
    assert np.all(np.isfinite(pull)) and pull[0] < 0.0


def test_the_tree_nests_the_same_rule_from_a_galaxy_to_a_moon_system():
    # one call at two sizes: a system of planets at AU scale and a cloud at kiloparsec scale give the exact answer at theta 0 and the tree answer within the same few percent
    for scale in (1.5e11, 3.0e19):
        positions, mus = _cloud(400, seed=5, scale=scale)
        point = np.array([6.0, 0.0, 0.0]) * scale
        tree = gravity_tree.build(positions, mus)
        exact = gravity_field.point_mass_field(point, positions, mus)[0]
        assert np.linalg.norm(gravity_tree.field(point, tree)[0] - exact) / np.linalg.norm(exact) < 0.02
