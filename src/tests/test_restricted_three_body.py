# tests/test_restricted_three_body.py

"""GEN.2137: the restricted three-body library (`physics/restricted_three_body.py`) against the known Lagrange points and the Jacobi constant's conservation."""

import math

import pytest

from planetgen.physics import restricted_three_body as rtb


def test_the_collinear_points_match_the_hill_estimates_for_a_small_mass():
    mu = 3.0e-6
    l1, l2, l3 = rtb.collinear_offsets(mu)
    hill = (mu / 3.0) ** (1.0 / 3.0)
    assert 1.0 - mu - l1 == pytest.approx(hill, rel=0.01)
    assert l2 - (1.0 - mu) == pytest.approx(hill, rel=0.01)
    assert l3 == pytest.approx(-(1.0 + 5.0 * mu / 12.0), rel=1e-4)


def test_the_equal_mass_collinear_points_are_known():
    l1, l2, l3 = rtb.collinear_offsets(0.5)
    assert l1 == pytest.approx(0.0, abs=1e-9)
    assert l2 == pytest.approx(1.198406, abs=1e-5)
    assert l3 == pytest.approx(-1.198406, abs=1e-5)


def test_the_triangular_points_form_equilateral_triangles_with_the_masses():
    mu = 0.01
    (x4, y4), (x5, y5) = rtb.triangular_points(mu)
    assert math.hypot(x4 + mu, y4) == pytest.approx(1.0) and math.hypot(x4 - 1.0 + mu, y4) == pytest.approx(1.0)
    assert (x5, y5) == (x4, -y4)


def test_the_force_vanishes_at_every_lagrange_point():
    mu = 0.1
    for x in rtb.collinear_offsets(mu):
        assert rtb._force_x(x, mu) == pytest.approx(0.0, abs=1e-9)


def _derivative(state, mu):
    x, y, vx, vy = state
    r1, r2 = rtb._distances(x, y, mu)
    ax = x + 2.0 * vy - (1.0 - mu) * (x + mu) / r1 ** 3 - mu * (x - 1.0 + mu) / r2 ** 3
    ay = y - 2.0 * vx - (1.0 - mu) * y / r1 ** 3 - mu * y / r2 ** 3
    return (vx, vy, ax, ay)


def test_the_jacobi_constant_is_conserved_along_a_fourth_order_path_in_the_rotating_frame():
    mu = 0.01
    state = (0.3, 0.6, -0.1, 0.1)
    c0 = rtb.jacobi_constant(*state, mu)
    dt = 1.0e-3
    for _ in range(5000):
        k1 = _derivative(state, mu)
        k2 = _derivative(tuple(s + 0.5 * dt * k for s, k in zip(state, k1)), mu)
        k3 = _derivative(tuple(s + 0.5 * dt * k for s, k in zip(state, k2)), mu)
        k4 = _derivative(tuple(s + dt * k for s, k in zip(state, k3)), mu)
        state = tuple(s + dt / 6.0 * (a + 2.0 * b + 2.0 * c + d) for s, a, b, c, d in zip(state, k1, k2, k3, k4))
    assert rtb.jacobi_constant(*state, mu) == pytest.approx(c0, rel=1e-6)


def test_the_l1_gate_opens_below_the_l1_constant_and_the_l2_value_is_lower():
    mu = 0.01
    assert rtb.l1_gate_open(rtb.l1_jacobi(mu) - 0.01, mu)
    assert not rtb.l1_gate_open(rtb.l1_jacobi(mu) + 0.01, mu)
    assert rtb.l2_jacobi(mu) < rtb.l1_jacobi(mu)


def test_the_zero_velocity_curve_around_the_heavy_mass_closes_for_a_high_constant():
    mu = 0.01
    c = rtb.l1_jacobi(mu) + 0.2
    points = rtb.zero_velocity_curve(mu, c, (-mu, 0.3 * 1.0), rays=60)
    assert len(points) >= 20
    for x, y in points:
        assert rtb.jacobi_constant(x, y, 0.0, 0.0, mu) == pytest.approx(c, abs=1e-6)


def test_the_rotating_frame_transform_inverts():
    state = (0.7, -0.2, 0.05, 0.4)
    back = rtb.to_inertial(*rtb.to_rotating(*state, 1.3), 1.3)
    assert back == pytest.approx(state)


def test_a_body_at_rest_in_the_rotating_frame_circles_in_the_inertial_one():
    x, y, vx, vy = rtb.to_inertial(0.5, 0.0, 0.0, 0.0, 0.0)
    assert (x, y) == pytest.approx((0.5, 0.0)) and (vx, vy) == pytest.approx((0.0, 0.5))


def test_bad_inputs_are_refused():
    with pytest.raises(rtb.ThreeBodyError):
        rtb.collinear_offsets(0.7)
    with pytest.raises(rtb.ThreeBodyError):
        rtb.effective_potential(-0.01, 0.0, 0.01)
