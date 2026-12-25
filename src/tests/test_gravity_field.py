# tests/test_gravity_field.py

"""GEN.198 (with TEST.131): the gravity field evaluator (`physics/gravity_field.py`)."""

import math

import numpy as np
import pytest

from planetgen.physics import constants, position
from planetgen.physics import gravity_field as gf
from planetgen.util import draw

G = constants.G
SUN = 1.989e30
EARTH = 5.972e24
AU = 1.495978707e11


def test_two_bodies_match_newton_to_a_billionth():
    point = (3.0e9, 4.0e9, 0.0)
    mu = G * 7.0e22
    sample = gf.evaluate(point, [(0.0, 0.0, 0.0)], [mu])
    expected = mu / 5.0e9 ** 2
    assert math.hypot(*sample.acceleration) == pytest.approx(expected, rel=1e-9)
    assert sample.acceleration[0] < 0.0 and sample.acceleration[1] < 0.0  # toward the source
    assert sample.potential == pytest.approx(-mu / 5.0e9, rel=1e-9)


def test_the_tidal_tensor_of_one_mass_stretches_along_the_line_and_squeezes_across_it():
    mu = G * SUN
    sample = gf.evaluate((AU, 0.0, 0.0), [(0.0, 0.0, 0.0)], [mu])
    tensor = np.array(sample.tidal)
    assert tensor[0, 0] == pytest.approx(2.0 * mu / AU ** 3, rel=1e-9)
    assert tensor[1, 1] == pytest.approx(-mu / AU ** 3, rel=1e-9) and tensor[2, 2] == pytest.approx(-mu / AU ** 3, rel=1e-9)
    assert abs(np.trace(tensor)) < 1e-9 * 2.0 * mu / AU ** 3  # vacuum: the trace of the tidal tensor is zero
    assert sample.tidal_max == pytest.approx(2.0 * mu / AU ** 3, rel=1e-9)


def test_the_sun_earth_l1_and_l2_lie_near_one_and_a_half_million_km_with_a_saddle_in_the_tide():
    """In the frame rotating with the Earth the effective pull is the field plus the centrifugal term; it vanishes at L1 and L2, where the effective tidal tensor is a saddle."""
    masses = [SUN, EARTH]
    mus = np.array([G * m for m in masses])
    omega2 = G * (SUN + EARTH) / AU ** 3
    center_of_mass = EARTH * AU / (SUN + EARTH)
    positions = np.array([[-center_of_mass, 0.0, 0.0], [AU - center_of_mass, 0.0, 0.0]])

    def effective(x):
        sample = gf.evaluate((x, 0.0, 0.0), positions, mus)
        return sample.acceleration[0] + omega2 * x, sample

    for sign in (-1.0, 1.0):
        low, high = AU - center_of_mass + sign * 1.0e9, AU - center_of_mass + sign * 3.0e9
        lo, hi = sorted((low, high))
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if effective(lo)[0] * effective(mid)[0] <= 0.0:
                hi = mid
            else:
                lo = mid
        root = 0.5 * (lo + hi)
        assert abs(root - (AU - center_of_mass)) == pytest.approx(1.5e9, rel=0.05)
        tensor = np.array(effective(root)[1].tidal) + omega2 * np.diag([1.0, 1.0, 0.0])
        eigenvalues = np.linalg.eigvalsh(tensor)
        assert eigenvalues[0] < 0.0 < eigenvalues[-1]  # a saddle: stretching along the line, squeezing across it


def test_the_field_is_finite_inside_a_softened_source():
    sample = gf.evaluate((0.0, 0.0, 0.0), [(0.0, 0.0, 0.0)], [G * SUN], softening_m=1.0e9)
    assert all(math.isfinite(c) for c in sample.acceleration) and math.isfinite(sample.potential) and math.isfinite(sample.tidal_max)
    assert sample.potential == pytest.approx(-G * SUN / 1.0e9)


def _sector(seed, n=3000):
    stream = draw.Stream(f"gravity_field_test:{seed}")
    positions = np.array([[stream.random() * 1.0e18, stream.random() * 1.0e18, stream.random() * 1.0e18] for _ in range(n)])
    mus = np.array([G * SUN * (0.1 + stream.random()) for _ in range(n)])
    return positions, mus


def test_the_near_and_far_split_agrees_with_the_exact_sum_to_a_stated_tolerance_on_a_random_sector():
    positions, mus = _sector(7)
    point = (0.5e18, 0.5e18, 0.5e18)
    error = gf.aggregated_error(point, positions, mus, 1.0e12, cell_m=1.0e17)
    assert error < 0.02
    assert gf.aggregated_error(point, positions, mus, 1.0e12, cell_m=1.0e17, theta=0.0) == 0.0


def test_the_split_does_not_depend_on_the_order_of_the_sources_and_the_same_seed_gives_the_same_field():
    positions, mus = _sector(11, n=500)
    point = (0.4e18, 0.6e18, 0.5e18)
    first = gf.evaluate(point, positions, mus, 1.0e12, cell_m=2.0e17)
    order = np.random.default_rng(0).permutation(len(mus))
    shuffled = gf.evaluate(point, positions[order], mus[order], 1.0e12, cell_m=2.0e17)
    again = gf.evaluate(point, *_sector(11, n=500), 1.0e12, cell_m=2.0e17)
    assert np.allclose(first.acceleration, shuffled.acceleration, rtol=1e-10) and first.potential == pytest.approx(shuffled.potential, rel=1e-10)
    assert first == again


def test_the_gradient_step_is_the_movement_threshold_of_the_scale_and_a_smooth_term_adds_its_own_gradient():
    class Harmonic:
        """A smooth potential with a pull of -k x: its gradient is -k everywhere."""

        k = 1.0e-12

        def acceleration(self, points):
            return -self.k * np.asarray(points)

        def potential(self, points):
            return 0.5 * self.k * (np.asarray(points) ** 2).sum(axis=1)

    for scale in gf.SCALES:
        sample = gf.evaluate((1.0e15, 0.0, 0.0), [], [], scale=scale, smooth=Harmonic())
        assert sample.tidal[0][0] == pytest.approx(-1.0e-12, rel=1e-6) and sample.tidal_max == pytest.approx(-1.0e-12, rel=1e-6)
        assert sample.gradient_over_step == pytest.approx(sample.tidal_max * position.THRESHOLDS_M[scale], rel=1e-12)


def test_bad_inputs_are_refused():
    with pytest.raises(gf.GravityFieldError):
        gf.evaluate((0.0, 0.0), [(1.0, 0.0, 0.0)], [1.0])
    with pytest.raises(gf.GravityFieldError):
        gf.evaluate((0.0, 0.0, 0.0), [(1.0, 0.0, 0.0)], [1.0, 2.0])
    with pytest.raises(gf.GravityFieldError):
        gf.evaluate((0.0, 0.0, 0.0), [(1.0, 0.0, 0.0)], [1.0], scale="galaxy")
