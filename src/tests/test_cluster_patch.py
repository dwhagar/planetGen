"""GEN.2181: a local patch of a cluster, drawn and integrated (`physics/cluster_patch.py`)."""

import numpy as np
import pytest

from planetgen.physics import cluster_orbits, cluster_patch as cp

MASS, RH, N = 1.0e4, 3.0, 100


def test_the_patch_is_drawn_from_the_profile_about_its_own_center_of_mass():
    masses, x, v = cp.plummer_patch(MASS, RH, N, "seed")
    assert masses.sum() == pytest.approx(MASS) and len(masses) == N
    assert np.average(x, axis=0, weights=masses) == pytest.approx((0, 0, 0), abs=1e-9)
    assert np.average(v, axis=0, weights=masses) == pytest.approx((0, 0, 0), abs=1e-12)
    assert cp.half_mass_radius_pc(masses, x) == pytest.approx(RH, rel=0.35)      # a sample of a hundred: the median radius scatters by about a quarter


def test_the_same_seed_gives_the_same_patch_and_another_seed_another():
    first, again, other = cp.plummer_patch(MASS, RH, N, "a"), cp.plummer_patch(MASS, RH, N, "a"), cp.plummer_patch(MASS, RH, N, "b")
    assert np.array_equal(first[1], again[1]) and not np.array_equal(first[1], other[1])


def test_the_patch_keeps_its_energy_and_its_half_mass_radius_over_ten_crossing_times():
    masses, x, v = cp.plummer_patch(MASS, RH, N, "seed")
    soft = cp.softening_pc(RH)
    e0, r0 = cp.energy(masses, x, v, soft), cp.half_mass_radius_pc(masses, x)
    step = cp.step_yr(MASS, RH)
    per_crossing = int(cp.STEPS_PER_CROSSING)
    worst_e = 0.0
    for _ in range(10):
        x, v = cp.advance(masses, x, v, step, per_crossing, soft)
        worst_e = max(worst_e, abs(cp.energy(masses, x, v, soft) - e0) / abs(e0))
    assert worst_e < 1.0e-3
    assert cp.half_mass_radius_pc(masses, x) == pytest.approx(r0, rel=0.25)


def test_the_patch_conserves_momentum():
    masses, x, v = cp.plummer_patch(MASS, RH, 50, "p")
    x, v = cp.advance(masses, x, v, cp.step_yr(MASS, RH), 400, cp.softening_pc(RH))
    assert (masses[:, None] * v).sum(axis=0) == pytest.approx((0, 0, 0), abs=1e-9 * MASS * cluster_orbits.crossing_time_yr(MASS, RH) ** -1 * RH)


def test_a_bad_patch_is_refused():
    with pytest.raises(cp.PatchError):
        cp.plummer_patch(MASS, RH, 1, "x")
    masses, x, v = cp.plummer_patch(MASS, RH, 5, "x")
    with pytest.raises(cp.PatchError):
        cp.advance(masses, x, v, 0.0, 3, 0.1)
