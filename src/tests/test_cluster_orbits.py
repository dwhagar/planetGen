"""GEN.2179: a cluster member's path in the cluster's potential (`physics/cluster_orbits.py`)."""

import math

import pytest

from planetgen.physics import cluster_orbits as co
from planetgen.physics import cluster_state

MASS = 1.0e4        # solar masses
RH = 3.0            # pc
A = co.plummer_scale_pc(RH)


def _circular(r):
    speed = math.sqrt(-r * co.acceleration(MASS, A, (r, 0.0, 0.0))[0])
    return (r, 0.0, 0.0), (0.0, speed, 0.0)


def test_the_plummer_scale_puts_half_the_mass_inside_the_half_mass_radius():
    enclosed = RH ** 3 / (RH * RH + A * A) ** 1.5      # M(<r) / M for a Plummer sphere is r^3 / (r^2 + a^2)^(3/2)
    assert enclosed == pytest.approx(0.5, abs=2e-4)


def test_a_member_in_a_fixed_potential_keeps_its_energy_and_angular_momentum():
    position, velocity = (4.0, 0.0, 1.0), (0.0, 0.0006, 0.0001)       # a bound, eccentric orbit
    e0, l0 = co.energy(MASS, A, position, velocity), co.angular_momentum(position, velocity)
    step = co.member_step_yr(MASS, RH)
    worst_e = worst_l = 0.0
    for _ in range(40):
        position, velocity = co.advance_fixed(MASS, A, position, velocity, step, 500)
        worst_e = max(worst_e, abs(co.energy(MASS, A, position, velocity) - e0) / abs(e0))
        l1 = co.angular_momentum(position, velocity)
        worst_l = max(worst_l, max(abs(a - b) for a, b in zip(l0, l1)) / max(abs(c) for c in l0))
    assert worst_e < 1.0e-4 and worst_l < 1.0e-9


def test_a_circular_orbit_stays_circular_and_comes_back_in_its_period():
    position, velocity = _circular(2.0)
    speed = math.hypot(*velocity)
    period = 2.0 * math.pi * 2.0 / speed
    step = co.member_step_yr(MASS, RH)
    steps = round(period / step)
    end, _ = co.advance_fixed(MASS, A, position, velocity, period / steps, steps)
    assert end == pytest.approx(position, abs=2.0e-3)


def test_a_sample_of_members_keeps_its_half_mass_radius():
    # the Plummer sphere is a stationary solution: positions drawn from it with an isotropic velocity at the local circular share stay in it
    import random
    rng = random.Random(7)
    radii0, stars = [], []
    for _ in range(300):
        u = rng.random() * 0.999
        r = A / math.sqrt(u ** (-2.0 / 3.0) - 1.0)
        cos_t, phi = 2.0 * rng.random() - 1.0, 2.0 * math.pi * rng.random()
        sin_t = math.sqrt(1.0 - cos_t ** 2)
        position = (r * sin_t * math.cos(phi), r * sin_t * math.sin(phi), r * cos_t)
        v_esc = math.sqrt(-2.0 * co.potential(MASS, A, position))
        while True:      # the speed of an isotropic Plummer sphere: q = v / v_esc has the density q^2 (1 - q^2)^3.5 (Aarseth, Henon and Wielen's rejection draw)
            q, g = rng.random(), 0.1 * rng.random()
            if g < q * q * (1.0 - q * q) ** 3.5:
                break
        speed = q * v_esc
        cos_v, phi_v = 2.0 * rng.random() - 1.0, 2.0 * math.pi * rng.random()
        sin_v = math.sqrt(1.0 - cos_v ** 2)
        stars.append((position, (speed * sin_v * math.cos(phi_v), speed * sin_v * math.sin(phi_v), speed * cos_v)))
        radii0.append(r)
    step = co.member_step_yr(MASS, RH)
    moved = [co.advance_fixed(MASS, A, p, v, step, 600)[0] for p, v in stars]
    median0 = sorted(radii0)[len(radii0) // 2]
    median1 = sorted(math.sqrt(sum(c * c for c in p)) for p in moved)[len(moved) // 2]
    assert median1 == pytest.approx(median0, rel=0.15)


def test_the_jacobi_radius_and_release():
    omega = 2.0e-8          # per year, about the Sun's
    radius = co.jacobi_radius_pc(MASS, omega)
    assert radius == pytest.approx((co.G_PC3_MSUN_YR2 * MASS / (2.0 * omega ** 2)) ** (1 / 3))
    assert not co.is_released((0.9 * radius, 0.0, 0.0), MASS, omega)
    assert co.is_released((1.1 * radius, 0.0, 0.0), MASS, omega)
    assert co.jacobi_radius_pc(MASS, 0.0) == math.inf
    assert co.is_released((0.0, 0.0, 0.0), 0.0, omega)


def _stored():
    return cluster_state.Cluster(initial_mass_sol=5.0e3, z=0.014, rho_amb_msun_pc3=1.0, c_env_myr=1000.0, density_z=0.0, expansion_unit=0.5)


def test_a_member_of_a_stored_cluster_stays_bound_while_the_cluster_lives():
    cluster = _stored()
    state = cluster_state.cluster_at(cluster, 1.0e7)
    position, velocity = (0.5 * state.half_mass_radius_pc, 0.0, 0.0), (0.0, 1.0e-6, 0.0)
    result = co.advance_member(cluster, 1.0e7, position, velocity, 2.0e6)
    assert result["released_at_yr"] is None
    assert math.sqrt(sum(c * c for c in result["position"])) < 5.0 * state.half_mass_radius_pc


def test_a_member_is_released_when_the_cluster_dissolves():
    cluster = cluster_state.Cluster(initial_mass_sol=100.0, z=0.014, rho_amb_msun_pc3=1.0, c_env_myr=10.0, density_z=0.0, expansion_unit=0.5)
    dissolves = cluster_state.dissolution_age_yr(cluster)       # a little under a million years
    assert math.isfinite(dissolves)
    start = 0.5 * dissolves
    state = cluster_state.cluster_at(cluster, start)
    result = co.advance_member(cluster, start, (0.5 * state.half_mass_radius_pc, 0.0, 0.0), (0.0, 1.0e-6, 0.0), 1.0e7)
    assert dissolves <= result["released_at_yr"] <= 1.05 * dissolves      # the step grows as the mass goes, so the release is seen within a few percent of the end


def test_the_same_inputs_give_the_same_bits():
    cluster = _stored()
    run = lambda: co.advance_member(cluster, 2.0e7, (1.0, 0.0, 0.0), (0.0, 2.0e-6, 0.0), 1.0e6)
    assert run() == run()


def test_a_negative_span_or_a_bad_step_is_refused():
    with pytest.raises(co.ClusterOrbitError):
        co.advance_member(_stored(), 1.0e7, (1.0, 0.0, 0.0), (0.0, 0.0, 0.0), -1.0)
    with pytest.raises(co.ClusterOrbitError):
        co.advance_fixed(MASS, A, (1.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0, 3)
