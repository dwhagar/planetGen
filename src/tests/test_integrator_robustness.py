# tests/test_integrator_robustness.py

"""TEST.977 (gravity item G4): conservation, step-halving convergence and an eccentric close pass for `kepler.universal_step`, `state_kernel` and the GEN.343 integrator."""

import math

import numpy as np
import pytest

from planetgen.physics import kepler, state_kernel
from planetgen.physics import perturbed_pass as pp

MU = 1.0  # units where G M = 1 and the semi-major axis is 1: the period is 2 pi


def _state(e, a=1.0, true_anomaly=0.0):
    """A state on an ellipse of axis `a` and eccentricity `e` in the x-y plane, at the true anomaly given."""
    p = a * (1.0 - e * e)
    r = p / (1.0 + e * math.cos(true_anomaly))
    speed = math.sqrt(MU / p)
    return ((r * math.cos(true_anomaly), r * math.sin(true_anomaly), 0.0),
            (-speed * math.sin(true_anomaly), speed * (e + math.cos(true_anomaly)), 0.0))


def _invariants(position, velocity):
    r = np.array(position)
    v = np.array(velocity)
    energy = 0.5 * v @ v - MU / np.linalg.norm(r)
    h = np.cross(r, v)
    laplace = np.cross(v, h) - MU * r / np.linalg.norm(r)
    return energy, h, laplace


@pytest.mark.parametrize("e", [0.0, 0.5, 0.9, 0.99, 0.999])
def test_the_universal_step_conserves_energy_momentum_and_the_laplace_vector_over_many_steps(e):
    position, velocity = _state(e, true_anomaly=0.3)
    energy0, h0, laplace0 = _invariants(position, velocity)
    for _ in range(2000):
        position, velocity = kepler.universal_step(position, velocity, MU, 0.37)
    energy1, h1, laplace1 = _invariants(position, velocity)
    assert abs(energy1 - energy0) < 1.0e-9 * abs(energy0)
    assert np.allclose(h1, h0, rtol=1.0e-9, atol=1.0e-12)
    assert np.allclose(laplace1, laplace0, rtol=1.0e-8, atol=1.0e-9)


@pytest.mark.parametrize("e", [0.0, 0.7, 0.99])
def test_halving_the_step_gives_the_same_state_to_rounding(e):
    """The step is the closed form, so two half steps are one whole step; a numerical integrator would converge at its order, this one agrees to 1e-9."""
    position, velocity = _state(e, true_anomaly=1.0)
    whole = kepler.universal_step(position, velocity, MU, 3.0)
    half = kepler.universal_step(position, velocity, MU, 1.5)
    half = kepler.universal_step(half[0], half[1], MU, 1.5)
    quarter = (position, velocity)
    for _ in range(4):
        quarter = kepler.universal_step(quarter[0], quarter[1], MU, 0.75)
    assert np.allclose(whole[0], half[0], rtol=0, atol=1.0e-8) and np.allclose(whole[0], quarter[0], rtol=0, atol=1.0e-8)
    assert np.allclose(whole[1], half[1], rtol=0, atol=1.0e-8) and np.allclose(whole[1], quarter[1], rtol=0, atol=1.0e-8)


def test_a_step_forward_then_back_returns_to_the_start_through_an_eccentric_periapsis():
    position, velocity = _state(0.999, true_anomaly=-0.5)
    forward = kepler.universal_step(position, velocity, MU, 1.7)
    back = kepler.universal_step(forward[0], forward[1], MU, -1.7)
    assert np.allclose(back[0], position, atol=1.0e-8) and np.allclose(back[1], velocity, atol=1.0e-6)


def test_the_state_kernel_agrees_with_the_universal_step_for_an_eccentric_close_pass():
    position, velocity = _state(0.99, true_anomaly=-1.0)
    expected = kepler.universal_step(position, velocity, MU, 2.9)
    states = np.array([[*position, *velocity]])
    out, status = state_kernel.step_many(states, np.array([MU]), np.array([2.9]))
    assert status[0] == state_kernel.OK
    assert np.allclose(out[0][:3], expected[0], rtol=0, atol=1.0e-7) and np.allclose(out[0][3:], expected[1], rtol=0, atol=1.0e-6)


def test_a_fixed_step_leapfrog_misses_an_eccentric_close_pass_that_the_adaptive_pass_holds():
    """The reason GEN.343 is adaptive: a kick-drift-kick step of a hundredth of the period loses energy at the periapsis of e = 0.99, the adaptive pass does not (`nbody_check` uses the fixed step)."""
    e = 0.99
    position, velocity = _state(e)
    pos, vel = np.array(position), np.array(velocity)
    energy0 = _invariants(pos, vel)[0]
    dt = 2.0 * math.pi / 100.0
    for _ in range(100):
        vel = vel - 0.5 * dt * MU * pos / np.linalg.norm(pos) ** 3
        pos = pos + dt * vel
        vel = vel - 0.5 * dt * MU * pos / np.linalg.norm(pos) ** 3
    leapfrog_error = abs(_invariants(pos, vel)[0] - energy0) / abs(energy0)
    # the same orbit through the pass: a planet of 1 kg about a host whose G M is 1 (in SI units the numbers scale; use real units with the same shape)
    from planetgen.physics import constants
    host = 1.989e30
    a = 1.495978707e11
    scale_v = math.sqrt(constants.G * host / a)
    body = pp.Body(1.0e3, 1.0, (a * (1.0 - e), 0.0, 0.0), (0.0, scale_v * math.sqrt((1.0 + e) / (1.0 - e)), 0.0))
    far = pp.Body(1.0, 1.0, (1.0e14, 0.0, 0.0), (0.0, 0.0, 0.0))
    period = 2.0 * math.pi * math.sqrt(a ** 3 / (constants.G * host))
    result = pp.integrate(host, [body, far], period)
    assert result.converged and result.energy_error < 1.0e-8
    assert leapfrog_error > 1.0e-4
    assert np.allclose(result.bodies[0].position_m, body.position_m, atol=1.0e-4 * a)  # one full period returns to the start
