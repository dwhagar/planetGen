# planetgen/physics/wisdom_holman.py

"""
A Wisdom-Holman map on a fixed grid: the symplectic tier of the propagator (N2 of the 8.1 plan, tier 2 of GEN.2159)
====================================================================================================================

For a group of bodies that pull on each other too much for the nested closed form (tier 0) and the secular rates (tier 1) but never pass close (a planetary system for gigayears, the stars of a flagged tree), the
cheap way to follow them is a symplectic map: the Hamiltonian is split into the parts that can be solved exactly and the small interaction between the bodies, and the map alternates them. This is the *democratic
heliocentric* split: coordinates `q_i` of each body from the host and the momenta `p_i = m_i (v_i - V)` taken against the barycenter, so

    H = sum_i [ p_i^2 / 2 m_i - G m_0 m_i / |q_i| ]  +  |sum_i p_i|^2 / (2 m_0)  -  sum_(i<j) G m_i m_j / |q_i - q_j|
          (a Kepler orbit of each body)                (the host's reflex motion)    (the interaction, a kick)

and one step of `dt` is `kick(dt/2) drift(dt/2) kepler(dt) drift(dt/2) kick(dt/2)`. The Kepler part is the closed form (`state_kernel.step_many`, which holds `kepler.universal_step`'s arithmetic), so a small
interaction costs one Kepler solve a body a step.

**Rules the map keeps (the research behind the plan).** (1) *A fixed grid:* a group advances only in whole steps of its own `step_s`, and no step is ever shortened to reach a requested time (a run that was shortened
diverged); `advance` takes a number of steps, and a time between grid points comes from the `Path` of the steps (`orbit_path.Path`), never from a short step. (2) *It does not go through encounters:* the map is
second order in the interaction and loses its energy bound when two bodies come within a few Hill radii; `encounter_flag` says when to hand the group to the IAS15-class pass of GEN.343 (`perturbed_pass`).

Units are metres, seconds and kilograms. The states are relative to the host (the frame the orbits are stored in), as `perturbed_pass.Body`; the host's own motion is not returned.
"""

import math

import numpy as np

from planetgen.physics import constants, perturbed_pass
from planetgen.util import detmath

HILL_HANDOFF = 3.0
"""float: Two bodies closer than this many mutual Hill radii of each other are an encounter for the map: hand the group to `perturbed_pass`. (stand-in, tier T6, tweak L1: the map's energy bound fails inside about this distance, and the generator's own spacing screen (`perturbed_pass.NEAR_HILL`) is wider.)"""
STEP_PERIOD_FRACTION = 1.0 / 20.0
"""float: The default grid, as a fraction of the shortest orbital period of the group. (stand-in, tier T6, tweak L0: the usual rule for the map, an energy error near 1e-7 for a planetary system.)"""


class WisdomHolmanError(ValueError):
    """A group the map cannot take."""


def default_step_s(host_mass_kg, bodies):
    """The grid step, `STEP_PERIOD_FRACTION` of the shortest period among the bodies about the host (periapsis-based for an eccentric orbit)."""
    mu = constants.G * host_mass_kg
    shortest = math.inf
    for body in bodies:
        r = float(np.linalg.norm(body.position_m))
        speed_sq = detmath.dot(body.velocity_m_s, body.velocity_m_s)
        energy = 0.5 * speed_sq - mu / r
        if energy >= 0.0:
            raise WisdomHolmanError("a body is not bound to the host: the map follows bound groups")
        axis = -mu / (2.0 * energy)
        shortest = min(shortest, 2.0 * math.pi * math.sqrt(axis ** 3 / mu))
    return STEP_PERIOD_FRACTION * shortest


def encounter_flag(host_mass_kg, bodies, hill_handoff=HILL_HANDOFF):
    """Whether any pair is within `hill_handoff` mutual Hill radii of each other (by separation, not by axis): the group belongs to the encounter pass."""
    for i in range(len(bodies)):
        for j in range(i + 1, len(bodies)):
            a = 0.5 * (np.linalg.norm(bodies[i].position_m) + np.linalg.norm(bodies[j].position_m))
            hill = ((bodies[i].mass_kg + bodies[j].mass_kg) / (3.0 * host_mass_kg)) ** (1.0 / 3.0) * a
            if np.linalg.norm(np.array(bodies[i].position_m) - np.array(bodies[j].position_m)) < hill_handoff * hill:
                return True
    return False


def _to_dh(host_mass_kg, masses, positions, velocities):
    total = host_mass_kg + masses.sum()
    drift = (masses[:, None] * velocities).sum(axis=0) / total
    return positions.copy(), masses[:, None] * (velocities - drift)


def _from_dh(host_mass_kg, masses, q, p):
    return q, p / masses[:, None] + p.sum(axis=0) / host_mass_kg


def _kick(masses, q, p, dt):
    n = len(masses)
    delta = q[None, :, :] - q[:, None, :]
    dist_sq = np.einsum("ijk,ijk->ij", delta, delta)
    np.fill_diagonal(dist_sq, 1.0)
    weight = constants.G * masses[:, None] * masses[None, :] / dist_sq ** 1.5
    np.fill_diagonal(weight, 0.0)
    return p + dt * np.einsum("ij,ijk->ik", weight, delta)


def _kepler(host_mass_kg, masses, q, p, dt):
    from planetgen.physics import state_kernel
    states = np.concatenate([q, p / masses[:, None]], axis=1)
    mus = np.full(len(masses), constants.G * host_mass_kg)
    out, status = state_kernel.step_many(states, mus, np.full(len(masses), dt))
    if np.any(status != state_kernel.OK):
        raise WisdomHolmanError("a Kepler step did not converge: a body is on the host or the state is not finite")
    return out[:, :3], out[:, 3:] * masses[:, None]


def advance(host_mass_kg, bodies, step_s, steps):
    """
    The group `steps` whole steps of `step_s` later, as a tuple of `perturbed_pass.Body` with the same masses, radii and parents. No step is shortened: the time reached is exactly `steps * step_s`.
    """
    if not host_mass_kg > 0.0 or not step_s > 0.0 or steps < 0 or int(steps) != steps:
        raise WisdomHolmanError("the host's mass and the step must be positive and the steps a whole number")
    if not bodies:
        raise WisdomHolmanError("a group needs at least one body")
    masses = np.array([b.mass_kg for b in bodies], dtype=float)
    if np.any(masses <= 0.0):
        raise WisdomHolmanError("the map needs every body to have a mass (a test body has none to kick)")
    q, p = _to_dh(host_mass_kg, masses, np.array([b.position_m for b in bodies], dtype=float), np.array([b.velocity_m_s for b in bodies], dtype=float))
    for _ in range(int(steps)):
        p = _kick(masses, q, p, 0.5 * step_s)
        q = q + 0.5 * step_s * p.sum(axis=0) / host_mass_kg
        q, p = _kepler(host_mass_kg, masses, q, p, step_s)
        q = q + 0.5 * step_s * p.sum(axis=0) / host_mass_kg
        p = _kick(masses, q, p, 0.5 * step_s)
    position, velocity = _from_dh(host_mass_kg, masses, q, p)
    return tuple(perturbed_pass.Body(b.mass_kg, b.radius_m, tuple(float(c) for c in position[i]), tuple(float(c) for c in velocity[i]), b.parent, b.density_kg_m3)
                 for i, b in enumerate(bodies))


def energy(host_mass_kg, bodies):
    """The barycentric energy of the host and the bodies (for the tests and the step's own check)."""
    masses = np.array([b.mass_kg for b in bodies], dtype=float)
    state = np.concatenate([np.array([b.position_m for b in bodies], dtype=float).ravel(), np.array([b.velocity_m_s for b in bodies], dtype=float).ravel()])
    return perturbed_pass._invariants(state, masses, host_mass_kg)[0]
