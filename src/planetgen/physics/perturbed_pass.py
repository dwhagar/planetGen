# planetgen/physics/perturbed_pass.py

"""
The perturbed pass for a system: the host, its siblings, moons and an outside perturber integrated through an encounter (GEN.343)
=================================================================================================================================

The update steps a planet on its own conic about its host (`kepler.universal_step`, the clockwork). That is exact for a lone body and wrong while something else pulls on it as hard as the host
does: a star's close flyby, a sibling at a close pass, a moon inside its planet's Hill sphere. This module is the other path (capture-and-ejection-design.md section 3, tier 2): it integrates
every body together, adaptively, for the stretch of time the encounter lasts.

* **Frame.** Positions and velocities are relative to the host (the frame the orbits are stored in). The equation of motion of a body about the host is the host's pull, plus for every other
  body the pull of that body on it *minus* the pull of that body on the host (the host tide, the indirect term): `a_i = -G M r_i / r_i^3 + sum_j G m_j ((r_j - r_i)/|r_j - r_i|^3 - r_j/|r_j|^3)`.
  This is the exact N-body problem written in the host's frame, so nothing is approximated by the choice of frame. A moon goes in with its planet as one more body (its state relative to the
  host); its `parent` names the planet whose Roche limit it is held to.
* **Integrator.** Dormand and Prince's eighth-order method (`scipy.integrate.DOP853`; REBOUND is not a dependency) with its own step control, stepped one accepted sub-step at a time.
* **Error control by energy.** The barycentric energy and angular momentum of the whole set are computed at the start and end. When the energy changes by more than `energy_tolerance` of its size
  the pass is run again with `REFINE` times the tolerance of the step control, up to `MAX_REFINEMENTS` times; the answer says how many it took and the error it ended with, and never claims
  more (`converged` false when the last try still drifted).
* **Contact and Roche limit, every sub-step.** After each accepted sub-step the pairs' separations are compared with the sum of their radii (a *contact*) and each moon's distance from its parent
  with the parent's Roche limit for the moon's density (a *roche* crossing). The first such event ends the pass at its time, found by bisection on the sub-step's dense output; the
  caller applies it (`physics/collision_outcome.resolve`, then `collision_apply.apply`) and may start a new pass from the state returned.
* **No perturber, no pass.** `advance` takes the cheap clockwork (`kepler.universal_step` for each body about the host) when it is given no perturber and no body is within `NEAR_HILL` of another
  in mutual Hill radii of the host; otherwise it calls `integrate`.

Units are SI (metres, seconds, kilograms) with `constants.G`.
"""

import dataclasses
import math

import numpy as np
from scipy.integrate import DOP853

from planetgen.physics import constants, kepler, orbits

REFINE = 0.01
"""float: The factor on the step control's tolerance for each rerun after an energy drift above the limit. (stand-in, tier T6, tweak L0: a hundredth takes a few orbits' worth of drift to the limit in one try.)"""
MAX_REFINEMENTS = 3
"""int: The most reruns a pass makes. (stand-in, tier T6, tweak L0: three hundredths of a hundredth of the start is far below the 1e-9 the first try gets for a smooth pass.)"""
RELATIVE_TOLERANCE = 1.0e-10
"""float: The step control's first relative tolerance. (stand-in, tier T6, tweak L0: the order that holds energy to 1e-9 over a close pass of a moderate eccentricity.)"""
ENERGY_TOLERANCE = 1.0e-8
"""float: The default relative energy change a pass may show. (stand-in, tier T6, tweak L0: far under every threshold the update uses, so a pass never shows as a visible energy error.)"""
NEAR_HILL = 3.5
"""float: Two bodies closer than this many mutual Hill radii of the host in semi-major axis are near enough to pull on each other, so `advance` integrates the system. (derived: the Hill spacing under which two planets' orbits are unstable for the generator's own screen, `generation.validation.check_orbit_spacing`.)"""


class PerturbedPassError(ValueError):
    """An input the pass cannot take."""


@dataclasses.dataclass(frozen=True)
class Body:
    """A body of the pass: `mass_kg`, `radius_m` (for contact), `position_m` and `velocity_m_s` relative to the host, and `parent`, the index in the list of the planet a moon orbits (else `None`)."""

    mass_kg: float
    radius_m: float
    position_m: tuple
    velocity_m_s: tuple
    parent: int | None = None
    density_kg_m3: float | None = None


@dataclasses.dataclass(frozen=True)
class Event:
    """What ended a pass early: `kind` `contact` or `roche`, the `time_s` it happened at (from the start), and the indices of the bodies."""

    kind: str
    time_s: float
    first: int
    second: int


@dataclasses.dataclass(frozen=True)
class Result:
    """The pass's answer. `bodies` are the states at `time_s` (the end of the step, or the first event), `event` is `None` when the step ran whole, `energy_error` the relative energy change, `converged` whether
    that is within the tolerance asked, `refinements` how many reruns it took and `steps` the sub-steps of the last run."""

    bodies: tuple
    time_s: float
    event: Event | None
    energy_error: float
    angular_momentum_error: float
    converged: bool
    refinements: int
    steps: int


def _arrays(host_mass_kg, bodies):
    if not host_mass_kg > 0.0 or not math.isfinite(host_mass_kg):
        raise PerturbedPassError("the host's mass must be positive and finite")
    if not bodies:
        raise PerturbedPassError("a pass needs at least one body besides the host")
    mass = np.array([b.mass_kg for b in bodies], dtype=float)
    radius = np.array([b.radius_m for b in bodies], dtype=float)
    state = np.concatenate([np.array([b.position_m for b in bodies], dtype=float).ravel(), np.array([b.velocity_m_s for b in bodies], dtype=float).ravel()])
    if not np.all(np.isfinite(state)) or np.any(mass < 0.0) or np.any(radius < 0.0):
        raise PerturbedPassError("every state, mass and radius must be finite and not negative")
    if any(np.linalg.norm(b.position_m) == 0.0 for b in bodies):
        raise PerturbedPassError("a body sits on the host")
    for index, body in enumerate(bodies):
        if body.parent is not None and (not 0 <= body.parent < len(bodies) or body.parent == index or not body.density_kg_m3 or not bodies[body.parent].density_kg_m3):
            raise PerturbedPassError("a moon names a parent in the list and both bodies need a density for the Roche limit")
    return mass, radius, state


def _accelerations(positions, mass, mu_host):
    """
    The host-frame accelerations of every body: the host's pull, the direct pull of every other body, and the host tide, minus the host's own acceleration toward every body (itself
    included, so a body's pull on the host is counted).
    """
    radius_sq = np.einsum("ij,ij->i", positions, positions)
    own = -mu_host * positions / (radius_sq ** 1.5)[:, None]
    host_motion = (constants.G * mass / radius_sq ** 1.5)[:, None] * positions
    delta = positions[None, :, :] - positions[:, None, :]
    dist_sq = np.einsum("ijk,ijk->ij", delta, delta)
    np.fill_diagonal(dist_sq, 1.0)
    weight = constants.G * mass[None, :] / dist_sq ** 1.5
    np.fill_diagonal(weight, 0.0)
    direct = np.einsum("ij,ijk->ik", weight, delta)
    return own + direct - host_motion.sum(axis=0)[None, :]


def _derivative(_, y, mass, mu_host):
    n = len(mass)
    positions = y[: 3 * n].reshape(n, 3)
    velocities = y[3 * n:]
    return np.concatenate([velocities, _accelerations(positions, mass, mu_host).ravel()])


def _barycentric(y, mass, host_mass):
    """Barycentric positions and velocities of the host (row 0) and the bodies from the host-frame state."""
    n = len(mass)
    positions = y[: 3 * n].reshape(n, 3)
    velocities = y[3 * n:].reshape(n, 3)
    total = host_mass + mass.sum()
    shift_p = -(mass[:, None] * positions).sum(axis=0) / total
    shift_v = -(mass[:, None] * velocities).sum(axis=0) / total
    return (np.vstack([shift_p, positions + shift_p]), np.vstack([shift_v, velocities + shift_v]), np.concatenate([[host_mass], mass]))


def _invariants(y, mass, host_mass):
    """Total energy and the angular momentum vector's size of the whole set, barycentric."""
    positions, velocities, masses = _barycentric(y, mass, host_mass)
    kinetic = 0.5 * float((masses * np.einsum("ij,ij->i", velocities, velocities)).sum())
    potential = 0.0
    for i in range(len(masses)):
        for j in range(i + 1, len(masses)):
            potential -= constants.G * masses[i] * masses[j] / float(np.linalg.norm(positions[i] - positions[j]))
    angular = np.cross(positions, velocities) * masses[:, None]
    return kinetic + potential, float(np.linalg.norm(angular.sum(axis=0)))


def _event_at(y, bodies, radius, roche):
    n = len(bodies)
    positions = y[: 3 * n].reshape(n, 3)
    for i in range(n):
        for j in range(i + 1, n):
            if radius[i] + radius[j] > 0.0 and np.linalg.norm(positions[i] - positions[j]) < radius[i] + radius[j]:
                return ("contact", i, j)
    for index, limit in roche:
        parent = bodies[index].parent
        if np.linalg.norm(positions[index] - positions[parent]) < limit:
            return ("roche", index, parent)
    return None


def _roche_limits(bodies):
    limits = []
    for index, body in enumerate(bodies):
        if body.parent is not None:
            parent = bodies[body.parent]
            limits.append((index, orbits.roche_limit_m(parent.radius_m, parent.density_kg_m3, body.density_kg_m3)))
    return limits


def _run(host_mass_kg, bodies, dt_s, rtol, mass, radius, y0):
    mu_host = constants.G * host_mass_kg
    roche = _roche_limits(bodies)
    n = len(bodies)
    scale = max(float(np.abs(y0[: 3 * n]).max()), 1.0)
    atol = np.concatenate([np.full(3 * n, rtol * scale), np.full(3 * n, rtol * max(float(np.abs(y0[3 * n:]).max()), 1.0e-6))])
    solver = DOP853(lambda t, y: _derivative(t, y, mass, mu_host), 0.0, y0, abs(dt_s), rtol=rtol, atol=atol, first_step=None)
    steps = 0
    previous_y, previous_t = y0.copy(), 0.0
    while solver.status == "running":
        solver.step()
        steps += 1
        hit = _event_at(solver.y, bodies, radius, roche)
        if hit is not None:
            dense = solver.dense_output()
            low, high = previous_t, solver.t
            for _ in range(60):
                middle = 0.5 * (low + high)
                if _event_at(dense(middle), bodies, radius, roche) is None:
                    low = middle
                else:
                    high = middle
            y_event = dense(high)
            return y_event, high, _event_at(y_event, bodies, radius, roche) or hit, steps
        previous_y, previous_t = solver.y.copy(), solver.t
    return solver.y, solver.t, None, steps


def integrate(host_mass_kg, bodies, dt_s, energy_tolerance=ENERGY_TOLERANCE):
    """
    Integrates the host and `bodies` (a list of `Body`, states relative to the host) `dt_s` seconds forward (positive only: a forecast is run forward from the stored state). It ends early at the first
    contact or Roche-limit crossing. Returns a `Result`.
    """
    if not dt_s > 0.0 or not math.isfinite(dt_s):
        raise PerturbedPassError("the step must be positive and finite")
    mass, radius, y0 = _arrays(host_mass_kg, bodies)
    energy0, angular0 = _invariants(y0, mass, host_mass_kg)
    rtol = RELATIVE_TOLERANCE
    for attempt in range(MAX_REFINEMENTS + 1):
        y, t, hit, steps = _run(host_mass_kg, bodies, dt_s, rtol, mass, radius, y0)
        energy1, angular1 = _invariants(y, mass, host_mass_kg)
        error = abs(energy1 - energy0) / abs(energy0)
        if error <= energy_tolerance or attempt == MAX_REFINEMENTS:
            break
        rtol *= REFINE
    n = len(bodies)
    positions, velocities = y[: 3 * n].reshape(n, 3), y[3 * n:].reshape(n, 3)
    final = tuple(dataclasses.replace(body, position_m=tuple(float(c) for c in positions[i]), velocity_m_s=tuple(float(c) for c in velocities[i])) for i, body in enumerate(bodies))
    event = Event(hit[0], float(t), hit[1], hit[2]) if hit is not None else None
    return Result(final, float(t), event, error, abs(angular1 - angular0) / angular0 if angular0 else 0.0, error <= energy_tolerance, attempt, steps)


def _mutual_hill_ratio(host_mass_kg, first, second):
    """The distance of two bodies' orbits in axis, over their mutual Hill radius about the host (large: well apart)."""
    def axis(body):
        r = float(np.linalg.norm(body.position_m))
        v2 = float(np.dot(body.velocity_m_s, body.velocity_m_s))
        energy = 0.5 * v2 - constants.G * host_mass_kg / r
        return -constants.G * host_mass_kg / (2.0 * energy) if energy < 0.0 else math.inf
    a1, a2 = axis(first), axis(second)
    if math.isinf(a1) or math.isinf(a2):
        return 0.0
    hill = ((first.mass_kg + second.mass_kg) / (3.0 * host_mass_kg)) ** (1.0 / 3.0) * 0.5 * (a1 + a2)
    return abs(a2 - a1) / hill if hill > 0.0 else math.inf


def advance(host_mass_kg, bodies, dt_s, perturbers=(), energy_tolerance=ENERGY_TOLERANCE):
    """
    Moves `bodies` `dt_s` forward. With no `perturber` (a list of `Body`, an outside star or planet in the host's frame) and no pair within `NEAR_HILL` mutual Hill radii the bodies go by
    the clockwork, each on its own conic (`kepler.universal_step`), and the result has `steps` 0; otherwise the whole set, perturbers last, is integrated and the perturbers' final states are
    returned with the bodies'.
    """
    bodies = list(bodies)
    perturbers = list(perturbers)
    near = any(_mutual_hill_ratio(host_mass_kg, bodies[i], bodies[j]) < NEAR_HILL for i in range(len(bodies)) for j in range(i + 1, len(bodies)))
    moons = any(body.parent is not None for body in bodies)
    if not perturbers and not near and not moons:
        mu = constants.G * host_mass_kg
        moved = []
        for body in bodies:
            position, velocity = kepler.universal_step(body.position_m, body.velocity_m_s, mu, dt_s)
            moved.append(dataclasses.replace(body, position_m=position, velocity_m_s=velocity))
        return Result(tuple(moved), dt_s, None, 0.0, 0.0, True, 0, 0)
    return integrate(host_mass_kg, bodies + perturbers, dt_s, energy_tolerance)
