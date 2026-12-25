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
* **Integrator (Boss, 12-21: an IAS15-class integrator written from the paper, not a library one).** the published IAS15 scheme: a 15th-order Gauss-Radau scheme, seven substeps at the
  Radau spacings `RADAU`, the acceleration over a step a degree-seven polynomial `a(t) = a0 + b0 t + b1 t^2 + ... + b6 t^7` found by predictor-corrector iteration on the substep
  accelerations until `b6` stops changing, and a step set from the size of `b6` against the accelerations (`EPSILON`), so the step shrinks through a close pass and grows again and no
  step is fixed by hand. The step ends exactly at the time asked. It works in units of the largest starting distance and the host's dynamical time, so the same arithmetic holds from moons to
  stars. (Every stored fuse names its integrator and grid: `INTEGRATOR` and the `steps` of the `Result`.)
* **Error control by energy.** The barycentric energy and angular momentum of the whole set are computed at the start and end. When the energy changes by more than `energy_tolerance` of its size
  the pass is run again with `REFINE` times the `EPSILON`, up to `MAX_REFINEMENTS` times; the answer says how many it took and the error it ended with, and never claims
  more (`converged` false when the last try still drifted).
* **Contact and Roche limit, every sub-step.** After each accepted step the pairs' separations are compared with the sum of their radii (a *contact*) and each moon's distance from its parent
  with the parent's Roche limit for the moon's density (a *roche* crossing). The first such event ends the pass at its time, found by bisection on the step's own polynomial (the same
  curve the integrator used); the caller applies it (`physics/collision_outcome.resolve`, then `collision_apply.apply`) and may start a new pass from the state returned.
* **No perturber, no pass.** `advance` takes the cheap clockwork (`kepler.universal_step` for each body about the host) when it is given no perturber and no body is within `NEAR_HILL = 3.5
  in mutual Hill radii of the host; otherwise it calls `integrate`.

Units are SI (metres, seconds, kilograms) with `constants.G`.
"""

import dataclasses
import math

import numpy as np

from planetgen.physics import constants, kepler, orbits
from planetgen.util import detmath

INTEGRATOR = "ias15"
"""str: The integrator a stored fuse names (GEN.2141): the published IAS15 scheme."""
RADAU = (0.0562625605369221464656522, 0.1802406917368923649875799, 0.3526247171131696373739078, 0.5471536263305553830014486,
         0.7342101772154105410531523, 0.8853209468390957680903598, 0.9775206135612875018911745)
"""tuple: The seven interior spacings of the eight-point Gauss-Radau rule on [0, 1] (the node at 0 is the step's start). (measured: the IAS15 paper's table, which the tests check against the roots of the Legendre combination.)"""
EPSILON = 1.0e-9
"""float: The size of `b6` against the accelerations a step may have. (measured: the value the IAS15 paper takes, at which the scheme holds energy to rounding for the problems it tests.)"""
REFINE = 0.01
"""float: The factor on `EPSILON` for each rerun after an energy drift above the limit. (stand-in, tier T6, tweak L0: a hundredth lowers the step's error by about 14 orders at fifteenth order.)"""
MAX_REFINEMENTS = 3
"""int: The most reruns a pass makes. (stand-in, tier T6, tweak L0: three hundredths of EPSILON is far below rounding.)"""
ENERGY_TOLERANCE = 1.0e-8
"""float: The default relative energy change a pass may show. (stand-in, tier T6, tweak L0: far under every threshold the update uses, so a pass never shows as a visible energy error.)"""
STEP_SHRINK_LIMIT = 0.8
"""float: A step is rejected and redone when the step the error asks for is under this share of the one taken. (stand-in, tier T6, tweak L0: an error of at most 5 EPSILON is kept.)"""
STEP_GROWTH_LIMIT = 4.0
"""float: The most a step may grow from one to the next. (stand-in, tier T6, tweak L0: keeps the predicted polynomial valid.)"""
MAX_ITERATIONS = 12
"""int: The most predictor-corrector iterations in a step. (measured: the IAS15 paper's own limit.)"""
CONVERGED = 1.0e-14
"""float: A step's iteration has converged when `b6` changes by less than this share of the largest acceleration. (stand-in, tier T6, tweak L0: just above rounding, where the paper's 1e-16 can never be met in float64.)"""
NOISE_FLOOR_SAFETY = 4.0
"""float: The share of the rounding floor of the error estimate that the step's tolerance is kept above. (stand-in, tier T6, tweak L0: the floor is an estimate within a factor of two, and a tolerance under it asks for steps the rounding cannot confirm.)"""
NOISE_FLOOR_GAIN = 0.25
"""float: A shortened step whose error is more than this share of the error before the shortening has met the rounding floor of the positions, not the truncation of the polynomial (stand-in, tier T6, tweak L0: the shortening is by 0.72 or less, so the truncation error falls to 0.1 or less; the rounding noise of the error itself varies by a factor of about two from step to step, so a fall to 0.5 can be noise, one to 0.25 or less is the polynomial)."""

MAX_STEPS = 2_000_000
"""int: The most steps a pass takes before it gives up (a collision course with a point). (stand-in, tier T6, tweak L0.)"""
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
    that is within the tolerance asked, `refinements` how many reruns it took and `steps` the steps of the last run (`integrator` names the scheme, what a stored fuse carries)."""

    bodies: tuple
    time_s: float
    event: Event | None
    energy_error: float
    angular_momentum_error: float
    converged: bool
    refinements: int
    steps: int
    integrator: str = INTEGRATOR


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


def _accelerations(positions, mus, mu_host):
    """
    The host-frame accelerations of every body: the host's pull, the direct pull of every other body, and the host tide, minus the host's own acceleration toward every body (itself
    included, so a body's pull on the host is counted).
    """
    radius_sq = np.einsum("ij,ij->i", positions, positions)
    own = -mu_host * positions / (radius_sq ** 1.5)[:, None]
    host_motion = (mus / radius_sq ** 1.5)[:, None] * positions
    delta = positions[None, :, :] - positions[:, None, :]
    dist_sq = np.einsum("ijk,ijk->ij", delta, delta)
    np.fill_diagonal(dist_sq, 1.0)
    weight = mus[None, :] / dist_sq ** 1.5
    np.fill_diagonal(weight, 0.0)
    direct = np.einsum("ij,ijk->ik", weight, delta)
    return own + direct - host_motion.sum(axis=0)[None, :]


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


def _roche_limits(bodies):
    limits = []
    for index, body in enumerate(bodies):
        if body.parent is not None:
            parent = bodies[body.parent]
            limits.append((index, orbits.roche_limit_m(parent.radius_m, parent.density_kg_m3, body.density_kg_m3)))
    return limits


_RADAU = np.array(RADAU)
_NODE_POWERS = _RADAU[:, None] ** (np.arange(7)[None, :] + 1.0)
_NODE_INVERSE = np.linalg.inv(_NODE_POWERS)
ROUNDING_AMPLIFICATION = float(np.abs(_NODE_INVERSE[6]).sum())
"""float: How much the rounding of one node's acceleration reaches `b6`: the sum of the sizes of the last row of the node inverse. (derived: `b6` is that row times the node accelerations.)"""


def _weighted_sum(weights, rows):
    """The sum over the first axis of `rows` of each row times its weight, added left to right (`detmath.matmul`, which is no BLAS: the same bits on every machine)."""
    return detmath.matmul(weights, rows.reshape(rows.shape[0], -1)).reshape(rows.shape[1:])


def _rounding_floor(positions):
    """
    The rounding floor of the error estimate at these positions: for each pair (a body with the host too) the relative size of the acceleration's rounding, twice the larger position's rounding over their
    separation (the acceleration falls as the square of it), the worst pair taken, times `ROUNDING_AMPLIFICATION`. A tolerance under it asks for steps the arithmetic cannot confirm (the step shrinks without the
    error following).
    """
    size = np.linalg.norm(positions, axis=1)
    worst = 1.0
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            separation = float(np.linalg.norm(positions[i] - positions[j]))
            worst = max(worst, max(float(size[i]), float(size[j])) / separation if separation > 0.0 else math.inf)
    return ROUNDING_AMPLIFICATION * 2.0 * np.finfo(float).eps * worst


def _predict(x0, v0, a0, b, dt, tau):
    """Position and velocity at the fraction `tau` of a step `dt` from the start state and the acceleration polynomial `b` (7 rows)."""
    k = np.arange(7)
    x = x0 + v0 * dt * tau + dt * dt * (a0 * tau * tau / 2.0 + _weighted_sum(tau ** (k + 3.0) / ((k + 2.0) * (k + 3.0)), b))
    v = v0 + dt * (a0 * tau + _weighted_sum(tau ** (k + 2.0) / (k + 2.0), b))
    return x, v


def _shift(a0, b, ratio):
    """The polynomial `b` of a step, as the first guess for the next step that is `ratio` times as long: the same acceleration curve continued past the end of this step."""
    coefficients = np.concatenate([a0[None, :], b])
    shifted = np.zeros_like(b)
    for m in range(1, 8):
        total = np.zeros_like(a0)
        for p in range(m, 8):
            total = total + coefficients[p] * math.comb(p, m)
        shifted[m - 1] = total * ratio ** m
    return shifted


def _ias15(host_mu, mus, y0, dt_total, epsilon, bodies, radius, roche):
    """
    One IAS15 run over `dt_total` in the units the caller scaled to (host `mu` 1). Returns `(state, time, event, steps)`; `event` is `(kind, i, j)` or `None`.
    """
    n = len(mus)
    x0 = y0[: 3 * n].reshape(n, 3).copy()
    v0 = y0[3 * n:].reshape(n, 3).copy()
    a0 = _accelerations(x0, mus, host_mu)
    scale = np.linalg.norm(a0, axis=1)
    dt = 1.0e-3 * float(np.min(np.sqrt(np.linalg.norm(x0, axis=1) / np.maximum(scale, 1.0e-300))))
    dt = min(dt, dt_total)
    b = np.zeros((7, n, 3))
    time = 0.0
    steps = 0
    while time < dt_total and steps < MAX_STEPS:
        final = time + dt >= dt_total * (1.0 - 1.0e-15)
        if final:
            dt = dt_total - time
        shrunk = None
        while True:
            for _ in range(MAX_ITERATIONS):
                nodes = np.empty((7, n, 3))
                for index, tau in enumerate(RADAU):
                    x_node, _v = _predict(x0, v0, a0, b, dt, tau)
                    nodes[index] = _accelerations(x_node, mus, host_mu)
                fresh = detmath.matmul(_NODE_INVERSE, (nodes - a0[None]).reshape(7, -1)).reshape(nodes.shape)
                change = float(np.abs(fresh[6] - b[6]).max()) / max(float(np.abs(nodes).max()), 1.0e-300)
                b = fresh
                if change < CONVERGED:
                    break
            reach = float(np.abs(nodes).max())
            error = float(np.abs(b[6]).max()) / reach if reach > 0.0 else 0.0
            tolerance = max(epsilon, NOISE_FLOOR_SAFETY * _rounding_floor(x0))
            wanted = dt * (tolerance / error) ** (1.0 / 7.0) if error > 0.0 else dt * STEP_GROWTH_LIMIT
            if shrunk is not None and error > NOISE_FLOOR_GAIN * shrunk[2]:
                # a step shorter by `ratio` should have cut the error by `ratio ** 7`; it did not, so what is left is the rounding of two close bodies far from the origin, which no shorter step removes:
                # the step before the shrink is the one to take (shortening it further only stalls the run)
                dt, b, wanted, error, final = shrunk[0], shrunk[1], shrunk[0], shrunk[2], shrunk[3]
                shrunk = None
                break
            if wanted < STEP_SHRINK_LIMIT * dt:
                shrunk = (dt, b, error, final)
                shorter = 0.9 * wanted
                b = b * ((shorter / dt) ** (np.arange(7) + 1.0))[:, None, None]
                dt = shorter
                final = False
                continue
            break
        shrunk = None
        x1, v1 = _predict(x0, v0, a0, b, dt, 1.0)
        hit = _event_at_positions(x1, bodies, radius, roche)
        steps += 1
        if hit is not None:
            low, high = 0.0, 1.0
            for _ in range(60):
                middle = 0.5 * (low + high)
                if _event_at_positions(_predict(x0, v0, a0, b, dt, middle)[0], bodies, radius, roche) is None:
                    low = middle
                else:
                    high = middle
            x_hit, v_hit = _predict(x0, v0, a0, b, dt, high)
            state = np.concatenate([x_hit.ravel(), v_hit.ravel()])
            return state, time + high * dt, _event_at_positions(x_hit, bodies, radius, roche) or hit, steps
        time += dt
        if time >= dt_total * (1.0 - 1.0e-15):
            return np.concatenate([x1.ravel(), v1.ravel()]), dt_total, None, steps
        next_dt = min(wanted, STEP_GROWTH_LIMIT * dt)
        b = _shift(a0, b, next_dt / dt)
        x0, v0 = x1, v1
        a0 = _accelerations(x0, mus, host_mu)
        dt = next_dt
    return np.concatenate([x0.ravel(), v0.ravel()]), time, None, steps


def _event_at_positions(positions, bodies, radius, roche):
    n = len(bodies)
    for i in range(n):
        for j in range(i + 1, n):
            if radius[i] + radius[j] > 0.0 and np.linalg.norm(positions[i] - positions[j]) < radius[i] + radius[j]:
                return ("contact", i, j)
    for index, limit in roche:
        parent = bodies[index].parent
        if np.linalg.norm(positions[index] - positions[parent]) < limit:
            return ("roche", index, parent)
    return None


def _run(host_mass_kg, bodies, dt_s, epsilon, mass, radius, y0):
    """One run in the scaled units: lengths over the largest starting distance, times over the host's dynamical time there; returns the physical state, time, event and steps."""
    n = len(bodies)
    length = max(float(np.linalg.norm(y0[: 3 * n].reshape(n, 3), axis=1).max()), 1.0)
    mu_host = constants.G * host_mass_kg
    unit_time = math.sqrt(length ** 3 / mu_host)
    scaled = np.concatenate([y0[: 3 * n] / length, y0[3 * n:] * unit_time / length])
    mus = constants.G * mass * unit_time ** 2 / length ** 3
    roche = [(index, limit / length) for index, limit in _roche_limits(bodies)]
    state, time, hit, steps = _ias15(1.0, mus, scaled, dt_s / unit_time, epsilon, bodies, radius / length, roche)
    physical = np.concatenate([state[: 3 * n] * length, state[3 * n:] * length / unit_time])
    return physical, time * unit_time, hit, steps


def integrate(host_mass_kg, bodies, dt_s, energy_tolerance=ENERGY_TOLERANCE):
    """
    Integrates the host and `bodies` (a list of `Body`, states relative to the host) `dt_s` seconds forward (positive only: a forecast is run forward from the stored state). It ends early at the first
    contact or Roche-limit crossing. Returns a `Result`.
    """
    if not dt_s > 0.0 or not math.isfinite(dt_s):
        raise PerturbedPassError("the step must be positive and finite")
    mass, radius, y0 = _arrays(host_mass_kg, bodies)
    energy0, angular0 = _invariants(y0, mass, host_mass_kg)
    epsilon = EPSILON
    for attempt in range(MAX_REFINEMENTS + 1):
        y, t, hit, steps = _run(host_mass_kg, bodies, dt_s, epsilon, mass, radius, y0)
        energy1, angular1 = _invariants(y, mass, host_mass_kg)
        error = abs(energy1 - energy0) / abs(energy0)
        if error <= energy_tolerance or attempt == MAX_REFINEMENTS:
            break
        epsilon *= REFINE
    n = len(bodies)
    positions, velocities = y[: 3 * n].reshape(n, 3), y[3 * n:].reshape(n, 3)
    final = tuple(dataclasses.replace(body, position_m=tuple(float(c) for c in positions[i]), velocity_m_s=tuple(float(c) for c in velocities[i])) for i, body in enumerate(bodies))
    event = Event(hit[0], float(t), hit[1], hit[2]) if hit is not None else None
    return Result(final, float(t), event, error, abs(angular1 - angular0) / angular0 if angular0 else 0.0, error <= energy_tolerance, attempt, steps)


def _mutual_hill_ratio(host_mass_kg, first, second):
    """The distance of two bodies' orbits in axis, over their mutual Hill radius about the host (large: well apart)."""
    def axis(body):
        r = float(np.linalg.norm(body.position_m))
        v2 = detmath.dot(body.velocity_m_s, body.velocity_m_s)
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
