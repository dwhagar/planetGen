# planetgen/physics/cluster_orbits.py

"""
A cluster member's path in the cluster's own potential, and when it is let go (GEN.2179; cluster item K3, tier K-A, mean field)
=================================================================================================================================

A star of a bound cluster moves in the smooth potential of the cluster, not as a point in the galactic one. The potential is a Plummer sphere of the cluster's mass at the age
(`cluster_state.cluster_at`, so it shrinks and swells with the cluster's history) with the scale `a = r_h / PLUMMER_HALF_MASS_RATIO` that puts half of the mass inside the
half-mass radius `r_h`. The star is stepped by the kick-drift-kick leapfrog, a symplectic second-order map that holds the energy and the angular momentum of a star in a fixed
potential to a bounded error over any number of orbits. Units here are parsecs, years and solar masses.

The galactic tide does not pull the star about; it limits the cluster: a star past the Jacobi radius `r_J = (G M / (2 Omega^2))^(1/3)` (the flat rotation curve's `kappa^2 = 2 Omega^2`)
of the cluster at its galactocentric angular rate `Omega` is no longer bound to it and is released to the galactic stage (`is_released`). The cluster's mass is zero once it has
dissolved, and every star is then released.

Nothing here draws a random number: the same stored cluster, star state and span give the same bits.
(derived: the Plummer sphere and the Jacobi radius are textbook closed forms of the cluster's own mass and radius; `PLUMMER_HALF_MASS_RATIO` is a number of the sphere's definition.)
"""

import math

from planetgen.physics import cluster_state, constants, unit_registry

_msun_to_kg = unit_registry.converter("Msun", "kg")

PLUMMER_HALF_MASS_RATIO = 1.3048
"""float: The half-mass radius of a Plummer sphere over its scale length, `1 / sqrt(2^(2/3) - 1)` (derived: the radius inside which the sphere holds half its mass)."""

G_PC3_MSUN_YR2 = constants.G * _msun_to_kg(1.0) * constants.SECONDS_PER_YEAR ** 2 / constants.PARSEC_M ** 3
"""float: The gravitational constant in pc^3 per solar mass per year^2 (derived: `G` converted)."""

PC_PER_YR_PER_KM_S = constants.SECONDS_PER_YEAR * 1000.0 / constants.PARSEC_M
"""float: Parsecs a year in one km/s (derived: unit conversion)."""

STEPS_PER_CROSSING = 200.0
"""float: How many steps of `member_step_yr` fit in the crossing time of the half-mass radius (stand-in, tier T6, tweak L0: the usual rule for a leapfrog, an energy error near 1e-5 of a bound orbit)."""


class ClusterOrbitError(ValueError):
    """An input the member's path cannot take."""


def plummer_scale_pc(half_mass_radius_pc):
    """The Plummer scale length, pc, of a cluster of half-mass radius `half_mass_radius_pc`."""
    if not half_mass_radius_pc > 0.0:
        raise ClusterOrbitError("the half-mass radius is positive")
    return half_mass_radius_pc / PLUMMER_HALF_MASS_RATIO


def acceleration(mass_sol, scale_pc, position_pc):
    """The pull of a Plummer sphere of `mass_sol` and scale `scale_pc` at `position_pc` (from its center), pc per year^2."""
    r2 = sum(c * c for c in position_pc) + scale_pc * scale_pc
    factor = -G_PC3_MSUN_YR2 * mass_sol / r2 ** 1.5
    return tuple(factor * c for c in position_pc)


def potential(mass_sol, scale_pc, position_pc):
    """The Plummer potential at `position_pc`, pc^2 per year^2 (negative)."""
    return -G_PC3_MSUN_YR2 * mass_sol / math.sqrt(sum(c * c for c in position_pc) + scale_pc * scale_pc)


def energy(mass_sol, scale_pc, position_pc, velocity_pc_yr):
    """The specific energy of a member, pc^2 per year^2: kinetic plus potential."""
    return 0.5 * sum(v * v for v in velocity_pc_yr) + potential(mass_sol, scale_pc, position_pc)


def angular_momentum(position_pc, velocity_pc_yr):
    """The specific angular momentum vector of a member, pc^2 per year."""
    x, y, z = position_pc
    vx, vy, vz = velocity_pc_yr
    return (y * vz - z * vy, z * vx - x * vz, x * vy - y * vx)


def crossing_time_yr(mass_sol, half_mass_radius_pc):
    """The time to cross the half-mass radius at the circular speed there, years: `r_h / sqrt(G M / r_h)`."""
    if not mass_sol > 0.0:
        raise ClusterOrbitError("the cluster has a mass")
    return half_mass_radius_pc / math.sqrt(G_PC3_MSUN_YR2 * mass_sol / half_mass_radius_pc)


def member_step_yr(mass_sol, half_mass_radius_pc):
    """The leapfrog step, years: a `STEPS_PER_CROSSING`th of the crossing time of the half-mass radius."""
    return crossing_time_yr(mass_sol, half_mass_radius_pc) / STEPS_PER_CROSSING


def advance_fixed(mass_sol, scale_pc, position_pc, velocity_pc_yr, step_yr, steps):
    """A member `steps` leapfrog steps of `step_yr` on in a potential that does not change: `(position, velocity)`."""
    if not step_yr > 0.0 or steps < 0 or int(steps) != steps:
        raise ClusterOrbitError("the step is positive and the steps a whole number")
    x, v = tuple(position_pc), tuple(velocity_pc_yr)
    for _ in range(int(steps)):
        a = acceleration(mass_sol, scale_pc, x)
        v = tuple(vi + 0.5 * step_yr * ai for vi, ai in zip(v, a))
        x = tuple(xi + step_yr * vi for xi, vi in zip(x, v))
        a = acceleration(mass_sol, scale_pc, x)
        v = tuple(vi + 0.5 * step_yr * ai for vi, ai in zip(v, a))
    return x, v


def jacobi_radius_pc(mass_sol, omega_per_yr):
    """The Jacobi (tidal) radius of a cluster of `mass_sol` at the galactocentric angular rate `omega_per_yr`, pc: `(G M / (2 Omega^2))^(1/3)`; infinite with no tide."""
    if omega_per_yr <= 0.0:
        return math.inf
    return (G_PC3_MSUN_YR2 * mass_sol / (2.0 * omega_per_yr ** 2)) ** (1.0 / 3.0)


def is_released(position_pc, mass_sol, omega_per_yr):
    """Whether a member at `position_pc` is past the Jacobi radius of the cluster (or the cluster is gone), so the galactic stage takes it."""
    if mass_sol <= 0.0:
        return True
    return math.sqrt(sum(c * c for c in position_pc)) > jacobi_radius_pc(mass_sol, omega_per_yr)


def advance_member(cluster, age_yr, position_pc, velocity_pc_yr, span_yr, omega_per_yr=0.0):
    """
    A member of a stored `cluster` from `age_yr` to `age_yr + span_yr`, in the cluster's potential as its history makes it at each step (`cluster_state.cluster_at`): returns
    `{"position", "velocity", "released_at_yr"}`, the last `None` while the member stays bound, else the age it first passed the Jacobi radius (the state is then the last one inside; the galactic stage
    takes it from there). A cluster that dissolves releases every star at the age its mass reaches zero.
    """
    if span_yr < 0.0:
        raise ClusterOrbitError("the span is forward")
    x, v, t = tuple(position_pc), tuple(velocity_pc_yr), age_yr
    end = age_yr + span_yr
    while t < end:
        state = cluster_state.cluster_at(cluster, t)
        if state.mass_sol <= 0.0 or is_released(x, state.mass_sol, omega_per_yr):
            return {"position": x, "velocity": v, "released_at_yr": t}
        step = min(member_step_yr(state.mass_sol, state.half_mass_radius_pc), end - t)
        x, v = advance_fixed(state.mass_sol, plummer_scale_pc(state.half_mass_radius_pc), x, v, step, 1)
        t += step
    return {"position": x, "velocity": v, "released_at_yr": None}
