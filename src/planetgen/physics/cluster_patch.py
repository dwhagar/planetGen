# planetgen/physics/cluster_patch.py

"""
A local patch of a cluster, drawn from its profile and integrated body by body (GEN.2181; cluster item K5, tier K-C, pure part)
================================================================================================================================

For a star in view or sent close by an encounter, a patch of the cluster around it is made: `n` equal-mass stars drawn from the Plummer profile of the cluster at its age (the same profile
`cluster_orbits` moves a single member in), with the cluster's mass carried by the patch, each with the isotropic speed the profile gives (the rejection draw of the sphere's distribution function). The patch
is integrated by direct summation with a softened pair force and the kick-drift-kick leapfrog on a fixed grid, in parsecs, years and solar masses (the units of `cluster_orbits`). The patch keeps its
half-mass radius and its energy (drift under a thousandth over ten crossing times, held by the tests); the rest of the cluster is the smooth potential, applied by the caller.

Deterministic: the draw is from a stream seeded by the caller's string, the sum order is fixed, and nothing else is drawn.
(stand-in, tier T6, tweak L1: `SOFTENING_OVER_SCALE`, the softening in Plummer scale lengths, small against the mean separation yet large enough that the fixed grid holds a close pair, and `STEPS_PER_CROSSING`.)
"""

import math

import numpy as np

from planetgen.physics import cluster_orbits
from planetgen.util import draw

SOFTENING_OVER_SCALE = 0.05
"""float: The softening length of the pair force over the Plummer scale length (stand-in, tier T6, tweak L1: a twentieth of the scale, a fraction of the mean separation of a patch of a hundred)."""

STEPS_PER_CROSSING = 400.0
"""float: How many leapfrog steps fit in a crossing time of the half-mass radius (stand-in, tier T6, tweak L1: twice the grid of a single member, since the patch has close pairs)."""


class PatchError(ValueError):
    """An input the patch cannot take."""


def plummer_patch(mass_sol, half_mass_radius_pc, n, seed):
    """`(masses, positions, velocities)` of `n` equal-mass stars of a Plummer sphere of `mass_sol` and half-mass radius `half_mass_radius_pc`, as arrays (solar masses, pc, pc a year), about their own center of mass."""
    if n < 2 or not mass_sol > 0.0 or not half_mass_radius_pc > 0.0:
        raise PatchError("a patch needs two stars or more of a cluster with a mass and a radius")
    stream = draw.Stream(seed)
    scale = cluster_orbits.plummer_scale_pc(half_mass_radius_pc)
    positions, velocities = np.zeros((n, 3)), np.zeros((n, 3))
    for i in range(n):
        u = 0.999 * stream.random()
        r = scale / math.sqrt(u ** (-2.0 / 3.0) - 1.0)
        cos_t, phi = 2.0 * stream.random() - 1.0, 2.0 * math.pi * stream.random()
        sin_t = math.sqrt(1.0 - cos_t * cos_t)
        positions[i] = (r * sin_t * math.cos(phi), r * sin_t * math.sin(phi), r * cos_t)
        v_esc = math.sqrt(-2.0 * cluster_orbits.potential(mass_sol, scale, positions[i]))
        while True:      # the density q^2 (1 - q^2)^3.5 of q = v / v_escape, by rejection
            q, g = stream.random(), 0.1 * stream.random()
            if g < q * q * (1.0 - q * q) ** 3.5:
                break
        cos_v, phi_v = 2.0 * stream.random() - 1.0, 2.0 * math.pi * stream.random()
        sin_v = math.sqrt(1.0 - cos_v * cos_v)
        velocities[i] = q * v_esc * np.array((sin_v * math.cos(phi_v), sin_v * math.sin(phi_v), cos_v))
    masses = np.full(n, mass_sol / n)
    positions -= np.average(positions, axis=0, weights=masses)
    velocities -= np.average(velocities, axis=0, weights=masses)
    return masses, positions, velocities


def _accelerations(masses, positions, softening_pc):
    delta = positions[None, :, :] - positions[:, None, :]
    r2 = np.einsum("ijk,ijk->ij", delta, delta) + softening_pc ** 2
    inverse = r2 ** -1.5
    np.fill_diagonal(inverse, 0.0)
    return cluster_orbits.G_PC3_MSUN_YR2 * np.einsum("ij,ijk->ik", masses[None, :] * inverse, delta)


def energy(masses, positions, velocities, softening_pc):
    """The total energy of the patch, solar masses pc^2 per year^2: kinetic plus the softened pair potential."""
    kinetic = 0.5 * float(np.sum(masses * np.einsum("ik,ik->i", velocities, velocities)))
    delta = positions[None, :, :] - positions[:, None, :]
    r = np.sqrt(np.einsum("ijk,ijk->ij", delta, delta) + softening_pc ** 2)
    pair = masses[:, None] * masses[None, :] / r
    np.fill_diagonal(pair, 0.0)
    return kinetic - 0.5 * cluster_orbits.G_PC3_MSUN_YR2 * float(pair.sum())


def half_mass_radius_pc(masses, positions):
    """The radius about the center of mass inside which half the patch's mass lies (equal masses: the median distance)."""
    center = np.average(positions, axis=0, weights=masses)
    radii = np.sort(np.linalg.norm(positions - center, axis=1))
    return float(radii[len(radii) // 2])


def softening_pc(half_mass_radius):
    """The softening length, pc, of a patch of half-mass radius `half_mass_radius`."""
    return SOFTENING_OVER_SCALE * cluster_orbits.plummer_scale_pc(half_mass_radius)


def advance(masses, positions, velocities, step_yr, steps, softening):
    """The patch `steps` leapfrog steps of `step_yr` on: `(positions, velocities)`."""
    if not step_yr > 0.0 or steps < 0 or int(steps) != steps:
        raise PatchError("the step is positive and the steps a whole number")
    x, v = positions.copy(), velocities.copy()
    a = _accelerations(masses, x, softening)
    for _ in range(int(steps)):
        v += 0.5 * step_yr * a
        x += step_yr * v
        a = _accelerations(masses, x, softening)
        v += 0.5 * step_yr * a
    return x, v


def step_yr(mass_sol, half_mass_radius):
    """The grid step, years: a `STEPS_PER_CROSSING`th of the crossing time of the half-mass radius."""
    return cluster_orbits.crossing_time_yr(mass_sol, half_mass_radius) / STEPS_PER_CROSSING
