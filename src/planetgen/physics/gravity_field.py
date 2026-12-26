# planetgen/physics/gravity_field.py

"""
The gravity field evaluator: pull, potential and tidal tensor at any point from the point masses and the galaxy's smooth potential (GEN.198)
================================================================================================================================================

Every mass in the galaxy is a point mass with a state vector (GEN.294), so the same masses that move the bodies also give a gravitational field. `evaluate` returns, for one point,
the acceleration vector, the potential per unit mass and the tidal tensor `T_ij = d a_i / d x_j` (the matrix of the pull's gradient: its eigenvalues are the stretching, positive, and squeezing,
negative, rates in s^-2), with its largest eigenvalue and the size of the gradient over the scale's own movement threshold. It is a pure function of the stored vectors: the same galaxy gives the
same field.

* **Plummer softening.** A source of `mu = G M` at a distance `d` pulls with `mu d / (d^2 + eps^2)^(3/2)` and has the potential `-mu / sqrt(d^2 + eps^2)`, so the field is finite at the source.
* **Near exact, far aggregated.** The sources are binned in cubic cells of edge `cell_m`. A cell whose center of mass is farther from the point than `cell_m / theta` (it subtends less than `theta`)
  is one source at that center of mass with the cell's summed `mu` (a monopole, whose error is of order `theta^2`); every other cell is summed source by source. The split is the same function of
  the inputs every call, so it does not depend on the order the sources are given in. `theta = 0` sums everything exactly (the reference the tests hold the split to).
* **The smooth term.** The galaxy's smooth potential (GEN.115) is given as `smooth`, an object with `acceleration(points)` returning `(n, 3)` and `potential(points)` returning `(n,)`; its gradient is
  taken by central differences over the scale's step. None is built yet, so a field with no `smooth` has only the point masses.
* **The gradient step** is the movement threshold of the scale being drawn, read from `physics/position.THRESHOLDS_M` (`galactic` for a sector, `system` for the System Map, `planetary` for a moon
  neighbourhood), not a copy. `gradient_over_step` is the largest tidal eigenvalue times that step: the change of pull across the least movement worth storing.

Units are metres, seconds and `mu` in m^3/s^2 (`field_kernel` uses the same; this module is plain NumPy so the web app may import it, and the compiled `field_kernel` stays the fast path of the sector
integrator). Course planning (NAV.6) does not use it: it plans around keep-out spheres.
"""

import dataclasses
import math

import numpy as np

from planetgen.physics import position
from planetgen.util import detmath

SCALES = tuple(position.THRESHOLDS_M)
"""tuple: The scales of `position.THRESHOLDS_M`: `galactic`, `system` and `planetary`."""
THETA = 0.3
"""float: The opening angle: a cell farther than `cell_m / THETA` is aggregated. (stand-in, tier T6, tweak L0: the usual tree-code choice; a monopole's error is about THETA squared of the cell's pull, 9 percent at worst and a few percent on average, and `theta = 0` is exact.)"""


class GravityFieldError(ValueError):
    """An input the evaluator cannot use."""


@dataclasses.dataclass(frozen=True)
class FieldSample:
    """The field at one point: `acceleration` (3 numbers, m/s^2), `potential` (m^2/s^2, negative), `tidal` (3 x 3, s^-2), `tidal_max` (its largest eigenvalue, s^-2), `gradient_over_step` (m/s^2)."""

    acceleration: tuple
    potential: float
    tidal: tuple
    tidal_max: float
    gradient_over_step: float


def _check(point, positions, mus, softening_m):
    point = np.asarray(point, dtype=float)
    positions = np.asarray(positions, dtype=float).reshape(-1, 3)
    mus = np.asarray(mus, dtype=float).reshape(-1)
    if point.shape != (3,) or not np.all(np.isfinite(point)) or not np.all(np.isfinite(positions)) or not np.all(np.isfinite(mus)):
        raise GravityFieldError("the point, the positions and the masses must be finite, the point three numbers")
    if len(positions) != len(mus) or np.any(mus < 0.0):
        raise GravityFieldError("each position needs one non-negative mass")
    if not softening_m >= 0.0:
        raise GravityFieldError("the softening must not be negative")
    return point, positions, mus


def _sum(point, positions, mus, softening_sq):
    """Pull, potential and tidal tensor of the sources `positions` (with `mus`) at `point`, summed exactly."""
    delta = positions - point
    s2 = np.einsum("ij,ij->i", delta, delta) + softening_sq
    s3 = s2 * np.sqrt(s2)
    s5 = s3 * s2
    pull = detmath.matmul(mus / s3, delta)
    potential = -float((mus / np.sqrt(s2)).sum())
    tensor = -np.eye(3) * float((mus / s3).sum()) + 3.0 * np.einsum("i,ij,ik->jk", mus / s5, delta, delta)
    return pull, potential, tensor


def _cells(positions, mus, cell_m):
    """`(centers of mass, summed mus, member index lists)` of the occupied cells."""
    keys = np.floor(positions / cell_m).astype(np.int64)
    order = np.lexsort((keys[:, 2], keys[:, 1], keys[:, 0]))
    cells = {}
    for index in order:
        cells.setdefault(tuple(keys[index]), []).append(index)
    centers, totals, members = [], [], []
    for _, indices in sorted(cells.items()):
        total = float(mus[indices].sum())
        centers.append((mus[indices, None] * positions[indices]).sum(axis=0) / total if total > 0.0 else positions[indices].mean(axis=0))
        totals.append(total)
        members.append(np.array(indices))
    return np.array(centers), np.array(totals), members


def point_mass_field(point, positions, mus, softening_m=0.0, cell_m=None, theta=THETA):
    """
    `(acceleration (3,), potential, tidal (3, 3))` at `point` from the point masses `positions` (n, 3 m) with `mus` (n, m^3/s^2). `cell_m` is the cell edge of the far aggregates (`None` or `theta == 0`:
    every source exact).
    """
    point, positions, mus = _check(point, positions, mus, softening_m)
    soft_sq = float(softening_m) ** 2
    if len(mus) == 0:
        return np.zeros(3), 0.0, np.zeros((3, 3))
    if cell_m is None or theta <= 0.0 or len(mus) < 8:
        return _sum(point, positions, mus, soft_sq)
    if not cell_m > 0.0:
        raise GravityFieldError("the cell edge must be positive")
    centers, totals, members = _cells(positions, mus, cell_m)
    distance = np.linalg.norm(centers - point, axis=1)
    far = distance > cell_m / theta
    pull = np.zeros(3)
    potential = 0.0
    tensor = np.zeros((3, 3))
    if far.any():
        pull, potential, tensor = _sum(point, centers[far], totals[far], soft_sq)
    for cell in np.flatnonzero(~far):
        p, u, t = _sum(point, positions[members[cell]], mus[members[cell]], soft_sq)
        pull, potential, tensor = pull + p, potential + u, tensor + t
    return pull, potential, tensor


def evaluate(point, positions, mus, softening_m=0.0, scale="system", cell_m=None, theta=THETA, smooth=None):
    """
    The field at `point` (3 numbers, m) from the point masses `positions` (n, 3) with `mus` (n,), Plummer-softened by `softening_m`, and the galaxy's `smooth` term if given, as a `FieldSample`.
    `scale` picks the gradient step (`galactic`, `system` or `planetary`); `cell_m` and `theta` set the near and far split.
    """
    if scale not in SCALES:
        raise GravityFieldError(f"the scale is one of {SCALES}, got {scale!r}")
    pull, potential, tensor = point_mass_field(point, positions, mus, softening_m, cell_m, theta)
    step = position.THRESHOLDS_M[scale]
    if smooth is not None:
        base = np.asarray(point, dtype=float)
        pull = pull + np.asarray(smooth.acceleration(base.reshape(1, 3)), dtype=float).reshape(3)
        potential += float(np.asarray(smooth.potential(base.reshape(1, 3)), dtype=float).reshape(-1)[0])
        gradient = np.zeros((3, 3))
        for axis in range(3):
            offset = np.zeros(3)
            offset[axis] = step
            plus = np.asarray(smooth.acceleration((base + offset).reshape(1, 3)), dtype=float).reshape(3)
            minus = np.asarray(smooth.acceleration((base - offset).reshape(1, 3)), dtype=float).reshape(3)
            gradient[:, axis] = (plus - minus) / (2.0 * step)
        tensor = tensor + gradient
    tensor = 0.5 * (tensor + tensor.T)
    largest = float(np.linalg.eigvalsh(tensor)[-1])
    return FieldSample(tuple(float(c) for c in pull), float(potential), tuple(tuple(float(c) for c in row) for row in tensor), largest, largest * step)


def aggregated_error(point, positions, mus, softening_m, cell_m, theta=THETA):
    """The relative difference of the pull with the far aggregates and with every source exact (the tolerance the near and far split is held to)."""
    exact = point_mass_field(point, positions, mus, softening_m)[0]
    split = point_mass_field(point, positions, mus, softening_m, cell_m, theta)[0]
    return float(np.linalg.norm(split - exact) / np.linalg.norm(exact))
