# planetgen/physics/restricted_three_body.py

"""
The circular restricted three-body library (GEN.2137; orbit item P3 of the multi-star plan)
==========================================================================================

A pure module shared by the system diagram and the gravity layer: the Jacobi constant, the zero-velocity curve, the L1 gate and the
rotating-frame transform of a massless body moving under two masses on a circular orbit.

Units are those of the problem: the separation of the two masses is 1, their summed mass is 1 and the mean motion is 1, so the
barycenter is the origin, the heavier mass `1 - mu` sits at `x = -mu` and the lighter `mu` at `x = 1 - mu` (`mu = m2 / (m1 + m2)`,
`0 < mu <= 0.5`). The same convention as `static/systemgravity.js` (`collinearOffsets`, `lagrangePoints`), which the tests hold this
module to.

- `collinear_offsets(mu)` gives L1, L2 and L3 on the axis (the roots of the force balance, by bisection) and `triangular_points(mu)`
  gives L4 and L5 at `(0.5 - mu, +-sqrt(3)/2)`.
- `effective_potential(x, y, mu)` is `Omega = (x^2 + y^2) / 2 + (1 - mu) / r1 + mu / r2` and `jacobi_constant(x, y, vx, vy, mu)` is
  `2 Omega - v^2`, conserved along a rotating-frame path.
- `forbidden(x, y, mu, C)` is true where `2 Omega < C`: the zero-velocity curve bounds it. `zero_velocity_curve(mu, C, center, rays)`
  walks rays from `center` and returns the first point on each where the curve is crossed.
- `l1_jacobi(mu)` is the constant at L1; `l1_gate_open(C, mu)` is true when a body of constant `C` can pass between the two masses
  (`C < C_L1`): the gate between the hosts' two spaces that a planet thrown out of one star crosses to visit the other.
- `to_rotating(x, y, vx, vy, t)` and `to_inertial(...)` turn an inertial state into the rotating frame at time `t` (mean motion 1) and back.

A non-finite number, `mu` outside `(0, 0.5]` or a body on a mass raises `ThreeBodyError`.
"""

import math

from planetgen.util import detmath


class ThreeBodyError(ValueError):
    """An input the restricted problem cannot take."""


def _check_mu(mu):
    if not math.isfinite(mu) or not 0.0 < mu <= 0.5:
        raise ThreeBodyError(f"mu must lie in (0, 0.5], got {mu!r}")


def _distances(x, y, mu):
    r1 = detmath.hypot(x + mu, y)
    r2 = detmath.hypot(x - 1.0 + mu, y)
    if r1 == 0.0 or r2 == 0.0:
        raise ThreeBodyError("the point is on one of the two masses")
    return r1, r2


def _force_x(x, mu):
    return x - (1.0 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1.0 + mu) / abs(x - 1.0 + mu) ** 3


def _root(low, high, mu):
    f_low = _force_x(low, mu)
    for _ in range(200):
        mid = 0.5 * (low + high)
        f_mid = _force_x(mid, mu)
        if (f_mid > 0.0) == (f_low > 0.0):
            low, f_low = mid, f_mid
        else:
            high = mid
    return 0.5 * (low + high)


def collinear_offsets(mu):
    """The x of L1, L2 and L3 in units of the separation, by bisection of the force balance: `(L1, L2, L3)`."""
    _check_mu(mu)
    eps = 1.0e-12
    return (_root(-mu + eps, 1.0 - mu - eps, mu), _root(1.0 - mu + eps, 3.0, mu), _root(-3.0, -mu - eps, mu))


def triangular_points(mu):
    """L4 and L5 as `((x, y), (x, -y))`."""
    _check_mu(mu)
    return (0.5 - mu, math.sqrt(3.0) / 2.0), (0.5 - mu, -math.sqrt(3.0) / 2.0)


def effective_potential(x, y, mu):
    """`Omega`, the centrifugal plus the two gravitational potentials (positive), in problem units."""
    _check_mu(mu)
    r1, r2 = _distances(x, y, mu)
    return 0.5 * (x * x + y * y) + (1.0 - mu) / r1 + mu / r2


def jacobi_constant(x, y, vx, vy, mu):
    """The Jacobi constant `2 Omega - v^2` of a rotating-frame state."""
    return 2.0 * effective_potential(x, y, mu) - (vx * vx + vy * vy)


def forbidden(x, y, mu, constant):
    """Whether the point is in the region the Jacobi constant `constant` forbids (`2 Omega < C`)."""
    return 2.0 * effective_potential(x, y, mu) < constant


def l1_jacobi(mu):
    """The Jacobi constant at L1: `2 Omega(L1)`."""
    l1 = collinear_offsets(mu)[0]
    return 2.0 * effective_potential(l1, 0.0, mu)


def l2_jacobi(mu):
    """The Jacobi constant at L2."""
    return 2.0 * effective_potential(collinear_offsets(mu)[1], 0.0, mu)


def l1_gate_open(constant, mu):
    """Whether a body of Jacobi constant `constant` can cross L1 between the two masses: `C < C_L1`."""
    return constant < l1_jacobi(mu)


def zero_velocity_curve(mu, constant, center, rays=180, r_max=3.0, steps=3000):
    """
    Points of the zero-velocity curve seen from `center` (x, y): for each of `rays` equally spaced directions the first place the ray
    goes from the allowed region (`2 Omega >= C`) to the forbidden one, refined by bisection. A ray that never leaves the allowed
    region within `r_max` gives no point. Returns a list of `(x, y)`.
    """
    _check_mu(mu)
    if rays < 3 or steps < 2 or not math.isfinite(constant):
        raise ThreeBodyError("rays must be at least 3, steps at least 2 and the constant finite")
    cx, cy = center
    if forbidden(cx, cy, mu, constant):
        raise ThreeBodyError("the center is inside the forbidden region")
    points = []
    for k in range(rays):
        angle = 2.0 * math.pi * k / rays
        dx, dy = math.cos(angle), math.sin(angle)
        previous = 0.0
        for step in range(1, steps + 1):
            r = r_max * step / steps
            try:
                blocked = forbidden(cx + r * dx, cy + r * dy, mu, constant)
            except ThreeBodyError:
                blocked = False
            if blocked:
                low, high = previous, r
                for _ in range(60):
                    mid = 0.5 * (low + high)
                    try:
                        mid_blocked = forbidden(cx + mid * dx, cy + mid * dy, mu, constant)
                    except ThreeBodyError:
                        mid_blocked = False
                    if mid_blocked:
                        high = mid
                    else:
                        low = mid
                points.append((cx + 0.5 * (low + high) * dx, cy + 0.5 * (low + high) * dy))
                break
            previous = r
    return points


def to_rotating(x, y, vx, vy, t):
    """An inertial state (barycenter frame, problem units, mean motion 1) in the rotating frame at time `t`: `(x', y', vx', vy')`."""
    c, s = math.cos(t), math.sin(t)
    xr, yr = c * x + s * y, -s * x + c * y
    vxr, vyr = c * vx + s * vy + yr, -s * vx + c * vy - xr
    return xr, yr, vxr, vyr


def to_inertial(xr, yr, vxr, vyr, t):
    """The inverse of `to_rotating`."""
    c, s = math.cos(t), math.sin(t)
    x, y = c * xr - s * yr, s * xr + c * yr
    vx = c * (vxr - yr) - s * (vyr + xr)
    vy = s * (vxr - yr) + c * (vyr + xr)
    return x, y, vx, vy
