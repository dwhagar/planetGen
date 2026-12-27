# planetgen/physics/secular_rates.py

"""
The secular rates library (tier 1): J2, general relativity and the Kozai quadrupole as rates on orbital elements (GEN.2191)
==============================================================================================================================

Over many orbits a perturbation that does not change an orbit's energy moves its elements slowly and smoothly; the rates of that drift are what tier 1 of the propagator applies instead of stepping orbit by
orbit (`Orbit.advance_elements`). This module is the pure part: each term is a function of the elements and the numbers of its cause, returning rates in radians a second, and `advance_elements` adds them.

* **J2** (`j2_rates`): a flattened primary precesses the node, `dOmega/dt = -3/2 n J2 (R/p)^2 cos i`, and the periapsis, `d omega/dt = 3/4 n J2 (R/p)^2 (5 cos^2 i - 1)`, with `p = a (1 - e^2)`. (derived: the
  first-order orbit-averaged result of the gravity field's zonal harmonic; the J2 of a body is the generator's own (GEN.2185 reads it).)
* **General relativity** (`gr_rates`): the periapsis advances `d omega/dt = 3 n G M / (c^2 a (1 - e^2))` (about 43 arcseconds a century for Mercury). (derived: the first post-Newtonian result.)
* **The Kozai quadrupole** (`kozai_rates`): a distant perturber of mass `m_out` on an orbit of axis `a_out` and eccentricity `e_out` exchanges eccentricity and inclination with the inner orbit at fixed
  `sqrt(1 - e^2) cos i`, on the time `t_K = (1 / n) (M / m_out) (a_out / a)^3 (1 - e_out^2)^(3/2)`; a test-particle inner orbit above the critical inclination `KOZAI_CRITICAL_DEG` grows eccentric. (derived: the
  orbit-averaged quadrupole Hamiltonian of a test particle.) Its octupole term, the tide of the galaxy and the tides of the bodies themselves are not here yet; Laplace-Lagrange for several planets stays in
  `physics/secular_chain`, which `System` takes over when the chain bundle is built.

Rates of the elements are in radians a second (`e` per second). All the terms add: `total_rates` sums those given. `advance_elements(elements, rates, dt)` moves the elements `dt` seconds by those rates held
fixed, which holds for the span the rates were found for (the caller's `valid_until`); use `advance_kozai` to integrate the Kozai terms, whose rates change as `e` changes.
"""

import math

from planetgen.physics import constants

KOZAI_CRITICAL_DEG = math.degrees(math.acos(math.sqrt(3.0 / 5.0)))
"""float: The inclination, about 39.2 degrees, past which a test particle's eccentricity grows (cos i = sqrt(3/5)). (derived: the quadrupole's critical inclination.)"""
ELEMENT_KEYS = ("e", "i", "node", "omega")


class SecularError(ValueError):
    """An input a rate cannot use."""


def _check(a_m, e):
    if not a_m > 0.0 or not 0.0 <= e < 1.0:
        raise SecularError("the axis must be positive and the eccentricity in [0, 1)")


def mean_motion(a_m, mu):
    return math.sqrt(mu / a_m ** 3)


def j2_rates(a_m, e, inclination, mu, j2, radius_m):
    """`{"node": ..., "omega": ...}` rates, rad/s, from the flattening `j2` of a primary of `radius_m` and parameter `mu`."""
    _check(a_m, e)
    n = mean_motion(a_m, mu)
    p = a_m * (1.0 - e * e)
    factor = n * j2 * (radius_m / p) ** 2
    return {"node": -1.5 * factor * math.cos(inclination), "omega": 0.75 * factor * (5.0 * math.cos(inclination) ** 2 - 1.0)}


def gr_rates(a_m, e, mu):
    """`{"omega": ...}` rate, rad/s, of the periapsis from general relativity about a mass of parameter `mu`."""
    _check(a_m, e)
    return {"omega": 3.0 * mean_motion(a_m, mu) * mu / (constants.SPEED_OF_LIGHT_M_S ** 2 * a_m * (1.0 - e * e))}


def kozai_time_s(a_m, mu_inner, m_inner_kg, m_outer_kg, a_out_m, e_out=0.0):
    """The quadrupole Kozai time `t_K`, seconds (the inner `mu` and mass give `n` and the mass ratio)."""
    _check(a_m, 0.0)
    _check(a_out_m, e_out)
    if not m_outer_kg > 0.0 or not m_inner_kg > 0.0:
        raise SecularError("both masses must be positive")
    return (1.0 / mean_motion(a_m, mu_inner)) * (m_inner_kg / m_outer_kg) * (a_out_m / a_m) ** 3 * (1.0 - e_out ** 2) ** 1.5


def kozai_rates(e, inclination, omega, t_kozai_s):
    """`{"e", "i", "node", "omega"}` rates of the test-particle quadrupole at these elements (the inclination follows from `sqrt(1 - e^2) cos i` being constant)."""
    if not 0.0 <= e < 1.0 or not t_kozai_s > 0.0:
        raise SecularError("e must lie in [0, 1) and the Kozai time be positive")
    root = math.sqrt(1.0 - e * e)
    sin_i, cos_i = math.sin(inclination), math.cos(inclination)
    de = 15.0 / 8.0 * e * root * math.sin(2.0 * omega) * sin_i ** 2 / t_kozai_s
    di = -e * cos_i * de / ((1.0 - e * e) * sin_i) if sin_i > 1.0e-12 else 0.0
    domega = 0.75 / t_kozai_s / root * (2.0 * (1.0 - e * e) + 5.0 * math.sin(omega) ** 2 * (e * e - sin_i ** 2))
    dnode = -0.75 / t_kozai_s * cos_i * (1.0 + 4.0 * e * e - 5.0 * e * e * math.cos(omega) ** 2) / root
    return {"e": de, "i": di, "node": dnode, "omega": domega}


def total_rates(*terms):
    """The sum of the rate dictionaries given (a key a term lacks adds nothing)."""
    total = dict.fromkeys(ELEMENT_KEYS, 0.0)
    for term in terms:
        for key, value in term.items():
            if key not in total:
                raise SecularError(f"unknown element {key!r}")
            total[key] += value
    return total


def advance_elements(elements, rates, dt_s):
    """`elements` (a dict with `e`, `i`, `node`, `omega`) moved `dt_s` by `rates` held fixed; angles wrap to [0, 2 pi)."""
    out = dict(elements)
    for key, rate in rates.items():
        out[key] = elements[key] + rate * dt_s
    for key in ("node", "omega"):
        out[key] = out[key] % (2.0 * math.pi)
    if not 0.0 <= out["e"] < 1.0:
        raise SecularError("the rates carried the eccentricity out of [0, 1): the span is longer than they hold")
    return out


def advance_kozai(elements, t_kozai_s, dt_s, steps=2000):
    """The elements after `dt_s` of the Kozai quadrupole integrated in `steps` fourth-order Runge-Kutta steps (its rates change as `e` and `i` change)."""
    state = [elements["e"], elements["i"], elements["node"], elements["omega"]]

    def derivative(s):
        r = kozai_rates(s[0], s[1], s[3], t_kozai_s)
        return [r["e"], r["i"], r["node"], r["omega"]]

    h = dt_s / steps
    for _ in range(steps):
        k1 = derivative(state)
        k2 = derivative([x + 0.5 * h * k for x, k in zip(state, k1)])
        k3 = derivative([x + 0.5 * h * k for x, k in zip(state, k2)])
        k4 = derivative([x + h * k for x, k in zip(state, k3)])
        state = [x + h / 6.0 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(state, k1, k2, k3, k4)]
    return {"e": state[0], "i": state[1], "node": state[2] % (2.0 * math.pi), "omega": state[3] % (2.0 * math.pi)}
