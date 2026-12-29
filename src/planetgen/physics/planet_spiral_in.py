# planetgen/physics/planet_spiral_in.py

"""
Tidal spiral-in of a close planet: the star's tide on a planet's orbit, and what the planet becomes on the way in (GEN.2215; piece P4 of reports/atmosphere-loss-coverage-2026-12-26/report.md)
=========================================================================================================================================================================================

A pure module that reads no body and draws nothing. Moons inspiral already (`moon_history`); a planet's orbit does the same under the tide it raises on its star, and a planet that spirals in is stripped on the way (its gas
fills its lobe, `roche_overflow`, and the star's XUV lifts more as it nears, `air_loss`) and ends engulfed or torn apart.

1. **The law** (`rate_m_s`). The constant-`Q` tide on the star, `da/dt = -(9/2) (1/Q') (M_p / M_s) (R_s / a)^5 a n (1 - Omega_s / n)` with `n = sqrt(G M_s / a^3)` the mean motion and `Omega_s` the star's spin: a planet
   inside the star's corotation radius (`n > Omega_s`, the usual hot planet) moves in, one outside it moves out, and at corotation the tide does nothing. `Q'` is the star's modified tidal quality factor (stand-in TSI1).
2. **The path** (`evolve`). The law is stepped with the step the smaller of one percent of the orbit over its rate and the time left (the rate goes as `a^(-11/2)`, so the last part of the fall is fast and must be
   followed), the star's size and spin held over the call; the caller chains calls over the star's history (its radius grows, its spin slows).
3. **The fate** (`fate_at`). The planet is *engulfed* when its orbit falls to the star's radius, *disrupted* inside its own Roche limit about the star (`ROCHE_LIMIT_FACTOR` planet radii times the cube root of the
   mass ratio, the fluid body's: stand-in TSI2), *stripping* once its lobe (`roche`, Eggleton) falls inside the radius of its gas (the hand-off to `roche_overflow`), and *kept* otherwise.

Not here: the star's spin history and radius growth (the caller passes them per call), the eccentric orbit's circularization (a separate law), the removal of the planet from the stored system and the paired census count of the planets moved or
removed (the swap's wiring, slice E7e of docs/design/composition/epoch-stepped-air-e7-plan.md). Nothing reads this module yet, so no stored output moves.

Every constant carries its registry row (docs/design/research/gap-filling-plan.md section 6.357).
"""

import math
from dataclasses import dataclass

from planetgen.physics import constants, roche

STELLAR_Q_PRIME = 1.0e7
"""float: The modified tidal quality factor of the star, `Q' = 3 Q / (2 k2)`, for the tide the planet raises on it. Stand-in TSI1, tier T6, tweak L0 (the value of a hot-Jupiter host is argued from the survival of
hot Jupiters and spans 1e5 to 1e9)."""

ROCHE_LIMIT_FACTOR = 2.16
"""float: The fluid Roche limit of a planet about its star in planet radii times the cube root of the mass ratio, `2.16 R_p (M_s / M_p)^(1/3)` (recalled, tier T2, not opened). Stand-in TSI2, tier T2, tweak L0."""

STEP_FRACTION = 0.01
"""float: The largest share of the orbit one step may move it (derived: numerical)."""

MAX_STEPS = 20000
"""int: A bound on the steps of one call (derived: numerical; an orbit still moving by then is taken to have fallen in)."""

_G = constants.G

KEPT, STRIPPING, DISRUPTED, ENGULFED = "kept", "stripping", "disrupted", "engulfed"
"""str: The four fates of `fate_at`."""


@dataclass
class Path:
    """
    The orbit after a call.

    Attributes:
        semi_major_axis_m (float): The orbit's size at the end (the radius it fell to when it ended early).
        years (float): The time spent (less than asked when the planet ended early).
        fate (str): `KEPT`, `STRIPPING`, `DISRUPTED` or `ENGULFED`.
        steps (int): The steps taken.
    """
    semi_major_axis_m: float
    years: float
    fate: str
    steps: int


def mean_motion_s(semi_major_axis_m, star_mass_kg):
    """The planet's mean motion, rad/s."""
    return math.sqrt(_G * star_mass_kg / semi_major_axis_m ** 3)


def rate_m_s(semi_major_axis_m, planet_mass_kg, star_mass_kg, star_radius_m, star_spin_rad_s, q_prime=STELLAR_Q_PRIME):
    """The change of the orbit's size, m/s (negative moves the planet in): see the module's law."""
    n = mean_motion_s(semi_major_axis_m, star_mass_kg)
    return (-4.5 / q_prime * (planet_mass_kg / star_mass_kg) * (star_radius_m / semi_major_axis_m) ** 5 * semi_major_axis_m * n
            * (1.0 - star_spin_rad_s / n))


def roche_limit_m(planet_radius_m, planet_mass_kg, star_mass_kg):
    """The distance inside which the star's tide tears the planet apart, m."""
    return ROCHE_LIMIT_FACTOR * planet_radius_m * (star_mass_kg / planet_mass_kg) ** (1.0 / 3.0)


def fate_at(semi_major_axis_m, planet_mass_kg, planet_radius_m, star_mass_kg, star_radius_m, gas_radius_m=None):
    """
    What the planet is at this orbit: `ENGULFED` at or inside the star's radius, `DISRUPTED` inside its Roche limit, `STRIPPING` once its gas (`gas_radius_m`, the radius of its photosphere; the planet's own radius when `None`)
    reaches its lobe, `KEPT` otherwise.
    """
    if semi_major_axis_m <= star_radius_m:
        return ENGULFED
    if semi_major_axis_m <= roche_limit_m(planet_radius_m, planet_mass_kg, star_mass_kg):
        return DISRUPTED
    lobe = semi_major_axis_m * roche.roche_lobe_fraction(planet_mass_kg, star_mass_kg)
    return STRIPPING if (gas_radius_m if gas_radius_m is not None else planet_radius_m) >= lobe else KEPT


def evolve(semi_major_axis_m, years, planet_mass_kg, planet_radius_m, star_mass_kg, star_radius_m, star_spin_rad_s, gas_radius_m=None, q_prime=STELLAR_Q_PRIME):
    """
    The orbit after `years` of the tide at a fixed star size and spin, as a `Path`. The call ends early when the planet is engulfed or disrupted (its fate is then final); a planet that is only stripping or kept goes on.
    """
    a = semi_major_axis_m
    t, end = 0.0, years * constants.SECONDS_PER_YEAR
    steps = 0
    while steps < MAX_STEPS and t < end:
        fate = fate_at(a, planet_mass_kg, planet_radius_m, star_mass_kg, star_radius_m, gas_radius_m)
        if fate in (ENGULFED, DISRUPTED):
            return Path(a, t / constants.SECONDS_PER_YEAR, fate, steps)
        steps += 1
        rate = rate_m_s(a, planet_mass_kg, star_mass_kg, star_radius_m, star_spin_rad_s, q_prime)
        if rate == 0.0:
            break
        dt = min(STEP_FRACTION * a / abs(rate), end - t)
        a += rate * dt
        t += dt
    fate = fate_at(a, planet_mass_kg, planet_radius_m, star_mass_kg, star_radius_m, gas_radius_m)
    if steps >= MAX_STEPS and t < end and rate < 0.0:
        fate = ENGULFED
    return Path(a, t / constants.SECONDS_PER_YEAR, fate, steps)


def inspiral_time_yr(semi_major_axis_m, planet_mass_kg, star_mass_kg, star_radius_m, q_prime=STELLAR_Q_PRIME):
    """The time to fall from `semi_major_axis_m` to the star's radius with a slow-spinning star, years: the closed form `(2 / 13) a^(13/2) / K` with `K = (9/2) sqrt(G / M_s) R_s^5 M_p / Q'` (the check of `evolve`)."""
    k = 4.5 / q_prime * math.sqrt(_G / star_mass_kg) * star_radius_m ** 5 * planet_mass_kg
    return (2.0 / 13.0) * (semi_major_axis_m ** 6.5 - star_radius_m ** 6.5) / k / constants.SECONDS_PER_YEAR
