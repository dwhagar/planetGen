# planetgen/generation/companion_law.py

"""
The companions-per-decade law of [R3108: Table 13] as a density over log10 of the period in days, for a
primary of a given birth mass (GEN.448, GEN.1869). `tuning.COMPANIONS_PER_DECADE_BY_PRIMARY_MASS` holds the values at log P 1, 3, 5
and 7 for five primary masses, joined by straight lines in log P and log mass, held flat under the first point and carried on past the last (see `companions_per_decade`).

This module is the law and nothing else: `multistar` draws the period of a pair from it (`sample_log_period`) and works out the share of a star's
companions that are inside 10 AU from it (`inside_share`), which the [Fe/H] trend of GEN.103 and GEN.705 moves.
"""

import functools
import math

import numpy as np

from planetgen import tuning
from planetgen.physics import unit_registry as units

_yr_to_d = units.converter("yr", "d")       # years to days, looked up once when the module loads
_DAYS_PER_YEAR = _yr_to_d(1.0)
"""float: The days in a year (365.25): the law counts a period in days, Kepler's third law in years."""

GRID_POINTS = 801
"""int: Points of the grid over log P that the law is integrated and inverted on (GEN.1869; a numerical resolution, derived from no source: more points change the weights in the fourth decimal)."""


def log_period_days(separation_au, total_mass_solar):
    """log10 of the period in days of a pair of this axis and total mass (Kepler's third law)."""
    return math.log10(math.sqrt(separation_au ** 3 / total_mass_solar) * _DAYS_PER_YEAR)


def separation_au(log_period, total_mass_solar):
    """The axis in AU of a pair of this total mass and log10 period in days."""
    years = 10.0 ** log_period / _DAYS_PER_YEAR
    return (years * years * total_mass_solar) ** (1.0 / 3.0)


@functools.lru_cache(maxsize=512)
def _anchors(born_mass_solar):
    """The four companions-per-decade values for a primary of this mass: straight in log mass between the table's
    bins, flat past the first and last."""
    table = tuning.COMPANIONS_PER_DECADE_BY_PRIMARY_MASS
    masses = [math.log10(mass) for mass, _values in table]
    columns = list(zip(*[values for _mass, values in table]))
    where = math.log10(max(born_mass_solar, 1e-6))
    return tuple(float(np.interp(where, masses, column)) for column in columns)


def companions_per_decade(log_period, born_mass_solar):
    """The companions per decade of period at `log_period` (array or number) for this primary mass: straight lines between the table's
    points, flat under the first, and past the last (log P 7) the last line carried on while it falls, never below zero (the table stops at
    a = 10^3 AU for a pair of two solar masses; the wide tail the tree draws out to its own axis cap must not stay flat)."""
    points, values = tuning.COMPANION_LOG_PERIODS_DAYS, _anchors(round(born_mass_solar, 4))
    inside = np.interp(log_period, points, values)
    slope = min((values[-1] - values[-2]) / (points[-1] - points[-2]), 0.0)
    beyond = np.maximum(values[-1] + slope * (np.asarray(log_period, dtype=float) - points[-1]), 0.0)
    return np.where(np.asarray(log_period, dtype=float) > points[-1], beyond, inside)


def weight(born_mass_solar, total_mass_solar, low_au, high_au):
    """The expected companions in an axis range: the density integrated over log P (0 for an empty range)."""
    if high_au <= low_au:
        return 0.0
    grid = np.linspace(log_period_days(low_au, total_mass_solar), log_period_days(high_au, total_mass_solar), GRID_POINTS)
    return float(np.trapezoid(companions_per_decade(grid, born_mass_solar), grid))


def weights_in_out(born_mass_solar, log_lo, log_mid, log_hi):
    """The law's expected companions between `log_lo` and `log_mid` and between `log_mid` and `log_hi` (log10 days)."""
    def part(low, high):
        """The expected companions between two log10 periods in days: the density integrated over the grid (0 for an empty range)."""
        if not low < high:
            return 0.0
        grid = np.linspace(low, high, GRID_POINTS)
        return float(np.trapezoid(companions_per_decade(grid, born_mass_solar), grid))
    return part(log_lo, log_mid), part(log_mid, log_hi)


def inside_share(born_mass_solar, total_mass_solar, edge_au, low_au, high_au):
    """The share of the companions between `low_au` and `high_au` that are inside `edge_au`."""
    whole = weight(born_mass_solar, total_mass_solar, low_au, high_au)
    return weight(born_mass_solar, total_mass_solar, low_au, min(edge_au, high_au)) / whole if whole > 0.0 else 0.0


def sample_log_period(born_mass_solar, log_lo, log_hi, u, edge=None, inside_weight=1.0, tight_weight=1.0):
    """
    log10 of a period in days drawn from the law cut to `[log_lo, log_hi]`, one uniform `u`.

    `inside_weight` multiplies the weight of the part under `edge` (the [Fe/H] trend of GEN.103 on the odds of a companion inside
    10 AU) and `tight_weight` the weight of the part under a day (the tight-tail knob, GEN.1855).
    """
    if not log_lo < log_hi:
        return log_lo
    grid = np.linspace(log_lo, log_hi, GRID_POINTS)
    density = companions_per_decade(grid, born_mass_solar)
    middle = 0.5 * (grid[:-1] + grid[1:])
    step = 0.5 * (density[:-1] + density[1:]) * np.diff(grid)
    if tight_weight != 1.0:
        step = np.where(middle < 0.0, step * tight_weight, step)
    if edge is not None and inside_weight != 1.0:
        step = np.where(middle < edge, step * inside_weight, step)
    cumulative = np.concatenate(([0.0], np.cumsum(step)))
    total = float(cumulative[-1])
    if total <= 0.0:
        return log_lo + (log_hi - log_lo) * u
    return float(np.interp(u * total, cumulative, grid))
