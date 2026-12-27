# planetgen/physics/orbit_path.py

"""
The Path record: the dense output of one propagator step (GEN.2193)
====================================================================

A step of a propagator (the closed form, the Wisdom-Holman map, the IAS15-class pass) gives states at its own grid points. A result *between* grid points is read from this record and never re-integrated
(no step is shortened to reach a requested time): a `Path` holds the sample times and the positions and velocities of one body at them, and answers `state_at(t)` by cubic Hermite interpolation over the
bracketing step, which reproduces the samples exactly and is accurate to fourth order in the step between them. The event finder (`event_finder`) root-finds on it, the diagram's `path` orbit model reads it and the
browser twin reads the same samples.

Frozen, with tuples only, so it can be cached, compared and handed between threads. Units are the caller's, so long as they are consistent (metres and seconds here).
"""

import bisect
import dataclasses
import math


class PathError(ValueError):
    """A path that cannot be built or asked."""


@dataclasses.dataclass(frozen=True)
class Path:
    """`times_s` increasing; `positions_m` and `velocities_m_s` one 3-tuple per time; `integrator` and `grid` name how the samples were made (a stored fuse carries them, GEN.2141)."""

    times_s: tuple
    positions_m: tuple
    velocities_m_s: tuple
    integrator: str = ""
    grid: str = ""

    def __post_init__(self):
        n = len(self.times_s)
        if n < 2 or len(self.positions_m) != n or len(self.velocities_m_s) != n:
            raise PathError("a path needs at least two samples, each with a position and a velocity")
        if any(not b > a for a, b in zip(self.times_s, self.times_s[1:])):
            raise PathError("the sample times must increase")
        if not all(math.isfinite(c) for row in (*self.positions_m, *self.velocities_m_s) for c in row) or not all(math.isfinite(t) for t in self.times_s):
            raise PathError("every sample must be finite")

    @property
    def start_s(self):
        return self.times_s[0]

    @property
    def end_s(self):
        return self.times_s[-1]

    def state_at(self, time_s):
        """`(position, velocity)` at `time_s` inside the path, by cubic Hermite interpolation of the bracketing samples."""
        if not self.start_s <= time_s <= self.end_s:
            raise PathError(f"{time_s} is outside the path, {self.start_s} to {self.end_s}")
        k = min(max(bisect.bisect_right(self.times_s, time_s) - 1, 0), len(self.times_s) - 2)
        t0, t1 = self.times_s[k], self.times_s[k + 1]
        h = t1 - t0
        s = (time_s - t0) / h
        h00, h10, h01, h11 = 2 * s ** 3 - 3 * s ** 2 + 1, s ** 3 - 2 * s ** 2 + s, -2 * s ** 3 + 3 * s ** 2, s ** 3 - s ** 2
        d00, d10, d01, d11 = (6 * s ** 2 - 6 * s) / h, 3 * s ** 2 - 4 * s + 1, (-6 * s ** 2 + 6 * s) / h, 3 * s ** 2 - 2 * s
        p0, p1, v0, v1 = self.positions_m[k], self.positions_m[k + 1], self.velocities_m_s[k], self.velocities_m_s[k + 1]
        position = tuple(h00 * a + h10 * h * va + h01 * b + h11 * h * vb for a, b, va, vb in zip(p0, p1, v0, v1))
        velocity = tuple(d00 * a + d10 * va + d01 * b + d11 * vb for a, b, va, vb in zip(p0, p1, v0, v1))
        return position, velocity


def from_orbit(orbit, start_s, end_s, samples, grid=""):
    """A `Path` of `samples` (at least 2) equally spaced states of an `orbit_value.Orbit` over `[start_s, end_s]`, the closed form's own samples (`integrator` `kepler`)."""
    if samples < 2 or not end_s > start_s:
        raise PathError("a path needs two or more samples over a window of positive length")
    times = tuple(start_s + (end_s - start_s) * i / (samples - 1) for i in range(samples))
    states = [orbit.state_at(t, beyond=True) for t in times]
    return Path(times, tuple(s[0] for s in states), tuple(s[1] for s in states), "kepler", grid or f"{samples - 1} steps")


def from_states(times_s, states, integrator="", grid=""):
    """A `Path` from `states`, a list of `(position, velocity)` at `times_s` (what a propagator step returns)."""
    return Path(tuple(times_s), tuple(tuple(s[0]) for s in states), tuple(tuple(s[1]) for s in states), integrator, grid)
