# planetgen/physics/event_finder.py

"""
The event finder library: crossing screen on Orbits, closest-approach sweep, root finding on dense output and the horizon law (GEN.2190)
===========================================================================================================================================

`find(first, second, window, ...)` asks whether two bodies of one parent (two `orbit_value.Orbit`s) touch, and when, in a window. It is the glue of four parts that already exist, so it adds no physics:

1. **The screen** (`Orbit.crosses`, which is `collision_screen.orbits_cross`): two orbits whose radial reaches do not overlap cannot meet, and the pair is dropped.
2. **The sweep** (`closest_approach.first_hit`): the pair's relative state is followed in chunks no longer than the curvature cap and the straight-line closest approach is found in each (`window_cap`), so no pass is
   missed at a large step; the states are the closed form of each Orbit, or, where a `Path` is given for a body (a perturbed pass, GEN.343), the path's own dense output.
3. **Root finding on dense output:** the first time the separation falls to the contact distance is refined by bisection on the relative state, to `TIME_TOLERANCE_S`, so a time between grid points is read from the
   record and never re-integrated (GEN.2193).
4. **The horizon** (`collision_screen.predictability_horizon_yr`): a regular orbit is forecast to any horizon; a chaotic one only to a few Lyapunov times, and a contact found beyond the horizon is not an integration: it is
   a *law* forecast, which carries its seed (GEN.2141).

The result is an `event_record.EventRecord` of kind `collision` (a fuse) or `None`. `apply` is not here: a found event is applied only when the real clock reaches it (the engine, GEN.2160).
"""

import math

from planetgen.physics import closest_approach, collision_screen, constants, event_record
from planetgen.util import detmath
from planetgen.util.format import format_duration_seconds

TIME_TOLERANCE_S = 1.0
"""float: The time the first contact is refined to, seconds. (stand-in, tier T6, tweak L0: the numeric resolution of the stored positions is far coarser, so a second is exact enough.)"""
SECONDS_PER_YEAR = constants.SECONDS_PER_YEAR


class EventFinderError(ValueError):
    """An input the finder cannot use."""


def _relative_state(first, second, paths):
    def state(orbit, key):
        if paths and key in paths:
            return lambda t: paths[key].state_at(t)
        return lambda t: orbit.state_at(t, beyond=True)

    a, b = state(first, "first"), state(second, "second")

    def relative(t):
        (pa, va), (pb, vb) = a(t), b(t)
        return tuple(y - x for x, y in zip(pa, pb)), tuple(y - x for x, y in zip(va, vb))

    return relative


def find(first, second, start_s, end_s, radius_first_m, radius_second_m, ids=("first", "second"), regular=True, seed_string="", paths=None, chunk_s=None):
    """
    The first contact of two orbits of one parent in `[start_s, end_s]` as an `EventRecord` of kind `collision` with its forecast (basis `integrated`, integrator `kepler`, or `law` past the horizon), or `None`.
    `radius_*_m` are the bodies' radii; `regular` says whether the group's orbit is regular (else the horizon is a few Lyapunov times); `paths` may give `{"first": Path, "second": Path}` for bodies that a
    propagator followed; `ids` are the bodies' uids for the record.
    """
    if not end_s > start_s:
        raise EventFinderError("the window must have positive length")
    if first.parent != second.parent:
        raise EventFinderError("the pair is of one parent")
    radii = radius_first_m + radius_second_m
    if not first.crosses(second, radius_first_m, radius_second_m):
        return None
    period_s = min(o.period_s for o in (first, second) if o.period_s) if (first.period_s or second.period_s) else end_s - start_s
    horizon_yr = collision_screen.predictability_horizon_yr(regular, period_s / SECONDS_PER_YEAR)
    horizon_end_s = start_s + horizon_yr * SECONDS_PER_YEAR if math.isfinite(horizon_yr) else end_s
    reach_end = min(end_s, horizon_end_s)
    relative = _relative_state(first, second, paths)
    chunk = chunk_s or max(period_s / 100.0, 1.0)
    cap = closest_approach.window_cap(radii, max(detmath.hypot(*relative(start_s)[1]), 1.0), 2.0 * math.pi / period_s, max(first.apoapsis_m, 1.0)) if period_s else math.inf
    approach = closest_approach.first_hit(relative, start_s, reach_end, radii, cap, chunk)
    if not approach.hit:
        return None
    low, high = max(start_s, approach.t_hit_s - chunk), approach.t_hit_s
    for _ in range(100):
        if high - low < TIME_TOLERANCE_S:
            break
        middle = 0.5 * (low + high)
        dp, _dv = relative(middle)
        if detmath.hypot(*dp) <= radii:
            high = middle
        else:
            low = middle
    time_s = high
    bodies = [event_record.EventBody(ids[0], "participant", "destroyed"), event_record.EventBody(ids[1], "participant", "destroyed")]
    forecast = event_record.Forecast("integrated", reach_end / SECONDS_PER_YEAR, "kepler", f"chunks of {format_duration_seconds(chunk)}, contact to {format_duration_seconds(TIME_TOLERANCE_S)}")
    return event_record.make("collision", time_s / SECONDS_PER_YEAR, bodies, {"separation_m": detmath.hypot(*relative(time_s)[0])}, seed_string, forecast)


def law_time(seed_stream, mean_interval_yr, start_yr, horizon_yr):
    """
    The time of a contact past the horizon, a draw from an exponential law of `mean_interval_yr` (a `util.draw.Stream`), as a `law` fuse: `None` if it falls beyond `start_yr + horizon_yr`; no integration stands behind it.
    """
    if not mean_interval_yr > 0.0:
        raise EventFinderError("the mean interval must be positive")
    wait = -mean_interval_yr * math.log(1.0 - seed_stream.random())
    return start_yr + wait if wait <= horizon_yr else None
