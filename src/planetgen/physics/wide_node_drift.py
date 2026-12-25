# planetgen/physics/wide_node_drift.py

"""
A wide node's drift carried forward in time, from where it is now (GEN.2170; orbit item C3b, pure part)
=======================================================================================================

`wide_node_history.walk` draws the pericenter's history from birth to the system's age in one call. The orbital update carries the same law on from the stored state: `drift` takes the node's
scaled angular momentum `j = sqrt(1 - e^2)` at `from_yr` and moves it to `to_yr` by the same random walk (steps of `STEP_SIZE sqrt(dt / tau)` in `j`, reflected at 0 and 1), reporting the smallest pericenter
reached, when, and the first time the pericenter fell under a limit (the pericenter under which the pair unseats a planet, `wide_node_history.lost_planet_pericenter_au`, or the contact distance of
the close-approach path of GEN.2169).

**Order free.** Time is cut into steps of `dt = tau / STEPS_PER_TAU` counted from the node's birth, and the draw of step `k` comes from a stream seeded by `(seed, node, k)` alone, so a span read in
pieces, one piece after another, gives exactly the state and the events of the same span read whole; no step is shortened. A step belongs to the piece that holds its end time, `k dt` in `(from_yr, to_yr]`.

Pure: the same stored node and span give the same bits. A node at or under `wide_node_history.WIDE_AXIS_AU`, or with infinite `tau`, keeps its ellipse.
(stand-in, tier T6, tweak L1: `STEPS_PER_TAU`, the walk's grid in steps per order-one time, a few times finer than the `STEPS` of the history walk over an age of several tau.)
"""

import dataclasses
import math

from planetgen.physics import wide_node_history as history
from planetgen.util import draw

STEPS_PER_TAU = 40.0
"""float: The grid of the drift in steps per order-one time `tau` (stand-in, tier T6, tweak L1: resolves a dip of the pericenter, which lasts a fraction of `tau`)."""


@dataclasses.dataclass(frozen=True)
class Drift:
    """The result over a span: `j_end` and `e_end` after it, the smallest pericenter `q_min_au` reached and when (`t_min_yr`), and `crossed_yr`, the first time the pericenter fell under the limit (`None` if it did not)."""

    j_end: float
    e_end: float
    q_min_au: float
    t_min_yr: float
    crossed_yr: float | None


def _j_of(e):
    return math.sqrt(1.0 - e * e)


def drift(a_au, j_from, tau_yr, from_yr, to_yr, seed, node_id, q_limit_au=None):
    """The node of axis `a_au`, scaled angular momentum `j_from` at `from_yr`, carried to `to_yr`; `q_limit_au` is the pericenter under which `crossed_yr` is set."""
    if not a_au > 0.0 or not 0.0 <= j_from <= 1.0 or not tau_yr > 0.0 or to_yr < from_yr or from_yr < 0.0:
        raise history.WideNodeError("the axis and tau are positive, j is in [0, 1] and the span is forward from a time not negative")
    e = math.sqrt(max(0.0, 1.0 - j_from * j_from))
    q_start = a_au * (1.0 - e)
    crossed = 0.0 if q_limit_au is not None and q_start < q_limit_au else None
    if a_au <= history.WIDE_AXIS_AU or math.isinf(tau_yr):
        return Drift(j_from, e, q_start, from_yr, from_yr if crossed is not None else None)
    dt = tau_yr / STEPS_PER_TAU
    scale = history.STEP_SIZE * math.sqrt(dt / tau_yr)
    first, last = math.floor(from_yr / dt) + 1, math.floor(to_yr / dt)
    j, q_min, t_min = j_from, q_start, from_yr
    crossed = from_yr if crossed is not None else None
    for k in range(first, last + 1):
        j += scale * draw.Stream(f"{seed}:wide-drift:{node_id}:{k}").gauss(0.0, 1.0)
        while j < 0.0 or j > 1.0:
            j = -j if j < 0.0 else 2.0 - j
        e = math.sqrt(max(0.0, 1.0 - j * j))
        q = a_au * (1.0 - e)
        if q < q_min:
            q_min, t_min = q, k * dt
        if crossed is None and q_limit_au is not None and q < q_limit_au:
            crossed = k * dt
    return Drift(j, math.sqrt(max(0.0, 1.0 - j * j)), q_min, t_min, crossed)


def drift_from_eccentricity(a_au, e_from, tau_yr, from_yr, to_yr, seed, node_id, q_limit_au=None):
    """`drift` for a node stored by its eccentricity."""
    if not 0.0 <= e_from < 1.0:
        raise history.WideNodeError("the eccentricity is in [0, 1)")
    return drift(a_au, _j_of(e_from), tau_yr, from_yr, to_yr, seed, node_id, q_limit_au)
