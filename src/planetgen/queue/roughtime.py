# planetgen/queue/roughtime.py

"""
A rough time for work nothing has timed yet (PERF.184). A server that has never run a stage has no recorded time, no
rate and no unit that has finished, and the estimate used to say "estimating" until the first unit came back. This is
the guess `runeta` falls back to then: what the host can run at once (its cores and memory), the units the stage
queued, and a default cost per unit. It is labeled as rough, and it is replaced as soon as there is something better:
the run's own rate, then the time and rate recorded for the stage (`stagetimes`).

The two constants are stand-ins (tier: educated guess from needed output, tweak level L3): a figure that is
sensible for the stages that exist, not a measurement. Pure functions of their arguments; `host_workers` reads the host.
"""

import math

UNIT_SECONDS = 20.0
"""float: Seconds one worker is assumed to spend on one unit of a stage nothing has timed."""

UNKNOWN_STAGE_WORKER_SECONDS = 600.0
"""float: Worker seconds assumed for a stage whose units are not known yet (not begun), divided by the workers."""

ROUGH_LOW_FACTOR = 0.4
"""float: The low end of the range around a rough figure, in times the figure (see `ROUGH_HIGH_FACTOR`, its high end)."""

ROUGH_HIGH_FACTOR = 3.0
"""float: The range around a rough figure, in times the figure: a guess with no measurement behind it is wide."""

OVERRUN_KEEP = 0.1
"""float: A stage that outlasts its untimed estimate keeps this share of it as its time left."""

CORE_SHARE = 0.8
"""float: The share of the cores the default worker count uses (`generation.run_common` sizes a run the same way)."""


def host_workers(cores=None, memory_bytes=None):
    """
    How many workers a run on this host would use: `CORE_SHARE` of the cores, no more than the memory holds at
    `queue.workers.WORKER_MEMORY_MB` each within `HOST_MEMORY_SHARE`, at least 1.

    Args:
        cores (int, optional): The host's cores; default the cores this process may run on.
        memory_bytes (int, optional): The host's memory; default what the OS says (`None`: no memory limit).
    """
    from planetgen.queue import work, workers
    cores = work.cpu_count() if cores is None else max(1, int(cores))
    if memory_bytes is None:
        memory_bytes = workers._physical_memory_bytes()
    count = max(1, int(cores * CORE_SHARE))
    if memory_bytes:
        count = min(count, max(1, int(memory_bytes * workers.HOST_MEMORY_SHARE / (workers.WORKER_MEMORY_MB * 2 ** 20))))
    return count


def stage_seconds(units=None, workers=None, unit_seconds=None, cost=None, item_seconds=None):
    """
    The rough seconds a stage takes: `units` units of `UNIT_SECONDS` each over the workers that can work at once
    (`min(workers, units)`), or `UNKNOWN_STAGE_WORKER_SECONDS` over the workers when `units` is not known yet.

    Args:
        units (int, optional): The stage's units, `None` before it is expanded.
        workers (int, optional): The workers the stage runs on; default `host_workers()`.
        unit_seconds (float, optional): What the job profile says a unit of the stage takes on this machine (OPS.159, `profiletime.unit_seconds`); `UNIT_SECONDS` where it says nothing.
        cost (float, optional): The stage's predicted cost, all units together, the items its units do (a sector stage: the expected systems).
        item_seconds (float, optional): What the profile says one item takes (`profiletime.item_seconds`). With `cost` and `units` it gives the unit's time by its size, ahead of `unit_seconds`, which is the median
            of units of every size (OPS.424: a median of 2,286 s for units that took 13h 6m 42s each, because the samples were small sectors).
    """
    workers = max(1, int(workers or host_workers()))
    if not units:
        return UNKNOWN_STAGE_WORKER_SECONDS / workers
    if item_seconds and cost and cost > 0:
        unit_seconds = item_seconds * cost / units
    return math.ceil(units / min(workers, units)) * (unit_seconds or UNIT_SECONDS)


def rough_range(seconds):
    """`(low, high)` around a rough figure (`ROUGH_LOW_FACTOR`, `ROUGH_HIGH_FACTOR`), `None` for no figure."""
    if seconds is None:
        return None
    return seconds * ROUGH_LOW_FACTOR, seconds * ROUGH_HIGH_FACTOR
