# planetgen/queue/warmsupersede.py

"""
A generation run supersedes every cache warm-up (Boss, 2026-12-22 EST: "a generation activity should always supersede and cancel a warm-up activity, so if I hit Generate it shouldn't wait on a warm-up,
because the galaxy is going to change anyway").

The supervisor's `RunStarts` duty calls `supersede` at every turn in which a generation run is live or has asked for the machine (a Generate page job's run, an API job, a one-sector regenerate). It
cancels, through the normal path (`runcontrol.cancel_run`: the run ends `canceled`, its queued units end at once, each job process that runs is asked to stop between two pieces and gives back its
memory claim), every cache warm-up that is live or held, and says how many units that was. Nothing else is touched: a database check or a visitor's job is not a warm-up.

A warm-up does not start again while a generation run is live or waiting: the warm-up a change starts waits for it (`planetgen.cli.warm._wait_for_generation`), one started by hand is refused, and the
generation run's own end asks for a warm-up of the new galaxy (`warmstart.request`). The changes a canceled automatic warm-up had taken are put back (`warmstart.put_back`) so none is forgotten.

The warm-up's own title is here, not in `planetgen.cli.warm`, so the queue need not import the command line.
"""

import time

from planetgen.queue import runline, runrecord
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

WARM_TITLE = "Cache warm-up"
"""str: The title of a cache warm-up's run in the run record (`planetgen.cli.warm.RUN_TITLE`)."""

BY_GENERATION = "a generation run, which has priority over every warm-up"
"""str: Who a warm-up that a generation run canceled is told it was canceled by; the run's error reads `canceled by <this>` (`planetgen.cli.warm` knows it as `Superseded`)."""

CANCELED_PREFIX = "canceled by "
"""str: How the error of a run that `runcontrol.cancel_run` ended with a `who` starts."""


def generation_wanted(conn):
    """
    The id or the title of what wants the machine for a generation run, or `None`: the live generation run, else a run asking to start (the waiting line, or a request that does not wait). A held generation run
    is not live and does not count (it has given the machine up and changes nothing until a person goes on).
    """
    live = runrecord.active_run(conn, runrecord.GENERATION)
    if live:
        return live
    for entry in runline.of_type(conn, runline.RUN):
        if (entry.get("kind") or runrecord.GENERATION) == runrecord.GENERATION:
            return entry.get("title") or "a generation run"
    for spec in runline.direct_starts(conn).values():
        if (spec.get("kind") or runrecord.GENERATION) == runrecord.GENERATION:
            return spec.get("title") or "a generation run"
    return None


def is_warm_up(run):
    """Whether the run record (`runrecord.read_run`) is a cache warm-up that is live or held."""
    return (run is not None and run.get("kind") == runrecord.MAINTENANCE and run.get("title") == WARM_TITLE
            and run.get("state") in runrecord.LIVE_STATES + (runrecord.HELD,))


def warm_ups(conn):
    """The cache warm-ups that are live or held, as run dicts, newest first."""
    found = []
    for run_id in runrecord.recent_runs(conn, limit=200):
        run = runrecord.read_run(conn, run_id)
        if is_warm_up(run):
            found.append(run)
    return found


def units_left(run):
    """`(done, left)`: the units of the run's stages that finished and those that had not when it is looked at."""
    done = sum(stage["done"] for stage in run["stages"])
    return done, max(0, sum(stage["units"] for stage in run["stages"]) - done)


def say(run, left, done, stopped):
    """The one line that tells what the cancel did, with real counts."""
    ran = (stopped or {}).get("jobs")
    running = f", {ran:,} of them running and asked to stop" if ran else ""
    began = run.get("started")
    spent = f" after {format_duration_seconds(max(0.0, time.time() - began))}" if began else ""
    return (f"A generation run is starting, so the cache warm-up {run['id']} was canceled{spent}: {left:,} warm-up unit{'' if left == 1 else 's'} "
            f"{'was' if left == 1 else 'were'} canceled{running}, {done:,} done and kept. The warm-up starts again when the generation ends, for the new galaxy.")


def supersede(conn, who=BY_GENERATION):
    """
    Cancels every live or held cache warm-up when a generation run is live or asking for the machine.

    Returns:
        list[tuple[str, int]]: The run id and the number of units canceled, of each warm-up canceled; empty when no generation run wants the machine or no warm-up stands.
    """
    if generation_wanted(conn) is None:
        return []
    from planetgen.queue import runcontrol
    canceled = []
    for run in warm_ups(conn):
        done, left = units_left(run)
        stopped = runcontrol.cancel_run(conn, run["id"], who=who)
        if stopped is None:
            continue
        log.normal(say(run, left, done, stopped))
        canceled.append((run["id"], left))
    return canceled


def superseded(error):
    """Whether a run's error says a generation run canceled it (`BY_GENERATION`)."""
    return bool(error) and str(error) == f"{CANCELED_PREFIX}{BY_GENERATION}"
