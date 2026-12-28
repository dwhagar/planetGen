# planetgen/queue/faults.py

"""
The faults the engine soak fires (OPS.444) and the kill matrix of stage 4 (OPS.438) shares: one injector, each fault a function of a `soakworld.World` that hurts one real process the way the machine would and says what it did.

A fault never waits for the engine to recover (the soak watches that); it ends when the hurt thing has been put back, as an operator or systemd would put it back: a server that was stopped is started again, a killed engine is left to `World.keep_engine_up`.
`FAULTS` maps each name to its function, `plan_delays` draws the seeded schedule the soak follows.

* `kill-worker`: SIGKILL of one job's process, as the kernel's memory killer does. The unit must be handed out again with a larger claim and finish once.
* `kill-engine`: SIGKILL of the engine. The soak starts it again after the delay systemd would wait; the runs carry on from their rows.
* `restart-redis`: Redis stopped for a few seconds and started again (it is append-only, so it comes back with what it held). Nothing may be marked failed.
* `restart-mysql`: MySQL stopped for a few seconds and started again. The engine stays up, holds what it cannot commit and resumes.
* `drain-restart`: what `update.sh` does to the engine when code it runs changed: asked to stop (SIGTERM, so it drains), then started again.
"""

import os
import random
import signal
import time
from dataclasses import dataclass

from planetgen.queue import soakworld
from planetgen.util.format import format_duration_seconds


@dataclass
class Fired:
    """What one fault did: its `name`, whether it `hit` anything (a worker fault finds none while no job runs), and `detail` in words."""

    name: str
    hit: bool
    detail: str
    seconds: float = 0.0


def kill_worker(world, rng):
    """SIGKILL one unit's process, chosen by `rng` among those the ledger says run; does not hit when none runs (a light job is not a unit: it has no row and is not handed out again)."""
    pids = world.unit_pids()
    if not pids:
        return Fired("kill-worker", False, "no unit process was running")
    pid = rng.choice(pids)
    try:
        os.kill(pid, signal.SIGKILL)
    except ProcessLookupError:
        return Fired("kill-worker", False, f"process {pid} ended before it was hit")
    return Fired("kill-worker", True, f"killed unit process {pid} of {len(pids)} running")


def kill_engine(world, rng):
    """SIGKILL the engine; the soak's `keep_engine_up` starts it again after systemd's delay."""
    pid = world.engine_pid()
    if pid is None:
        return Fired("kill-engine", False, "the engine was not running")
    world.stop_engine(kill=True)
    return Fired("kill-engine", True, f"killed the engine (process {pid}); it starts again after {format_duration_seconds(soakworld.RESTART_SECONDS)}")


def _outage(world, rng, name, stop, start, what):
    """Stops a server for `rng`'s few seconds and starts it again; `stop` and `start` are the world's methods for it."""
    seconds = rng.choice((3.0, 5.0, 8.0))
    began = time.monotonic()
    stop()
    time.sleep(seconds)
    start()
    return Fired(name, True, f"{what} stopped for {format_duration_seconds(seconds)} and started again", time.monotonic() - began)


def restart_redis(world, rng):
    """Redis stopped for a few seconds and started again."""
    return _outage(world, rng, "restart-redis", world.stop_redis, world.start_redis, "Redis")


def restart_mysql(world, rng):
    """MySQL stopped for a few seconds and started again."""
    return _outage(world, rng, "restart-mysql", world.stop_mysql, world.start_mysql, "MySQL")


def drain_restart(world, rng):
    """The engine asked to stop (SIGTERM: it drains its units, as `systemctl stop planetgen-engine` makes it) and started again at once, as update.sh does after it changed code the engine runs."""
    began = time.monotonic()
    pid = world.engine_pid()
    if pid is None:
        return Fired("drain-restart", False, "the engine was not running")
    world.stop_engine()
    stopped = time.monotonic() - began
    world.start_engine()
    return Fired("drain-restart", True, f"the engine stopped in {format_duration_seconds(stopped)} and was started again", time.monotonic() - began)


FAULTS = {"kill-worker": kill_worker, "kill-engine": kill_engine, "restart-redis": restart_redis, "restart-mysql": restart_mysql, "drain-restart": drain_restart}
"""dict: Fault name -> the function that fires it, `function(world, rng) -> Fired`."""

HOLDS_ENGINE = ("drain-restart",)
"""tuple: The faults that start the engine again themselves; the soak does not also restart it for them."""


def plan_delays(seed, count, spread_seconds, names=None):
    """
    The seeded schedule: `count` faults, each `(delay_seconds_after_the_one_before, name)`, the names dealt so every kind comes up before any repeats and the delays spread over about `spread_seconds`. The same seed gives the same schedule.
    """
    rng = random.Random(f"soak-schedule:{seed}")
    kinds = list(names or FAULTS)
    names_in_order = []
    while len(names_in_order) < count:
        round_ = kinds[:]
        rng.shuffle(round_)
        names_in_order.extend(round_)
    gap = spread_seconds / max(count, 1)
    return [(round(rng.uniform(0.5, 1.5) * gap, 1), name) for name in names_in_order[:count]]
