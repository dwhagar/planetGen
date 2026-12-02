# planetgen/cli/supervisor.py

"""
The supervisor process (OPS.207): one per host, started on demand by a submit, a status poll or the cache warm-up, and ending after an idle spell.

Usage:
    python -m planetgen.cli.supervisor [--url REDIS_URL] [--idle-seconds N]

It takes the host's lock first (`planetgen.queue.supervisor.take_lock`) and exits at once with status 0 when another supervisor holds it; it does not start while an update runs
that it is not part of, or while everything is stopped (status 75, `updateguard.EX_TEMPFAIL`). With the lock it makes the duties of a turn and hands them to
`planetgen.queue.supervisor.Supervisor`, which goes through them turn after turn until a signal, an update or the idle time ends it (`should_stop`). In the order of a turn: the runs
Redis lost (`LostRuns`), the reconciler, the starts of runs and the watch of their units, the three holds (memory pressure, the database's latency, free disk space), the requests to
pause, resume, stop or cancel (`controls.Controls`), and the two hand-outs, of the light jobs and of the forked jobs of the runs (`lightjobs.LightJobs`, `supervisor.Launches`).
"""

import argparse
import os
import signal

from planetgen import _version
from planetgen.admin import updateguard
from planetgen.db import store
from planetgen.queue import controls, dbsignal, diskgate, jobhost, lightjobs, pressure, pressurelearn, redisqueue, supervisor
from planetgen.util import log


def should_stop(stopping):
    """Whether the supervisor ends at its next turn (OPS.298): a signal asked it to, or an update runs that it is not part of. A supervisor the update's own command started (`check-math`, `warm`) belongs to the update and stays: it stopped after its first turn before, so the command that asked for it waited a minute and failed."""
    return bool(stopping) or (updateguard.is_updating() and not updateguard.inside_update())


def main(argv=None):
    """
    Starts the supervisor and runs it to its end (this module's docstring says what it does).

    Returns:
        int: 0 when it ran to its end, or was not started because another supervisor holds the host's lock; `updateguard.EX_TEMPFAIL` (75) when it was not started because an update runs or
            everything is stopped.
    """
    parser = argparse.ArgumentParser(prog="planetgen.cli.supervisor", description=__doc__.strip().splitlines()[0])
    parser.add_argument("--url", help="the Redis server (default: PLANETGEN_REDIS_URL, else config.json's redis.url)")
    parser.add_argument("--idle-seconds", type=float, default=supervisor.IDLE_SECONDS,
                        help=f"exit after this long with nothing to watch (default {supervisor.IDLE_SECONDS:.0f})")
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    log.set_component("supervisor")
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    try:
        updateguard.refuse_while_updating("The supervisor")
    except updateguard.UpdateRunning as exc:
        log.debug("The supervisor was not started: %s", exc, area="queue")
        return updateguard.EX_TEMPFAIL
    lock = supervisor.take_lock()
    if lock is None:
        log.debug("The supervisor was not started: another one holds the host's lock.", area="queue")
        return 0
    stopping = []
    for number in (signal.SIGTERM, signal.SIGINT):
        signal.signal(number, lambda *_: stopping.append(True))
    log.debug("The supervisor %s starts with release %s.", os.getpid(), _version.__version__, area="queue")
    connection = redisqueue.connect(args.url)
    templates = jobhost.TemplateSet(background=True)        # one set of warm templates for both hand-outs
    lights = lightjobs.LightJobs(connection, forker=templates)
    recorder = pressurelearn.Recorder(store.get_control_connection)
    controller = pressure.Controller(launcher=lambda: launches.launcher, recorder=recorder)      # OPS.231: the one memory controller; it looks first each turn, so both hand-outs ask it before they admit
    prober = dbsignal.Prober(store.get_control_connection).start()
    database = dbsignal.controller(prober, record=recorder.note_database)      # OPS.248: the same hold with the database's latency for its signal
    disk = diskgate.controller(connection, store.get_control_connection)      # OPS.288: the same hold with the free space of the database's, the run record's and the state folder's drives for its signal; it also holds the run
    hold = lambda: controller.holding() or database.holding() or disk.holding()      # noqa: E731 -- any says why nothing of the bulk or upkeep lanes is admitted
    launches = supervisor.Launches(connection, forker=templates, also_held=lights.holders, hold=hold)
    lights.also_held = launches.holders      # each hand-out is judged against the claims of the other (OPS.230)
    lights.hold = hold
    requests = controls.Controls(connection, launches=launches)     # before the launcher: a request to stop is seen before the next hand-out (OPS.234)
    duties = (supervisor.LostRuns(connection), supervisor.Reconciler(connection), supervisor.RunStarts(connection), supervisor.RunWatches(connection), controller, database, disk, requests, lights, launches)
    reason = supervisor.Supervisor(supervisor.SystemClock(), supervisor.RedisStore(connection), supervisor.ProcessTable(), duties=duties,
                                   stop=lambda: should_stop(stopping), idle_seconds=args.idle_seconds).run()
    prober.close()
    log.debug("The supervisor exits: %s.", reason, area="queue")
    lock.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
