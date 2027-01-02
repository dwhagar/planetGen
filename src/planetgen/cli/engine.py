# planetgen/cli/engine.py

"""
The job engine as a service (OPS.434): the supervisor, run for as long as the host is up.

Usage:
    python -m planetgen.cli.engine run [--url REDIS_URL]

`planetgen-engine.service` (`examples/systemd/`) runs this; on a developer machine run it in a terminal. It is the only way a supervisor starts: the web app and the command line never start one (they say
"the engine is not running" and leave their request on the ledger or the Redis list, to be served when it is back).

It never ends for lack of work and never for an error:

* An update that is running owns the checkout and the database, so the engine waits for it to end (it tells systemd it is ready and keeps pinging while it waits) and an engine that was running when an update
  began ends its turn and waits the same way. A supervisor the update's own command started (`inside_update`: `check-math`, `warm`) is let through, as it always was.
* Another engine on the host (a terminal beside the service) holds the host's lock; this one waits for it and takes over when it ends.
* MySQL and Redis that are down, still loading or refusing connections are waited out with a back-off in HMS (`planetgen.queue.waitfor`): before the loop starts, and in the loop (`Supervisor.run`).
* Under systemd it sends `READY=1` as soon as it is up (waiting for an update or the lock is a ready state), `WATCHDOG=1` after every duty that finished (a loop that hangs, not only one that crashes, is restarted by `WatchdogSec=`, so one duty may take under a minute) and
  `STATUS=` with the duties that are failing, which `systemctl status` shows.

It ends only on SIGTERM or SIGINT (a stop, which is a drain of what it started) and, to wait for an update, by returning to the wait above.
"""

import argparse
import os
import signal
import time

from planetgen import _version
from planetgen.admin import updateguard
from planetgen.db import store
from planetgen.queue import controls, dbsignal, diskgate, jobhost, lightjobs, pressure, pressurelearn, redisqueue, schedule, supervisor, waitfor
from planetgen.util import log, sdnotify

WAIT_SECONDS = 2.0
"""float: How often the engine looks again while it waits for an update or another engine."""


def say(text):
    """One line of the engine's own, through the logging layer (`log.normal`), which writes to the console and so to systemd's journal as well as the activity log."""
    log.normal(text)


def should_stop(stopping):
    """Whether the supervisor ends at its next turn (OPS.298): a signal asked it to, or an update runs that it is not part of. A supervisor the update's own command started (`check-math`, `warm`) belongs to the update and stays."""
    return bool(stopping) or (updateguard.is_updating() and not updateguard.inside_update())


class Watchdog:
    """What the engine tells systemd: ready once, a ping after every turn that completed, and its status line when that changes."""

    def __init__(self, notify=sdnotify.notify, clock=time.monotonic):
        self.notify = notify
        self.clock = clock
        self.ready = False
        self.status = None
        self.supervisor = None

    def ping(self, status=None):
        """Tells systemd the process is well: `READY=1` the first time, then `WATCHDOG=1`, and `STATUS=` when `status` (or the supervisor's failing duties) differs from the last."""
        states = ["WATCHDOG=1"]
        if not self.ready:
            states.insert(0, "READY=1")
            self.ready = True
        status = status if status is not None else self._status()
        if status != self.status:
            self.status = status
            states.append(f"STATUS={status}")
        self.notify(*states)

    def _status(self):
        loop = self.supervisor
        if loop is None:
            return "starting"
        failing = loop.failing_now()
        if failing:
            return f"turn {loop.turns}; failing: " + "; ".join(f"{item['duty']} ({item['cause']})"[:200] for item in failing)
        return "running"


def wait_to_start(stopping, watchdog, sleep=time.sleep):
    """
    Waits until the engine may start: no update runs that it is not part of, and the host's lock is free. Pings the watchdog while it waits.

    Returns:
        file or None: The open file that holds the host's lock, or `None` when it was asked to stop first.
    """
    said = None
    while not stopping:
        if updateguard.is_updating() and not updateguard.inside_update():
            why = "an update is running"
        else:
            lock = supervisor.take_lock()
            if lock is not None:
                return lock
            why = "another engine holds the host's lock"
        if why != said:
            said = why
            say(f"The engine is waiting: {why}.")
        watchdog.ping(f"waiting: {why}")
        sleep(WAIT_SECONDS)
    return None


def galaxy_databases():
    """The names of the galaxy databases on the server, which the calendar's upkeep runs for one by one."""
    return [entry["name"] for entry in store.list_databases(store.DEFAULT_MYSQL_CONFIG)]


def build(args, stopping, watchdog):
    """The supervisor with its duties, made once MySQL and Redis answer (waited for, never given up on); returns `(loop, parts)` where `parts` are what must be closed at the end."""
    stop = lambda: bool(stopping)  # noqa: E731
    connection = redisqueue.connect(args.url)

    def reachable():
        connection.ping()
        control = store.get_control_connection()
        control.close()

    waitfor.retrying(reachable, "reaching Redis and the control database", stop=stop, tick=watchdog.ping, also=waitfor.SETUP_ERRORS)
    templates = jobhost.TemplateSet(background=True)        # one set of warm templates for both hand-outs, built on first use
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
    calendar = schedule.Schedule(connection, store.get_control_connection, galaxy_databases)      # OPS.442: the orbits, tiles, smoke and warm-up timers
    duties = (supervisor.LostRuns(connection), supervisor.Reconciler(connection), supervisor.RunStarts(connection), supervisor.RunWatches(connection), controller, database, disk, requests, lights,
              *([calendar] if getattr(args, "calendar", False) else []), launches)
    loop = supervisor.Supervisor(supervisor.SystemClock(), supervisor.RedisStore(connection), supervisor.ProcessTable(), duties=duties,
                                 stop=lambda: should_stop(stopping), on_turn=watchdog.ping)
    watchdog.supervisor = loop
    return loop, (prober,)


def run(args):
    """Runs the engine until it is told to stop; returns 0. An update ends its turn and it waits for the update to end, then starts again; nothing else but a signal ends it."""
    log.set_component("engine")
    stopping = []
    for number in (signal.SIGTERM, signal.SIGINT):
        signal.signal(number, lambda *_: stopping.append(True))
    watchdog = Watchdog()
    watchdog.ping("starting")
    say(f"The engine {os.getpid()} starts with release {_version.__version__}.")
    while not stopping:
        lock = wait_to_start(stopping, watchdog)
        if lock is None:
            break
        try:
            try:
                loop, parts = build(args, stopping, watchdog)
            except waitfor.Stopped:
                break
            try:
                reason = loop.run()
            finally:
                for part in parts:
                    part.close()
            say(f"The engine's loop ended: {reason}.")
        finally:
            lock.close()
    watchdog.notify("STOPPING=1")
    return 0


def status(args):
    """`status`: says whether an engine is alive and exits 0 when it is, 1 when not (what `update.sh` asks before it starts the engine of its own warm-up, OPS.435)."""
    from planetgen.queue import redisqueue, supervisor
    try:
        alive = supervisor.is_alive(redisqueue.connect(args.url))
    except Exception as exc:  # noqa: BLE001 -- no answer is "not running"
        log.swallowed("cli/engine", "status", exc)
        alive = False
    say("the job engine is running" if alive else "the job engine is not running")
    return 0 if alive else 1


def soak(args):
    """`soak`: the engine soak (OPS.444, `queue/soak.py`): a private world, the same real jobs run twice (left alone and with faults fired), a written report. Exits 0 when everything matches and ended well."""
    import tempfile

    from planetgen.queue import soak as soak_run
    from planetgen.queue import soakworld
    soakworld.World.require()
    root = args.folder or tempfile.mkdtemp(prefix="planetgen-soak-")
    report = args.report or os.path.join(root, "report.txt")
    if args.matrix:
        return soak_run.matrix(root, args.seed, args.memory_mb, report)
    return soak_run.soak(root, args.seed, args.quick, args.memory_mb, report)


def main(argv=None):
    """The command's entry point: `run` runs the engine until stopped, `status` says whether one is running, `soak` tests it under semi-real conditions."""
    parser = argparse.ArgumentParser(prog="planetgen.cli.engine", description=__doc__.strip().splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    runner = sub.add_parser("run", help="run the job engine until stopped")
    runner.add_argument("--url", help="the Redis server (default: PLANETGEN_REDIS_URL, else config.json's redis.url)")
    runner.add_argument("--calendar", action="store_true", help="also run the nightly and monthly upkeep (orbits, map tiles, cache warm-up, smoke run) on the engine's own calendar; the service unit sets it")
    asker = sub.add_parser("status", help="say whether the job engine is running (exit 0 when it is)")
    asker.add_argument("--url", help="the Redis server (default: PLANETGEN_REDIS_URL, else config.json's redis.url)")
    tester = sub.add_parser("soak", help="test the engine under semi-real conditions, in a private world, and write a report")
    tester.add_argument("--quick", action="store_true", help="a run of minutes (for a pull request), not hours")
    tester.add_argument("--matrix", action="store_true", help="fire each fault once, alone, in a world of its own, and say for each whether the engine held")
    tester.add_argument("--seed", type=int, default=1, help="the seed of the job mix and the fault schedule (the same seed repeats them)")
    tester.add_argument("--memory-mb", type=float, default=None, help="the memory the engine's gate may use (default: the machine's own)")
    tester.add_argument("--folder", help="where the private world and its logs are kept (default: a new folder under the temporary folder)")
    tester.add_argument("--report", help="where the report is written (default: report.txt in the folder)")
    log.add_debug_arguments(parser)
    args = parser.parse_args(argv)
    if args.command == "status":
        return status(args)
    if args.command == "soak":
        return soak(args)
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
