# planetgen/queue/supervisor.py

"""
The supervisor (OPS.207, S1 of the job engine's stage 2): one process per host that, in the stages that follow, makes every decision about the queue
(`docs/design/operations/job-engine.md`, `/mnt/project-files/reports/job-engine-design-2026-11-13.md` section 3.2). Here it only lives: it takes the host's
lock, publishes that it is alive and since when, logs its turns, and exits after an idle spell. Nothing it does changes a run.

* One per host, by a kernel file lock (`flock`) on `supervisor.lock` in the state folder (`maintenance.state_dir`). The kernel frees the lock the moment
  the process ends, however it ends, so a dead supervisor never blocks the next.
* Started on demand and detached (`ensure_started`) by any submit (`workers.ensure_workers`), any status poll (the Queue page) and the maintenance
  warm-up's start; a sign of life in Redis (`alive_key`) says it need not be, and a short claim (`starting_key`) keeps a burst of callers from starting two.
* Its loop takes everything it touches as arguments (`Supervisor`: a clock, a store, a process table, the question "is there anything to watch?"), so the
  engine simulator (`/mnt/project-files/engine/stage0/enginesim.py`, OPS.212) can drive the real loop with a fake clock and fake store.
* A duty whose turn fails does not stop the others and is tried again at the next turn. It is said once with its cause, counted, and carried in the sign of life (`failing`) until a turn of it
  works (`Supervisor._failed`, OPS.357): a supervisor that takes its turns while one of its duties does nothing is alive and not well.
"""

import fcntl
import json
import os
import socket
import sys
import time

import redis

from planetgen.admin import maintenance
from planetgen.queue import lightjobs, planrows, redisqueue, runline, runrecord, warmsupersede
from planetgen.util import log, logrecord, process
from planetgen.util.format import format_duration_seconds

LOCK_NAME = "supervisor.lock"
"""str: The file in the state folder the supervisor holds a lock on while it lives."""

TURN_SECONDS = 2.0
"""float: How long the supervisor waits between its turns."""

BUSY_TURN_SECONDS = 1.0
"""float: The wait between turns while a run is live, so a dead or quiet unit is judged as often as the starter used to (OPS.208)."""

IDLE_SECONDS = 300.0
"""float: How long the supervisor goes on with nothing to watch before it exits; the next submit, poll or timer starts it again."""

ALIVE_SECONDS = 15
"""int: How long the sign of life lasts after a turn writes it: several turns, so one slow turn is not a death."""

RECENT_KEPT = 20
"""int: How many of its latest acts the supervisor keeps for the Queue page (OPS.214)."""

RECENT_SECONDS = 7 * 86400
"""int: How long the list of its latest acts is kept after the last one."""

LOG_EVERY_TURNS = 30
"""int: The turns between the supervisor's own lines in the log (a turn that changes nothing is not worth a line each)."""

FAILING_CAUSE_CHARS = 300
"""int: How much of the error of a duty's failed turn the supervisor keeps and shows (`Supervisor._failed`)."""


def lock_path():
    """The file the supervisor's lock is taken on."""
    return os.path.join(maintenance.state_dir(), LOCK_NAME)


def take_lock(path=None):
    """
    Takes the host's supervisor lock without waiting.

    Returns:
        file or None: The open file that holds the lock (keep it open for as long as the lock is wanted), or `None` when another process holds it.
    """
    path = path or lock_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    handle = open(path, "a+", encoding="ascii")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        handle.close()
        return None
    return handle


def alive_key():
    """The hash the supervisor publishes its sign of life in: `pid`, `since` (Unix seconds), `turn_at`, `turns`; it expires `ALIVE_SECONDS` after a turn."""
    return runrecord.supervisor_alive_key()


def recent_key():
    """The list of the supervisor's latest acts, newest first, each a JSON `{"at", "what", "reason"}` (OPS.214): what it did and why, in words."""
    return runrecord._k("supervisor", "recent")


def requests_key():
    """The list of the requests for the supervisor (OPS.234: pause, resume, Stop All, the end of a run's jobs), each a JSON line; `controls.Controls` takes them at each turn."""
    return runrecord._k("supervisor", "requests")


def pages_key():
    """The hash of the Generate page jobs that have not ended (OPS.244): job id -> the time it began. A supervisor with one on it has something to watch (`busy`), so it does not end while a step of a job runs."""
    return runrecord._k("supervisor", "pages")


def starting_key():
    """The string a caller sets to say it is starting the supervisor, so the callers that follow do not."""
    return runrecord.supervisor_starting_key()


FAILING_FIELD = "failing"
"""str: The field of the sign of life that lists the duties whose turns are failing (`RedisStore.fault`), absent while every duty works."""


class RedisStore:
    """What the supervisor reads and writes in Redis: its sign of life."""

    def __init__(self, connection):
        self.connection = connection

    def publish(self, pid, since, now, turns):
        """Writes the sign of life: who, since when, the time of this turn and the count of turns."""
        pipe = self.connection.pipeline()
        pipe.hset(alive_key(), mapping={"pid": pid, "since": since, "turn_at": now, "turns": turns})
        pipe.expire(alive_key(), ALIVE_SECONDS)
        pipe.execute()

    def publish_holders(self, held, now):
        """Writes the claims the duties hold, for the gate's line in the processes that follow a run (`memorygate.publish_engine`)."""
        from planetgen.queue import memorygate
        memorygate.publish_engine(self.connection, held, now)

    def retract(self):
        """Takes the sign of life down, as the supervisor does when it ends."""
        self.connection.delete(alive_key())

    def fault(self, failing):
        """Writes the duties whose turns are failing into the sign of life (OPS.357, `Supervisor.failing_now`), or takes the field away when none is: a supervisor that publishes its turns while one of
        its duties does nothing is alive and not well, and whoever reads the sign of life is told."""
        if failing:
            pipe = self.connection.pipeline()
            pipe.hset(alive_key(), FAILING_FIELD, json.dumps(failing))
            pipe.expire(alive_key(), ALIVE_SECONDS)         # never a sign of life with no end: a field written to a key that had just run out would otherwise keep every later supervisor from starting
            pipe.execute()
        else:
            self.connection.hdel(alive_key(), FAILING_FIELD)

    def note(self, now, what, reason=""):
        """Adds an act to the list the Queue page shows (OPS.214): what the supervisor did and why."""
        pipe = self.connection.pipeline()
        pipe.lpush(recent_key(), json.dumps({"at": now, "what": what, "reason": reason}))
        pipe.ltrim(recent_key(), 0, RECENT_KEPT - 1)
        pipe.expire(recent_key(), RECENT_SECONDS)
        pipe.execute()

    def busy(self):
        """Whether there is anything for a supervisor to watch: a live run, a run waiting for the machine, a Generate page job that has not ended."""
        return bool(self.connection.llen(requests_key())) or bool(self.connection.hlen(runline._starts_key())) or any(runrecord.active_run(self.connection, kind) for kind in (runrecord.GENERATION, runrecord.MAINTENANCE, runrecord.CHECK)) \
            or bool(self.connection.zcard(runline._line_key())) or bool(self.connection.hlen(pages_key())) or bool(self.connection.zcard(lightjobs.pending_key())) or bool(self.connection.scard(lightjobs.running_key()))


class SystemClock:
    """The wall clock; the simulator gives a fake with the same two calls."""

    def now(self):
        """The time now, Unix seconds."""
        return time.time()

    def sleep(self, seconds):
        """Waits `seconds`."""
        time.sleep(seconds)


class ProcessTable:
    """The host's processes as the supervisor asks about them; the simulator gives a fake."""

    def alive(self, pid):
        """Whether process `pid` exists."""
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
        return True


RUN_KINDS = (runrecord.GENERATION, runrecord.MAINTENANCE, runrecord.CHECK)
"""tuple: The kinds of run that can be live; each holds its own active key (`runrecord.active_run`)."""


def running_stage(conn, run_id):
    """
    The stage of the run whose units are being worked now (its plan is stored and not every unit is done), or `None`: no stage is in flight (the run is between stages, or its next stage has not
    been cut yet). At most one stage of a run is in flight.
    """
    count = len(json.loads(runrecord._s(conn.hget(runrecord.run_key(run_id), "stages")) or "[]"))
    for index in range(count):
        plan = planrows.read_plan(conn, run_id, index)
        if plan is None:
            return None
        if plan["units"] and conn.scard(runrecord.done_key(run_id, index)) < plan["units"]:
            return index
    return None


def live_runs(connection):
    """The ids of the runs that are live now, one at most for each kind."""
    found = []
    for kind in RUN_KINDS:
        run_id = runrecord.active_run(connection, kind)
        if run_id and runrecord._s(connection.hget(runrecord.run_key(run_id), "state")) in runrecord.LIVE_STATES:
            found.append(run_id)
    return found


class RunWatches:
    """
    OPS.208: the watch of every live run's units, which was the starter's (`unitwatch.UnitWatch`, `unitstuck.Stuck`, OPS.138 and OPS.140) and is the supervisor's now. At each `turn` it finds
    the stage in flight of each live run, judges the beat of its running units (a change of state logged once, the dead and the quiet acted on after two checks), and drops the watch of a
    stage that ended or of a run that is over. A run whose starting process is gone is watched all the same (W2 of the audit).

    Args:
        connection (redis.Redis): The server the runs are on.
        make (callable, optional): `make(connection, run_id, stage, kind)` builds the watch of one stage (`unitwatch.UnitWatch` with the run's gap history and rates where left out); the
            simulator passes its own.
    """

    def __init__(self, connection, make=None):
        """`watches` holds the watch of each stage in flight, by `(run_id, stage)`."""
        self.connection = connection
        self.make = make or self._unit_watch
        self.watches = {}

    @staticmethod
    def _unit_watch(connection, run_id, stage, kind):
        """The watch of one stage as the supervisor makes it: a `unitwatch.UnitWatch` given the run's history of gaps (`commandgaps.history_of`) and the rates of its units (`unitrates.rate_of`)."""
        from planetgen.queue import commandgaps, unitrates, unitwatch
        return unitwatch.UnitWatch(connection, run_id, stage, kind, history_of=commandgaps.history_of(connection, run_id), rate_of=unitrates.rate_of(connection, run_id))

    def _kind_of(self, run_id, stage):
        """The command of the stage, from the steps the run recorded."""
        key = json.loads(runrecord._s(self.connection.hget(runrecord.run_key(run_id), "stages")))[stage]["key"]
        return next(item["kind"] for item in runrecord.read_steps(self.connection, run_id) if item["key"] == key)

    def live_runs(self):
        """The ids of the runs that are live now, one at most for each kind."""
        return live_runs(self.connection)

    def turn(self):
        """
        Judges the units of every stage in flight, once.

        Returns:
            list: The `(run_id, stage)` of each stage watched this turn.
        """
        wanted = {}
        for run_id in self.live_runs():
            stage = running_stage(self.connection, run_id)
            if stage is not None:
                wanted[(run_id, stage)] = None
        for key in [key for key in self.watches if key not in wanted]:
            self._drop(key)
        for key in wanted:
            try:
                if key not in self.watches:
                    self.watches[key] = self.make(self.connection, key[0], key[1], self._kind_of(*key))
                self.watches[key].check()
            except Exception as exc:  # noqa: BLE001 -- one run's watch failing must not stop the watch of the others, or the supervisor
                log.swallowed("queue/supervisor", "RunWatches.turn", exc)
        return sorted(wanted)

    def _drop(self, key):
        """Forgets the watch of the stage `key` and has it take down the verdicts it published (`clear`); a failure there is passed over, the verdicts being for the page."""
        watch = self.watches.pop(key)
        try:
            watch.clear()
        except Exception as exc:  # noqa: BLE001 -- the verdicts are for the page
            log.swallowed("queue/supervisor", "RunWatches._drop", exc)

    def clear(self):
        """Drops every watch (the supervisor ends)."""
        for key in list(self.watches):
            self._drop(key)


SUPERVISED_SECONDS = 15
"""int: How long a run counts as watched by the supervisor after a turn that saw it (`runrecord.supervised_key`): several turns, so one slow turn is not a death."""

LOST_RUNS_SECONDS = 30.0
"""float: How often the supervisor looks for runs Redis lost (`LostRuns`), the first time at once."""

REPAIR_GRACE_SECONDS = 30.0
"""float: How long a stage may stand finished without its end having queued the next opening before the supervisor ends it (OPS.186): the unit that ends a stage is normally at it at once, and
a conclusion can take a while, so a lease (`runrecord.ending_key`) still held by a process that may be running is waited for however long it is (`runrecord.ending_held`)."""


class Reconciler:
    """
    OPS.210: each turn, and first thing when the supervisor starts, compares what the run records say with what is so and corrects it, and says so in the supervisor's acts (OPS.214).

    * Every live run is marked as watched (`runrecord.supervised_key`), so a new run does not take over a run whose starting process is gone (`runrecord.holder_is_dead`): the run
      goes on without it, its stages advancing from the units, and ends by itself; one that only its starter uses (`starter_only`) is ended instead (TEST.930, `_end_a_starters_run`).
    * A stage that finished (its last unit counted it) and whose end never queued the next opening (that unit's process was killed, or Redis failed it), found after `REPAIR_GRACE_SECONDS`, is ended
      by `units.repair_unended_stages` (OPS.186): the conclusion not yet done is done, the opening not yet queued is queued, each once.

    Args:
        connection (redis.Redis): The server the runs are on.
        clock (callable, optional): `clock() -> Unix seconds`; the wall clock where left out.
        repair (callable, optional): `repair(connection, run_id) -> [stages]`; `units.repair_unended_stages` where left out. The simulator passes its own.
    """

    def __init__(self, connection, clock=time.time, repair=None):
        """Keeps the three arguments of the class; `supervisor` is set by `attach`."""
        self.connection = connection
        self.clock = clock
        self.repair = repair
        self.supervisor = None

    def attach(self, supervisor):
        """The supervisor that runs this duty, so what it corrects goes into the supervisor's acts."""
        self.supervisor = supervisor

    def _act(self, what, reason):
        """Says `what` this duty did and why in the supervisor's acts; nothing for a duty no supervisor took (a test)."""
        if self.supervisor is not None:
            self.supervisor.act(what, reason)

    def _note_a_starter_that_stopped(self, run_id):
        """The first time a live run is found with its starter's sign of life gone, says so once, in the run's own log and in the supervisor's acts (OPS.253): the process that started the run
        is not following it any more, and the supervisor carries it on."""
        if self.connection.exists(runrecord.alive_key(run_id)):
            return
        now = self.clock()
        if not self.connection.set(runrecord.starter_gone_key(run_id), now, nx=True, ex=runrecord.KEEP_SECONDS):
            return
        line = f"the run's starter stopped by {logrecord.local_text(now)}; the supervisor carries the run on"
        runrecord.log(self.connection, run_id, line[0].upper() + line[1:] + ".", level="warning", kind="run.starter_stopped", now=now)
        self._act(f"carries run {run_id} on", line)

    def _end_a_starters_run(self, run_id):
        """
        TEST.930: a run only its starter uses (`start_run(starter_only=True)`: a command that prints a system to its output) is ended when the starter is gone, found at once when it ran on this host
        (its process id is not running) and else when its sign of life has run out: nothing would read what it makes, and it would hold the machine for the minutes it takes. Says so in the run's own log and
        in the supervisor's acts.

        Returns:
            bool: Whether the run was one of these and was ended.
        """
        if runrecord._s(self.connection.hget(runrecord.run_key(run_id), "starter_only")) != "1" or not runrecord.starter_is_gone(self.connection, run_id):
            return False
        from planetgen.queue import runcontrol
        line = "the run's starter stopped and nothing else uses what the run makes; the supervisor ends the run"
        runrecord.log(self.connection, run_id, line[0].upper() + line[1:] + ".", level="warning", kind="run.starter_stopped", now=self.clock())
        runcontrol.cancel_run(self.connection, run_id, who="the supervisor", now=self.clock())
        self._act(f"ended run {run_id}", line)
        return True

    def turn(self):
        """
        Marks the live runs watched and ends the stages that stand finished without their end.

        Returns:
            list: The `(run_id, stage)` of each stage it ended.
        """
        from planetgen.queue import units
        repair = self.repair or units.repair_unended_stages
        repaired = []
        for run_id in live_runs(self.connection):
            if self._end_a_starters_run(run_id):
                continue
            self._note_a_starter_that_stopped(run_id)
            self.connection.set(runrecord.supervised_key(run_id), "1", ex=SUPERVISED_SECONDS)
            for stage in units.unended_stages(self.connection, run_id):
                finished = runrecord._s(self.connection.hget(runrecord.stage_key(run_id, stage), "ended"))
                if finished and self.clock() - float(finished) < REPAIR_GRACE_SECONDS:
                    continue
                if runrecord.ending_held(self.connection, run_id, stage):
                    continue            # a process is ending it now (the lease of one that was killed at it does not count: the repair takes it over, OPS.336)
                try:
                    done = repair(self.connection, run_id)
                except Exception as exc:  # noqa: BLE001 -- a stage that could not be ended now is ended at the next turn, or fails the run through the unit's own failure
                    log.swallowed("queue/supervisor", "Reconciler.turn", exc)
                    continue
                repaired.extend((run_id, index) for index in done)
                if done:
                    self._act(f"ended stage {stage + 1} of run {run_id}", "it had finished and its end had not queued the next stage")
        return repaired

    def clear(self):
        """Nothing to drop."""


class LostRuns:
    """
    OPS.284: the runs Redis lost. A restart of the machine or of Redis takes the runs' records with it; the control database keeps a copy of each run that has rows in the ledger (`runstore`). Each `turn`,
    at most every `LOST_RUNS_SECONDS`, this puts back into Redis the runs whose record is gone and ends the ones that were live (failed, killed, their ledger rows ended), so a run does not stay `running` in the
    ledger with nothing to carry it on, and `finish-run` and the pages find it.

    Args:
        connection (redis.Redis): The server the runs are on.
        clock (callable, optional): `clock() -> Unix seconds`; the wall clock where left out.
        settle (callable, optional): `settle(connection) -> [run ids]`; `runstore.settle_lost` where left out. The simulator passes its own.
    """

    def __init__(self, connection, clock=time.time, settle=None):
        """`at` is the clock time of the last look, `None` before the first (which is made at once); `supervisor` is set by `attach`."""
        self.connection, self.clock, self.settle = connection, clock, settle
        self.supervisor = None
        self.at = None

    def attach(self, supervisor):
        """The supervisor that runs this duty, so what it settles goes into the supervisor's acts."""
        self.supervisor = supervisor

    def turn(self):
        """Returns the ids of the runs it ended."""
        now = self.clock()
        if self.at is not None and now - self.at < LOST_RUNS_SECONDS:
            return []
        self.at = now
        from planetgen.queue import runstore
        try:
            ended = (self.settle or runstore.settle_lost)(self.connection)
        except Exception as exc:  # noqa: BLE001 -- a control database that cannot be read now is read at the next turn
            log.swallowed("queue/supervisor", "LostRuns.turn", exc)
            return []
        if ended and self.supervisor is not None:
            self.supervisor.act(f"ended {len(ended)} run(s) that could not go on", ", ".join(ended) + " (lost with Redis, or nothing able to run: the run record says which)")
        return ended

    def clear(self):
        """Nothing to drop."""


WARM_UP_LOOK_SECONDS = 2.0
"""float: How often `RunStarts` looks for a cache warm-up to cancel while a generation run is live or asking (the look reads the run records)."""


class RunStarts:
    """
    OPS.211: the starting of runs, which each process that wanted one did for itself and is the supervisor's alone now. A process that wants a run leaves its ask (`runline.start_when_free`: a
    place in the waiting line for a run that waits, a request of its own for one that does not) and follows the run the supervisor started for it. Each turn this answers the asks that do not wait
    (a run that finds the machine taken is refused, with the run that holds it named) and starts the first run of the line when the machine is free; a run that finds it taken stays in the line.

    Args:
        connection (redis.Redis): The server the asks are on.
        start (callable, optional): `start(connection, **arguments)`; `runrecord.start_run` where left out. The simulator passes its own.
    """

    def __init__(self, connection, start=None):
        """Keeps the two arguments of the class; `supervisor` is set by `attach`."""
        self.connection = connection
        self.start = start
        self.supervisor = None
        self.looked_for_warm_ups = 0.0

    def attach(self, supervisor):
        """Takes the supervisor that runs this duty, so each run it starts goes into the supervisor's acts."""
        self.supervisor = supervisor

    def _act(self, what, reason):
        """Says `what` this duty did and why in the supervisor's acts; nothing for a duty no supervisor took (a test)."""
        if self.supervisor is not None:
            self.supervisor.act(what, reason)

    def _begin(self, ticket, spec):
        """
        Starts the run an ask describes and returns its id; raises `runrecord.Busy` when the machine is taken. The id is chosen and written down before the start, and a start that is carried out
        again (the supervisor was killed in it, Redis failed it) uses the same id and finds the run if it was made, so an ask never starts two runs.
        """
        run_id = runline.starting(self.connection, ticket)
        if run_id is None:
            run_id = runrecord.new_run_id(time.time())
            runline.decide(self.connection, ticket, starting=run_id)
        if self.connection.exists(runrecord.run_key(run_id)):
            return run_id
        arguments = dict(spec)
        arguments["stages"] = [runrecord.Stage(**stage) for stage in arguments["stages"]]
        arguments["run_id"] = run_id
        run_id = (self.start or runrecord.start_run)(self.connection, **arguments)
        self.connection.set(runrecord.supervised_key(run_id), "1", ex=SUPERVISED_SECONDS)       # watched from its first moment, whatever the next turn of the reconciler does
        return run_id

    def _supersede_warm_ups(self):
        """A generation run that is live or asks for the machine cancels every cache warm-up (`warmsupersede`); a failure to do it is said and the turn goes on."""
        if time.monotonic() - self.looked_for_warm_ups < WARM_UP_LOOK_SECONDS:
            return
        self.looked_for_warm_ups = time.monotonic()
        try:
            for run_id, left in warmsupersede.supersede(self.connection):
                self._act("canceled a cache warm-up", f"{run_id}, {left:,} unit{'' if left == 1 else 's'} left: a generation run has priority over every warm-up")
        except redis.exceptions.RedisError:
            raise
        except Exception as exc:  # noqa: BLE001 -- the generation run must still start
            log.swallowed("queue/supervisor", "RunStarts._supersede_warm_ups", exc)

    def turn(self):
        """
        Answers every ask that does not wait and starts the first waiting run if the machine is free. A Redis error ends the turn and the next one carries on: what was not answered is
        still on Redis.

        Returns:
            int: How many runs it started.
        """
        started = 0
        self._supersede_warm_ups()
        for ticket, spec in runline.direct_starts(self.connection).items():
            if runline.verdict(self.connection, ticket) is None:
                try:
                    run_id = self._begin(ticket, spec)
                except runrecord.Busy as busy:
                    runline.decide(self.connection, ticket, busy=str(busy))
                except redis.exceptions.RedisError:
                    raise
                except Exception as exc:  # noqa: BLE001 -- the ask is answered with the failure, and the others are still answered
                    log.swallowed("queue/supervisor", "RunStarts.turn", exc)
                    runline.decide(self.connection, ticket, failed=f"the run could not be started: {exc}")
                else:
                    runline.decide(self.connection, ticket, run_id=run_id)
                    self._act("started a run", f"{spec.get('title') or 'a run'} ({run_id}), asked for without waiting")
                    started += 1
            runline.end_direct(self.connection, ticket)
        waiting = runline.waiting_start(self.connection)
        if waiting is not None:        # the supervisor of the host is the only one that starts a run, so the ask is not claimed
            ticket, spec = waiting
            if runline.verdict(self.connection, ticket) is not None:
                runline.leave(self.connection, ticket)          # answered, and the supervisor was killed before it left the line
                return started
            try:
                run_id = self._begin(ticket, spec)
            except runrecord.Busy:
                pass        # it keeps its place; the machine is taken
            except redis.exceptions.RedisError:
                raise
            except Exception as exc:  # noqa: BLE001 -- the run that asked is told, and the line goes on
                log.swallowed("queue/supervisor", "RunStarts.turn", exc)
                runline.decide(self.connection, ticket, failed=f"the run could not be started: {exc}")
                runline.leave(self.connection, ticket)
            else:
                runline.decide(self.connection, ticket, run_id=run_id)
                runline.leave(self.connection, ticket)
                self._act("started a run", f"{spec.get('title') or 'a run'} ({run_id}), first in the line and the machine free")
                started += 1
        return started

    def clear(self):
        """Nothing to drop: an ask not answered stays on Redis for the next supervisor."""


class Launches:
    """
    OPS.228: the hand-out of the units of runs whose stages are cut for forked jobs (`wrapper.forked`). Each turn it asks the launcher (`launcher.Launcher`) to settle what ended and hand out
    what is ready; no template is started until a job needs one. The launcher, its control connection and its templates are made on the first turn that needs them and let go with the
    supervisor (`clear`: every job's pipe closes, so each finishes and exits at its next safe point).

    **A control connection that is lost is replaced** (OPS.357). The launcher keeps one connection to the control database for the supervisor's life, and a connection of the store does not open
    again by itself. After a restart of MySQL, or a connection the server dropped, every turn of the launcher raised, the supervisor went on past it (`Supervisor.turn`) and kept its sign of life
    up: no job was handed out or settled again, the run stayed live, so the supervisor stayed busy and nothing took its place. A turn that fails with a lost connection (`store.is_lost_connection`)
    now gives the launcher a new one (`_reconnect`) and fails still, for the supervisor to say; the launcher and the job processes it started are kept, the ends it had not written are settled at its
    next turn (`Launcher.unsettled`), and a row it had marked and not forked is found by `Launcher.recover`, which looks at once.

    Args:
        connection (redis.Redis): The server the run records are on (what each kind has used lately, for the dispatch rule).
        make (callable, optional): `make()` returns the launcher; the simulator and the tests pass their own.
        connect (callable, optional): `connect()` opens a connection to the control database: the launcher's own, and the one that takes its place; `store.get_control_connection` where left out.
    """

    label = "the hand-out of jobs"
    """str: What the supervisor calls this duty when it says its turn failed (`Supervisor.turn`)."""

    def __init__(self, connection, make=None, forker=None, also_held=None, hold=None, connect=None):
        self.connection, self.make = connection, make
        self.hold = hold                # the memory controller's `holding` (OPS.231), which the launcher asks before it admits
        self.forker = forker            # the supervisor's templates, shared with the light jobs (`lightjobs.LightJobs`); the launcher's own where left out
        self.also_held = also_held
        self.connect = connect
        self.launcher = None
        self.supervisor = None

    def attach(self, supervisor):
        """The supervisor that runs this duty, so a connection it replaces goes into the supervisor's acts."""
        self.supervisor = supervisor

    def holders(self):
        """The claims of the jobs this duty holds, for the light jobs' dispatch (OPS.230)."""
        return self.launcher.holders() if self.launcher is not None else []

    def _connect(self):
        from planetgen.db import store
        return (self.connect or store.get_control_connection)()

    def _made(self):
        from planetgen.queue import jobhost, launcher, scheduler
        return launcher.Launcher(self._connect(), self.forker or jobhost.TemplateSet(background=True), used=lambda: scheduler.usage(self.connection), redis=self.connection,
                                 also_held=self.also_held, hold=self.hold)

    def turn(self):
        """Returns how many jobs it started. A turn that failed because a connection to the database is gone looks at the launcher's own and replaces it if it is the one (`_reconnect`, OPS.357); the
        failure is raised all the same, and the next turn works on the new connection."""
        from planetgen.db import store
        if self.launcher is None:
            self.launcher = (self.make or self._made)()
        try:
            if self._paused():
                self.launcher.ended()           # a pause lets the jobs that run finish their piece and settles their ends, and forks nothing new (OPS.234)
                self.launcher.recover()
                return 0
            return len(self.launcher.turn())
        except Exception as exc:
            if store.is_lost_connection(exc):
                self._reconnect(exc)
            raise

    def _reconnect(self, cause):
        """
        Gives the launcher a new connection to the control database if its own is gone (OPS.357; see the class). A lost connection that was not the launcher's (its own still answers) changes
        nothing, and neither does a database that is still away: the next turn fails the same way and asks again. The launcher, with the jobs it started and the ends it has not settled, is kept;
        what the lost connection had not committed the server rolled back, so the launcher's look for rows with no process (`Launcher.recover`) is due at once.

        Returns:
            bool: Whether the launcher has a new connection.
        """
        from planetgen.db import store
        old = self.launcher.control
        try:
            old.execute("SELECT 1").fetchone()
            return False                    # it answers: the connection that was lost was another one, and its user's to replace
        except Exception as exc:  # noqa: BLE001 -- anything but a lost connection is a connection that answers, with an error of its own
            if not store.is_lost_connection(exc):
                log.swallowed("queue/supervisor", "Launches._reconnect", exc)
                return False
        try:
            made = self._connect()
        except Exception as exc:  # noqa: BLE001 -- the database is still away: the launcher keeps what it has, and the next failed turn asks again
            log.swallowed("queue/supervisor", "Launches._reconnect", exc)
            return False
        self.launcher.control = made
        self.launcher.recovered_at = None
        try:
            old.close()
        except Exception as exc:  # noqa: BLE001 -- a connection that is gone has nothing to close
            log.swallowed("queue/supervisor", "Launches._reconnect", exc)
        if self.supervisor is not None:
            self.supervisor.act("gave the launcher a new connection to the control database", f"its own was lost ({type(cause).__name__}: {cause})")
        return True

    def _paused(self):
        """Whether the queues are paused by hand (`pause`)."""
        from planetgen.queue import pause
        return pause.is_paused(self.connection)

    def clear(self):
        if self.launcher is not None:
            self.launcher.stop()
            self.launcher = None


class Supervisor:
    """
    The supervisor's loop with its dependencies passed in (OPS.207): `clock` (`now()`, `sleep(seconds)`), `store` (`publish(pid, since, now, turns)`,
    `retract()`, `busy()`), `table` (`alive(pid)`), the process id it publishes, and `stop`, a callable that says the process was asked to end.
    `lines` is called with each line the supervisor logs, in place of the log, for a test.
    """

    def __init__(self, clock, store, table, pid=None, stop=lambda: False, idle_seconds=IDLE_SECONDS, turn_seconds=TURN_SECONDS, lines=None, duties=()):
        """
        `idle_seconds` is how long it goes on with nothing to watch and `turn_seconds` the wait between two turns that find nothing; `duties` are run in the order given, and each that has an `attach` is
        given this supervisor. `since` is when the first turn began, `turns` their count and `idle_since` when it last began to find nothing to watch.
        """
        self.clock = clock
        self.store = store
        self.table = table
        self.pid = os.getpid() if pid is None else pid
        self.stop = stop
        self.idle_seconds = idle_seconds
        self.turn_seconds = turn_seconds
        self.lines = lines
        self.duties = tuple(duties)      # what it does each turn (OPS.208 to OPS.210): objects with `turn()`, `clear()` and, if they say what they did, `attach(supervisor)`
        for duty in self.duties:
            attach = getattr(duty, "attach", None)
            if attach is not None:
                attach(self)
        self.since = None
        self.turns = 0
        self.idle_since = None
        self.failing = {}               # place in `duties` -> what is known of a duty whose last turn failed (`_failed`, OPS.357)
        self._faulted = False           # whether the store's sign of life says a duty is failing (`RedisStore.fault`)

    def say(self, text):
        """One line of the supervisor's own: to `lines` where a test gave it, else to the log at debug level (area `queue`)."""
        if self.lines is not None:
            self.lines(text)
        else:
            log.debug(text, area="queue")

    def act(self, what, reason=""):
        """Says what the supervisor did and why: in the log and, where the store keeps them, in the list the Queue page shows (OPS.214). The duties call it for each thing they do (the supervisor they were given by `attach`)."""
        self.say(f"The supervisor {self.pid}: {what}" + (f" ({reason})" if reason else "") + ".")
        note = getattr(self.store, "note", None)
        if note is not None:
            note(self.clock.now(), what, reason)

    def turn(self):
        """One turn: publishes the sign of life, then notes whether there is anything to watch. Nothing else yet (OPS.208 and the items after it add the watch).

        Returns:
            bool: Whether there is anything to watch.
        """
        now = self.clock.now()
        if self.since is None:
            self.since = now
            self.act("started", "something asked for one")
        self.turns += 1
        self.store.publish(self.pid, self.since, now, self.turns)
        busy = bool(self.store.busy())
        for place, duty in enumerate(self.duties):
            try:
                duty.turn()
            except Exception as exc:  # noqa: BLE001 -- a turn that failed is the next turn's to do again, and one duty failing leaves the others
                self._failed(place, duty, exc, now)
                log.swallowed("queue/supervisor", "Supervisor.turn", exc)
            else:
                self._worked(place, now)
        self._publish_holders(now)
        failing = self.failing_now()
        fault = getattr(self.store, "fault", None)          # a store that keeps no faults (the simulator's) is not asked
        if fault is not None and (failing or self._faulted):
            fault(failing)              # at every turn while a duty is failing (a turn longer than the sign of life lasts leaves a new one with no such field), and once when none is any more
            self._faulted = bool(failing)
        if self.turns == 1 or self.turns % LOG_EVERY_TURNS == 0:
            unwell = "".join(f"; {item['duty']} has failed for {item['turns']} turn(s): {item['cause']}" for item in failing)
            self.say(f"The supervisor {self.pid}, turn {self.turns}: {'something to watch' if busy else 'nothing to watch'}{unwell}.")
        return busy

    def _publish_holders(self, now):
        """Publishes what the duties hold (`holders()` of each that has one) so that a log line in another process says who holds the memory and the cores; a store that cannot is skipped, and a failure is not a failed turn."""
        publish = getattr(self.store, "publish_holders", None)
        if publish is None:
            return
        try:
            held = [holder for duty in self.duties for holder in (getattr(duty, "holders", None) or (lambda: []))()]
            publish(held, now)
        except Exception as exc:  # noqa: BLE001 -- an addition to a line that is said anyway
            log.swallowed("queue/supervisor", "Supervisor._publish_holders", exc)

    def _failed(self, place, duty, exc, now):
        """
        Notes that the turn of `duty` failed (OPS.357). The supervisor goes on past it, as it always did: the next turn does it again, and the other duties are not held up. But it used to go on in
        silence (one debug line a turn) with its sign of life up, which is how a launcher that had lost its connection handed out nothing for the rest of a supervisor's life and nobody was told. Now
        the first failed turn of a duty is said once with its cause, as an act the Queue page shows and as a warning in the log; a failure of another kind is said again; every failed turn is
        counted; and the duty stays in `failing` (and so in the sign of life, `RedisStore.fault`) until a turn of it works.
        """
        label = getattr(duty, "label", None) or f"the duty {type(duty).__name__}"
        kind, cause = type(exc).__name__, f"{type(exc).__name__}: {exc}"[:FAILING_CAUSE_CHARS]
        was = self.failing.get(place)
        if was is None or was["kind"] != kind:
            self.act(f"{label} failed", cause)
            log.warning(f"The supervisor {self.pid}: {label} failed, and is tried again at every turn: {cause}")
        self.failing[place] = {"duty": label, "kind": kind, "cause": cause, "since": was["since"] if was else now, "turns": (was["turns"] if was else 0) + 1}

    def _worked(self, place, now):
        """Notes that the turn of the duty at `place` worked: one that had been failing is said to work again, with how long it did not."""
        was = self.failing.pop(place, None)
        if was is not None:
            self.act(f"{was['duty']} works again", f"after {was['turns']} failed turn(s) in {format_duration_seconds(max(now - was['since'], 0.0))}")

    def failing_now(self):
        """The duties whose last turn failed, in the order they run: each `duty` (what the supervisor calls it), `cause` (the error of its last failed turn), `since` (Unix seconds of the first failed
        turn of this spell) and `turns` (how many have failed in a row). Empty when every duty works."""
        return [{"duty": item["duty"], "cause": item["cause"], "since": item["since"], "turns": item["turns"]} for _place, item in sorted(self.failing.items())]

    def run(self, max_turns=None):
        """
        Runs turns until it is asked to stop, has been idle for `idle_seconds`, or has run `max_turns`.

        Returns:
            str: Why it ended: `stopped`, `idle` or `turns`.
        """
        while True:
            busy = self.turn()
            now = self.clock.now()
            if busy:
                self.idle_since = None
            elif self.idle_since is None:
                self.idle_since = now
            if self.stop():
                reason = "stopped"
            elif self.idle_since is not None and now - self.idle_since >= self.idle_seconds:
                reason = "idle"
            elif max_turns is not None and self.turns >= max_turns:
                reason = "turns"
            else:
                self.clock.sleep(BUSY_TURN_SECONDS if busy else self.turn_seconds)
                continue
            for duty in self.duties:
                duty.clear()
            self.store.retract()
            self.act("ended", {"stopped": "it was asked to stop", "idle": f"nothing to watch for {format_duration_seconds(self.idle_seconds)}",
                               "turns": "the turn limit"}[reason] + f", after {self.turns} turn(s)")
            return reason


def overview(connection):
    """
    What the Queue page and `GET /api/admin/work/supervisor` show of the supervisor (OPS.214): `alive`, and while it is, its `pid`, `since` and `turn_at` (Unix seconds) and `turns`; and
    `recent`, its latest acts newest first, each `at`, `what`, `reason`.
    While a duty's turns are failing (OPS.357) it also has `failing`: each `duty`, `cause`, `since` (Unix seconds) and `turns` (`Supervisor.failing_now`); the key is absent while every duty works.
    """
    fields = {runrecord._s(k): runrecord._s(v) for k, v in connection.hgetall(alive_key()).items()}
    recent = []
    for raw in connection.lrange(recent_key(), 0, RECENT_KEPT - 1):
        try:
            recent.append(json.loads(runrecord._s(raw)))
        except ValueError:
            continue
    body = {"alive": bool(fields), "recent": recent}
    if fields:
        body.update(pid=int(fields["pid"]), since=float(fields["since"]), turn_at=float(fields["turn_at"]), turns=int(fields["turns"]))
        try:
            failing = json.loads(fields.get(FAILING_FIELD) or "[]")
        except ValueError:
            failing = []
        failing = [item for item in failing if isinstance(item, dict)] if isinstance(failing, list) else []      # written by `RedisStore.fault` alone; anything else in the field is no fault to show
        if failing:
            body["failing"] = failing
    return body


def is_alive(connection):
    """Whether a supervisor's sign of life is up."""
    return bool(connection.exists(alive_key()))


def supervisor_argv(url=None, python=None):
    """The command line that starts a supervisor."""
    return [python or sys.executable, "-m", "planetgen.cli.supervisor", *(["--url", url] if url else [])]


def _spawn(argv, on_exit=None):
    """Starts the supervisor process, detached, in the repository's folder (the test suite replaces this: a test never starts a process of the engine)."""
    from planetgen.queue import workers
    redisqueue.start_detached(argv, workers.REPO_DIR, on_exit=on_exit)


FOREIGN_CLAIM_SECONDS = 900
"""int: How long a claim to be starting the supervisor, made by a caller on another host, is believed (OPS.319). Nothing here can tell whether that caller still runs, and one that started a supervisor has
it say so in seconds (the sign of life), so a claim that old is a caller that died. Stand-in: a design edge, long enough for the slowest start."""


def _claim_token():
    """
    What a caller writes to say it is starting the supervisor (OPS.319): `host:pid:identity:since`, its host, its process id, what tells it from a later process given the same id
    (`process.start_identity`) and the Unix second it wrote it, so a claim whose caller is gone, or whose id another process now has, or that a caller on another host left, can be told from a live one.
    """
    return f"{socket.gethostname()}:{os.getpid()}:{process.start_identity(os.getpid())}:{int(time.time())}"


def _claim_is_stale(connection, now=None):
    """
    Whether the claim to be starting the supervisor is one nobody can still be keeping (OPS.251: no time limit decides it for a caller on this host): its caller ran on this host and that process is gone or is
    another process now (a reused id, `process.same_process`); or it was made by a caller on another host more than `FOREIGN_CLAIM_SECONDS` ago (the one time limit, for the one caller that cannot be asked); or it is
    not a claim of this form at all.
    """
    held = connection.get(starting_key())
    held = held.decode() if isinstance(held, bytes) else held
    if held is None:
        return True
    parts = held.rsplit(":", 3)
    if len(parts) != 4 or not parts[1].isdigit() or not parts[3].isdigit():
        return True
    host, pid, identity, since = parts
    if host == socket.gethostname():
        return not process.same_process(int(pid), identity)
    return (time.time() if now is None else now) - int(since) > FOREIGN_CLAIM_SECONDS


def _release_claim(connection, token):
    """Ends the claim `token` made, when it is still the one held (the supervisor process it was made for has ended)."""
    if connection.get(starting_key()) in (token, token.encode()):
        connection.delete(starting_key())


_last_failure = None
"""str | None: Why the last `ensure_started` could not start a supervisor (OPS.293), `None` after one that did or found one alive."""


def last_failure():
    """Why the last attempt to start a supervisor failed in this process, or `None`."""
    return _last_failure


def ensure_started(connection=None, url=None, start=None):
    """
    Starts a supervisor, detached, unless one is alive or another caller is starting one now. Cheap for the caller that finds one alive (one Redis
    read), so a submit, a status poll and a timer each call it. Never raises: a supervisor that could not be started is the next call's to start.

    The claim to be starting one has no time limit (OPS.251): it ends when the process it was made for ends (the notice `redisqueue.start_detached` gives), and a claim whose
    caller is gone is found stale at once.

    Args:
        start (callable, optional): What starts the process, given the command line; default `_spawn` in the repository's folder.

    Returns:
        bool: Whether this call started one.
    """
    global _last_failure
    try:
        connection = connection or redisqueue.connect(url)
        if is_alive(connection):
            _last_failure = None
            return False
        token = _claim_token()
        if not connection.set(starting_key(), token, nx=True):
            if not _claim_is_stale(connection):
                return False
            connection.delete(starting_key())
            if not connection.set(starting_key(), token, nx=True):
                return False
        argv = supervisor_argv(url)
        try:
            if start is None:
                _spawn(argv, on_exit=lambda status: _release_claim(connection, token))
            else:
                start(argv)
        except Exception:
            _release_claim(connection, token)       # nothing started: the claim is not the next caller's to wait out
            raise
        _last_failure = None
        return True
    except Exception as exc:  # noqa: BLE001 -- the engine's own bookkeeping never fails the submit or the page that asked
        _last_failure = f"{type(exc).__name__}: {exc}"
        log.swallowed("queue/supervisor", "ensure_started", exc)
        return False
