# planetgen/queue/launcher.py

"""
The launcher (OPS.228, slice A; D3 of `/mnt/project-files/reports/job-engine-items-stage-3-6-2026-11-13.md`): the supervisor's turn that hands out the jobs of the ledger.
`supervisor.Launches` runs it for every unit, every cut of a stage and every step of a Generate page job (RQ and its workers are gone, OPS.235).

Each turn (`Launcher.turn`) begins with a new look at the ledger (one commit, which ends the read the turn before left open, OPS.356), then:

1. **Ends.** Every job process that ended (`TemplateSet.poll`) is looked at: a unit writes its own attempt and its row's end (`units.run_unit_on`, as in an RQ worker), so a row that is `done` or `failed`
   is left as the unit wrote it. A row still `running` was left by a process that died without ending it: its attempt is closed `lost` with the signal named and the unit is handed out once more
   (`RETRIES`), else it is `failed` and held, as a unit that failed for good is (`Launcher._hold`, OPS.349). What a job says on its pipe is read before its end is judged. A unit that did nothing because its run is held goes back to `waiting` for Retry held; any other
   unit that did nothing is `canceled` (`Launcher._after_skip`, OPS.348). An end that could not be written (the control connection was lost, a statement was refused) is not lost with its turn: it and the ends behind
   it are kept and settled first at the next turn (`Launcher.ended`, OPS.357).
2. **Tickets.** Every `ready` job row whose `not_before` has passed, of a run that is not held, is a `scheduler.Ticket` (its claim from the row: `claim_mb`, the lane of its `job_class`), oldest first. A turn reads `READY_WINDOW` of them
   at most; of more, the oldest of each stage in turn, so every stage with a ready row is among the tickets (`Launcher.ready_rows`, OPS.335).
3. **Dispatch.** `dispatch.dispatch` over the tickets, the host and the claims of the jobs this launcher has running says which go now. A job that does not go has its reason written to the row's `waited`.
4. **Starts.** Each admitted job is marked `running` (so no turn hands it out twice), then forked from the template of its lane (`TemplateSet.fork`) running `forkedjob.run`, which takes the attempt in the
   ledger and runs the unit as an RQ worker does. (Taking the attempt moves to this turn when the units' own bookkeeping is deleted, OPS.228's last slice.)

The launcher holds no decision of its own: the order and the reasons are `dispatch`'s, the fork is `jobhost`'s, the rows are `ledger`'s. Its state is the jobs it has started and not yet seen end; the ledger
holds the rest, so a launcher that starts over reads `running` rows it does not hold and settles those whose process is gone (`Launcher.recover`, every `RECOVER_SECONDS`). A turn also
writes the next window of unit rows of each stage that wants one (`Launcher.spawn`, OPS.240), and hands nothing out while the memory controller holds admission (`hold`, OPS.231).
"""

import json
import os
import signal
import time
import types

from planetgen.queue import claims, dispatch, jobhost, ledger, memorygate, pagerun, planrows, runrecord, scheduler, tokens, workers
from planetgen.queue.memorygate import Claim, Holder
from planetgen.util import log
from planetgen.util.settings import get_settings

KILLED = "killed"
"""str: The error kind of an attempt whose process ended on a signal (`Launcher._outcome`)."""
RETRIES = 1
"""int: How many times a unit whose process died without ending its attempt is handed out again (what RQ's `Retry(max=1)` did). Hand-outs are counted, not attempts: an attempt that gave its memory back
or that the unit's own process ran again after a passing failure is not one (`ledger.uncounted_attempts`, OPS.401)."""

RUNNER = "planetgen.queue.forkedjob.run"
"""str: What a handed-out job runs in its process."""

READY_WINDOW = 500
"""int: How many `ready` rows a turn reads (the oldest, and of more than this many the oldest of each stage in turn, `Launcher.ready_rows`; `dispatch` judges the top 64 of them)."""

LIMIT_SECONDS = 120
"""int: How long what holds a stage back (`Launcher._publish_limits`, written at every turn) stays in Redis, seconds: a supervisor that is gone leaves nothing in the line two minutes later."""

READY_COLUMNS = "id, run_id, stage, command, item_key, arguments, claim_mb, job_class, waited, attempt, UNIX_TIMESTAMP(updated_at) AS since"
"""str: What a turn reads of a `ready` row."""

READY_RULE = "state = 'ready' AND (not_before IS NULL OR not_before <= NOW(6)) AND run_id NOT IN (SELECT id FROM engine_runs WHERE state = 'held')"
"""str: The rows a turn may hand out: `ready`, no longer held back by a retry's wait, and of no run the ledger says is held (OPS.348: a held run keeps its `ready` rows for Retry held; handed out during the
hold, each forked a process that found its run not live and did nothing)."""

SKIPPED_TEXT = "skipped: the run is no longer live or the unit was already done"
"""str: What the row of a job that did nothing says when it is ended `canceled` (`engine_jobs.waited`)."""

HELD_SKIP_TEXT = "the run is held: Retry held hands it out again"
"""str: What the row of a unit says that was handed out while its run was held and is `waiting` again (OPS.348)."""

HOLDABLE_STATES = (*runrecord.LIVE_STATES, runrecord.HELD)
"""tuple[str]: The states of a run whose unit the launcher holds when its job died for good (`Launcher._hold`, OPS.349): a live run, and one held already, whose Retry held then hands the unit out with the
rest. A run that is over has nothing to carry on, and one Redis does not have would be given keys that nothing ever removes."""

LANES = {"bulk": memorygate.LANE_BULK, "maintenance": memorygate.LANE_MAINTENANCE, "interactive": memorygate.LANE_INTERACTIVE, "long": memorygate.LANE_LONG}
"""dict: The lane of each `job_class` a row can have; any other class is the `other` lane."""

TEMPLATES = {"maintenance": "app"}
"""dict: The template (`jobhost.WARM_SETS`) a job of a class is forked from when it is not the one its command names (`jobhost.template_key`): the maintenance lane's units build the site's app, which its template holds built (OPS.229)."""

YIELDED_TEXT = "stopped to give memory back; it starts again when the host has room"
"""str: What the row of a job the memory controller asked to stop says (`engine_jobs.waited`)."""

SPAWN_SECONDS = 2.0
"""float: How often the launcher looks for a stage that wants its next window of unit rows (`planrows.spawn_window`, OPS.240)."""

RECOVER_SECONDS = 30.0
"""float: How often the rows left `running` by a supervisor that ended are looked for."""

SETTLE_TRIES = 3
"""int: How many turns try to write the end of a job whose process ended before the end is left to `Launcher.recover` (OPS.357). A turn that failed because the control connection was lost is not one of
them: the supervisor replaces the connection (`supervisor.Launches`) and the end is written on the new one."""

HOLDER_NAME = "job-{}"
"""str: The name of a job's ticket, and of its claim among the holders, from its row id (`job-<id>`)."""


def claim_of_row(row):
    """The claim of a job row: the kind is `unit:<command>`, the memory its `claim_mb` (the minimum when the plan gave none), one core, the lane of its class."""
    mb = float(row["claim_mb"]) if row["claim_mb"] else float(memorygate.MIN_CLAIM_MB)
    return Claim(f"unit:{row['command']}", mb, 1.0, LANES.get(row["job_class"], memorygate.LANE_OTHER))


def _arguments(row):
    """The row's `arguments` (JSON) as a dict: `{}` for none and for text that does not parse, `{"value": ...}` for a value that is not a dict."""
    try:
        loaded = json.loads(row["arguments"]) if row["arguments"] else {}
    except ValueError:
        return {}
    return loaded if isinstance(loaded, dict) else {"value": loaded}


class Started:
    """A job this launcher handed out and has not seen end."""

    def __init__(self, row, job, key, claim, began=0.0, memory_kills=None):
        self.row, self.job, self.key, self.claim, self.began = row, job, key, claim, began
        self.memory_kills = memory_kills        # `memorygate.oom_kill_count()` when the job began (OPS.294): a SIGKILL is a memory kill only if the count has risen since
        self.peak_mb = 0.0          # the most its processes held that a turn saw (`Launcher.holders`)
        self.said = []
        self.asked = False          # the controller asked it to stop at its next piece (`Launcher.yield_youngest`)

    def drain(self):
        """Adds what the job has written on its pipe since the last look to `said`."""
        self.said += self.job.messages()

    def skipped(self):
        """Whether the unit said it did nothing of its own: its run is no longer live, its unit already done or held (`units.run_unit_on` returns `skipped` and writes no attempt), or its unit already done and
        the end of its stage, which a killed process had left undone, carried on (`resumed`, OPS.336: read as a failure, such a unit was handed out again at every turn while the end's lease stood)."""
        return any(message.get("event") == "unit" and ((message.get("result") or {}).get("skipped") or (message.get("result") or {}).get("resumed")) for message in self.said)

    def stopped(self):
        """Whether the unit said it stopped between two pieces (`units._work_of_unit` returns `stopped`): asked to by the supervisor, or its run was no longer live."""
        return any(message.get("event") == "unit" and (message.get("result") or {}).get("stopped") for message in self.said)

    def error(self):
        """The last thing the job said about its failure (`error`), or `None`."""
        for message in reversed(self.said):
            if message.get("event") in ("failed", "error"):
                return message.get("error")
        return None


class Launcher:
    """One supervisor's hand-outs. `control` is the control connection; `forker` is a `jobhost.TemplateSet` (`fork(kind, runner, job)`, `poll()`); `galaxy` is `run_id -> connection` for the
    galaxy the run writes to (or `None`); `also_held` returns the claims of the jobs another duty of the supervisor holds (OPS.230: the site's light jobs)."""

    def __init__(self, control, forker, galaxy=None, clock=time.time, read_host=memorygate.read_host, used=None, runner=RUNNER, redis=None, also_held=None, hold=None, spawner=None, memory_kills=None, held_mb=memorygate.held_mb):
        self.control, self.forker, self.galaxy, self.redis = control, forker, galaxy, redis
        self.spawner = spawner if spawner is not None else redis       # the connection whose runs' windows `spawn` writes (a test of the engine in one process gives only this one)
        self.hold = hold or (lambda: None)      # the memory controller's `holding` (OPS.231): why nothing is admitted now, or `None`
        self.also_held = also_held or (lambda: [])      # the claims the site's light jobs hold (`lightjobs.LightJobs.holders`): the bulk lane is judged against them
        self.clock, self.read_host, self.runner = clock, read_host, runner
        self.held_mb = held_mb      # `held_mb(pid) -> MB` a process and its children hold now (a test gives its own)
        self.memory_kills = memory_kills if memory_kills is not None else (lambda: memorygate.oom_kill_count())      # the kernel's count of memory kills (OPS.294); a test gives its own
        self.used = used if used is not None else (lambda: {})
        self.running = {}           # job id -> Started
        self.unsettled = []         # the ends `TemplateSet.poll` gave that are not settled yet (`ended`, OPS.357): `(template key, jobhost.Exit)`, oldest first
        self._tries = {}            # job id -> how many turns have failed to settle its end
        self.recovered_at = None
        self.spawned_at = None
        self._said_limits = {}      # (Redis run id, stage index) -> the text `_publish_limits` last wrote, so a stage that holds nothing back any more is taken down
        self._held_back = {}        # (ledger run, stage) -> (the stage's limit, units it held back at the last turn): `_within_caps`, said by `_publish_limits`
        self._stages = {}           # (ledger run, stage) -> its `open` row's arguments (`_stage_of`)

    # -- ends ------------------------------------------------------------------------------------------------------------------

    def _killed_for_memory(self, started):
        """Whether the kernel killed a process for want of memory while `started` ran (OPS.294): its count rose since the job began. No reading, before or now, is no evidence."""
        before, now = started.memory_kills, self.memory_kills()
        return before is not None and now is not None and now > before

    def _outcome(self, started, exit_):
        """`(outcome, error kind, error text)` of an end the unit did not write itself."""
        error = started.error()
        if exit_.signal is not None:
            name = signal.Signals(exit_.signal).name
            if exit_.signal == signal.SIGKILL and self._killed_for_memory(started):         # OPS.249: the kernel's kill for memory is a SIGKILL; it is the kill the memory controller's record learns from (`pressurelearn.read_record`)
                return "killed_memory", KILLED, error or f"the job process ended on {name}: the kernel killed a process for want of memory while it ran"
            if exit_.signal == signal.SIGKILL:         # OPS.294: any other SIGKILL (a person's, a supervisor's) is not a memory kill and teaches the memory record nothing
                return "lost", KILLED, error or f"the job process ended on {name}; the kernel's memory kill count did not rise while it ran, so it was not killed for memory"
            return "lost", KILLED, error or f"the job process ended on {name}"
        if exit_.code is None:
            return "lost", "lost", error or "the job process ended and nothing said how"
        return "failed", "failed", error or f"the job process exited with code {exit_.code}"

    def ended(self):
        """
        Settles every process that ended (see the module). Returns the ids of the jobs that ended.

        `TemplateSet.poll` gives each end once, so an end whose settling failed (the control connection was lost, a statement was refused) must not be lost with the turn (OPS.357): what the settle had written
        and not committed is rolled back, the job stays in the launcher's hands, and that end with the ends behind it is kept (`unsettled`) and settled first at the next turn, whole and with what its
        process said. Before, the job whose settle failed had already left `running` (its row `running`, for `recover` to end as lost with a supervisor), and the ends behind it were dropped: those jobs
        stayed in `running` for the supervisor's life, holding their claims, their rows `running` with nothing to settle them. An end that cannot be written in `SETTLE_TRIES` turns is given up as it was
        before (the job leaves `running` and `recover` ends its row), so one end that never settles does not stop the turns. A connection that is gone is not counted against the end: it is kept for as
        long as the database is away, since a job given up is ended as lost, whatever its process had done.
        """
        from planetgen.db import store
        done = []
        ends, self.unsettled = [*self.unsettled, *self.forker.poll()], []
        for place, (_key, exit_) in enumerate(ends):
            found = next((job_id for job_id, started in self.running.items() if started.job.id == exit_.id and started.key == _key), None)
            if found is None:
                continue
            try:
                self._settle(found, exit_)
            except Exception as exc:
                self.unsettled = ends[place:]
                self.control.rollback()         # never raises for a connection that is gone (`store.Connection.rollback`): the server ended its transaction with it
                if store.is_lost_connection(exc):
                    raise                       # the connection's failure and not this end's: the end waits for the next connection
                self._tries[found] = self._tries.get(found, 0) + 1
                if self._tries[found] < SETTLE_TRIES:
                    raise
                self.unsettled = []             # given up for this one job, as every failed settle was before: its row is `running` with no process, which `recover` ends, and the ends behind it go on
                self.recovered_at = None
                log.warning(f"The end of job {found} could not be written in {SETTLE_TRIES} turns ({type(exc).__name__}: {exc}); the launcher's look for lost jobs ends it.")
            self._tries.pop(found, None)
            started = self.running.pop(found)
            try:
                started.job.close()
            except Exception as exc:  # noqa: BLE001 -- the end is written; a pipe that would not close is not a reason to settle it again
                log.swallowed("queue/launcher", "ended", exc)
            done.append(found)
        return done

    def _settle(self, found, exit_):
        """Writes the end of the job `found`, whose process ended as `exit_` says (the branches are the module's step 1). The job is read from `running` and left there: `ended` takes it out once this has
        returned, so a settle that raised is done again from its start (what the job said is kept on its `Started`, and `_grow` gives the same claim twice)."""
        started = self.running[found]
        started.drain()
        self.control.commit()                                       # a new look: the job's own last writes (its attempt done, its row done) are what this reads, not the snapshot of an earlier read
        row = self.control.execute("SELECT state, attempt FROM engine_jobs WHERE id = ?", (found,)).fetchone()
        opening = started.row["command"] == planrows.OPENING
        skipped = started.skipped()
        if row is not None and row["state"] == "running" and exit_.code == 0 and (skipped or opening):
            ledger.end_running(self.control, found, "done")             # an opening has the launcher's attempt; a unit's attempt is its own (none when it skipped)
            finished = opening and not skipped
            state, waited = ("done", None) if finished else self._after_skip(started, opening)
            ledger.set_job_state(self.control, found, state, waited=waited)
            self.control.commit()
        elif row is not None and row["state"] in ("running", "waiting") and exit_.code == 0 and started.asked and started.stopped():
            ledger.end_running(self.control, found, "lost", error_kind=ledger.STOPPED, error_text="stopped between two pieces to give memory back")       # the unit wrote its own end as `lost`, kind `stopped`
            ledger.set_job_state(self.control, found, "ready", waited=YIELDED_TEXT)         # it goes again when there is room, and the stop does not count as one of its attempts
            self.control.commit()
        elif row is not None and row["state"] == "running":
            outcome, kind, text = self._outcome(started, exit_)
            ledger.end_running(self.control, found, outcome, error_kind=kind, error_text=text)
            page = started.row["command"] == pagerun.STEP
            again = not page and row["attempt"] - ledger.uncounted_attempts(self.control, found) <= RETRIES
            ledger.set_job_state(self.control, found, "ready" if again else "failed", waited=None if again else text[:ledger.WAITED_CHARS])
            if again and kind == KILLED:
                self._grow(found, started)
            if page:                # the steps after the one that was cut off are not run: the job is over (the page's Retry starts the rest)
                pagerun.fail_rest(self.control, started.row["run_id"], text)
            self.control.commit()
            if not again and not page:
                self._hold(started.row, text, killed=kind == KILLED)        # OPS.349: with no retry left it failed for good, and its run is told

    def _after_skip(self, started, opening):
        """
        `(state, waited)` of the row of a job that did nothing of its own (`Started.skipped`), by what its run's record says at this turn (OPS.348). Every skip used to end the row `canceled`, which is right for a
        run that is over and for a unit already done, and loses the unit of a run that is held: Retry held (and the end of an update) queues again the rows that are not done or canceled, so the unit was never
        run and its stage never ended. So:

        * the unit of a run that is **held** goes back to `waiting`, as a unit a drain stopped does, and Retry held hands it out again;
        * the unit of a run that is **live** again (it was carried on between the unit's look and this turn) and not done is `ready` once more, unless it is itself held for good, which keeps the `failed`
          its hold gave it (`held.hold_unit`), the state Retry held queues again;
        * every other skip is `canceled`, as it was: the run is over or unknown, or the unit is done. An opening is `canceled` in every case (`units.reopen_pending` queues the opening a hold skipped).

        A launcher with no Redis (a test of the rows alone) cancels, as before. A record that cannot be read leaves the unit `ready`: it looks again when it is handed out, and no unit is lost to a read.
        """
        said = next((message for message in reversed(started.said) if message.get("event") == "unit"), {})
        run_id, stage, unit = said.get("run_id"), said.get("stage"), said.get("unit")
        if opening or self.spawner is None or run_id is None or stage is None or unit is None:
            return "canceled", SKIPPED_TEXT
        from planetgen.queue import held
        try:
            if self.spawner.sismember(runrecord.done_key(run_id, stage), unit):
                return "canceled", SKIPPED_TEXT
            state = runrecord.run_state(self.spawner, run_id)
            if state == runrecord.HELD:
                return "waiting", HELD_SKIP_TEXT
            if state != "running":              # what the unit itself asks (`units._run_settings`): a run that is canceling is not carried on
                return "canceled", SKIPPED_TEXT
            return ("failed", None) if held.is_held(self.spawner, run_id, stage, unit) else ("ready", None)
        except Exception as exc:  # noqa: BLE001 -- see above
            log.swallowed("queue/launcher", "_after_skip", exc)
            return "ready", None

    def _grow(self, job_id, started):
        """A job process the kernel (or any signal) killed is handed out again, and its retry claims `memorygate.GROW_FACTOR` times what this attempt claimed and runs alone (`claim`): the process was
        killed for want of memory more often than for any other reason, and a second kill at the same claim would be the same kill (OPS.236; `memorygate.grow` had no caller after OPS.235 deleted `units.horse_killed`)."""
        if self.redis is None:
            return
        try:
            memorygate.grow(self.redis, started.claim.kind, str(job_id), started.claim.mb)
        except Exception as exc:  # noqa: BLE001 -- the retry still runs, at the claim it had
            log.swallowed("queue/launcher", "_grow", exc)

    def _killed_before(self, row):
        """Whether the attempt before this hand-out of `row` ended killed by a signal (`ledger.attempt_row`)."""
        if not row["attempt"]:
            return False
        before = ledger.attempt_row(self.control, row["id"], row["attempt"])
        return before is not None and before["error_kind"] == KILLED

    def _gone(self, pid):
        """Whether the process `pid` is not there (a job whose attempt names no process is gone too)."""
        if not pid:
            return True
        try:
            os.kill(int(pid), 0)
        except ProcessLookupError:
            return True
        except PermissionError:
            return False
        return False

    def _clear_opening_mark(self, row):
        """Takes the mark "this stage is being opened" off the run record when the process that was opening it is gone (`recover`): a process killed with its supervisor never took it off, and it told every follower
        that an opening was under way. The opening handed out again sets it again. Never raises: the row is settled whatever happens here."""
        try:
            runrecord.end_opening(self.spawner, _arguments(row)["run_id"])
        except Exception as exc:  # noqa: BLE001 -- the mark is a note for the pages; the opening is settled without it
            log.swallowed("queue/launcher", "_clear_opening_mark", exc)

    def recover(self):
        """The rows `running` that this launcher did not start (a supervisor that ended took its launcher's memory with it): one whose attempt's process is gone, or that has no attempt (the supervisor
        ended between marking it and forking it), is settled like a job that died (its attempt closed `lost`, the job handed out once more, else `failed` and held, `_hold`). A row whose process is alive is the unit's own to end.
        Returns the ids settled."""
        now = self.clock()
        if self.recovered_at is not None and now - self.recovered_at < RECOVER_SECONDS:
            return []
        self.recovered_at = now
        settled = []
        failed = []
        for row in self.control.execute("SELECT j.id, j.run_id, j.stage, j.command, j.item_key, j.arguments, j.attempt, a.pid AS pid FROM engine_jobs j"
                                        " LEFT JOIN engine_attempts a ON a.job_id = j.id AND a.attempt = j.attempt WHERE j.state = 'running'").fetchall():
            if row["id"] in self.running or not self._gone(row["pid"]):
                continue
            text = "the supervisor that handed the job out ended and its process is gone"
            ledger.end_running(self.control, row["id"], "lost", error_kind="lost", error_text=text)
            page = row["command"] == pagerun.STEP
            again = not page and row["attempt"] - ledger.uncounted_attempts(self.control, row["id"]) <= RETRIES      # OPS.349, OPS.401: the budget `_settle` counts by; an attempt it does not count is not one of the unit's tries here either
            ledger.set_job_state(self.control, row["id"], "ready" if again else "failed", waited=None if again else text)
            if page:
                pagerun.fail_rest(self.control, row["run_id"], text)
            elif not again:
                failed.append((row, text))
            settled.append(row["id"])
            if row["command"] == planrows.OPENING and self.spawner is not None:
                self._clear_opening_mark(row)
        self.control.commit()
        for row, text in failed:
            self._hold(row, text)           # OPS.349: with no retry left it failed for good, and its run is told
        self._requeue_stopped()
        if self.redis is not None:
            pagerun.tidy(self.control, self.redis)
        return settled

    def _requeue_stopped(self):
        """
        Hands out again the units a stop of the engine left `waiting` (OPS.438). A unit that was asked to stop (the engine ended on SIGTERM, which is a drain of what it started) closes its own attempt `lost`
        and puts its row back to `waiting`, the state a held run's units wait in for Retry held (`held.retry_held`, `held.resume_after_update`). That is right for a run held for an update. But a service engine
        that was restarted (`systemctl restart`, a crash, the reboot of the machine) has no update guard to end: the run was never held, its unit stood `waiting` and nothing handed it out (the engine soak,
        a run begun just before a restart never ended). A `waiting` unit of a run that is live (not held, not over) whose last attempt ended `lost` and that no process of this launcher runs is `ready` again;
        the attempt does not count against its retries (`ledger.uncounted_attempts`, a stop is not a failure).
        """
        rows = self.control.execute(
            "SELECT j.id FROM engine_jobs j JOIN engine_attempts a ON a.job_id = j.id AND a.attempt = j.attempt"
            " WHERE j.state = 'waiting' AND j.attempt > 0 AND a.outcome = 'lost' AND j.run_id IN (SELECT id FROM engine_runs WHERE state IN ('waiting', 'running'))").fetchall()
        for row in rows:
            if row["id"] not in self.running:
                ledger.set_job_state(self.control, row["id"], "ready")
        if rows:
            self.control.commit()

    # -- tickets and dispatch --------------------------------------------------------------------------------------------------

    def tickets(self):
        """`(tickets, rows)` of the ready jobs: the tickets for `dispatch`, the rows by ticket name."""
        rows = self._within_caps(self.ready_rows())
        named = {HOLDER_NAME.format(row["id"]): row for row in rows}
        return [scheduler.Ticket(name, self.claim(row), float(row["since"]), 0, "launcher") for name, row in named.items()], named

    def ready_rows(self):
        """
        The `ready` rows a turn reads, oldest first: every one of them while they are fewer than `READY_WINDOW`. Of more, the oldest of each stage in turn (the first row of every stage, then the second of
        every stage, and so on) up to `READY_WINDOW` rows, so a stage with a long line of ready rows never fills the read by itself (OPS.335): the oldest `READY_WINDOW` of the table hid every row written
        after them (another run's opening, a page job's first step, a check) for as long as that many of the stage's units were held back by its cap. A single stage with a long line reads the same rows as before.
        """
        rows = self.control.execute(f"SELECT {READY_COLUMNS} FROM engine_jobs WHERE {READY_RULE} ORDER BY id LIMIT ?", (READY_WINDOW,)).fetchall()
        if len(rows) < READY_WINDOW:
            return rows
        return self.control.execute(
            f"SELECT {READY_COLUMNS} FROM engine_jobs JOIN (SELECT id AS top_id FROM (SELECT id, ROW_NUMBER() OVER (PARTITION BY run_id, stage ORDER BY id) AS place FROM engine_jobs WHERE {READY_RULE}) AS placed"
            " ORDER BY place, id LIMIT ?) AS top ON top_id = id ORDER BY id", (READY_WINDOW,)).fetchall()

    def _stage_of(self, row):
        """What the `open` row of the stage of `row` says (`{"run_id", "index", "cap"}`; `{}` while the stage is not cut). Kept once read, for the cut never changes."""
        key = (row["run_id"], row["stage"])
        if key not in self._stages:
            found = self.control.execute("SELECT arguments FROM engine_jobs WHERE run_id = ? AND stage = ? AND command = 'open' AND item_key = '' AND state = 'done'", key).fetchone()
            if found is None:
                return {}
            self._stages[key] = json.loads(found["arguments"] or "{}") or {}
        return self._stages[key]

    def _cap_of(self, row):
        """The most units of the stage of `row` that run at once: the run's own limit (`--workers`, the `cap` of the stage's `open` row), or `None` for no limit of the stage's own. What the host's memory
        holds is the memory gate's to say, unit by unit, from what the claims held really take (`dispatch.dispatch`): a static share of the host divided by a worst-case figure (the rule that stood here, `workers.stage_worker_cap`)
        held a stage of 3,050 MB claims to 2 units on a 16 GB host while 8 GB were free, 7 cores were idle and each worker held 1.8 GB (job-20261220-174625-033a, PERF.306)."""
        return self._stage_of(row).get("cap")

    def claim(self, row):
        """The claim of the job row: what the gate has learned of its kind (`memorygate.claim_mb`, the job profile's figure once this machine has history) raised from the typed figure, the cores and named
        resources of its command, the cut's whole lane for an opening; the typed figure of the row alone where the launcher has no Redis to read the learned ones from (the tests)."""
        if self.redis is None:
            return claim_of_row(row)
        opened = self._stage_of(row)
        token = opened.get("run_id")
        lane = LANES.get(row["job_class"], memorygate.LANE_OTHER)
        try:
            if row["command"] == planrows.OPENING:
                named = _arguments(row)
                command = claims.cut_command(self.redis, named["run_id"], named["index"])
                kind = f"cut:{command or 'unknown'}"
                return Claim(kind, memorygate.claim_mb(self.redis, kind, claims.CUT_MB, job_id=str(row["id"]), token=named["run_id"]), 1.0, lane, True)
            kind = f"unit:{row['command']}"
            named_tokens = claims.unit_tokens(row["command"])
            if self._killed_before(row) and tokens.ALONE not in named_tokens:
                named_tokens += (tokens.ALONE,)         # a unit the kernel killed runs again alone, on a claim grown by `_grow`
            return Claim(kind, memorygate.claim_mb(self.redis, kind, claims.unit_table_mb(row["command"]), job_id=str(row["id"]), token=token), claims.UNIT_CPU, lane, False, named_tokens)
        except claims.NoClaim:
            return claim_of_row(row)

    def _upkeep_limit(self):
        """The most units of the maintenance class (the cache warm-up and the checks, `planrows.JOB_CLASSES`) that run at once, or `None` for no limit of their own (OPS.229): `queue.maintenance_workers` while a generation run
        is live, so upkeep never takes more than its guaranteed share from the run (PERF.150); none when no generation run is (the memory gate and the stage's own cap still hold)."""
        if self.redis is None:
            return None
        try:
            live = runrecord.active_run(self.redis, runrecord.GENERATION)
        except Exception as exc:  # noqa: BLE001 -- a run that cannot be read leaves the upkeep to the memory gate
            log.swallowed("queue/launcher", "_upkeep_limit", exc)
            return None
        return get_settings().queue.maintenance_workers if live else None

    def _within_caps(self, rows):
        """`rows` less the units the stage's limit holds back (OPS.228): of each stage, no more units run at once than `_cap_of` says; and, of the maintenance class, no more at once than `_upkeep_limit` (OPS.229)."""
        taken, upkeep = {}, 0
        self._held_back = {}
        for started in self.running.values():
            if started.row["command"] != planrows.OPENING:
                key = (started.row["run_id"], started.row["stage"])
                taken[key] = taken.get(key, 0) + 1
            upkeep += started.row["job_class"] == "maintenance"
        limit = self._upkeep_limit() if any(row["job_class"] == "maintenance" for row in rows) else None
        kept = []
        for row in rows:
            if limit and row["job_class"] == "maintenance" and row["command"] != planrows.OPENING:
                if upkeep >= limit:
                    continue
                upkeep += 1
            if row["command"] == planrows.OPENING:
                kept.append(row)
                continue
            key, cap = (row["run_id"], row["stage"]), self._cap_of(row)
            if cap and taken.get(key, 0) >= cap:
                if limit and row["job_class"] == "maintenance":
                    upkeep -= 1
                self._held_back[key] = (cap, self._held_back.get(key, (cap, 0))[1] + 1)
                continue
            taken[key] = taken.get(key, 0) + 1
            kept.append(row)
        return kept

    def holders(self):
        """
        The claims this launcher holds, each with what its processes hold now: the gate counts the part of a claim not yet taken (`claim - held`) as spoken for, so units admitted in consecutive turns before
        any of them has grown cannot together pass what is free (OPS.339: `held_mb` was the claim itself, so that part was always 0).
        """
        found = []
        for job_id, started in self.running.items():
            now = self.held_mb(started.job.pid)
            started.peak_mb = max(started.peak_mb, now)
            found.append(Holder(HOLDER_NAME.format(job_id), started.claim, started.job.pid, "launcher", now, started.peak_mb))
        return found

    def _note(self, rows, turn):
        """Writes the reason each job of `turn.reasons` was not admitted to its row's `waited`, where the Queue page reads it: only a reason that changed, and only on a row that is still `ready`."""
        for name, reason in turn.reasons.items():
            row = rows.get(name)
            if row is None or row["waited"] == reason[:ledger.WAITED_CHARS]:
                continue
            self.control.execute("UPDATE engine_jobs SET waited = ? WHERE id = ? AND state = 'ready'", (reason[:ledger.WAITED_CHARS], row["id"]))
        self.control.commit()

    def _publish_limits(self, rows, reasons):
        """
        Says what holds each stage's units back, where the log of the run that follows the stage can read it (`runrecord.limit_key`, `units._quiet_line`): the stage's own limit (`--workers`) when it kept units
        from starting, and the reason the gate gave the units that waited (the first of them, with how many wait). A stage with nothing held back is written nothing, and what a stage said last is taken
        down when it holds nothing any more. It is written at every turn and expires with the supervisor. Never raises: the line is an addition.
        """
        if self.redis is None:
            return
        said = {}
        try:
            for key, (cap, count) in self._held_back.items():
                said.setdefault(key, []).append(f"the stage's limit of {cap:,} unit(s) at once (the run's workers setting) holds {count:,} unit(s) back")
            waiting = {}
            for name, reason in reasons.items():
                row = rows.get(name)
                if row is not None and row["command"] != planrows.OPENING:
                    waiting.setdefault((row["run_id"], row["stage"]), []).append(reason)
            for key, found in waiting.items():
                said.setdefault(key, []).append(f"{len(found):,} unit(s) wait for the memory gate: {found[0]}")
            now = {}
            for key, parts in said.items():
                opened = self._stage_of({"run_id": key[0], "stage": key[1]})
                if "run_id" in opened and "index" in opened:
                    now[(opened["run_id"], opened["index"])] = "; ".join(parts)
            for key, text in now.items():
                self.redis.set(runrecord.limit_key(*key), text, ex=LIMIT_SECONDS)
            for key in set(self._said_limits) - set(now):
                self.redis.delete(runrecord.limit_key(*key))
            self._said_limits = now
        except Exception as exc:  # noqa: BLE001 -- the stall line says it when it can; a failure is not a failed turn
            log.swallowed("queue/launcher", "_publish_limits", exc)

    def _job_of(self, row):
        """What `forkedjob.run` takes for the unit `row`: the Redis run id and the stage's index (from the stage's `open` row, `planrows.record_cut`), the unit's number, command, arguments and cost, and its
        row. A unit is given a retry when it has not had one."""
        if row["command"] == pagerun.STEP:             # a step of a Generate page job (OPS.244): the process runs the step's command line and follows it; it is never handed out twice
            return {"page_step": True, "run": row["run_id"], "row": row["id"], "kind": row["command"], "retries_left": 0}
        if row["command"] == planrows.OPENING:         # the cut of a stage (`planrows.queue_opening`)
            named = _arguments(row)
            return {"opening": True, "run_id": named["run_id"], "stage": named["index"], "kind": row["command"], "row": row["id"], "retries_left": max(0, RETRIES - row["attempt"] + ledger.uncounted_attempts(self.control, row["id"]))}
        opened = self.control.execute("SELECT arguments FROM engine_jobs WHERE run_id = ? AND stage = ? AND command = 'open' AND item_key = ''", (row["run_id"], row["stage"])).fetchone()
        plan = json.loads(opened["arguments"]) if opened and opened["arguments"] else {}
        if "run_id" not in plan or "index" not in plan:
            raise LookupError(f"the stage {row['stage']!r} of ledger run {row['run_id']} has no open row that names its run and index")
        unit = _arguments(row)
        return {"run_id": plan["run_id"], "stage": plan["index"], "unit": int(row["item_key"]), "kind": row["command"], "args": unit.get("args", {}), "cost": unit.get("cost"), "row": row["id"],
                "retries_left": max(0, RETRIES - row["attempt"] + ledger.uncounted_attempts(self.control, row["id"]))}

    def start(self, row):
        """Hands the job out: marked `running`, then one fork. Returns the `Started`, or `None` for a row another turn took."""
        claim = self.claim(row)         # read before the row is marked and the process forked (OPS.357): a claim that cannot be read leaves the row `ready` for the next turn
        if self.control.execute("UPDATE engine_jobs SET state = 'running', waited = NULL WHERE id = ? AND state = 'ready'", (row["id"],)).rowcount == 0:
            self.control.rollback()
            return None
        self.control.commit()
        try:
            key, forked = self.forker.fork(row["command"], self.runner, self._job_of(row), **({"template": TEMPLATES[row["job_class"]]} if row["job_class"] in TEMPLATES else {}))
        except jobhost.NotReady as exc:                 # its template is still being built: the row is handed out at a later turn
            ledger.set_job_state(self.control, row["id"], "ready", waited=str(exc)[:ledger.WAITED_CHARS])
            self.control.commit()
            return None
        except Exception as exc:
            text = f"{type(exc).__name__}: {exc}"
            ledger.set_job_state(self.control, row["id"], "failed", waited=text[:ledger.WAITED_CHARS])
            self.control.commit()
            self._hold(row, text)
            raise
        # In the launcher's hands before another statement can fail (OPS.357). The attempt of an opening or a page step used to be written first, and the claim read after it: a control connection lost
        # there left a process the launcher did not hold, and `recover`, which finds no attempt for such a row and so takes its process for gone, handed the opening out a second time beside it.
        started = self.running[row["id"]] = Started(row, forked, key, claim, self.clock(), memory_kills=self.memory_kills())
        if row["command"] in (planrows.OPENING, pagerun.STEP):          # an opening and a page step have no unit to begin their attempt: the launcher does, with the process that runs it
            ledger.begin_attempt(self.control, row["id"], pid=forked.pid)
        return started

    def _hold(self, row, text, killed=False):
        """
        Tells the run of a job that failed for good and that no process of its own could tell: its row is `failed` already, and here its run is held with the error text, a unit joining its stage's held
        ones (`held.hold_unit`), so the rest of the stage goes on and Retry held hands the unit out again. Two kinds of job come here:

        * one that could not be started (its process was never forked: its arguments could not be handed over, its template is gone), OPS.283;
        * one whose process died with its row still `running` and that has no retry left (`ended`: killed twice, or gone without a word; `recover`: lost with the supervisor that started it), OPS.349.
          `held.py` has always said that a kill with no retry left is held. It was, while the kill reached `units.unit_failed` as a worker's exception; since the launcher hands the units out, the kill
          is seen here, and nothing told the run: the row was `failed`, the run stayed `running` with a unit that would never end, there was no Retry held, and the stuck-run rule failed the whole run
          `runstore.STUCK_FAILED_SECONDS` later.

        `killed` says the process ended on a signal, which the run's record then says too (`held.hold_unit`). The rest of a Generate page job is failed (`pagerun.fail_rest`; `ended` and `recover` do that
        themselves, in the transaction that fails the step), and an opening holds its run at once, since a stage that was not cut has no unit to wait for. A run that is over, or that Redis does not
        have, is written nothing: it has nothing to carry on, and the failed row is its history (`HOLDABLE_STATES`). Never raises: the row is failed whatever happens here, and a run that could not be
        held is said (`log.swallowed`) and left to the stuck-run rule.
        """
        if self.spawner is None:
            return
        from planetgen.queue import held
        try:
            if row["command"] == pagerun.STEP:
                pagerun.fail_rest(self.control, row["run_id"], text)
            elif row["command"] == planrows.OPENING:
                named = _arguments(row)
                reason = f"stage {named['index'] + 1} could not be opened: {text}"
                if runrecord.hold_run(self.spawner, named["run_id"], reason):
                    held.mark_run(self.spawner, named["run_id"], "held", reason)
                    if killed:
                        runrecord.mark_killed(self.spawner, named["run_id"], reason)
                log.warning(f"Run {named['run_id']}: {reason}")
            else:
                job = self._job_of(row)
                if runrecord.run_state(self.spawner, job["run_id"]) in HOLDABLE_STATES:
                    held.hold_unit(self.spawner, job["run_id"], job["stage"], job["unit"], row["id"], text, killed=killed)
        except Exception as exc:  # noqa: BLE001 -- the row is failed already; say that the run could not be held
            log.swallowed("queue/launcher", "_hold", exc)

    def spawn(self):
        """
        Writes the next window of unit rows of each stage that wants one (OPS.240, `planrows.spawn_window`), at most every `SPAWN_SECONDS`, for the runs whose Redis this launcher has. A stage whose window cannot
        be written (its item file is missing or torn, the ledger refuses) is a lasting failure: the `spawn` row is `failed` with the reason and the run is held, never a stage that quietly has fewer units.
        Returns how many unit rows it wrote.
        """
        now = self.clock()
        if self.spawner is None or (self.spawned_at is not None and now - self.spawned_at < SPAWN_SECONDS):
            return 0
        self.spawned_at = now
        written = 0
        for row_id, _run, _stage, arguments in planrows.spawn_rows(self.control):
            try:
                written += planrows.spawn_window(self.spawner, arguments["run_id"], arguments["index"])
            except Exception as exc:  # noqa: BLE001 -- the stage cannot go on whole: say why and hold the run
                text = f"{type(exc).__name__}: {exc}"
                self.control.rollback()
                ledger.set_job_state(self.control, row_id, "failed", waited=text[:ledger.WAITED_CHARS])
                self.control.commit()
                from planetgen.queue import held
                reason = f"stage {arguments['index'] + 1} could not write its next units: {text}"
                if runrecord.hold_run(self.spawner, arguments["run_id"], reason):
                    held.mark_run(self.spawner, arguments["run_id"], "held", reason)
                log.warning(f"Run {arguments['run_id']}: {reason}")
        return written

    def turn(self):
        """
        One turn: a new look at the ledger, then ends, windows, tickets, dispatch, starts. Returns the ids of the jobs started.

        The new look (OPS.356) is one commit before anything is read. The control connection lives as long as the supervisor and does not autocommit, so the first read of a turn opens a transaction, and every
        read after it sees the ledger as it stood then (MySQL's repeatable read) until something commits on the connection. A turn that found nothing ready committed nothing, so the turns after it read the
        same snapshot until a job of this launcher ended (`ended`) or `recover` ran, `RECOVER_SECONDS` apart: a row another process made `ready` while the supervisor had nothing running (a new run's
        opening, the first step of a Generate page job, Retry held, the end of an update) was handed out up to that much later. It is the open read of OPS.323 (`dbsignal.Prober`), which also holds a shared
        metadata lock on the ledger's tables; there the fix is a rollback after each probe, here a turn has writes of its own, each committed where it is made, so the look is a commit and changes nothing
        that was written. The supervisor's controls read on this connection too (`controls.Controls._control_connection`) and so read no older than a turn.
        """
        self.control.commit()
        self.ended()
        self.recover()
        self.spawn()
        waiting, rows = self.tickets()
        if not waiting:
            self._publish_limits(rows, {})
            return []
        held = self.hold()
        if held:                    # OPS.231: the host is short of memory; the bulk and maintenance lanes wait, each row saying why
            reasons = {name: held for name in rows}
            self._note(rows, types.SimpleNamespace(reasons=reasons))
            self._publish_limits(rows, reasons)
            return []
        now = self.clock()
        decided = dispatch.dispatch(waiting, self.read_host(), [*self.holders(), *self.also_held()], now, self.used())
        self._note(rows, decided)
        self._publish_limits(rows, decided.reasons)
        started = [self.start(rows[name]) for name in decided.admitted]
        return [item.row["id"] for item in started if item is not None]

    def yield_youngest(self):
        """
        The memory controller's ask (OPS.231): asks the youngest unit that runs on the bulk lane (the one that began last, so the one that has done the least) to stop at its next piece, once; of the units
        whose command resumes after the pieces it finished (`commands.spec(kind).resumes`) when there are any, since a stop costs the others their work. Returns `(row id, command)` of the job asked, or `None`
        when none can be asked (an opening is never asked: its cut is whole or nothing).
        """
        from planetgen.queue import commands
        candidates = [started for started in self.running.values()
                      if not started.asked and started.row["command"] != planrows.OPENING and started.row["job_class"] == "bulk"]
        resumable = [started for started in candidates if started.row["command"] in commands.REGISTRY and commands.spec(started.row["command"]).resumes]
        pool = resumable or candidates
        if not pool:
            return None
        chosen = max(pool, key=lambda started: (started.began, started.row["id"]))
        try:
            chosen.job.send({"op": "stop"})
        except (OSError, ValueError) as exc:
            log.swallowed("queue/launcher", "yield_youngest", exc)
            return None
        chosen.asked = True
        return chosen.row["id"], chosen.row["command"]

    def stop(self):
        """Lets go of every job (their pipes close, so each finishes and exits at its next safe point), stops the templates and closes the control connection."""
        for started in self.running.values():
            started.job.close()
        self.running = {}
        for held in (getattr(self.forker, "stop", None), getattr(self.control, "close", None)):
            if held is not None:
                held()
