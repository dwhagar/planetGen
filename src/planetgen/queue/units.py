# planetgen/queue/units.py

"""
A stage of a run on the new work queue (PERF.97, step 3 of the rebuild, docs/design/operations/redis-and-the-work-queue.md
5.1): the units of one stage, each a row of the job ledger that the supervisor's launcher hands out to a job process forked for it (OPS.228, `launcher.Launcher`; RQ and its workers are gone, OPS.235),
and followed by the process that started the run until the stage is done. The wrapper (`queue/wrapper.py`, PERF.118)
cuts a stage into its units and starts a run; this file runs a unit, ends its stage and follows it.

* **A unit is data.** Its row (`engine_jobs`, written by `planrows`) holds a `kind` and a JSON dict of arguments, and the job process is given them with the run id, the stage and the unit's index
  (`forkedjob.run`, which calls `run_unit_on`): the ledger carries data, not code. The `kind` names
  a command in `commands.REGISTRY`, a table in code, so what the ledger holds can pick a command but can't name a
  function. A unit carries no password: the job process reads the database's credentials from its own settings.
* **The barrier is the done set.** A unit that finishes stores its result (a JSON value), then adds its index to
  the stage's done set (`runrecord.unit_done`); the unit that completes the set is the one that moves the run on (`_end_stage`).
  A unit that runs twice (handed out again after its process was killed) counts once. The result is written before the index,
  so a unit found done has its result.
* **Nothing depends on the worker count.** The units are cut from the work (`static_chunks`), each draws from a
  stream of its own, and the order they are taken in changes nothing.
* **The starter follows** (`follow_stage`): it reads the done set, the stored results and the units' progress
  every poll, hands them to the caller, and makes sure a supervisor is alive as it goes (its `ensure`). It is a client: if it dies, the run
  goes on as far as the supervisor takes it, and the Queue page (PERF.99) can show and clear it.
* **A unit that fails for good is held** (`fail_unit`, which `forkedjob.run` calls when the unit raises; OPS.221, `held.hold_unit`): the rest of the run goes on, and the run is held for a person when nothing more
  of it can run. A unit with no row in the ledger fails the run; the units still waiting then see the run is no longer live and do nothing. A unit that is already in
  the done set did its work: a failure after that neither ends the run nor runs the unit again, unless it left the end of its stage unfinished, which the unit's next hand-out finishes
  (`repair_unended_stages`) and which fails the run when no hand-out is left. A failure that `failures` judges passing does not come to `fail_unit`: the unit is run again in the same process after a
  wait (`failures.retry_wait`, OPS.220).

The unit that completes the last stage finishes the run; the unit that completes an earlier one queues the opening of the next
(`enqueue_open`, PERF.254): the cut of a stage is a job of its own (`run_opening_on`), with its own claim on the memory gate (`claims.CUT_MB`,
`planetgen.queue.memorygate`), so it runs when the host can give it the bulk lane to itself, in a process that is named when it fails or is
killed, and not inside the process of the last unit of the stage before.
"""

import json
import os
import resource
import time


from planetgen.datasets import fetch
from planetgen.db import store
from planetgen.queue import attemptlog, attempts, commandgaps, engine, events, failures, held, jobprofiles, ledger, planrows, redisqueue, runrecord, unitbeat, unitrates, usage, waitfor
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

UNIT_FUNCTION = "planetgen.queue.units.run_unit"
"""str: The dotted name RQ ran a unit under. The function went with RQ (OPS.235); only `row_of`, which nothing in the product calls, still reads the name."""

MAX_UNITS = 4000
"""int: The most units one stage queues; Redis memory and queuing cost follow the unit count (about 7 MB at this
many), so a stage with more work uses bigger units."""

STATIC_UNITS = 512
"""int: About how many units a stage is cut into when the work allows. The count comes from the work and never
from the number of workers, so the same work is the same units at any worker count; 512 keeps the largest
sensible pool (the 2 million-object ceiling's 95% of 64 cores) busy to the end."""



ENDING_LEASE_SECONDS = 1800
"""int: How long the process that ends a stage holds the lease (`runrecord.ending_key`) against a second attempt, at most. It gives the lease back when it is done; the lease of a process that was killed
while it held it is taken over by the next attempt of this host at once (`runrecord.take_lease`, OPS.336), and only a holder nobody can ask (another host's) is waited out for this long."""

OPEN_TRIES = 4
"""int: How many times the queuing of an opening is tried before the run fails (a Redis hiccup is not the run's end)."""

POLL_SECONDS = 0.25
"""float: How often `follow_stage` reads the run."""

ENSURE_SECONDS = 5.0
"""float: How often `follow_stage` calls its `ensure`: the wrapper's makes sure a supervisor is alive to hand the units out (`wrapper.supervisor_pump`)."""

QUIET_LINE_SECONDS = 1800.0
"""float: How long a stage may finish no unit before `follow_stage` says so in the log, and how often it says so after (OPS.253): a stage whose units are long, or wait on one another, was silent for hours."""


class RunStopped(RuntimeError):
    """The run ended (failed, was canceled or went stale) before its stage was done."""


KILLED_EXCEPTIONS = failures.KILLED_EXCEPTIONS
"""tuple[str]: The names of the exceptions with which RQ ends a unit from outside (its time limit, its worker lost): a run a unit ended with one of them was killed (OPS.144), not failed by its own code.
RQ is gone (OPS.235) and nothing raises an exception of these names today; `fail_unit` still asks."""


def job_id(run_id, stage, unit):
    """The name of a unit's job, `<run>-s<stage>-u<unit>`, which the engine is given as the unit's `job` (`engine.run`). It was the RQ job id, by which a unit was found from the run (cancel, PERF.99)."""
    return f"{run_id}-s{stage}-u{unit}"


def unit_timeout(expected_seconds=None):
    """
    The time limit RQ puts on a unit: the ceiling (`redisqueue.MAX_TIMEOUT_SECONDS`, 6 hours), whatever the stage's expected time (OPS.140). It is a backstop only: a unit
    that is dead or stuck is found by its beat (`unitwatch`, `unitstuck`) in a minute or a few, and a unit whose counter moves is never ended for taking longer than
    estimated (Boss, 11-09). `expected_seconds` is kept in the signature for the callers that name it. Never -1 (no limit).
    Nothing in the product calls this since RQ went (OPS.235): no time limit is put on a unit's job process.
    """
    return redisqueue.MAX_TIMEOUT_SECONDS


def coarsen(count, size):
    """
    The size of a piece, `size` or a whole multiple of it, that cuts `count` items into at most `MAX_UNITS` pieces: a
    stage whose cut has a fixed piece size (a chunk of tiles, a range of ids) uses this so a big galaxy makes bigger
    units rather than more than the cap, which the cut refuses (`wrapper._open`). The same `count` and `size` always give the same
    piece, whatever the number of workers.
    """
    pieces = -(-count // size) if count > 0 else 0
    return size * max(1, -(-pieces // MAX_UNITS))


def static_chunks(rows, units=STATIC_UNITS, max_rows=None):
    """
    Cuts `rows` (consecutive items, each `row[-1]` its weight) into about `units` units of about equal total
    weight, in order: the cut depends on the rows alone, so it is the same whatever number of workers takes
    them. A unit holds at most `max_rows` rows (default: any number), and never more than `MAX_UNITS` units are
    made: a cut that would make more is made coarser (about half the cap's worth by weight, and by rows).

    Returns:
        list[list]: The rows of each unit, in the order given.
    """
    rows = list(rows)
    if not rows:
        return []
    half = max(MAX_UNITS // 2 - 1, 1)
    target = sum(row[-1] for row in rows) / max(min(units, half), 1)
    limit = max(max_rows or len(rows), -(-len(rows) // half))
    chunks, current, weight = [], [], 0.0
    for row in rows:
        current.append(row)
        weight += row[-1]
        if weight >= target or len(current) >= limit:
            chunks.append(current)
            current, weight = [], 0.0
    if current:
        chunks.append(current)
    return chunks


EXPECTED_SECONDS_ARG = "expected_seconds"
"""str: The key of a unit's arguments that gives the seconds that unit alone is predicted to take, for the heartbeat judge (its expected rate, OPS.135); the time limit does not read it (`unit_timeout`)."""


def row_of(job):
    """The ledger row id (OPS.216) a unit's RQ job was queued with, or `None` for a job that has none (an opening, a run cut before the plan was rows).
    Nothing in the product calls this since RQ went (OPS.235): the launcher gives a unit its row (`launcher.Launcher._job_of`)."""
    args = getattr(job, "args", None) or ()
    return args[6] if getattr(job, "func_name", None) == UNIT_FUNCTION and len(args) > 6 else None


def run_unit_on(conn, run_id, stage, unit, kind, args, cost=None, row=None, halt=None):
    """
    A unit run on the Redis connection `conn`: `forkedjob.run` calls it in the job process the template forked (OPS.226). A unit whose run is no longer live, that is done already or that is held does
    nothing (`{"skipped": True}`); one found done whose stage was left without its end finishes that end first (`{"resumed": True}`, OPS.186).

    `halt`, when given, is a callable the engine asks between two pieces: it returns the reason the unit is to stop there (a request from the supervisor, the supervisor gone) or `None`.
    """
    live, wanted = _run_settings(conn, run_id)
    if not live:
        return {"skipped": True}
    if conn.sismember(runrecord.done_key(run_id, stage), unit):
        if stage_unended(conn, run_id, stage):          # OPS.186: the attempt that finished the stage was killed before it queued the next opening
            repair_unended_stages(conn, run_id)
            return {"resumed": True}
        return {"skipped": True}
    if held.is_held(conn, run_id, stage, unit):         # OPS.221: a unit that failed for good and is handed out again does nothing; "Retry held" lets it run again by hand
        return {"skipped": True}
    result = _relayed(conn, run_id, wanted, lambda: _do_unit(conn, run_id, stage, unit, kind, args, cost, row, halt))
    held.settle(conn, run_id)                           # a unit that ends beside a held one may have been the last thing that could run
    return result


def _run_settings(conn, run_id):
    """`(live, debug areas)` of the run for a job of it: whether it is running, and, having set the worker's GEN.599 switch to the run's
    (`fetch.set_disregard_missing_data`), the debug areas its workers relay (`""` for an ordinary run)."""
    state, disregard, debug = conn.hmget(runrecord.run_key(run_id), "state", "disregard_missing_data", "debug")
    if runrecord._s(state) != "running":
        return False, ""
    fetch.set_disregard_missing_data(bool(runrecord._s(disregard)))      # GEN.599: the run's own switch, in every worker
    return True, runrecord._s(debug) or ""


def _relayed(conn, run_id, wanted, work):
    """`work()`, with what it logs relayed to the process that started the run for a debug run (`wanted`, the areas: this worker's stdout
    goes nowhere, so the starter prints the lines as they arrive)."""
    if not wanted:
        return work()
    with log.relayed(conn, runrecord.debug_key(run_id), "" if wanted == "all" else wanted):
        return work()


def _proportional_mb(pid):
    """The memory a process holds, MB, with the pages it shares split among the processes that share them (the `Pss` of
    /proc/<pid>/smaps_rollup); 0.0 where the system does not say."""
    try:
        with open(f"/proc/{pid}/smaps_rollup", encoding="ascii") as handle:
            for line in handle:
                if line.startswith("Pss:"):
                    return int(line.split()[1]) / 1024.0                   # kilobytes
    except (OSError, ValueError):
        pass
    return 0.0


def peak_resident_mb():
    """
    What the process that ran this unit holds of the host's memory, MB (PERF.226): its own and its parent's together, shared
    pages counted once (`Pss` of the two), or, where the system does not say, the most resident memory this process has held. The parent is
    the template the job process was forked from (`template`), which holds the warm set the job shares. The measure was made for an RQ worker and its horse
    (a fork of the worker, so its resident size counted the worker's tables but not the worker's own pages beside it): the two
    measured 1,487 MB resident in the horse and 2,180 MB together.
    """
    resident = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0     # kilobytes on Linux
    return max(resident, resident_mb())


def resident_mb():
    """What this process and its parent (the template beside the job process it forked) hold now, MB, shared pages counted once (`_proportional_mb`); 0.0 where the system does not say."""
    return _proportional_mb(os.getpid()) + _proportional_mb(os.getppid())


def _profile_unit(conn, run_id, stage, unit, kind, finished, worked, peak, figures):
    """
    OPS.155: the unit's row in `job_profiles` (items, worked seconds, memory and processor, peak and average) and its figures in the stage's usage hash, which the stage's own row is
    worked out from when the stage ends (`runrecord._record_stage_time`). Best effort: a profile is not worth a unit.
    """
    if not jobprofiles.enabled():
        return
    try:
        jobprofiles.record(f"unit:{kind}", items=finished, seconds=worked, peak_mb=peak, avg_mb=figures["mem_avg_mb"], cpu_peak=figures["cpu_peak"], cpu_avg=figures["cpu_avg"],
                           seconds_peak=worked, seconds_avg=worked)
        conn.hset(runrecord.usage_key(run_id, stage), unit, json.dumps({"seconds": worked, "wall": figures["seconds"], "peak_mb": peak, "avg_mb": figures["mem_avg_mb"],
                                                                      "cpu_peak": figures["cpu_peak"], "cpu_seconds": figures["cpu_seconds"]}))
        conn.expire(runrecord.usage_key(run_id, stage), runrecord.KEEP_SECONDS)
    except Exception as exc:        # noqa: BLE001
        log.debug(f"Job profiles: unit {unit} of stage {stage} of run {run_id} was not profiled ({exc}).", area="queue")


def _do_unit(conn, run_id, stage, unit, kind, args, cost, row=None, halt=None):
    """
    Takes the attempt in the ledger (`attempts.begin`, OPS.217: the unit's attempt number is raised and written to the galaxy), does the unit (`_work_of_unit`) and writes how the attempt ended.
    An attempt that finds another has taken the unit over (`attempts.Replaced`) has rolled back, counts nothing and ends `replaced`; the other attempt's result stands. A unit run again after a
    passing failure (OPS.220) has an attempt for each run; the one that ends here is the last.
    """
    attempt = attempts.begin(conn, run_id, row, args, pid=os.getpid())
    latest = [attempt]            # `_work_of_unit` puts the attempt of each run again here
    with attemptlog.capture(conn, attempt, run_id, stage, unit, kind):        # OPS.223: a restarted attempt writes a debug log of its own
        try:
            result = _work_of_unit(conn, run_id, stage, unit, kind, args, cost, attempt, halt, latest)
        except attempts.Replaced as replaced:
            log.debug(f"Unit {unit} of stage {stage} of run {run_id} ({kind}) was replaced by a later attempt and stops: {replaced}.", area="queue")
            conn.hdel(runrecord.progress_key(run_id, stage), unit)
            if latest[0] is not None:
                latest[0].end("replaced", peak_mb=peak_resident_mb())
            return {"replaced": True}
        except BaseException as exc:
            if latest[0] is not None:
                kind_of_error, text, outcome = attempts.failure(exc)
                latest[0].end(outcome, error_kind=kind_of_error, error_text=f"[{failures.classify(exc)}]{_on(args)} {text}", stack_text=text, peak_mb=peak_resident_mb())
            raise
        if latest[0] is not None:
            latest[0].end("done" if "seconds" in result else "lost", error_kind=ledger.STOPPED if result.get("stopped") else None, peak_mb=peak_resident_mb())
    return result


SLEEP = time.sleep
"""callable: How the engine waits before it runs a unit again (a test puts its own clock here)."""


def _wait_to_retry(conn, run_id, seconds):
    """Waits `seconds`, a second at a time; returns whether the run is still live at the end (a cancel or a failure of the run in the meantime ends the wait)."""
    left = seconds
    while left > 0:
        SLEEP(min(left, 1.0))
        left -= 1.0
        if not _run_settings(conn, run_id)[0]:
            return False
    return _run_settings(conn, run_id)[0]


def _retry_attempt(conn, run_id, attempt, args, latest, exc):
    """The attempt of the next run of a unit that failed with `exc` (OPS.220): this one ends `failed`, with its kind, and the next is begun (a unit with no row has none to end or begin)."""
    if attempt is None:
        return None
    kind_of_error, text, outcome = attempts.failure(exc)
    attempt.end(outcome, error_kind=kind_of_error, error_text=f"[{failures.classify(exc)}]{_on(args)} {text}", stack_text=text, peak_mb=peak_resident_mb())
    latest[0] = attempts.begin(conn, run_id, attempt.row, args, pid=os.getpid())
    return latest[0]


def _work_of_unit(conn, run_id, stage, unit, kind, args, cost, attempt, halt=None, latest=None):
    """
    The work of one unit under its attempt. The command's pieces run under the unit's beat (`engine.run` inside `unitbeat.UnitBeat`); a failure that passes is run again after its wait (`failures.retry_wait`),
    each time under an attempt of its own, the newest of which is left in `latest`. Then the unit's figures are noted (its longest gap, its rate, its profile), the attempt is finished in the galaxy
    (`attempt.finish`), the result stored and the unit counted (`runrecord.unit_done`), and the unit that completes its stage ends it (`_end_stage`).

    Returns `{"seconds": ...}`, or `{"stopped": True}` for a unit the engine stopped between two pieces or whose run ended while it waited to run again: that unit is not done and nothing of it is counted.
    """
    started = time.monotonic()
    latest = [attempt] if latest is None else latest
    log.trace(f"unit {unit} of stage {stage} of run {run_id} starts in worker {os.getpid()}: {kind}, cost {cost}, "
              f"arguments {_short(args)}", area="queue")
    used = usage.Usage(resident_mb)         # OPS.155: the memory and processor of this unit, peak and average
    with unitbeat.UnitBeat(conn, run_id, stage, unit, resident=resident_mb, stack_file=unitbeat.stack_path(run_id, stage, unit), usage=used) as report:       # OPS.136: a thread of this horse writes the beat while the work loop only sets numbers
        retries = 0
        while True:
            try:
                result = engine.run(kind, args, report, redis=conn, run_id=run_id, stage=stage, unit=unit, job=job_id(run_id, stage, unit), attempt=attempt, halt=halt)
                break
            except engine.UnitStopped as stopped:         # OPS.191: the engine found the run no longer live between two pieces; the unit stays undone, as one a cancel stops does
                log.debug(f"Unit {unit} of stage {stage} of run {run_id} ({kind}) ends between two pieces: {stopped}.", area="queue")
                conn.hdel(runrecord.progress_key(run_id, stage), unit)
                return {"stopped": True}
            except Exception as exc:        # noqa: BLE001 -- what to do with a failure is `failures`' to say (OPS.220)
                wait = failures.retry_wait(conn, run_id, exc, retries)
                if wait is None:
                    raise
                retries += 1
                log.warning(f"Unit {unit} of stage {stage} of run {run_id} ({kind}) failed with a passing error ({type(exc).__name__}: {_short(str(exc))}); "
                            f"it is run again in {format_duration_seconds(wait)} (run again {retries} time(s) in a row).")
                runrecord.log(conn, run_id, f"unit {unit} of stage {stage} run again in {format_duration_seconds(wait)} after {type(exc).__name__}", level="warning", kind="unit.retry",
                              stage=stage)
                attempt = _retry_attempt(conn, run_id, attempt, args, latest, exc)
                with unitbeat.waiting("retry"):
                    live = _wait_to_retry(conn, run_id, wait)
                if not live:
                    conn.hdel(runrecord.progress_key(run_id, stage), unit)
                    return {"stopped": True}
        gap = report.longest_gap()
        finished, worked = report.totals()
    commandgaps.note(conn, run_id, kind, gap)       # OPS.135
    unitrates.note(conn, run_id, kind, finished, worked)        # PERF.147: how fast this command's units work, for the ETA of a unit's bar
    peak = peak_resident_mb()
    _profile_unit(conn, run_id, stage, unit, kind, finished, worked, peak, used.summary())       # OPS.155: what this kind of unit costs, kept for the self-tuning jobs (nothing reads it yet)
    seconds = time.monotonic() - started
    log.trace(f"unit {unit} of stage {stage} of run {run_id} finished its work in {format_duration_seconds(seconds)}", area="queue")
    log.flush_relayed()         # before the unit counts as done, so the starter has every line when it sees it
    if attempt is not None:
        attempt.finish()        # OPS.217: the done mark is true in the galaxy first, and only where this attempt is still the unit's (`attempts.Replaced` otherwise)
    conn.hset(runrecord.results_key(run_id, stage), unit, json.dumps(result))
    outcome = runrecord.unit_done(conn, run_id, stage, unit, cost=cost, seconds=seconds, peak_mb=peak)
    conn.hdel(runrecord.progress_key(run_id, stage), unit)
    events.emit(conn, "unit.done", run_id=run_id, stage=stage, unit=unit, done=outcome.done, seconds=round(seconds, 3))          # OPS.436
    log.trace(f"unit {unit} of stage {stage} of run {run_id} recorded; "
              f"{'it completes the stage: the next is queued' if outcome.advance else f'{outcome.done} unit(s) done'}",
              area="queue")
    if outcome.advance:
        from planetgen.queue import wrapper         # the wrapper queues units, so it imports this file
        _end_stage(conn, run_id, stage, wrapper)
    return {"seconds": seconds}


def stage_unended(conn, run_id, stage):
    """OPS.186: whether `stage` was completed (its `advanced` flag is set) and its end has not queued the next opening: the state a kill or a failure in the end leaves."""
    return bool(conn.exists(runrecord.advanced_key(run_id, stage))) and planrows.RELEASE not in planrows.ended(conn, run_id, stage)


def reopen_pending(conn, run_id):
    """
    OPS.222: queues the opening of the first stage that was never opened when the run was held (the opening job found the run not live and skipped itself, so nothing else would queue it), once the stage before
    it has ended and unless its opening row is waiting for or in the launcher's hands. Returns the index of the stage whose opening it queued, or `None`.
    """
    count = len(runrecord.declared_stages(conn, run_id))
    for index in range(count):
        if conn.exists(runrecord.opened_key(run_id, index)):
            continue
        if (index == 0 or runrecord._s(conn.hget(runrecord.stage_key(run_id, index - 1), "ended"))) and not planrows.opening_pending(conn, run_id, index):
            enqueue_open(conn, run_id, index)
            return index
        return None
    return None


def unended_stages(conn, run_id):
    """OPS.186: the stages of a live run that were completed and whose end has not queued the next opening, in order (what the reconciler of OPS.210 looks for)."""
    if runrecord._s(conn.hget(runrecord.run_key(run_id), "state")) != "running":
        return []
    count = len(json.loads(runrecord._s(conn.hget(runrecord.run_key(run_id), "stages")) or "[]"))
    return [stage for stage in range(count) if stage_unended(conn, run_id, stage)]


def repair_unended_stages(conn, run_id, wrapper=None):
    """
    OPS.186: finds the stages of the run that finished and did not advance and ends each (`_end_stage`: concludes what was not concluded, queues the opening
    that was not queued, and only that). The next hand-out of a unit that was killed there calls it for its stage (`run_unit_on`), and the supervisor's reconciler (OPS.210) calls it for
    every live run, so a stage whose end was lost is never waited on for ever.

    Returns:
        list: The indexes of the stages it ended.
    """
    if wrapper is None:
        from planetgen.queue import wrapper             # the wrapper queues units, so it imports this file
    repaired = unended_stages(conn, run_id)
    for stage in repaired:
        _end_stage(conn, run_id, stage, wrapper)
    return repaired


def _end_stage(conn, run_id, stage, wrapper, sleep=time.sleep):
    """
    What the unit that completes `stage` does for the run (PERF.172): the command's conclusion (`wrapper.conclude_stage_job`), the stage's
    statistics (`wrapper.finish_stage_job`), and the queuing of the next stage's opening (`enqueue_open`). A failure in the conclusion is the run's failure, said at
    once with the stage named (`wrapper.conclude_stage_job` ends the run `failed` and raises).

    OPS.186: idempotent and resumable. The stage's end jobs in the ledger say how far it got (`planrows.ended`: `CONCLUDE`, `FINISH` and `RELEASE`, each marked when it is done, `planrows.mark_ended`), so a
    later attempt (the retry of a unit whose process was killed here, `run_unit_on`; the supervisor's reconciler, `repair_unended_stages`) goes on from there and never concludes twice. The queuing is tried
    `OPEN_TRIES` times, and its last failure is raised. A lease
    keeps a second attempt from ending the stage beside the first. The lease names its holder (OPS.336): one left by a process that was killed here is taken over by the next attempt (the unit's retry, the
    supervisor's reconciler) at once, where it stood for `ENDING_LEASE_SECONDS` and the stage with it; and it is given back only by the process that holds it.

    A process killed after it queued the opening and before it marked `RELEASE` leaves the next attempt to find the opening queued, cutting, or done. That attempt queues nothing then
    (`_opening_under_way`, OPS.336) and only writes the mark: while the lease stood for half an hour the cut was long over when it came; taken over at once, it comes while the cut runs.
    """
    lease = runrecord.ending_key(run_id, stage)
    mine = runrecord.take_lease(conn, lease, ENDING_LEASE_SECONDS)
    if mine is None:
        return                      # another attempt is ending this stage
    try:
        got = planrows.ended(conn, run_id, stage)
        if planrows.RELEASE in got:
            return
        took = 0.0 if planrows.CONCLUDE in got else wrapper.conclude_stage_job(conn, run_id, stage)
        if planrows.FINISH not in got:
            wrapper.finish_stage_job(conn, run_id, stage, took)
        for attempt in range(OPEN_TRIES):
            try:
                if not _opening_under_way(conn, run_id, stage + 1):
                    enqueue_open(conn, run_id, stage + 1)
                break
            except Exception as exc:        # noqa: BLE001 -- a Redis hiccup is tried again; the last one is raised
                if attempt == OPEN_TRIES - 1:
                    raise
                log.warning(f"Run {run_id}: queuing the opening of stage {stage + 1} failed ({type(exc).__name__}: {exc}); trying again.")
                sleep(0.5 * 2 ** attempt)
        planrows.mark_ended(conn, run_id, stage, planrows.RELEASE)
    finally:
        runrecord.release_lease(conn, lease, mine)


def _opening_under_way(conn, run_id, index):
    """
    Whether the opening of stage `index` was queued already by an earlier attempt at the end of the stage before it (OPS.336): the stage is cut (`runrecord.opened_key`), or its opening row is waiting for or in
    the launcher's hands (`planrows.opening_pending`, the test `reopen_pending` makes). Never for an index past the last stage, which has no opening: there `enqueue_open` finishes the run.
    """
    if index >= len(runrecord.declared_stages(conn, run_id)):
        return False
    return bool(conn.exists(runrecord.opened_key(run_id, index))) or planrows.opening_pending(conn, run_id, index)


def enqueue_open(conn, run_id, index):
    """
    Queues the opening of stage `index` of the run (PERF.254, OPS.228): the cut of the stage into its units, and of each stage after it that has no units, as a job of its own that the supervisor's launcher hands out
    (`planrows.queue_opening`), claiming the lane's memory to itself (`claims.CUT_MB`). An index past the last stage only finishes the run, which needs no job (and no stage row to hang one on).
    """
    if index >= len(runrecord.declared_stages(conn, run_id)):
        _open_stage(conn, run_id, index)
        return
    planrows.queue_opening(conn, run_id, index)


def run_opening_on(conn, run_id, index):
    """
    The opening of stage `index` run on the Redis connection `conn` by a job process the launcher forked (OPS.228; `forkedjob.run_opening` calls it). A run that is no longer live, or a stage already opened, is
    left alone. Returns `{"opened": True}` or `{"skipped": True}`.
    """
    live, wanted = _run_settings(conn, run_id)
    if not live or conn.exists(runrecord.opened_key(run_id, index)):
        return {"skipped": True}
    return _relayed(conn, run_id, wanted, lambda: _open_stage(conn, run_id, index))


def _open_stage(conn, run_id, index):
    """
    Queues stage `index` (`wrapper.advance`: the cut of the stage, and of each stage after it that has no units, or the end of the run past the last) and marks the stage opened. A failure there
    fails the run, with the stage named, and is raised again.
    """
    from planetgen.queue import wrapper         # the wrapper queues units, so it imports this file
    try:
        wrapper.advance(conn, run_id, index)
    except Exception as exc:
        runrecord.finish_run(conn, run_id, "failed", error=f"stage {wrapper.stage_label(conn, run_id, index)} could not "
                                                           f"start: {type(exc).__name__}: {exc}")
        raise
    conn.set(runrecord.opened_key(run_id, index), 1, ex=runrecord.KEEP_SECONDS)     # OPS.187: from here a failure RQ reports for this job is not the run's
    log.flush_relayed()
    return {"opened": True}


def _short(value, limit=300):
    """`value` as JSON text for a log line, cut to `limit` characters with its whole length said."""
    text = json.dumps(value, default=str)
    return text if len(text) <= limit else text[:limit] + f"... ({len(text)} chars)"


TABLE_KINDS = frozenset({"scatter-mass", "scatter-luminosity", "scatter-backfill", "scatter-band", "generate-start-sector",
                         "generate-neighborhood", "generate-sectors", "generate-unplaced-sector"})
"""frozenset: The commands whose units draw stars from the bright-star sampling tables (PERF.226), so a unit of one is forked
from the template that holds the tables built (`jobhost.template_key`: `tables`, whose warm set is `warm_star_tables`); any other unit is forked from a
template without them. `generate-system` is not one
(PERF.266): a one-off system draws its star from the generator's own laws and never reads a sampling table, and building them all at the
start of its process took 56 s on a cold table cache (a fresh checkout) for nothing."""


def warm_star_tables():
    """Builds the sampling table of every population at the sectors' floor (PERF.42, PERF.226) in the process that calls it: the `tables`
    template (`jobhost.WARM_SETS`), so that every job forked from it starts with them, for the units that draw stars (`TABLE_KINDS`). Opens no connection."""
    from planetgen import tuning
    from planetgen.generation import star_population
    for population in star_population.POPULATIONS:
        star_population.warm_bins(tuning.BRIGHT_STAR_MIN_LUMINOSITY_SOL, population)


LABEL_ITEMS_SHOWN = 4
"""int: How many of a unit's sectors its label names (a sector unit has one; a run of them is named by its first and its count)."""


def unit_label(args):
    """
    What the unit works on, in words, for the text of its failure (OPS.285): the sectors of an `items` list of flat `shell, band, wedge` triples as their addresses (`12/3/0`, `seed.address_text`), or the ids of a
    `low`, `high` range. A failure's text then names its own address after the stage ended and its item file went; empty for a unit that names neither. Never raises.
    """
    try:
        if not isinstance(args, dict):
            return ""
        items = args.get("items")
        if isinstance(items, (list, tuple)) and items and len(items) % 3 == 0:
            from planetgen.galaxy import seed
            places = [seed.address_text(tuple(items[start:start + 3])) for start in range(0, len(items), 3)]
            shown = ", ".join(places[:LABEL_ITEMS_SHOWN]) + (f" and {len(places) - LABEL_ITEMS_SHOWN} more" if len(places) > LABEL_ITEMS_SHOWN else "")
            return f"sector{'s' if len(places) > 1 else ''} {shown}"
        if isinstance(args.get("low"), int) and isinstance(args.get("high"), int):
            return f"ids {args['low']:,} to {args['high']:,}"
    except Exception as exc:  # noqa: BLE001 -- the label is an addition to a failure's text, which is said without it
        log.swallowed("queue/units", "unit_label", exc)
    return ""


def _on(args):
    """` (on sector 12/3/0)` for a failure's text: where the unit was working, or empty."""
    label = unit_label(args)
    return f" (on {label})" if label else ""


def fail_unit(connection, run_id, stage, unit, kind, retries_left, exc_type, exc_value, _traceback, row=None, args=None):
    """
    What a unit's failure does to its run (`forkedjob.run` calls it when the unit raises): the run fails with the unit and the error recorded, unless the
    unit's result is stored and counted already. `row` is the unit's row in the job ledger: a unit that has one is held for a person instead (OPS.221, `held.hold_unit`) and the run goes on.
    `args` are the unit's own arguments: the text of the failure names where the unit was working (`unit_label`, OPS.285).
    Returns whether the unit failed for good (the run was failed or the unit held).
    """
    unqueued = ""
    where_on = _on(args)
    if connection.sismember(runrecord.done_key(run_id, stage), unit):
        unended = stage_unended(connection, run_id, stage) and runrecord._s(connection.hget(runrecord.run_key(run_id), "state")) == "running"
        if not unended or (retries_left or 0) > 0:
            # OPS.186: with the stage's end unfinished, a retry left is what finishes it (`run_unit_on` resumes it); with none left the run fails below
            log.debug(f"Unit {unit} of stage {stage} of run {run_id} was done when RQ failed it ({exc_type.__name__}: "
                      f"{exc_value}); the run goes on.")
            return False
        unqueued = " (the stage was finished but the opening of the next could not be queued)"
    from planetgen.queue import wrapper             # the wrapper queues units, so it imports this file
    stage_name = wrapper.stage_name(connection, run_id, stage)
    # OPS.162: the failure reaches error.log with the run, stage, unit and kind beside the traceback (RQ's own copy has none of them)
    log.record_error("queue", f"Unit {unit} of stage {stage_name}{where_on} failed: {exc_type.__name__}: {exc_value}",
                     exc_info=(exc_type, exc_value, _traceback), run_id=run_id, stage=stage, stage_name=stage_name, unit=unit, kind=kind)
    if row is not None and not unqueued:
        # OPS.221: a unit with a row in the ledger is held for a person; the rest of the run goes on, and the run is held when nothing more can run
        held.hold_unit(connection, run_id, stage, unit, row, f"{exc_type.__name__}: {exc_value}{where_on}{held.where(_traceback)}", killed=exc_type.__name__ in KILLED_EXCEPTIONS)
        return True
    runrecord.finish_run(connection, run_id, "failed",
                         error=f"unit {unit} of stage {stage_name}{where_on} failed{failures.describe(connection, run_id, exc_value)}: "
                               f"{exc_type.__name__}: {exc_value}{unqueued}", killed=exc_type.__name__ in KILLED_EXCEPTIONS)
    return True


def _progress(conn, run_id, stage):
    """`{unit: (done, estimate)}` of the units reporting now (OPS.136: read from the beat record of each)."""
    found = {}
    for unit, raw in conn.hgetall(runrecord.progress_key(run_id, stage)).items():
        record = unitbeat.parse(raw)
        if record is None:
            continue
        try:
            done, estimate = float(record["done"]), float(record["estimate"])
            if estimate > 0.0:        # a unit that has not said how much work it has is on the beat record but has no bar
                found[int(unit)] = (done, estimate)
        except (KeyError, ValueError, TypeError):
            continue
    return found


def _step_now(conn, run_id, stage, seen):
    """
    The second-level count of the stage as one (OPS.192): `{"name", "done", "total", "units"}` (`units` the working units behind the count) for the units still working, from the beat records. The count is the first working unit's
    step; the units that are in a step of the same name add their counts to it (four units each removing their share of a table are one count of the table). `None` where no working
    unit is in a step.
    """
    found = {}
    for unit, raw in conn.hgetall(runrecord.progress_key(run_id, stage)).items():
        record = unitbeat.parse(raw)
        if record is None or not record.get("step"):
            continue
        try:
            number = int(unit)
            if number not in seen:
                found[number] = (str(record["step"]), float(record.get("step_done") or 0.0), float(record.get("step_total") or 0.0))
        except (ValueError, TypeError):
            continue
    if not found:
        return None
    name = found[min(found)][0]
    same = [counts for counts in found.values() if counts[0] == name]
    return {"name": name, "done": sum(counts[1] for counts in same), "total": sum(counts[2] for counts in same), "units": len(same)}


def follow_stage(conn, run_id, stage, units, on_result, on_progress=None, ensure=None, clock=time.monotonic,
                 sleep=time.sleep, on_debug=None, touch=True, on_step=None):
    """
    Follows stage `stage` of the run until its `units` units are done: calls `on_result(unit, result)` once for
    each as it finishes and `on_progress(unit, done, estimate)` for those still working, and `ensure()` every
    `ENSURE_SECONDS` (the wrapper's makes sure a supervisor is alive, `wrapper.supervisor_pump`), and `on_debug()` at every poll and when the stage ends
    (a debug run prints the lines its workers relayed, `planetgen.util.log.RelayReader`).

    Args:
        touch (bool): Whether this process says the run is alive (`runrecord.touch`) at every poll. The process that
            started the run does; one that only watches it (`wrapper.follow`, PERF.235) does not, so a run whose own
            process is gone is not taken for a live one on its account.

        on_step (callable, optional): `on_step(step)` at every poll with the stage's second-level count (`_step_now`: `{"name", "done", "total"}`, or `None` when no unit is in one), and once with
            `None` when the stage ends, so a display that drew it can take it down (OPS.192).

    Raises:
        RunStopped: The run is no longer live and the stage is not complete (a unit failed, or it was canceled).
    """
    try:
        _follow(conn, run_id, stage, units, on_result, on_progress, ensure, clock, sleep, on_debug, touch, on_step)
    finally:
        if on_step is not None:
            on_step(None)


def _gate_note(conn, seen, units):
    """` ` and the gate's figures (`memorygate.gate_words`) when units are still to start, so a stage that runs fewer units than it has workers says what limits it (OPS.270); `""` when the gate cannot be read."""
    if seen >= units:
        return ""
    from planetgen.queue import memorygate
    try:
        return f" ({memorygate.gate_words(conn)})"
    except Exception as exc:  # noqa: BLE001 -- the note is an addition to a line that is said anyway
        log.swallowed("queue/units", "_gate_note", exc)
        return ""


def _limit_note(conn, run_id, stage, seen, units):
    """` Held back: ` and what the supervisor says holds the stage's units from starting (`launcher.Launcher._publish_limits`: the stage's own limit, or the gate's reason for the units that wait), so the line names the limit; `""` when none is said."""
    if seen >= units:
        return ""
    try:
        said = conn.get(runrecord.limit_key(run_id, stage))
    except Exception as exc:  # noqa: BLE001 -- the note is an addition to a line that is said anyway
        log.swallowed("queue/units", "_limit_note", exc)
        return ""
    return f" Held back: {runrecord._s(said)}." if said else ""


def _quiet_line(conn, run_id, stage, units, seen, quiet_for):
    """The line the log gets when a stage has finished no unit for `quiet_for` seconds (OPS.253): how long, how many units are done, and what the running ones are doing."""
    from planetgen.queue import runview, unitwatch, wrapper
    cause = runview.stall_cause(unitwatch.read(conn, run_id, stage))
    return f"Stage '{wrapper.stage_name(conn, run_id, stage)}': no unit has finished for {format_duration_seconds(quiet_for)}; {seen} of {units} units are done" + (f", the others: {cause}." if cause else ".") + _limit_note(conn, run_id, stage, seen, units) + _gate_note(conn, seen, units)


def _follow(conn, run_id, stage, units, on_result, on_progress, ensure, clock, sleep, on_debug, touch, on_step=None):
    """
    The loop of `follow_stage` (see there). Each poll it hands on the units newly done (`drain`) and ends when all are; raises `RunStopped` when the run is no longer live; reports the progress and the step
    of the units still working; says so in the log when no unit has finished for `QUIET_LINE_SECONDS`; and calls `ensure` every `ENSURE_SECONDS`.
    """
    seen = set()
    last_ensure = float("-inf")
    last_finish = last_said = clock()

    def drain():
        """Hands `on_result` each unit that is done and was not seen yet, in unit order, with its stored result, and notes when a unit last finished."""
        nonlocal last_finish
        done = {int(unit) for unit in conn.smembers(runrecord.done_key(run_id, stage))} - seen
        if done:
            ordered = sorted(done)
            for unit, raw in zip(ordered, conn.hmget(runrecord.results_key(run_id, stage), ordered)):
                on_result(unit, json.loads(runrecord._s(raw)))
            seen.update(ordered)
            last_finish = clock()

    last_said_box = [last_said]
    last_ensure_box = [last_ensure]

    def poll():
        """One look at the run: True when every unit is done. The reads are of Redis, which may be away; `waitfor.retrying` waits it out (OPS.438)."""
        nonlocal last_finish
        if touch:
            runrecord.touch(conn, run_id)
        drain()
        if on_debug is not None:
            on_debug()
        if len(seen) >= units:
            return True
        state = runrecord.run_state(conn, run_id)
        if state not in runrecord.LIVE_STATES:
            drain()         # the last units may have finished between the two reads
            if on_debug is not None:
                on_debug()
            if len(seen) >= units:
                return True
            error = runrecord._s(conn.hget(runrecord.run_key(run_id), "error"))
            raise RunStopped(error or f"the run {state} before the stage was done")
        if on_progress is not None:
            for unit, (done, estimate) in _progress(conn, run_id, stage).items():
                if unit not in seen:
                    on_progress(unit, done, estimate)
        if on_step is not None:
            on_step(_step_now(conn, run_id, stage, seen))
        now = clock()
        if now - max(last_finish, last_said_box[0]) >= QUIET_LINE_SECONDS:
            last_said_box[0] = now
            log.normal(_quiet_line(conn, run_id, stage, units, len(seen), now - last_finish))
        if ensure is not None and clock() - last_ensure_box[0] >= ENSURE_SECONDS:
            last_ensure_box[0] = clock()
            ensure()
        return False

    while not waitfor.retrying(poll, f"following the stage {stage} of run {run_id}", sleep=sleep, clock=clock):
        sleep(POLL_SECONDS)
