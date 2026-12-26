# planetgen/api/workqueue.py

"""
Admin endpoints behind the work queue page (ADM.10, `web/queue_page.py`), reading and controlling the runs in Redis
(PERF.99, `planetgen/queue/runrecord.py`): the queue's state (workers active, the server's load, the run that owns the
machine, the whole-queue pause), the runs with their stages, and the controls on them (cancel, clear a run that stopped
answering, delete a finished one). Every route needs a logged-in admin past the forced credential change; every change
is written to the audit and activity logs (`audit`).

Beside those: what each running unit of a run is doing (OPS.138, `/<id>/units`) and the jobs that belong to no run
(OPS.142, `/jobs`); the job ledger's history of the runs and of one run's jobs (OPS.224, `/history`, `/<id>/jobs`);
carrying a held run on (OPS.221, the `retry-held` control); stopping everything and letting it start again (PERF.186,
on `/queue`); the phases of the cache warm-up (PERF.141, `/warm`); the supervisor process (OPS.214, `/supervisor`); why
jobs have not started (OPS.233, `/waiting`); and what the queue has learned about each kind of job, with the pins an
admin sets (OPS.158, `/tuning`).

Rerunning a run (Retry) starts a Generate page job, so it lives with the page (`web/queue_page.py`), not here.
"""

import json
import re
import time

from flask import Blueprint, Response, g, jsonify, request, stream_with_context

from planetgen.queue import controls, eventstream, held, jobbeat, jobview, ledger, planrows, load as systemLoad, pause as queuePause, profileclaim, redisqueue, runcontrol, runrecord, runview, stopall, supervisor, unitwatch, waiting, warmphases
from planetgen.util import log, sse

from .authz import audit, require_admin
from .common import ApiError, get_control_db, require_json_body
from .routes import _paginate
from .schemas import QueueAction, RunAction, TuningAction, parse_body

PAUSE_WAIT_SECONDS = 5.0
"""float: How long the Queue page's Pause and Resume wait for the supervisor to answer before they do it themselves."""

bp = Blueprint("workqueue", __name__, url_prefix="/api/admin/work")
"""flask.Blueprint: This module's routes, under `/api/admin/work` (registered by `planetgen/web/app.py`'s
`create_app`)."""

EVENTS_SHOWN = 300
"""int: How many of a run's last events its detail carries."""


def _connection():
    """A Redis client that answers, or `None`."""
    try:
        connection = redisqueue.connect()
        connection.ping()
        return connection
    except Exception as exc:  # noqa: BLE001 -- any connection failure
        log.swallowed("api/workqueue", "_connection", exc)
        return None


def _run_id(value):
    """`value` when it has the shape of a run id (`runrecord.RUN_ID_RE`); otherwise the 404 an unknown run gets."""
    if not isinstance(value, str) or not runrecord.RUN_ID_RE.match(value):
        raise ApiError("No such run.", 404)
    return value


def _status(connection, now):
    """The queue's state for the page: the pause, the run that owns the machine and whether it has gone quiet, the
    workers and the runs live now."""
    paused = queuePause.state(connection)
    holder = runrecord.active_run(connection)
    held = runrecord.read_run(connection, holder) if holder else None
    live = [run_id for kind in runrecord.KINDS for run_id in [runrecord.active_run(connection, kind)] if run_id]
    heard = None if held is None else max(now - (held["updated"] or held["started"] or now), 0.0)
    return {
        "paused": paused["paused"], "paused_by": paused["by"], "paused_at": paused["at"],
        "holder": holder, "holder_title": held["title"] if held else None, "heartbeat_age_s": heard,
        "stale": runrecord.is_stale(held, now) if held else False,
        "workers_active": controls.running_units(connection),
        "runs_active": len(live),
    }


@bp.route("")
@require_admin(fresh=True)
def work():
    """
    `GET /api/admin/work[?limit=&offset=]` -- the queue and one page of runs, newest first: `{"available", "status":
    {...`_status`, "load": systemLoad.load_average()}, "items": [`runview.summary`], "total", "limit", "offset"}`.
    `available` is false (and the rest empty) when no Redis server answers. `stopped` is the stop-all hold
    (`stopall.state()`), given either way.
    """
    limit, offset = _paginate(request.args)
    load = systemLoad.load_average()
    connection = _connection()
    if connection is None:
        return jsonify({"available": False, "status": {"load": load}, "stopped": stopall.state(), "items": [],
                        "total": 0, "limit": limit, "offset": offset})
    now = time.time()
    status = _status(connection, now)
    status["load"] = load
    ids = runrecord.recent_runs(connection, limit=10_000)
    items = []
    for run_id in ids[offset:offset + limit]:
        run = runrecord.read_run(connection, run_id)
        if run is not None:
            items.append(runview.summary(run, now, runview.cause_of_stalled(connection, run, now)))
    return jsonify({"available": True, "status": status, "stopped": stopall.state(), "items": items,
                    "total": len(ids), "limit": limit, "offset": offset})


DATABASE_RE = re.compile(r"^[A-Za-z0-9_$]{1,64}$")
"""re.Pattern: A database name as `GET /api/admin/work/warm` takes it."""


@bp.route("/warm")
@require_admin()
def warm():
    """
    `GET /api/admin/work/warm?database=NAME` -- what the cache warm-up has done on that database, phase by phase
    (`warmphases.read`, PERF.141): `{"available", "run", "phases": [{"name", "text", "families", "state",
    "state_text", "line", "built", "cached", "left_out", "seconds", "started_at", "finished_at"}], "auto":
    {"enabled", "wanted", "holder"}}`.
    """
    database = request.args.get("database") or ""
    if not DATABASE_RE.match(database):
        raise ApiError("`database` must name a database.", 400)
    from planetgen.web import warmup    # the phases are the web layer's (`planetgen warm` builds them)
    return jsonify(warmphases.read(database, warmup.PHASES))


@bp.route("/<run_id>")
@require_admin(fresh=True)
def run_detail(run_id):
    """
    `GET /api/admin/work/<id>` -- one run with its stages and the last events of its log:
    `{"run": `runview.detail`, "events": [{"id", "t", "level", "kind", "message"}], "log": bool}`; an event also holds the
    `stage` (from 0), `stages`, `unit` and `seconds` it was logged with, when it has them, which is what
    `runrecord.event_record` makes a log record of, so a page draws the same line the download holds (UX.123). `log` is
    whether the log can be downloaded (`/log`).
    """
    run_id = _run_id(run_id)
    connection = _connection()
    run = runrecord.read_run(connection, run_id) if connection is not None else None
    if run is None:
        raise ApiError("No such run.", 404)
    events = runrecord.last_events(connection, run_id, EVENTS_SHOWN)
    now = time.time()
    return jsonify({"run": runview.detail(run, now, runview.cause_of_stalled(connection, run, now)), "log": True,
                    "events": [{"id": entry_id, "t": float(fields.get("t", 0)), "level": fields.get("level", "info"),
                                "kind": fields.get("kind", "log"), "message": fields.get("message", ""),
                                **{name: fields[name] for name in runrecord.EVENT_FIELD_NAMES if name in fields}}
                               for entry_id, fields in events]})


@bp.route("/jobs", methods=["GET"])
@require_admin()
def running_jobs():
    """
    `GET /api/admin/work/jobs` -- the jobs that are not units of a run and are running, from their beats (OPS.142): `{"jobs": [{"kind" ("api" or "tile-prefetch"), "job", "label",
    "state" ("working" or "dead"), "reason", "phase", "running_seconds", "beat_age_seconds"}]}`, the longest running first. A job that died stays listed, as `dead`, for an hour.
    """
    connection = _connection()
    if connection is None:
        return jsonify({"jobs": [], "available": False})
    return jsonify({"jobs": jobbeat.states(connection), "available": True})


@bp.route("/<run_id>/units")
@require_admin()
def run_units(run_id):
    """
    `GET /api/admin/work/<id>/units` -- what each running unit of the run is doing (OPS.138): `{"units": [{"stage", "unit", "state", "severity", "reason", "actionable", "agreed",
    "counter", "rate", "projected_finish_seconds", "still_seconds", "over_limit", "phase", "waiting_on", "done", "estimate", "restarts", "resident_mb", "beat_age_seconds",
    "running_seconds", "progress", "step"}]}`, as the process that follows the run last judged them (`unitwatch`, the judge of `beatjudge`). `progress` is the unit's own bar (PERF.147, `taskprogress.as_dict`: `show` once the unit is expected or has been running over 15 s, `percent`,
    `eta_seconds`, `source` stored, blended or live). `step` is what the unit counts inside its own count (OPS.192): `{"name", "done", "total", "progress"}` with its own bar, or `null`. `state` is `working`, `slow`, `waiting`, `quiet`, `looping` or `dead`; only the stage being followed has units, and a run that is over has none.
    """
    run_id = _run_id(run_id)
    connection = _connection()
    run = runrecord.read_run(connection, run_id) if connection is not None else None
    if run is None:
        raise ApiError("No such run.", 404)
    units = [{"stage": index, "unit": unit, **shown} for index in range(len(run["stages"])) for unit, shown in sorted(unitwatch.read(connection, run_id, index).items())]
    return jsonify({"units": units})


def _control(connection=None, run_id=None):
    """The ledger's control connection: the one that holds the run's rows, or the configured one for the history of every run."""
    from planetgen.db import store
    if run_id is not None:
        return planrows.control_connection(connection, run_id)
    return store.get_control_connection(store.control_mysql_config())


def _one_of(name, allowed):
    """The query parameter `name`, `None` when it is not given or empty; a 400 for a value that is not one of
    `allowed`."""
    value = request.args.get(name) or None
    if value is not None and value not in allowed:
        raise ApiError(f"`{name}` is one of {', '.join(allowed)}.", 400)
    return value


_NAME_RE = re.compile(r"^[A-Za-z0-9_.:-]{1,160}$")
"""re.Pattern: A stage key, command name, kind or galaxy name as the ledger's filters take it."""


def _name(name):
    """The query parameter `name`, `None` when it is not given or empty; a 400 for a value that does not fit
    `_NAME_RE`."""
    value = request.args.get(name) or None
    if value is not None and not _NAME_RE.match(value):
        raise ApiError(f"`{name}` is not a valid name.", 400)
    return value


@bp.route("/history")
@require_admin()
def history():
    """
    `GET /api/admin/work/history[?state=&kind=&galaxy=&limit=&offset=]` -- the runs the job ledger holds (OPS.224, `jobview.history`), newest first: `{"available", "total", "items":
    [{"id", "kind", "galaxy", "state", "held_reason", "created", "started", "finished", "jobs": {state: n}, "attempts"}], "limit", "offset"}`. `state` is one of the ledger's run states.
    """
    limit, offset = _paginate(request.args)
    filters = {"state": _one_of("state", ledger.RUN_STATES), "kind": _name("kind"), "galaxy": _name("galaxy")}
    try:
        control = _control()
    except Exception as exc:  # noqa: BLE001 -- no control database: the page says the ledger is not there
        log.swallowed("api/workqueue", "history", exc)
        return jsonify({"available": False, "total": 0, "items": [], "limit": limit, "offset": offset})
    try:
        found = jobview.history(control, limit=limit, offset=offset, **filters)
    finally:
        control.close()
    return jsonify({"available": True, **found, "limit": limit, "offset": offset})


def _ledger_run(run_id):
    """`(redis, run's engine_runs id)` of the run `run_id`, or a 404 for a run that is unknown or has not been cut yet (it has no rows)."""
    connection = _connection()
    if connection is None or runrecord.read_run(connection, run_id) is None:
        raise ApiError("No such run.", 404)
    engine = jobview.engine_run(connection, run_id)
    if engine is None:
        raise ApiError("This run has no jobs in the ledger yet.", 404)
    return connection, engine


@bp.route("/<run_id>/jobs")
@require_admin()
def run_jobs(run_id):
    """
    `GET /api/admin/work/<id>/jobs[?state=&stage=&command=&limit=&offset=]` -- the run's jobs from the ledger, in the order they were planned (OPS.224, `jobview.jobs`): `{"engine_run", "counts":
    {state: n}, "total", "items": [{"id", "stage", "command", "item", "state", "attempts", "class", "claim_mb", "waits", "last", "created", "updated"}], "limit", "offset"}`. `waits` says why a job
    that is not running is not: the gate's reason, a retry hold, or what it needs. `state` is one of the ledger's job states.
    """
    run_id = _run_id(run_id)
    limit, offset = _paginate(request.args)
    filters = {"state": _one_of("state", ledger.JOB_STATES), "stage": _name("stage"), "command": _name("command")}
    connection, engine = _ledger_run(run_id)
    control = _control(connection, run_id)
    try:
        found = jobview.jobs(control, engine, time.time(), limit=limit, offset=offset, **filters)
    finally:
        control.close()
    return jsonify({**found, "limit": limit, "offset": offset})


@bp.route("/<run_id>/jobs/<job_id>")
@require_admin()
def run_job(run_id, job_id):
    """`GET /api/admin/work/<id>/jobs/<job id>` -- one job of the run with every attempt it has had (OPS.224, `jobview.job`): the job as `jobs` gives it, `arguments` and `attempt_rows`."""
    run_id = _run_id(run_id)
    if not runrecord.LEDGER_JOB_ID_RE.match(job_id):
        raise ApiError("No such job.", 404)
    connection, engine = _ledger_run(run_id)
    control = _control(connection, run_id)
    try:
        found = jobview.job(control, engine, int(job_id), time.time())
    finally:
        control.close()
    if found is None:
        raise ApiError("No such job.", 404)
    return jsonify(found)


@bp.route("/<run_id>/log")
@require_admin(fresh=True)
def run_log(run_id):
    """`GET /api/admin/work/<id>/log` -- the run's whole log as `{"text": ...}`, one line to an event: from Redis while its
    record lasts, else the file kept in the jobs directory (the last `runcontrol.KEEP_LOGS`)."""
    run_id = _run_id(run_id)
    connection = _connection()
    if connection is not None and runrecord.read_run(connection, run_id) is not None:
        text = runrecord.log_text(connection, run_id)
    else:
        path = runcontrol.log_path(run_id)
        try:
            with open(path, "r", encoding="utf-8") as handle:
                text = handle.read()
        except (OSError, TypeError):
            raise ApiError("No such run.", 404) from None
    return jsonify({"text": text})


@bp.route("/<run_id>/control", methods=["POST"])
@require_admin(fresh=True)
def control(run_id):
    """
    `POST /api/admin/work/<id>/control` `{"action": "cancel"|"clear"|"retry-held"}`. `retry-held` carries a run held for a person on (OPS.221: its held units are queued again, `held.retry_held`) and returns `{"ok",
    "requeued"}`; 409 when another run owns the machine. Cancel stops a live run now (its waiting units are
    taken off the queue, its started ones sent the stop command, the machine is freed); clear ends a run that has stopped
    answering (`runcontrol.is_clearable`) and frees the machine. Returns `{"ok": bool, "canceled", "stopped"}`: false
    when the run is over or, for clear, still answering.
    """
    action = parse_body(RunAction, require_json_body()).action
    run_id = _run_id(run_id)
    connection = _connection()
    if connection is None:
        raise ApiError("Redis is not answering.", 503)
    run = runrecord.read_run(connection, run_id)
    if run is None:
        raise ApiError("No such run.", 404)
    who = g.admin_user["username"]
    if action == "retry-held":
        try:
            carried = held.retry_held(connection, run_id, who=who)
        except runrecord.Busy as exc:
            raise ApiError(str(exc), 409) from exc
        if carried is not None:
            audit("work.retry-held", target=f"run:{run_id}", detail=f"{carried['requeued']} units; {run['title'][:150]}")
        return jsonify({"ok": carried is not None, **(carried or {})})
    stopped = (runcontrol.cancel_run if action == "cancel" else runcontrol.clear_run)(connection, run_id, who=who)
    if stopped is not None:
        audit(f"work.{action}", target=f"run:{run_id}", detail=run["title"][:200])
    return jsonify({"ok": stopped is not None, **(stopped or {})})


@bp.route("/<run_id>/delete", methods=["POST"])
@require_admin(fresh=True)
def delete(run_id):
    """`POST /api/admin/work/<id>/delete` deletes a finished run's record. `{"ok": bool}`: false for a live run."""
    run_id = _run_id(run_id)
    connection = _connection()
    if connection is None:
        raise ApiError("Redis is not answering.", 503)
    ok = runrecord.delete_run(connection, run_id)
    if ok:
        audit("work.delete", target=f"run:{run_id}")
    return jsonify({"ok": ok})


@bp.route("/clear-finished", methods=["POST"])
@require_admin(fresh=True)
def clear_finished():
    """`POST /api/admin/work/clear-finished` deletes every finished run's record (ADM.41). `{"cleared": <count>}`;
    live runs stay."""
    connection = _connection()
    if connection is None:
        raise ApiError("Redis is not answering.", 503)
    cleared = runcontrol.clear_finished(connection)
    if cleared:
        audit("work.clear", detail=f"{cleared} finished runs")
    return jsonify({"cleared": cleared})


@bp.route("/clear-all", methods=["POST"])
@require_admin(fresh=True)
def clear_all():
    """`POST /api/admin/work/clear-all` cancels every run that is not over, held ones included, and deletes every run's record. `{"canceled": <count>, "cleared": <count>}`."""
    connection = _connection()
    if connection is None:
        raise ApiError("Redis is not answering.", 503)
    canceled, cleared = runcontrol.clear_all(connection, who=g.admin_user["username"])
    audit("work.clear", detail=f"all runs: {canceled} canceled, {cleared} deleted")
    return jsonify({"canceled": canceled, "cleared": cleared})


@bp.route("/queue", methods=["POST"])
@require_admin(fresh=True)
def queue():
    """
    `POST /api/admin/work/queue` `{"action": "pause"|"resume"|"stop-all"|"resume-all"}` pauses
    the whole queue (the workers of the generation and maintenance lanes take no job
    until it's resumed; running tasks finish; PERF.152) or resumes it. `{"ok": bool}`: false when it
    already was.

    `stop-all` (PERF.186, `stopall.stop_all`) stops everything: the hold, every run and job canceled, every queue
    emptied, every planetgen worker and command process on the host ended, and nothing starts until `resume-all`
    lifts the hold. It works with no Redis answering. `{"ok": true, "summary": {"runs", "queued", "job", "killed",
    "survivors", "already"}}`; `resume-all` returns `{"ok": whether it was stopped}`.
    """
    action = parse_body(QueueAction, require_json_body()).action
    if action == "stop-all":
        summary = stopall.stop_all(g.admin_user["username"], connection=_connection())
        audit("work.queue.stop-all", target="queue",
              detail=f"{summary['runs']} runs, {summary['queued']} queued, {summary['killed']} processes")
        return jsonify({"ok": True, "summary": summary})
    if action == "resume-all":
        ok = stopall.resume_all(_connection())
        if ok:
            audit("work.queue.resume-all", target="queue")
        return jsonify({"ok": ok})
    connection = _redis()
    who = g.admin_user["username"]
    asked = controls.ask(connection, action, who, wait=PAUSE_WAIT_SECONDS)          # OPS.234: the supervisor writes the flag and notes it as its act; with none alive the page does it
    if asked is not None and not asked.get("pending"):
        ok = bool(asked.get("ok"))
    elif action == "pause":
        ok = queuePause.pause(who, connection)
    else:
        ok = queuePause.resume(connection)
    if ok:
        audit(f"work.queue.{action}", target="queue")
    return jsonify({"ok": ok})


def _redis():
    """A Redis client that answers, or a 503 that says why none does (`_connection` is the same without the error,
    for the routes that still have an answer without Redis)."""
    try:
        connection = redisqueue.connect()
        connection.ping()
    except Exception as exc:  # noqa: BLE001 -- any connection failure
        raise ApiError(f"Redis is not answering: {exc}", 503) from exc
    return connection


@bp.route("/supervisor", methods=["GET"])
@require_admin()
def supervisor_state():
    """`GET /api/admin/work/supervisor` -- the supervisor process (OPS.214): `alive` and, while it is, `pid`, `since`, `turn_at` (Unix seconds) and `turns`; `recent`, its latest acts newest
    first, each `at`, `what` and `reason`. While the turns of one of its duties are failing it also has `failing` (OPS.357): each `duty`, `cause`, `since` (Unix seconds) and `turns`. A poll of it
    starts nothing (OPS.434): `alive` is false while the engine is not running."""
    connection = _redis()
    return jsonify(supervisor.overview(connection))


@bp.route("/events", methods=["GET"])
@require_admin()
def engine_events():
    """`GET /api/admin/work/events` -- the engine's live event stream (OPS.436, `queue/eventstream.py`), as Server-Sent Events: a `snapshot` first (the engine's sign of life and the live runs with their counts), then each
    `engine` event as it happens, `resync` when the client's `Last-Event-ID` is older than the capped stream holds, `down` when Redis does not answer. The response ends by itself after `eventstream.SECONDS`; the
    browser reconnects with its last id and misses nothing. `?last=` stands for the header where a client cannot set it."""
    try:
        connection = _redis()
    except ApiError:
        connection = None
    last = request.headers.get("Last-Event-ID") or request.args.get("last") or None

    def body():
        if connection is None:
            yield sse.retry(eventstream.RETRY_MILLISECONDS)
            yield sse.frame("down", json.dumps({"reason": "Redis does not answer", "poll_seconds": eventstream.POLL_FALLBACK_SECONDS}))
            return
        yield from eventstream.stream(connection, last)

    response = Response(stream_with_context(body()), mimetype="text/event-stream")
    response.headers["Cache-Control"] = "no-store"
    response.headers["X-Accel-Buffering"] = "no"          # nginx: pass events through
    return response


@bp.route("/waiting", methods=["GET"])
@require_admin()
def waiting_state():
    """`GET /api/admin/work/waiting` -- why jobs have not started (OPS.233, `queue/waiting.py`): `classes` (for each job class with a job not started: `waiting` and `ready` counts, the age of the
    oldest of each in seconds, `retry_in_seconds`, `reasons` as `{reason, count}`, `more`), `started` (each class's starts in the last hour: `count`, `median_seconds`, `longest_seconds`) and `gate`
    (the memory gate's figures in words) and `light` (the site's light jobs not started, UX.320: `lanes` with `lane`, `count`, `oldest_seconds`, `deadline_seconds`, `reasons` and `functions`, `total`, `shown`; `None` when Redis does not answer)."""
    body = waiting.overview(get_control_db())
    try:
        body["light"] = waiting.light_overview(_redis())
    except ApiError:
        body["light"] = None             # Redis is down: the ledger's half of the answer still stands
    return jsonify(body)


@bp.route("/tuning", methods=["GET"])
@require_admin()
def tuning():
    """`GET /api/admin/work/tuning` -- what the queue has learned per job kind (OPS.158): `self_tuning` (whether the job profile is read), `kinds` (each `kind`, `typed_mb`, `figure_mb`
    the claim from the profile, `pinned_mb`, `samples`, `last_sample`, `changed` the newest change made to it, `current` whether code still emits the kind, OPS.316) and `changes` (the newest 20 changes the engine or an admin made)."""
    return jsonify(profileclaim.overview(_redis()))


@bp.route("/tuning", methods=["POST"])
@require_admin(fresh=True)
def set_tuning():
    """
    `POST /api/admin/work/tuning` `{"action": "pin", "kind": "unit:x", "mb": 1500}` fixes the claim of a job kind, `"unpin"` lets the profile decide again and `"clear"` forgets everything
    learned about the kind (OPS.158). Logged with the other changes of the engine and written to the audit log. Returns the new overview.
    """
    body = parse_body(TuningAction, require_json_body())
    connection = _redis()
    who = g.admin_user["username"]
    if body.action == "pin":
        profileclaim.pin(connection, body.kind, body.mb, who)
    elif body.action == "unpin":
        if not profileclaim.unpin(connection, body.kind, who):
            raise ApiError("That kind has no pin.", 404)
    else:
        profileclaim.clear(connection, body.kind, who)
    audit(f"work.tuning.{body.action}", target=body.kind, detail=f"mb={body.mb}" if body.mb is not None else "")
    return jsonify(profileclaim.overview(connection))
