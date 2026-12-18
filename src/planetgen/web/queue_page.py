# planetgen/web/queue_page.py

"""
The admin work queue page (ADM.10, PERF.99): `/admin/queue` lists the runs in Redis (`planetgen/queue/runrecord.py`)
newest first, under the number of workers active and the server's load ("x / x / x" over 1, 5 and 15 minutes), the run
that owns the machine and the whole-queue pause; `/admin/queue/<id>` shows one run, its stages with their counters and
the last lines of its log. Every control (cancel, clear a run that stopped answering, retry, delete, pause the whole
queue) first shows a confirmation page (`/admin/queue/confirm/<action>`), then posts to `/admin/queue/action`, and is
written to the activity log. The three buttons of the tuning panel (fix a claim, release it, forget what was learned)
post straight to `/admin/queue/action`, with no confirmation page.

`/admin/queue/<id>/jobs` and `/admin/queue/<id>/job/<job_id>` show a run's jobs as the job ledger records them, with every
attempt (OPS.224), and `/admin/queue/<id>/log` is the run's whole log as a download. `/admin/queue` also shows what the
engine says about itself, each panel left out when the API has nothing for it: the supervisor process (OPS.214), why jobs
have not started (OPS.233), what the queue has learned per job kind (OPS.158), the jobs that are not units of a run
(OPS.142), the cache warm-up (PERF.141) and the ledger's run history.

Reads and controls go through the API (`api/workqueue.py`); Retry starts a Generate page job (`web/jobs.py`), like the
Generate page's own forms.
"""

import json
import time

from flask import Response, abort, current_app, request, url_for

from planetgen.web.lib import apiclient
from planetgen.web.lib.datatable import Column, Facet, Result, Table, time_text
from planetgen.queue import jobview, ledger, progress_rate, runline, runrecord, warmphases
from planetgen.admin import activity_log
from planetgen.util import log, logrecord
from planetgen.util.format import counted, format_bytes, format_duration_seconds, format_megabytes, format_rate

from . import bp, jobs, tables
from .admin_pages import came_from, safe_next, _api_message, _cookie_header, _flash, _render, _require_admin, _see_other, _take_flash
from .helpers import crumb, db_name

KIND_LABELS = {"generation": "Generation", "maintenance": "Maintenance", "check": "Database check"}
"""dict[str, str]: What each kind of run is called on the pages."""

STATE_LABELS = {
    "running": "Running",
    "held": "Held",
    "canceling": "Canceling",
    "done": "Done",
    "failed": "Failed",
    "canceled": "Canceled",
}
"""dict[str, str]: What each state of a run (`runrecord`) is called on the pages."""

STAGE_STATE_LABELS = {"waiting": "Waiting", "running": "Running", "done": "Done"}
"""dict[str, str]: What each state of a run's stage is called on the run's page."""

ACTION_TEXT = {
    "cancel": ("Cancel", "Its running units are stopped and nothing more is started; the units that finished keep "
                         "what they saved. The machine is free for the next run at once."),
    "retry-held": ("Retry held", "Every unit that failed for good is queued again as it was cut, and the run takes the machine back and goes on. Use it after the cause is fixed (the "
                                 "failed jobs list each error). Refused while another run owns the machine."),
    "clear": ("Clear", "It has stopped answering: its process is gone or it has not been heard from for too long. It is "
                       "ended as failed and the machine is freed so the next run can start."),
    "resume": ("Resume run", "The run was ended from outside its work (killed, canceled or cleared). A new run carries it on: the stages it finished are kept, and the first stage it did not finish "
                             "and the ones after it carry on from what the run's records say is done: finished units are not done again and a unit that stopped starts after the pieces it finished. It runs as a Generate page job you can follow there."),
    "retry": ("Retry", None),
    "delete": ("Delete", "The run's record and log are deleted. Nothing it generated is touched."),
    "fill-habitability": ("Regenerate habitability",
                          "Re-scores the habitability of every planet and moon from the conditions already stored: the "
                          "PHI-6 index, the six domains with their tiers, the survival equipment levels, the note, and "
                          "the double-star flux swing. It does not re-draw a planet, so after a change that alters how "
                          "planets are drawn a regeneration is needed instead. It runs as a queue run you can follow "
                          "here, stop, and start again; the result is the same however often it runs."),
    "fill-map-luminosity": ("Fill map luminosity",
                            "Fills the map luminosity of the scattered phenomena that do not have it yet, from their "
                            "stored masses, so the Galaxy Map's glow includes them. It only fills rows still empty. It "
                            "runs as a queue run you can follow here, stop, and start again."),
    "clear-finished": ("Clear finished runs", "Every finished run's record is deleted, leaving the ones still running. "
                                              "Nothing they generated is touched."),
    "clear-all": ("Clear ALL runs", "Cancels every run that is not over, held ones included, stops what they are doing, and deletes every run's record, whatever its state. Nothing they "
                                    "generated is touched. A run cleared this way cannot be finished any more."),
    "queue-pause": ("Pause the queue", "No run starts or takes another unit until you resume the queue. "
                                       "Running units finish first."),
    "queue-resume": ("Resume the queue", "Runs waiting for the queue start again, one at a time."),
    "queue-stop-all": ("Stop everything", "Cancels every run and the Generate page's job, empties every queue, and ends "
                                          "every planetgen worker and command process on this server with the processes "
                                          "they started. Nothing starts again, not even from the map, until you press "
                                          "Resume. What the runs already saved stays; the runs must be started again."),
    "queue-resume-all": ("Resume", "Lifts the stop: work can start again. Nothing is started by this."),
}
"""dict: `{action: (button label, what the confirmation page says it does)}` for every control that has a confirmation page.
`retry` has no fixed text: its page says what will run again (`_confirm_text`, `_retry_plan`)."""


QUEUE_WIDE_ACTIONS = ("clear-finished", "clear-all")
"""tuple[str]: The controls that act on the whole queue, not one run."""

FILL_COMMANDS = {"fill-habitability": "rescore-habitability", "fill-map-luminosity": "fill-map-luminosity"}
"""dict: The Queue page's start buttons (ADM.129) and the `planetgen` command each starts as a job, with the rules of
any generation run: refused while another run is live, one run lock, the audit entry, Stop, and Retry."""


def _is_site_wide(action):
    """Whether `action` acts on no particular run (so its confirmation page takes no `?run=`)."""
    return action.startswith("queue-") or action in QUEUE_WIDE_ACTIONS or action in FILL_COMMANDS

RETRYABLE = ("plan", "scatter", "clear-scatter", "fill-map-luminosity", "rescore-habitability", "refill-effect-ledger", "clean-nebula-field",
             "galaxy", "sectors", "link", "backfill", "settle", "sector", "population", "territories")
"""tuple[str]: The `planetgen` commands whose run Retry starts again (the command line the run recorded)."""


def _eta_text(eta, live):
    """The time left as a range around the estimate, "estimating" while a running run has none (PERF.33, never dashes),
    `""` for a run that isn't running."""
    if not live:
        return ""
    if eta is None or eta.get("seconds") is None:
        return "estimating"
    if eta.get("stalled"):
        return f"waiting on progress ({eta['cause']})" if eta.get("cause") else "waiting on progress"
    low, high = progress_rate.eta_range(eta["seconds"])
    if eta.get("rough") and eta.get("low") is not None:       # PERF.184: a guess from the host, not from timings
        low, high = eta["low"], eta["high"]
    low_text, high_text = format_duration_seconds(low), format_duration_seconds(high)
    text = high_text if low_text == high_text else f"{low_text} to {high_text}"
    return f"{text} (not timed yet)" if eta.get("rough") else text


def _can_resume(run):
    """
    Whether Resume run is offered on `run` (OPS.144): a generation run that was killed (the run record's `killed` flag, `runrecord.mark_killed`) and ended failed or canceled, which no run has carried on, on the galaxy and the
    build it worked on (`generate_page.finish_status` reads all of that from the run record, as the Generate page's "Finish the last run" does).
    """
    if not run.get("killed") or run["live"] or run["state"] not in ("failed", "canceled") or run["kind"] != "generation":
        return False
    from . import generate_page            # the Generate page imports this site's pages
    return generate_page.finish_status(db_name(), run["id"])["error"] is None


def _actions(run):
    """The controls an admin can use on `run` now."""
    if run["state"] == "held":
        return ["retry-held", "cancel"]
    if run["live"]:
        return ["cancel", "clear"] if run["stale"] else ["cancel"]
    actions = ["resume"] if _can_resume(run) else []
    if run["state"] in ("failed", "canceled") and _retry_plan(run) is not None:
        actions.append("retry")
    actions.append("delete")
    return actions


def _progress_text(run):
    """Where a run is, for its row: the stage it is at with the stage's label while it runs, else how many stages it had, then
    how many of its units are done when it counts units. "" for a run with no stage."""
    stage = run["stage"]
    if stage is None:
        return ""
    where = f"{logrecord.counting_text('Stage', stage['index'] + 1, stage['count'])}: {stage['label']}" if run["live"] else \
        f"{stage['count']} stage{'s' if stage['count'] != 1 else ''}"
    units = f", {run['units_done']} of {run['units']} {counted('unit', run['units'])}" if run["units"] else ""
    return where + units


def run_view(run):
    """A run (the API's `runview.summary`) as the pages show it."""
    return {
        "id": run["id"],
        "title": run["title"],
        "kind": KIND_LABELS.get(run["kind"], run["kind"]),
        "who": run["who"],
        "state": run["state"],
        "state_label": STATE_LABELS.get(run["state"], run["state"]),
        "error": run["error"],
        "killed": run.get("killed", False),
        "killed_reason": run.get("killed_reason"),
        "started_at": _iso(run["started"]),
        "finished_at": _iso(run["finished"]),
        "duration": format_duration_seconds(run["seconds"]),
        "progress": _progress_text(run),
        "percent": run["percent"],
        "eta": _eta_text(run["eta"], run["live"]),
        "stale": run["stale"],
        "live": run["live"],
        "job_url": url_for("web.generate_job", job_id=run["job"]) if run["job"] and jobs.JOB_ID_RE.match(run["job"]) else None,
        "url": url_for("web.admin_queue_run", run_id=run["id"]),
        "log_url": url_for("web.admin_queue_log", run_id=run["id"]),
        "actions": [(action, ACTION_TEXT[action][0]) for action in _actions(run)],
    }


def _retry_plan(run):
    """
    What Retry on `run` runs again, as `{"kind", "title", "steps", "database", "describe"}`, or `None`: for a run a
    Generate page job started, that job's steps from the one that didn't finish; for a run started anywhere else, the
    same `planetgen` command line. Either way the whole command is retried, not the one run: generation skips what is
    already there, so only the missing work is done again.
    """
    if run["kind"] != "generation":
        return None
    if run.get("job") and jobs.JOB_ID_RE.match(run["job"]):
        try:
            found = jobs.remaining_steps(run["job"])
        except OSError:
            found = None
        if found is not None:
            job, steps = found
            return {"kind": job.get("kind") or "galaxy", "title": f"Retry: {job.get('title') or run['title']}",
                    "steps": steps, "database": job.get("database"),
                    "describe": ", then ".join(step["label"] for step in steps)}
    argv = [str(arg) for arg in run.get("argv") or []]
    if argv and argv[0] in RETRYABLE:
        label = " ".join(["planetgen", *argv])
        return {"kind": argv[0], "title": f"Retry: {label}"[:200],
                "steps": [{"label": label, "argv": [jobs.python_executable(), *jobs.GENERATE_COMMAND, *argv]}],
                "database": run.get("database"), "describe": label}
    return None


def _stopped_view(stopped):
    """The stop-all hold for the page: `stopped`, who and when (ISO)."""
    stopped = stopped or {}
    return {"stopped": bool(stopped.get("stopped")), "by": stopped.get("by"), "at": _iso(stopped.get("at"))}


def _workers_text(count):
    """The Workers active tile's value: the count with its noun, or `unknown` for a count that could not be read (OPS.306)."""
    if count is None:
        return "unknown"
    return f"{count} {'worker' if count == 1 else 'workers'}"


def _status_view(status):
    """The queue's state (the API's `status`) as the page's tiles show it: the workers active, the runs active, the load, the
    pause with who set it and when, the run that owns the machine with its link, how long ago it was heard from and whether it
    has stopped answering."""
    load = status.get("load") or {}
    return {
        "workers_active": status.get("workers_active"),       # OPS.306: None says the count could not be read (the tile says "unknown", not 0)
        "workers_text": _workers_text(status.get("workers_active")),
        "runs_active": status.get("runs_active", 0),
        "load": load.get("text") or "unknown",
        "load_label": "Load average, 1 / 5 / 15 minutes",
        "paused": status.get("paused", False),
        "paused_by": status.get("paused_by"),
        "paused_at": _iso(status.get("paused_at")),
        "holder": status.get("holder"),
        "holder_title": status.get("holder_title"),
        "heartbeat": format_duration_seconds(status.get("heartbeat_age_s")),
        "stale": status.get("stale", False),
        "holder_url": url_for("web.admin_queue_run", run_id=status["holder"]) if status.get("holder") else None,
    }


def _load(cookie_header, run_id):
    """`(detail, run)` from the API -- the whole answer and the run in it -- or `(None, None)`."""
    try:
        body = apiclient.admin_work_run(cookie_header, run_id)
    except apiclient.NotFoundError:
        return None, None
    return body, body["run"]


def _job_cells(run):
    """One run as the Runs table's cells."""
    view = run_view(run)
    links = []
    for action, label in view["actions"]:
        links += [" "] if links else []
        links.append({"text": label, "href": url_for("web.admin_queue_confirm", action=action, run=view["id"])})
    if view["job_url"]:
        links += [" "] if links else []
        links.append({"text": "Job", "href": view["job_url"]})
    started = time_text(view["started_at"]) or "not yet"
    stale = " (not answering)" if view["stale"] else ""
    return [
        {"text": view["title"], "href": view["url"]},
        {"text": view["state_label"] + stale},
        {"text": started},
        {"text": view["duration"] or ""},
        {"text": view["eta"]},
        {"text": view["progress"]},
        {"text": "", "parts": links} if links else {"text": ""},
    ]


def _jobs_load(state, limit, offset, want_facets):
    """The runs, newest first, `limit` from `offset`."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        abort(403)
    body = apiclient.admin_work(_cookie_header(), limit=limit, offset=offset)
    return Result([_job_cells(run) for run in body["items"]], body["total"], None)


JOBS_TABLE = tables.register(Table(
    "queue-jobs", "Runs",
    [Column("job", "Run", sortable=False), Column("status", "Status", sortable=False), Column("started", "Started", sortable=False),
     Column("duration", "Duration", sortable=False), Column("left", "Time left", sortable=False),
     Column("progress", "Progress", sortable=False),
     Column("actions", "Actions", sortable=False)],
    _jobs_load, prefix="jobs_", noun=("run", "runs"),
))
"""Table: The Runs table of the Queue page (`queue-jobs`, parameters prefixed `jobs_`): the runs newest first; no column sorts."""


JOB_STATE_LABELS = {"waiting": "Waiting", "ready": "Ready", "running": "Running", "done": "Done", "failed": "Failed", "canceled": "Canceled"}
"""dict: The ledger's job states (`ledger.JOB_STATES`) in words."""

RUN_STATE_LABELS = {"waiting": "Planned", "running": "Running", "held": "Held", "done": "Done", "canceled": "Canceled"}
"""dict: The ledger's run states (`ledger.RUN_STATES`) in words."""


def _facet_options(counts, labels):
    """Filter-menu options from `{value: count}`, in the order of `labels`, then the others by name."""
    order = {value: number for number, value in enumerate(labels)}
    return [{"value": value, "label": labels.get(value, value), "count": counts[value]}
            for value in sorted(counts, key=lambda value: (order.get(value, len(order)), value)) if counts[value]]


def _history_cells(item):
    """One run of the ledger as the History table's cells."""
    jobs = item["jobs"]
    total = sum(jobs.values())
    failed = f", {jobs['failed']:,} failed" if jobs.get("failed") else ""
    held = f" ({item['held_reason']})" if item["state"] == "held" and item["held_reason"] else ""
    return [{"text": f"Run {item['id']}: {KIND_LABELS.get(item['kind'], item['kind'])}"},
            {"text": item["galaxy"] or "", "muted": not item["galaxy"]},
            {"text": RUN_STATE_LABELS.get(item["state"], item["state"]) + held},
            {"text": time_text(_iso(item["started"])) or "not yet"},
            {"text": time_text(_iso(item["finished"])) or ""},
            {"text": f"{jobs.get('done', 0):,} of {total:,} {counted('job', total)} done{failed}, {item['attempts']:,} {counted('attempt', item['attempts'])}"}]


def _history_load(state, limit, offset, want_facets):
    """The ledger's runs, newest first, `limit` from `offset`, under the filters of the state and kind menus."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        abort(403)
    body = apiclient.admin_work_history(_cookie_header(), limit=limit, offset=offset, state=(state.filters["history_state"] or [None])[0],
                                        kind=(state.filters["history_kind"] or [None])[0])
    facets = None
    if want_facets:
        facets = {"history_state": _facet_options(body["facets"]["state"], RUN_STATE_LABELS),
                  "history_kind": _facet_options(body["facets"]["kind"], KIND_LABELS)}
    return Result([_history_cells(item) for item in body["items"]], body["total"], facets)


HISTORY_TABLE = tables.register(Table(
    "queue-history", "Run history",
    [Column("run", "Run", sortable=False), Column("galaxy", "Galaxy", sortable=False), Column("state", "State", sortable=False), Column("started", "Started", sortable=False),
     Column("finished", "Finished", sortable=False), Column("jobs", "Jobs", sortable=False)],
    _history_load, facets=[Facet("history_state", "State"), Facet("history_kind", "Kind")], prefix="history_", noun=("run", "runs"),
))
"""Table: The Run history table of the Queue page (`queue-history`, prefix `history_`): the ledger's runs newest first, with
the State and Kind filters."""


def _attempt_text(last):
    """A job's newest attempt in a line: how it ended, what it cost."""
    if not last:
        return ""
    cost = [format_megabytes(last['peak_mb'])] if last.get("peak_mb") else []
    cost += [f"{format_duration_seconds(last['cpu_seconds'])} of processor"] if last.get("cpu_seconds") else []
    return last["words"] + (f" ({', '.join(cost)})" if cost else "")


def _run_jobs_load(state, limit, offset, want_facets):
    """The jobs of the run `?run=` names, from the ledger, `limit` from `offset`, under the state menu and the `?stage=` and `?command=` filters."""
    _identity, bounce = _require_admin()
    if bounce is not None:
        abort(403)
    run_id = request.view_args.get("run_id") or request.args.get("run") or ""
    if not runrecord.RUN_ID_RE.match(run_id):
        abort(404, description="No such run.")
    try:
        body = apiclient.admin_work_run_jobs(_cookie_header(), run_id, limit=limit, offset=offset, state=(state.filters["rjobs_state"] or [None])[0],
                                             stage=request.args.get("stage"), command=request.args.get("command"))
    except apiclient.NotFoundError:
        return Result([], 0, None)
    rows = [[{"text": f"{item['stage']} {item['command']}" + (f" {item['item']}" if item["item"] else ""),
              "href": url_for("web.admin_queue_job", run_id=run_id, job_id=item["id"])},
             {"text": JOB_STATE_LABELS.get(item["state"], item["state"])},
             {"text": str(item["attempts"])},
             {"text": _attempt_text(item["last"])},
             {"text": item["waits"]}] for item in body["items"]]
    facets = {"rjobs_state": _facet_options(body["counts"], JOB_STATE_LABELS)} if want_facets else None
    return Result(rows, body["total"], facets)


RUN_JOBS_TABLE = tables.register(Table(
    "queue-run-jobs", "Jobs",
    [Column("job", "Job", sortable=False), Column("state", "State", sortable=False), Column("attempts", "Attempts", sortable=False),
     Column("last", "Newest attempt", sortable=False), Column("waits", "Why it waits", sortable=False)],
    _run_jobs_load, facets=[Facet("rjobs_state", "State")], prefix="rjobs_", noun=("job", "jobs"),
))
"""Table: The Jobs table of one run's jobs page (`queue-run-jobs`, prefix `rjobs_`): the run's jobs from the ledger, with the
State filter."""


def _warm_view(warm):
    """The cache warm-up panel (PERF.141): its phases, the run they belong to and what the automatic start waits for, or `None`."""
    if warm is None or not warm["available"]:
        return None
    run = warm["run"] or {}
    auto = warm["auto"]
    return {
        "run_state": run.get("state"),
        "run_text": warmphases.STATE_TEXT.get(run.get("state"), "No run recorded"),
        "run_started": time_text(_iso(run.get("started_at"))) or "",
        "run_finished": time_text(_iso(run.get("finished_at"))) or "",
        "run_reason": run.get("reason") or "",
        "run_error": run.get("error") or "",
        "phases": [{**phase, "started": time_text(_iso(phase["started_at"])), "finished": time_text(_iso(phase["finished_at"])),
                    "number": number} for number, phase in enumerate(warm["phases"], 1)],
        "auto_enabled": auto["enabled"], "auto_wanted": auto["wanted"], "auto_running": auto["holder"] is not None,
        "index_size": format_bytes(warm["index"]["size_bytes"]) if warm["index"]["size_bytes"] else "",
        "index_kinds": [{**row, "built": time_text(_iso(row["built_at"])),
                         "rows_text": f"{row['rows']:,}" if row["rows"] is not None else "",
                         "uncharted_text": f"{row['uncharted']:,}" if row.get("uncharted") else "0"}
                        for row in warm["index"]["kinds"]],
    }


def _leads(row):
    """Which figure a run of the kind claims (OPS.250): the one an admin fixed, the profile's once the kind is proven on this machine (the typed figure is then the default and the clamp), the profile's from fewer samples, else the typed one."""
    if row.get("pinned_mb"):
        return "Fixed"
    if row.get("figure_mb") is None:
        return "Typed"
    return "Profile (proven)" if row.get("proven") else "Profile"


def _tuning_view(body):
    """The panel of what the queue has learned per job kind (OPS.158), or `None` when there is nothing to show: for each kind the typed claim, the claim from the job profile, a pin, the samples and
    the newest change; and the latest changes the engine and the admins made. A kind no code emits any more (`current` false, OPS.316) is kept out of `rows` and listed in `retired`, which the page
    shows folded, so the table lists what the queue still learns and the old ones stay reachable to forget."""
    if not body or not (body.get("kinds") or body.get("changes")):
        return None
    rows = [{"kind": row["kind"], "typed": format_megabytes(row.get("typed_mb")), "learned": format_megabytes(row.get("figure_mb")), "pinned": format_megabytes(row.get("pinned_mb")), "is_pinned": bool(row.get("pinned_mb")),
             "leads": _leads(row), "samples": f"{row.get('samples') or 0:,}", "last_sample": row.get("last_sample") or "",
             "changed": (row["changed"]["reason"] if row.get("changed") else ""), "current": row.get("current", True)} for row in body["kinds"]]
    changes = [{"at": _iso(item["at"]), "what": item["what"], "kind": item["kind"], "old": f"{item['old']:,.0f}" if item.get("old") is not None else "none", "new": f"{item['new']:,.0f}",
                "reason": item["reason"]} for item in body["changes"]]
    return {"on": body.get("self_tuning", True), "rows": [row for row in rows if row["current"]], "retired": [row for row in rows if not row["current"]], "changes": changes}


def _supervisor_view(body, now=None):
    """
    The panel of the supervisor process (OPS.214): whether it is alive, since when, how long since its last turn and its latest acts with their reasons. `None` when the API gave nothing,
    so the page loads without it. `failing` (OPS.357) is the duties whose turns are failing, each with what it is called, for how long and how many turns, and its last error: a supervisor that
    takes its turns while one of its duties does nothing is alive and not well, and the panel says so.
    """
    if not body:
        return None
    now = time.time() if now is None else now
    acts = [{"at": act["at"], "what": act["what"], "reason": act.get("reason") or ""} for act in body.get("recent", [])]
    if not body.get("alive"):
        return {"alive": False, "state": "Not running. It starts again by itself when work arrives or this page is polled.", "acts": acts, "failing": []}
    since, turn_at = body["since"], body["turn_at"]
    failing = [{"duty": item.get("duty") or "a duty", "turns": f"{int(item.get('turns') or 0):,}", "for": format_duration_seconds(max(now - float(item.get("since") or now), 0.0)),
                "cause": item.get("cause") or ""} for item in body.get("failing") or []]
    return {"alive": True, "pid": body["pid"], "since": since, "up": format_duration_seconds(max(now - since, 0.0)), "turn": format_duration_seconds(max(now - turn_at, 0.0)),
            "turns": f"{body['turns']:,}", "acts": acts, "failing": failing,
            "state": ""}


def _waiting_view(body):
    """
    The panel of why jobs have not started (OPS.233): for each job class the jobs waiting on another job and the jobs ready that the gate has not let start, the age of the oldest of each, the reasons
    with how many jobs gave each, the next retry, and how long the jobs that started in the last hour waited from their making to their start. `None` when the API gave nothing or no job waits and
    none started lately, so the page loads without it.
    """
    if not body:
        return None
    started = {item["job_class"]: item for item in body.get("started", [])}
    rows = [{"name": item["job_class"], "waiting": f"{item['waiting']:,}", "ready": f"{item['ready']:,}",
             "oldest_waiting": format_duration_seconds(item["oldest_waiting_seconds"]) if item["waiting"] else "-",
             "oldest_ready": format_duration_seconds(item["oldest_ready_seconds"]) if item["ready"] else "-",
             "retry": format_duration_seconds(item["retry_in_seconds"]) if item.get("retry_in_seconds") is not None else "-",
             "reasons": [{"text": reason["reason"], "count": f"{reason['count']:,}"} for reason in item["reasons"]],
             "more": f"{item['more']:,}" if item.get("more") else "",
             "started": (f"{started[item['job_class']]['count']:,} started, the middle one after {format_duration_seconds(started[item['job_class']]['median_seconds'])}, "
                         f"the longest {format_duration_seconds(started[item['job_class']]['longest_seconds'])}") if item["job_class"] in started else ""}
             for item in body.get("classes", [])]
    quick = [{"name": item["job_class"], "text": f"{item['count']:,} started, the middle one after {format_duration_seconds(item['median_seconds'])}, the longest {format_duration_seconds(item['longest_seconds'])}"}
             for item in body.get("started", []) if item["job_class"] not in {row["name"] for row in rows}]
    light = _light_view(body.get("light"))
    if not rows and not quick and light is None:
        return None
    return {"rows": rows, "quick": quick, "gate": body.get("gate") or "", "light": light}


def _light_view(body):
    """
    The site's light jobs that have not started (UX.320), by lane: how many, how long the oldest has waited, how long until the first of them is dropped for want of anyone asking (its deadline), the
    reasons and the functions. `None` when none waits or Redis gave nothing.
    """
    if not body or not body.get("lanes"):
        return None
    rows = []
    for item in body["lanes"]:
        left = item.get("deadline_seconds")
        rows.append({"name": item["lane"], "count": f"{item['count']:,}", "oldest": format_duration_seconds(item["oldest_seconds"]),
                     "deadline": "none" if left is None else ("due now" if left <= 0 else f"in {format_duration_seconds(left)}"),
                     "reasons": [{"text": reason["reason"], "count": f"{reason['count']:,}"} for reason in item["reasons"]],
                     "functions": ", ".join(f"{function['function']} ({function['count']:,})" for function in item["functions"])})
    more = body.get("total", 0) - body.get("shown", 0)
    return {"rows": rows, "total": f"{body.get('total', 0):,}", "more": f"{more:,}" if more > 0 else ""}


def _beating_view(body):
    """The panel of jobs that are not units of a run (OPS.142), or `None` when none is running."""
    jobs = (body or {}).get("jobs") or []
    if not jobs:
        return None
    names = {"api": "API job", "tile-prefetch": "Map tile prefetch"}
    return {"rows": [{"kind": names.get(job["kind"], job["kind"]), "label": job["label"], "id": job["job"], "state": job["state"], "dead": job["state"] == "dead",
                      "phase": job["phase"], "running": format_duration_seconds(job["running_seconds"]), "heard": format_duration_seconds(job["beat_age_seconds"])} for job in jobs]}


def _iso(seconds):
    """A time given in seconds since the epoch as the ISO text `time_text` reads, or `None`."""
    if not seconds:
        return None
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(float(seconds)))


@bp.route("/admin/queue")
def admin_queue():
    """The queue's state and the runs, newest first (a data table)."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    cookie_header = _cookie_header()
    error = None
    jobs_table = history_table = None
    warm = beating = tuning = supervisor = waiting = None
    try:
        try:
            beating = _beating_view(apiclient.admin_work_jobs(cookie_header))
        except apiclient.ApiClientError:
            beating = None
        try:
            supervisor = _supervisor_view(apiclient.admin_work_supervisor(cookie_header))
        except apiclient.ApiClientError:
            supervisor = None
        try:
            waiting = _waiting_view(apiclient.admin_work_waiting(cookie_header))
        except apiclient.ApiClientError:
            waiting = None
        try:
            tuning = _tuning_view(apiclient.admin_work_tuning(cookie_header))
        except apiclient.ApiClientError:
            tuning = None
        try:
            warm = apiclient.admin_work_warm(cookie_header, db_name())
        except apiclient.ApiClientError:
            warm = None
        body = apiclient.admin_work(cookie_header, limit=1, offset=0)
        if body["available"]:
            jobs_table = tables.render(JOBS_TABLE, request.path, anchor="jobs")
            try:
                if apiclient.admin_work_history(cookie_header, limit=1)["total"]:
                    history_table = tables.render(HISTORY_TABLE, request.path, anchor="history")
            except apiclient.ApiClientError:
                history_table = None             # the ledger is not there: the page has no history panel
    except apiclient.ApiError as exc:
        body, error = {"available": False, "status": {}, "items": [], "total": 0}, _api_message(exc)
    flashed = _take_flash()
    return _render(
        "admin_queue.html", flashed=True, title="Work Queue", section="admin_queue",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Queue")],
        description="The generation runs on this server, and the controls to cancel, clear, retry, or delete them.",
        admin=admin, available=body["available"], queue=_status_view(body["status"]), stopped=_stopped_view(body.get("stopped")), jobs_table=jobs_table, history_table=history_table, beating=beating, tuning=tuning, supervisor=supervisor, why_waiting=waiting,
        warm=_warm_view(warm),
        error=error or flashed.get("error"), message=flashed.get("message"),
    )


def _event_view(event):
    """The event as the logging layer's display line (`logrecord.display_line`, UX.123): the run's download holds the same
    record as a file line, so the page and the file show one event the same way."""
    line = logrecord.display_line(runrecord.event_record(event))
    return {"line": line, "pair": (logrecord.display_severity(line), line)}


def _stage_rows(run):
    """The stages of `run` as the rows of its page: number, label, state, units done, when it started, how long it took, its
    longest unit and its memory peak."""
    return [{
        "number": number,
        "label": stage["label"],
        "state": stage["state"],
        "state_label": STAGE_STATE_LABELS[stage["state"]],
        "units": f"{stage['done']} of {stage['units']} {counted('unit', stage['units'])}" if stage["units"] else "",
        "started": _iso(stage["started"]),
        "duration": format_duration_seconds(stage["seconds"]),
        "longest": format_duration_seconds(stage["longest_unit"]) if stage.get("longest_unit") else "",
        "peak": format_megabytes(stage["peak_mb"]) if stage.get("peak_mb") else "",
    } for number, stage in enumerate(run["stages"], 1)]


UNIT_STATE_LABELS = {"working": "Working", "slow": "Slow", "waiting": "Waiting", "busy": "Busy", "quiet": "Quiet", "looping": "Looping", "dead": "Dead"}
"""dict: The words for the states `beatjudge` gives a running unit (OPS.138), in the order the summary lists them."""

UNIT_ROWS_SHOWN = 200
"""int: The most units the run's page lists; the rest are counted in the summary (a wide stage runs a few hundred at once)."""


def _unit_rows(run, units):
    """
    The running units of `run` as the page's rows (OPS.139): what `GET /api/admin/work/<id>/units` says about each, worst state first so the ones that need a look are on top.

    Returns:
        tuple: `(rows, summary, hidden)`: the rows (at most `UNIT_ROWS_SHOWN`), the summary line (`"12 units: 10 working, 2 quiet"`) and how many rows are left out,
        `([], "", 0)` where none is running.
    """
    if not units:
        return [], "", 0
    order = {state: number for number, state in enumerate(reversed(list(UNIT_STATE_LABELS)))}
    labels = [stage["label"] for stage in run["stages"]]
    rows = []
    for unit in sorted(units, key=lambda row: (order.get(row["state"], 99), -(row.get("beat_age_seconds") or 0.0), row["stage"], row["unit"])):
        done, estimate = unit.get("done") or 0.0, unit.get("estimate") or 0.0
        if not unit.get("counter"):
            counter = "no counter"
        elif estimate:
            counter = f"{done:,.0f} of {estimate:,.0f}"
        else:
            counter = f"{done:,.0f}"
        rate = unit.get("rate")
        left = unit.get("projected_finish_seconds")
        phase = unit.get("phase") or ""
        if unit.get("waiting_on"):
            phase = f"{phase} (waiting on {unit['waiting_on']})" if phase else f"waiting on {unit['waiting_on']}"
        rows.append({
            "step": _step_text(unit.get("step")),
            "stage": f"{unit['stage'] + 1}. {labels[unit['stage']]}" if 0 <= unit["stage"] < len(labels) else str(unit["stage"] + 1),
            "unit": unit["unit"],
            "state": unit["state"],
            "state_label": UNIT_STATE_LABELS.get(unit["state"], unit["state"]),
            "severity": unit.get("severity") or "",
            "phase": phase,
            "counter": counter,
            "progress": unit.get("progress"),
            "rate": format_rate(rate, 1.0),
            "left": format_duration_seconds(left) if left is not None else "",
            "beat": format_duration_seconds(unit.get("beat_age_seconds")),
            "running": format_duration_seconds(unit.get("running_seconds")),
            "memory": format_megabytes(unit["resident_mb"]) if unit.get("resident_mb") else "",
            "reason": unit.get("reason") or "",
            "stop": bool(unit.get("agreed")),
        })
    counts = {state: sum(1 for unit in units if unit["state"] == state) for state in UNIT_STATE_LABELS}
    summary = f"{len(units)} {counted('unit', len(units))}: " + ", ".join(f"{count} {state}" for state, count in counts.items() if count)
    return rows[:UNIT_ROWS_SHOWN], summary, max(len(rows) - UNIT_ROWS_SHOWN, 0)


def _step_text(step):
    """A unit's second-level count (OPS.192: `unitwatch.step_view`) as its row shows it: `{"name", "text", "bar"}`, `None` for a unit that has none. The text is the name, the count and the rate in words; `bar` is the unit's own bar."""
    if not step:
        return None
    done, total = step.get("done") or 0.0, step.get("total") or 0.0
    progress = step.get("progress") or {}
    text = f"{step['name']}: {done:,.0f} of {total:,.0f}" if total else f"{step['name']}: {done:,.0f}"
    rate = progress.get("rate")
    if rate:
        text += f", {format_rate(rate, 1.0)}"
    if progress.get("eta_seconds") is not None:
        text += f", {format_duration_seconds(progress['eta_seconds'])} left"
    return {"name": step["name"], "text": text, "bar": progress}


def _live_units(cookie_header, run):
    """The verdict on each running unit of a live run (OPS.138), `[]` for a run that is over or when the route does not answer."""
    if not run["live"]:
        return []
    try:
        return apiclient.admin_work_units(cookie_header, run["id"])
    except apiclient.NotFoundError:
        return []


def _run_back_url():
    """Where Cancel returns to: the page the run's page was opened from, not a confirmation step or the page itself."""
    back = came_from(request.path)
    return "" if back.startswith("/admin/queue/confirm/") else back


@bp.route("/admin/queue/<run_id>")
def admin_queue_run(run_id):
    """One run: its facts, its stages and the last lines of its log."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    if not runrecord.RUN_ID_RE.match(run_id):
        abort(404, description="No such run.")
    body, run = _load(_cookie_header(), run_id)
    if run is None:
        abort(404, description="No such run.")
    flashed = _take_flash()
    unit_rows, unit_summary, unit_hidden = _unit_rows(run, _live_units(_cookie_header(), run))
    try:
        job_counts = _count_line(apiclient.admin_work_run_jobs(_cookie_header(), run_id, limit=1)["counts"])
    except apiclient.NotFoundError:
        job_counts = ""                          # a run not cut yet has no jobs in the ledger
    return _render(
        "admin_queue_run.html", flashed=True, title=run["title"][:80] or "Run", section="admin_queue",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Queue", "admin_queue"), crumb("Run")],
        admin=admin, run=run_view(run), stages=_stage_rows(run), job_counts=job_counts, unit_rows=unit_rows, unit_summary=unit_summary, unit_hidden=unit_hidden, events=[_event_view(event) for event in body["events"]],
        back_url=_run_back_url(),
        error=flashed.get("error"), message=flashed.get("message"),
    )


@bp.route("/admin/queue/<run_id>/jobs")
def admin_queue_jobs(run_id):
    """One run's jobs from the ledger (OPS.224), filtered by state, each with its attempts and why it waits."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    if not runrecord.RUN_ID_RE.match(run_id):
        abort(404, description="No such run.")
    body, run = _load(_cookie_header(), run_id)
    if run is None:
        abort(404, description="No such run.")
    try:
        counts = apiclient.admin_work_run_jobs(_cookie_header(), run_id, limit=1)["counts"]
    except apiclient.NotFoundError:
        counts = None
    return _render(
        "admin_queue_jobs.html", flashed=False, title=f"Jobs of {run['title'][:60]}", section="admin_queue",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Queue", "admin_queue"), crumb("Run", "admin_queue_run", run_id=run_id), crumb("Jobs")],
        description="The jobs of one run as the job ledger records them, with every attempt and why a job is waiting.",
        admin=admin, run=run_view(run), counts=_count_line(counts), table=None if counts is None else tables.render(RUN_JOBS_TABLE, request.path, anchor="jobs", run=run_id),
    )


def _count_line(counts):
    """The jobs by state as one line ("12 waiting, 3 running, 40 done"), `""` for none."""
    return "" if counts is None else ", ".join(f"{count:,} {JOB_STATE_LABELS[state].lower()}" for state, count in counts.items() if count)


def _time_cell(seconds):
    """A time in seconds since the epoch as an attempt row shows it; "" for none."""
    return time_text(_iso(seconds)) or ""


@bp.route("/admin/queue/<run_id>/job/<job_id>")
def admin_queue_job(run_id, job_id):
    """One job of a run with every attempt it has had: how each ended, what it cost, its error, its stack file (OPS.224)."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    if not runrecord.RUN_ID_RE.match(run_id) or not runrecord.LEDGER_JOB_ID_RE.match(job_id):
        abort(404, description="No such job.")
    try:
        found = apiclient.admin_work_run_job(_cookie_header(), run_id, job_id)
    except apiclient.NotFoundError:
        abort(404, description="No such job.")
    attempts = [{"number": item["attempt"], "words": item["words"], "outcome": item["outcome"], "pid": item["pid"] or "", "started": _time_cell(item["started"]),
                 "ended": _time_cell(item["ended"]), "memory": format_megabytes(item["peak_mb"]) if item["peak_mb"] else "", "cpu": format_duration_seconds(item["cpu_seconds"]) if item["cpu_seconds"] is not None else "",
                 "error_kind": item["error_kind"] or "", "error_text": item["error_text"] or "", "stack_file": item["stack_file"] or ""} for item in found["attempt_rows"]]
    name = f"{found['stage']} {found['command']}" + (f" {found['item']}" if found["item"] else "")
    return _render(
        "admin_queue_job.html", flashed=False, title=name[:80], section="admin_queue",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Queue", "admin_queue"), crumb("Run", "admin_queue_run", run_id=run_id), crumb("Jobs", "admin_queue_jobs", run_id=run_id), crumb("Job")],
        description="One job of a run: its state, why it waits and every attempt it has had.",
        admin=admin, run_id=run_id, job=found, name=name, state_label=JOB_STATE_LABELS.get(found["state"], found["state"]), attempts=attempts,
        arguments=json.dumps(found["arguments"], indent=2, sort_keys=True)[:4000] if found["arguments"] is not None else "",
    )


@bp.route("/admin/queue/<run_id>/log")
def admin_queue_log(run_id):
    """A run's whole log as a plain-text download."""
    _admin, bounce = _require_admin()
    if bounce is not None:
        abort(403)   # a file download, not a page: a plain 403 like the other json_only views
    if not runrecord.RUN_ID_RE.match(run_id):
        abort(404, description="No such run.")
    try:
        text = apiclient.admin_work_run_log(_cookie_header(), run_id)
    except apiclient.NotFoundError:
        abort(404, description="No such run.")
    response = Response(text, mimetype="text/plain")
    response.headers["Content-Disposition"] = f'attachment; filename="run-{run_id}.log"'
    response.headers["Cache-Control"] = "no-store"
    return response


admin_queue_log.json_only = True  # not a page: tests/test_web_a11y.py skips it


def _resume_text(run):
    """What Resume run on `run` would do, in words for its confirmation page: why it was killed, the stages it keeps and where the new run starts."""
    from . import generate_page
    found = generate_page.finish_status(db_name(), run["id"])
    if found["error"]:
        return ""
    reason = f" It was killed: {run['killed_reason']}." if run.get("killed_reason") else ""
    kept = len(found["carried"])
    return (f"{reason} The new run keeps {kept} finished {'stage' if kept == 1 else 'stages'} and carries on in “{found['again'][0]}”"
            f" ({len(found['again'])} {'stage' if len(found['again']) == 1 else 'stages'} to run).")


def _confirm_text(action, run):
    """`(heading, explanation)` for the confirmation page."""
    label, explanation = ACTION_TEXT[action]
    if _is_site_wide(action):
        return f"{label}?", explanation
    if action == "resume":
        found = _resume_text(run)
        return f"Resume “{run['title']}”?", explanation + found
    if action == "retry":
        plan = _retry_plan(run)
        return (f"Retry “{run['title']}”?",
                f"Starts a Generate page job that runs {plan['describe']} on {db_name()}. Work that is "
                f"already done is skipped.")
    return f"{label} “{run['title']}”?", explanation


@bp.route("/admin/queue/confirm/<action>")
def admin_queue_confirm(action):
    """The confirmation page every control goes through first (`?run=<id>`)."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    run_id = request.args.get("run") or ""
    if action not in ACTION_TEXT:
        abort(404, description="No such action.")
    run = None
    if not _is_site_wide(action):
        if not runrecord.RUN_ID_RE.match(run_id):
            abort(404, description="No such run.")
        _body, run = _load(_cookie_header(), run_id)
        if run is None:
            abort(404, description="That run is no longer there.")
        if action == "retry" and _retry_plan(run) is None:
            return _flash(_see_other(url_for("web.admin_queue_run", run_id=run_id)),
                          error="That run can't be retried from here.")
        if action == "resume" and not _can_resume(run):
            return _flash(_see_other(url_for("web.admin_queue_run", run_id=run_id)),
                          error="That run can't be resumed: it was not killed, or it was carried on already, or the galaxy or the build changed.")
    heading, explanation = _confirm_text(action, run)
    back = url_for("web.admin_queue_run", run_id=run_id) if run else url_for("web.admin_queue")
    return _render(
        "admin_queue_confirm.html", title="Confirm", section="admin_queue",
        breadcrumbs=[crumb("Admin", "admin"), crumb("Queue", "admin_queue"), crumb("Confirm")],
        admin=admin, heading=heading, explanation=explanation, action=action, run_id=run_id,
        button=ACTION_TEXT[action][0], back=back, next_url=safe_next(request.args.get("next"), default=""),
    )


def _start_retry(admin, plan, retry_of):
    """Starts `plan` (`_retry_plan`) as a Generate page job; behind a running job it waits in the list and starts by
    itself (PERF.154). Returns `(message, error)`."""
    database = db_name()
    if plan["database"] and plan["database"] != database:
        return None, (f"That run wrote {plan['database']}, but this site shows {database}. "
                      f"Run it again from the command line instead.")
    try:
        submitted = jobs.submit(plan["kind"], plan["title"], plan["steps"], admin=admin.get("username"), database=database)
    except runline.LineFull as exc:
        return None, str(exc)
    except OSError as exc:
        log.exception(f"Could not start {plan['title']}: {exc}")
        return None, f"The job could not be started: {exc}"
    if submitted.job_id is None:
        activity_log.event("GEN", "job.queue", user=admin.get("username"), kind=plan["kind"], db=database,
                           title=plan["title"], **({"retry_of": retry_of} if retry_of else {"started_from": "queue page"}))
        return f"{submitted.running} is running, so {plan['title']} waits its turn (place {submitted.position}) and starts by itself.", None
    activity_log.event("GEN", "job.start", user=admin.get("username"), job=submitted.job_id, kind=plan["kind"], db=database,
                       title=plan["title"], **({"retry_of": retry_of} if retry_of else {"started_from": "queue page"}))
    return f"Started {plan['title']}.", None


def _start_fill(admin, cookie_header, action):
    """
    Starts the `planetgen` command behind a start button (`FILL_COMMANDS`, ADM.129) as a Generate page job on this
    site's database, as a retry does (`_start_retry`). Refused while everything is stopped; behind a live run it waits its
    turn in the list (PERF.154). Returns `(message, error)`.
    """
    label = ACTION_TEXT[action][0]
    body = apiclient.admin_work(cookie_header, limit=1, offset=0)
    if (body.get("stopped") or {}).get("stopped"):
        return None, "Everything is stopped. Press Resume first; nothing starts until then."
    command = FILL_COMMANDS[action]
    plan = {"kind": command, "title": label, "database": db_name(),
            "steps": [{"label": f"planetgen {command}",
                       "argv": [jobs.python_executable(), *jobs.GENERATE_COMMAND, command]}]}
    message, error = _start_retry(admin, plan, None)
    return message, error


def _start_resume(admin, cookie_header, run):
    """
    Starts `planetgen finish-run --run <id>` (OPS.144, the command behind the Generate page's "Finish the last run", PERF.182) as a Generate page job on this site's database: a new run that keeps the stages `run` finished and runs
    the rest. Refused while everything is stopped, or when the run cannot be carried on (the reason is the command's own). Returns `(message, error)`.
    """
    from . import generate_page
    body = apiclient.admin_work(cookie_header, limit=1, offset=0)
    if (body.get("stopped") or {}).get("stopped"):
        return None, "Everything is stopped. Press Resume first; nothing starts until then."
    found = generate_page.finish_status(db_name(), run["id"])
    if found["error"]:
        return None, found["error"] + " Nothing was changed."
    label = f"Resume run: {found['title']}"
    plan = {"kind": "finish_run", "title": label, "database": db_name(),
            "steps": [{"label": label, "argv": [jobs.python_executable(), *jobs.GENERATE_COMMAND, "finish-run", "--run", run["id"]]}]}
    return _start_retry(admin, plan, run["id"])


@bp.route("/admin/queue/action", methods=["POST"])
def admin_queue_action():
    """Runs a confirmed control, then back to the run (or the list)."""
    admin, bounce = _require_admin()
    if bounce is not None:
        return bounce
    cookie_header = _cookie_header()
    action = request.form.get("action") or ""
    run_id = request.form.get("run") or ""
    target = url_for("web.admin_queue")
    message = error = None
    try:
        if action == "queue-pause":
            ok = apiclient.admin_work_queue(cookie_header, "pause")
            message = "The queue is paused." if ok else "The queue was already paused."
        elif action == "queue-stop-all":
            done = apiclient.admin_work_stop_all(cookie_header)
            message = (f"Everything is stopped: {done['runs']} run(s) canceled"
                       f"{' and the Generate job' if done['job'] else ''}, {done['queued']} queued job(s) removed, "
                       f"{done['killed']} process(es) ended. Nothing starts until you press Resume.")
            if done["survivors"]:
                error = (f"{len(done['survivors'])} process(es) belong to another user and could not be ended from here; "
                         f"run 'sudo planetgen queue stop-all' on the server (pids {', '.join(map(str, done['survivors']))}).")
        elif action == "queue-resume-all":
            ok = apiclient.admin_work_queue(cookie_header, "resume-all")
            message = "Resumed: work can start again." if ok else "Nothing was stopped."
        elif action == "queue-resume":
            ok = apiclient.admin_work_queue(cookie_header, "resume")
            message = "The queue is running again." if ok else "The queue wasn't paused."
        elif action == "clear-finished":
            cleared = apiclient.admin_work_clear_finished(cookie_header)
            message = f"Cleared {cleared} finished {'run' if cleared == 1 else 'runs'}." if cleared \
                else "There were no finished runs to clear."
        elif action == "clear-all":
            canceled, cleared = apiclient.admin_work_clear_all(cookie_header)
            message = (f"Cleared {cleared} {'run' if cleared == 1 else 'runs'}" + (f", {canceled} of them canceled first" if canceled else "") + ".") if cleared \
                else "There were no runs to clear."
        elif action in ("tuning-pin", "tuning-unpin", "tuning-clear"):
            kind = (request.form.get("kind") or "").strip()
            try:
                mb = float(request.form.get("mb") or "") if action == "tuning-pin" else None
            except ValueError:
                mb = None
            if not kind or (action == "tuning-pin" and mb is None):
                error = "Name the job kind and, to fix it, the claim in megabytes."
            else:
                apiclient.admin_work_tuning_set(cookie_header, action.removeprefix("tuning-"), kind, mb)
                message = (f"{kind} now claims {format_megabytes(mb)} until the pin is released." if action == "tuning-pin"
                           else f"{kind} is decided by the job profile again." if action == "tuning-unpin"
                           else f"What was learned for {kind} is forgotten; its next run claims from the typed table.")
        elif action in FILL_COMMANDS:
            message, error = _start_fill(admin, cookie_header, action)
            if message:
                target = url_for("web.generate", _anchor="current-job")
        elif action == "resume":
            _body, run = _load(cookie_header, run_id) if runrecord.RUN_ID_RE.match(run_id) else (None, None)
            if run is None:
                return _flash(_see_other(target), error="That run is no longer there.")
            target = url_for("web.admin_queue_run", run_id=run_id)
            message, error = _start_resume(admin, cookie_header, run)
            if message:
                target = url_for("web.generate", _anchor="current-job")
        elif action in ("cancel", "clear", "retry", "retry-held", "delete"):
            _body, run = _load(cookie_header, run_id) if runrecord.RUN_ID_RE.match(run_id) else (None, None)
            if run is None:
                return _flash(_see_other(target), error="That run is no longer there.")
            target = url_for("web.admin_queue_run", run_id=run_id)
            if action == "delete":
                if apiclient.admin_work_delete(cookie_header, run_id):
                    return _flash(_see_other(url_for("web.admin_queue")), message="Deleted the run's record.")
                error = "Only a finished run can be deleted."
            elif action == "retry":
                plan = _retry_plan(run)
                if plan is None:
                    error = "That run can't be retried from here."
                else:
                    message, error = _start_retry(admin, plan, run_id)
                    if message:
                        target = url_for("web.generate", _anchor="current-job")
            else:
                ok = apiclient.admin_work_control(cookie_header, run_id, action)
                if ok and action == "retry-held":
                    message = f"The held units of “{run['title']}” are queued again and the run goes on."
                elif ok:
                    message = f"{'Canceled' if action == 'cancel' else 'Cleared'} “{run['title']}”."
                    if action == "cancel":     # back to the page the run's page was opened from, as the Generate job page does
                        target = safe_next(request.form.get("next"), default=target)
                elif action == "retry-held":
                    error = f"“{run['title']}” is not held any more."
                elif action == "clear":
                    error = f"“{run['title']}” is still answering, or has finished. Cancel it instead."
                else:
                    message = f"“{run['title']}” has finished already."
        else:
            error = "Unknown action."
    except apiclient.ApiError as exc:
        error = _api_message(exc)
    # The API wrote each change to the audit and activity logs; a retry is logged as the job it starts (`_start_retry`).
    return _flash(_see_other(target), **({"error": error} if error else {"message": message}))
