# planetgen/queue/stopall.py

"""
Stop everything (PERF.186): the one way to end all work on the host and keep it from starting again until an admin says
so. `stop_all` writes the hold, cancels every live run and the Generate page's job and its waiting ones, stops the site's
light jobs, has the supervisor end every job process it forked and the rows of the ledger (`controls.stop_everything`;
there is no queue to empty since RQ went, OPS.235), and kills every planetgen job runner and command process on this host
together with the processes they started. While the hold is there nothing starts: `refuse_while_stopped` (called by
`updateguard.refuse_while_updating`, which every start of a run, a job, the supervisor, a whole-map build and an orbital
update already calls) raises `Stopped`, the tile prefetch queues nothing, and a supervisor that is still alive forks no
job while the queue pause that is set with the hold is on (`supervisor.Launches.turn`).
`resume_all` removes the hold and the queue pause (`pause`).

The hold is a file in the state folder (`maintenance.state_dir`, `stopped.json`), not a flag in Redis, so it survives a
restart of Redis, the web server and the host, and is seen by the command line, the web server and a supervisor that starts alike. The
Queue page and `planetgen queue stop-all` / `resume` are the controls.

Only processes this user may signal can be killed: run it as root (or as the web user when the work was started from the
site); what could not be signalled is reported, and the hold still keeps the rest from starting anything.
"""

import contextlib
import json
import os
import signal
import subprocess
import tempfile
import time
from datetime import datetime, timezone

from planetgen.admin import maintenance, stop_reason
from planetgen.util import log
from planetgen.util import process

FILE_NAME = "stopped.json"
"""str: The hold's file in the state folder: `{"by": name, "at": Unix seconds}` as JSON."""

RESUME_HINT = "planetgen queue resume"
"""str: The command that lifts the hold (the Queue page's Resume button does the same)."""

TERM_SECONDS = 5.0
"""float: How long processes asked to end (SIGTERM) get before they are killed (SIGKILL)."""

ROUNDS = 4
"""int: How many times the process list is looked at and what is found killed: a process that a dying parent started
in its last moment is found by the next look."""

ROOT_MODULES = ("planetgen.cli.generate", "planetgen.web.job_runner", "planetgen.cli.warm",
                "planetgen.cli.orbits", "planetgen.cli.smoke", "planetgen.cli.benchmark", "planetgen.cli.reset",
                "planetgen.cli.checkdb", "planetgen.cli.stage_progress")
"""tuple: The modules whose processes `stop_all` ends, with every process they started (their command line has `-m`
and the module). Not the maintenance, migrate and config commands, nor this one."""

ORPHAN_MARKERS = ("multiprocessing.spawn", "multiprocessing.forkserver")
"""tuple: The command lines of a process pool's children; one whose parent is gone (adopted by init) is a left-over of a
job that was killed, and is ended too."""


class Stopped(Exception):
    """Work was refused because everything was stopped; the message says what and how to resume."""


def _now():
    """The time now, Unix seconds: what the hold's `at` is written from."""
    return time.time()


def path():
    """The hold's file."""
    return os.path.join(maintenance.state_dir(), FILE_NAME)


def state():
    """The hold as it stands: `{"stopped": bool, "by": name or None, "at": Unix seconds or None}`."""
    try:
        with open(path(), "r", encoding="utf-8") as handle:
            body = json.load(handle)
    except OSError:
        return {"stopped": False, "by": None, "at": None}
    except ValueError:
        body = {}       # a hold whose file is damaged still holds
    if not isinstance(body, dict):
        body = {}
    return {"stopped": True, "by": body.get("by"), "at": body.get("at")}


def is_stopped():
    """Whether the hold is on."""
    return state()["stopped"]


def _since(held):
    """`" since <the hold's time in UTC>"` for the refusal's message, or `""` for a hold that names no time (`held` is `state`'s dict)."""
    if not held.get("at"):
        return ""
    return " since " + datetime.fromtimestamp(held["at"], timezone.utc).strftime("%Y-%m-%d %H:%M:%SZ")


def refuse_while_stopped(what):
    """
    Raises `Stopped` naming `what` when the hold is on.

    Args:
        what (str): What was about to start ("A Generate job", "The supervisor").
    """
    held = state()
    if not held["stopped"]:
        return
    by = f" by {held['by']}" if held.get("by") else ""
    raise Stopped(f"{what} can't start: everything was stopped{by}{_since(held)}. Nothing starts until an admin resumes "
                  f"it (`{RESUME_HINT}`, or Resume on the admin Queue page).")


def _write_hold(who):
    """Writes the hold's file, naming `who` (64 characters at most) and the time, through a temporary file renamed into place; the state folder is made where it is missing. A hold that is on already is
    left as it is: the first is the one kept. Returns whether this call wrote it."""
    target = path()
    os.makedirs(os.path.dirname(target) or ".", exist_ok=True)
    if os.path.exists(target):
        return False        # the first hold is the one kept
    fd, temp = tempfile.mkstemp(prefix=".stopped-", dir=os.path.dirname(target) or ".")
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        json.dump({"by": str(who or "")[:64] or None, "at": _now()}, handle)
        handle.write("\n")
        os.fchmod(handle.fileno(), 0o644)       # SEC.62: on the open file, never by its name, which the web user's folder could swap for a link
    os.replace(temp, target)
    return True


# ---------------------------------------------------------------------
# The processes
# ---------------------------------------------------------------------

def process_table():
    """`{pid: (ppid, args)}` of every process on the host, `{}` where `ps` fails."""
    try:
        listing = subprocess.run(["ps", "-axww", "-o", "pid=,ppid=,args="], capture_output=True, text=True, timeout=20,
                                 check=False).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    table = {}
    for line in listing.splitlines():
        parts = line.split(None, 2)
        if len(parts) == 3 and parts[0].isdigit() and parts[1].isdigit():
            table[int(parts[0])] = (int(parts[1]), parts[2])
    return table


def _ancestors(table, pid):
    """`pid`, its parent, the parent's parent and so on, as a set, as far as `table` (`process_table`) names a parent."""
    found = set()
    while pid and pid not in found:
        found.add(pid)
        pid = table.get(pid, (0, ""))[0]
    return found


def _is_root(args):
    """Whether the command line `args` runs one of `ROOT_MODULES`: the module is a word of its own in it (after `-m`), or joined to the flag (`-m<module>`)."""
    words = args.split()
    for module in ROOT_MODULES:
        if module in words or f"-m{module}" in words:
            return True
    return False


def find_targets(table, protected=()):
    """
    The pids `stop_all` ends: every process running one of `ROOT_MODULES` or an orphaned pool child, and every
    descendant of those, less `protected` (this process and the processes that started it).

    Args:
        table (dict): `process_table`.
        protected (iterable): Pids never returned.

    Returns:
        list: Pids, parents before children.
    """
    roots = [pid for pid, (ppid, args) in table.items()
             if _is_root(args) or (ppid == 1 and any(marker in args for marker in ORPHAN_MARKERS))]
    children = {}
    for pid, (ppid, _args) in table.items():
        children.setdefault(ppid, []).append(pid)
    ordered, seen = [], set(protected)
    queue = sorted(roots)
    while queue:
        pid = queue.pop(0)
        if pid in seen:
            continue
        seen.add(pid)
        ordered.append(pid)
        queue.extend(sorted(children.get(pid, [])))
    return ordered


_alive = process.pid_alive
"""callable: `process.pid_alive`: whether a process with the pid is running here (a process of another user counts as running, a zombie does not)."""


def _signal(pids, number):
    """Sends `number` to each pid; returns the pids that could not be signalled for want of permission."""
    refused = []
    for pid in pids:
        try:
            os.kill(pid, number)
        except PermissionError:
            refused.append(pid)
        except OSError:
            pass
    return refused


def kill_processes(protected=None, term_seconds=None):
    """
    Ends every planetgen job runner and command process on this host (`find_targets`) and what they started: SIGTERM, then SIGKILL for what is
    left after `term_seconds`, looking again up to `ROUNDS` times for what the dying ones started.

    Returns:
        dict: `{"killed": count, "survivors": [pid, ...]}`; a survivor is a process this user may not signal.
    """
    term_seconds = TERM_SECONDS if term_seconds is None else term_seconds
    mine = {os.getpid()}
    protected = set(protected or ()) | mine
    killed, survivors = set(), []
    for _round in range(ROUNDS):
        table = process_table()
        protected |= _ancestors(table, os.getpid())
        targets = find_targets(table, protected)
        if not targets:
            survivors = []
            break
        killed.update(targets)
        for pid in targets:
            stop_reason.leave(pid, "stop-all ended every planetgen worker and command on this machine")
        refused = set(_signal(targets, signal.SIGTERM))
        deadline = time.monotonic() + term_seconds
        while time.monotonic() < deadline and any(_alive(pid) for pid in targets if pid not in refused):
            time.sleep(0.1)
        left = [pid for pid in targets if pid not in refused and _alive(pid)]
        refused |= set(_signal(left, signal.SIGKILL))
        time.sleep(0.2)
        survivors = sorted(pid for pid in targets if _alive(pid))
        protected |= set(refused)       # a process this user may not signal is not tried again
    return {"killed": len(killed), "survivors": survivors}


# ---------------------------------------------------------------------
# Runs, queues and jobs
# ---------------------------------------------------------------------

def _cancel_runs(connection, who):
    """Cancels every run of the server that is live or held (`runcontrol.cancel_run`, naming `who`; a run that is over answers `None` and is not counted). A run whose cancel fails is logged as swallowed
    and the next is tried. Returns how many it canceled."""
    from planetgen.queue import runcontrol, runrecord

    canceled = 0
    for run_id in runrecord.recent_runs(connection, limit=100_000):
        try:
            if runcontrol.cancel_run(connection, run_id, who=who) is not None:
                canceled += 1
        except Exception as exc:       # noqa: BLE001 -- the next run, and the kill that follows, still go ahead
            log.swallowed("queue/stopall", "_cancel_runs", exc)
    return canceled


def _empty_queues(connection):
    """Stops the site's light jobs (OPS.235: RQ is gone, so there is no queue of waiting jobs to empty; the rows of the ledger are canceled by `controls.stop_everything`). Returns how many it stopped."""
    from planetgen.queue import lightjobs

    try:
        return lightjobs.stop_all(connection)        # OPS.230: the site's light jobs are not on a queue; the supervisor ends the ones that run
    except Exception as exc:       # noqa: BLE001 -- the rest of the stop still goes ahead
        log.swallowed("queue/stopall", "_empty_queues", exc)
        return 0


def _job_roots():
    """The jobs folders that exist (looked for, never made: an update on a new machine must not create it as root)."""
    from planetgen.web import jobs

    roots = dict.fromkeys((jobs.configured_jobs_dir(), os.path.join(tempfile.gettempdir(), "planetgen-jobs")))
    return [root for root in roots if os.path.isdir(root)]


def _stop_jobs():
    """Drops the Generate page's waiting jobs and cancels its running one (`jobs.cancel_job`: a request to the supervisor that ends its rows and stops its step); the processes
    that are left are ended by `kill_processes`. Returns `(jobs stopped, folders)`."""
    from planetgen.web import jobs

    stopped, roots = 0, _job_roots()
    for root in roots:
        with contextlib.suppress(Exception):
            jobs.discard_all_queued(root)
        with contextlib.suppress(Exception):
            active = jobs.active_job(root)
            if active:
                jobs.cancel_job(active["id"], root)
                stopped += 1
    return stopped, roots


def _free_job_locks(roots):
    """Frees the Generate page's job lock whoever holds it (`jobs.free_lock`), where a jobs folder exists (`roots`, from `_stop_jobs`); an `OSError` from it is passed over."""
    from planetgen.web import jobs

    if roots:
        with contextlib.suppress(OSError):
            jobs.free_lock()


def stop_all(who=None, connection=None, kill=True, hold=True):
    """
    Stops everything: the hold first (so nothing starts while the rest is done), then the Generate page's job, every live
    run, the site's light jobs and the job processes the supervisor forked (with the rows of the ledger), and last every planetgen process on the host.

    Args:
        who (str, optional): Who stopped it, for the hold, the run records and the audit.
        connection: The Redis client (default the configured server; `None` when none answers: the hold and the kill
            still happen).
        kill (bool): Tests pass `False` to leave the process table alone.
        hold (bool): Whether to leave the hold on. `update.sh` passes `False`: the update's own lock keeps new work
            out while it runs, and the site works again after it, but nothing the update left running survives it.

    Returns:
        dict: `{"already": the hold was on, "runs": canceled, "queued": the site's light jobs stopped and rows of the ledger
            canceled, "job": a page job was stopped, "jobs": job processes the supervisor stopped, "killed": processes ended by the scan,
            "survivors": pids this user could not signal}`.
    """
    from planetgen.queue import controls, pause, redisqueue

    already = (not _write_hold(who)) if hold else is_stopped()
    if connection is None:
        with contextlib.suppress(Exception):
            connection = redisqueue.connect()
            connection.ping()
    summary = {"already": already, "runs": 0, "queued": 0, "job": 0, "jobs": 0, "killed": 0, "survivors": []}
    job_roots = []
    try:
        summary["job"], job_roots = _stop_jobs()
    except Exception as exc:       # noqa: BLE001 -- the kill below stops the job's processes whatever this did
        log.swallowed("queue/stopall", "stop_all", exc)
    if connection is not None:
        if hold:
            with contextlib.suppress(Exception):
                pause.pause(who or "stop everything", connection)
        summary["runs"] = _cancel_runs(connection, who)
        with contextlib.suppress(Exception):
            summary["queued"] = _empty_queues(connection)
        with contextlib.suppress(Exception):
            stopped = controls.stop_everything(connection, who)     # OPS.234: the supervisor ends every job process it forked, and the rows of the ledger; the scan below is the second line
            summary["jobs"], summary["queued"] = stopped["jobs"], summary["queued"] + stopped["rows"]
    if kill:
        summary.update(kill_processes())
    if connection is not None:
        with contextlib.suppress(Exception):
            summary["queued"] += _empty_queues(connection)      # what a dying process queued in its last moment
    _free_job_locks(job_roots)
    return summary


def resume_all(connection=None):
    """
    Lifts the hold and the queue pause, so work can start again; nothing is started by this.

    Returns:
        bool: Whether the hold was on.
    """
    from planetgen.queue import pause, redisqueue

    was = is_stopped()
    with contextlib.suppress(OSError):
        os.remove(path())
    try:
        pause.resume(connection or redisqueue.connect())
    except Exception as exc:       # noqa: BLE001 -- no Redis, no pause to lift
        log.swallowed("queue/stopall", "resume_all", exc)
    return was
