# planetgen/admin/updateguard.py

"""
The update guard (OPS.41, OPS.53, OPS.54)
=========================================

While `update.sh` (or a manual `planetgen.cli.migrate` that has something to
migrate) changes the checkout and the databases, nothing else may run:

* **The site is closed** (OPS.41): maintenance mode (`admin/maintenance.py`) is turned on with the cause
  `UPDATE_CAUSE` before anything changes and turned off only when the update has finished. An update that fails
  leaves it on, with a message naming the step and the command that turns it off, because the database may be
  half migrated.
* **Running work is listed first and stopped only with the operator's word** (OPS.53, DB.29): every Generate job,
  run in the run record (PERF.96), queued job on the shared queues and long command-line run (the orbital update,
  the Galaxy Map warm-up) is printed; the update goes on only when the operator agrees to cancel them (`--yes`, or
  a typed y on the terminal), each is stopped through its own cancel path, and the update waits until none is
  left. A job that does not stop in time is reported and the update stops before it has changed anything. Nobody
  to ask is a no: a run started by systemd or cron (`started_unattended`) and one with no terminal refuse unless
  `--yes` was given, and a question left unanswered for `PROMPT_SECONDS` is a no too.
* **A run started by systemd stops everything but generation** (DB.29, Boss 11-06): the monthly timer and the admin Update
  button have nobody to ask, so a `systemd` start cancels the work it lists without `--yes`, each with a stop reason
  saying so (`stop_reason`), except what is generating new content (a Generate job, a generation run, a job on the
  generation queue; the items marked `protect`). Those are never canceled: with any of them running the update
  changes nothing and says so, and the next firing or press tries again. Cron and a person's own start keep the old
  rule (the question, or `--yes`).
* **Nothing new starts** (OPS.53, OPS.54): the update takes a lock, `update.lock` in the state folder, and
  `refuse_while_updating` (called by the Generate page's job starter, the API's job queue, the work queue's runs,
  the queue's workers and the orbital update) refuses for as long as the lock is held by a live process or the
  maintenance state still has the cause `UPDATE_CAUSE`.

A run that is not a queue job registers itself in the state folder's `running` folder (`running`), which is how
the guard sees it. The folder is open to every user (mode 1777: each user a run starts as registers there) and the guard
often runs as root, so a marker is believed only when it is a plain file, named for its own pid, owned by the user the
process of that pid runs as (SEC.38): a local user cannot make the guard signal somebody else's process, and a marker is
written to a name that does not exist yet, never through a link. This module imports no Flask and, at import time, nothing outside the standard library and
`admin/maintenance.py`; the sources of running work import what they need when they are asked.
"""

import contextlib
import json
import os
import select
import signal
import stat
import sys
import tempfile
import time
from datetime import datetime, timezone

from planetgen.admin import maintenance, stop_reason
from planetgen.queue import stopall
from planetgen.util import log
from planetgen.util import process
from planetgen.util.format import format_duration_seconds

UPDATE_CAUSE = "update"
"""str: The maintenance `cause` of an update."""

UPDATE_REASON = "The site is being updated and will be back in a moment."
"""str: What visitors are told while an update runs."""

EX_TEMPFAIL = 75
"""int: The exit code of a run that did nothing because an update is running (BSD `EX_TEMPFAIL`): a timer simply
tries again at its next firing."""

LOCK_ENV = "PLANETGEN_UPDATE_LOCK_FILE"
"""str: The environment variable that names the lock file."""

OWNER_ENV = "PLANETGEN_UPDATE_PID"
"""str: The process id of the update that runs a command (set by `update.sh`), so a `migrate` it starts knows the
update already holds the lock."""

LOCK_NAME = "update.lock"
"""str: The lock file's name in the state folder (`lock_path`)."""

RUNNING_DIR = "running"
"""str: The name, in the state folder, of the folder the long command-line runs register in (`running_dir`)."""

STOP_SECONDS = 600
"""int: How long the update waits for the work it canceled to end."""

POLL_SECONDS = 2.0
"""float: How often it looks again while it waits."""

PROMPT_SECONDS = 30
"""int: How long the question to cancel the running work waits for an answer; silence is a no (DB.29)."""

TIMER_PARENTS = ("cron", "crond", "anacron", "atd")
"""tuple: The names of the processes whose children have no person at the keyboard."""

TURN_OFF_HINT = "python -m planetgen.cli.maintenance off"
"""str: The command that opens the site again after a failed update."""


class UpdateRunning(OSError):
    """Work was refused because an update is running; the message says what and why."""


def _iso(moment):
    """A UTC `datetime` as the guard's time text, `2026-10-15T08:00:00Z`."""
    return moment.strftime("%Y-%m-%dT%H:%M:%SZ")


def _now():
    """This moment as the guard's time text."""
    return _iso(datetime.now(timezone.utc))


pid_alive = process.pid_alive
"""Whether a process with this id is running here (`util.process.pid_alive`; a test patches this name)."""


def lock_path():
    """The lock file: `PLANETGEN_UPDATE_LOCK_FILE`, else `update.lock` in the state folder."""
    return os.environ.get(LOCK_ENV) or os.path.join(maintenance.state_dir(), LOCK_NAME)


def read_lock():
    """The update's lock (`{"pid", "since", "by", "kept"}`) while its process is alive, else `None`. The lock of a
    process that died is ignored (and replaced by the next update)."""
    try:
        with open(lock_path(), "r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict) or not pid_alive(data.get("pid")):
        return None
    return data


def is_updating():
    """Whether an update runs: its lock is held by a live process, or maintenance mode still has the update's cause
    (an update that failed leaves the site closed, and nothing may run until an admin opens it)."""
    state = maintenance.read()
    return read_lock() is not None or (state["enabled"] and state["cause"] == UPDATE_CAUSE)


def inside_update():
    """Whether this process was started by the update that holds the lock (`OWNER_ENV`)."""
    lock = read_lock()
    try:
        return lock is not None and lock["pid"] == int(os.environ.get(OWNER_ENV, ""))
    except ValueError:
        return False


def refuse_while_updating(what):
    """
    Raises `UpdateRunning` naming `what` when an update runs. The update's own commands (`inside_update`) pass.
    Raises `UpdateRunning` too when everything was stopped (`stopall`, PERF.186), saying so.

    Args:
        what (str): What was about to start ("A Generate job", "The orbital update").
    """
    try:
        stopall.refuse_while_stopped(what)      # PERF.186: stopped, then not even an update's own commands start work
    except stopall.Stopped as exc:
        raise UpdateRunning(str(exc)) from exc
    if inside_update() or not is_updating():
        return
    raise UpdateRunning(f"{what} can't start: the site is being updated. Try again when the update has finished "
                        f"(if it failed, an admin opens the site again with `{TURN_OFF_HINT}`).")


def _write_lock(pid, by, kept):
    """
    Writes the lock for process `pid`: a temporary file renamed into place, so a reader never finds half a lock.
    `by` says who started the update. `kept` says the site was already closed by an admin when the update began, so
    `end` leaves that closing alone.

    The state folder is the web user's and update.sh runs this as root, so the lock is written through
    `backup.core.atomic_write` (a new temporary name, mode and owner set through its descriptor), never through a
    temporary name a link planted in the folder could sit under (SEC.62).
    """
    from planetgen.backup import core as backup_core       # here, not at import time (the module docstring)
    text = json.dumps({"pid": pid, "since": _now(), "by": by, "kept": kept}) + "\n"
    backup_core.atomic_write(lock_path(), text.encode("utf-8"), mode=0o644, hint=maintenance.FIX_HINT)


def _remove_lock():
    """Removes the lock file. One that is not there, or cannot be removed, is passed over."""
    with contextlib.suppress(OSError):
        os.unlink(lock_path())


# ---------------------------------------------------------------------
# What is running
# ---------------------------------------------------------------------

def running_dir():
    """The folder the long command-line runs register in."""
    return os.path.join(maintenance.state_dir(), RUNNING_DIR)


@contextlib.contextmanager
def running(kind, title, **extra):
    """
    Registers this process as running `kind` (`"orbits"`, `"warm-map"`) for the guard to list and cancel, for the
    length of the block. A folder that can't be written only means the guard does not see this run. `extra` is kept in
    the marker (`admin/cachebuild.py` reads `refuse`). The marker is written and removed through the folder opened
    without following a link (`stop_reason.open_shared_file`, SEC.67), as root's runs write it too.
    """
    name = f"{kind}-{os.getpid()}.json"
    registered = False
    try:
        with stop_reason.open_shared_file(running_dir(), name) as handle:        # SEC.38: every user a run starts as may register
            json.dump({"kind": kind, "title": title, "pid": os.getpid(), "since": _now(), **extra}, handle)
        registered = True
    except OSError:
        registered = False
    try:
        yield
    finally:
        if registered:
            stop_reason.remove_shared_file(running_dir(), name)


def process_owner(pid):
    """The user id the process `pid` runs as (its `/proc` folder's owner), or `None` when that cannot be told."""
    try:
        return os.stat(f"/proc/{int(pid)}").st_uid
    except (OSError, ValueError, TypeError):
        return None


def marker_is_genuine(name, status, data):
    """
    Whether the marker file `name` (its `os.fstat` as `status`, parsed as `data`) was left by the process it names
    (SEC.38): a plain file (not a link) called `<kind>-<pid>.json` for that very pid, owned by the user that pid runs
    as. A marker anybody may forge would let a local user have the guard (root, in `update.sh`) signal any process of
    the machine. Where the owner of the process cannot be told, a guard running as root believes nothing; any other
    user can only signal their own processes anyway. The status is the one of the file that was read, never looked up
    again by its name (SEC.67).
    """
    pid = data.get("pid")
    if not isinstance(pid, int) or isinstance(pid, bool) or pid <= 0 or name != f"{data.get('kind')}-{pid}.json":
        return False
    if not stat.S_ISREG(status.st_mode):
        return False
    return runs_as(pid, status.st_uid)


def runs_as(pid, uid):
    """
    Whether the process `pid` runs as the user `uid` (`process_owner`), the test a pid read from a file anybody of that
    user could have written passes before it is signaled (SEC.38: the run markers, `marker_is_genuine`; SEC.69: the step
    of a Generate job, `web/jobs._end_step_group`). Where the owner of the process cannot be told, a caller running as
    root believes nothing; any other user can only signal their own processes anyway.
    """
    owner = process_owner(pid)
    if owner is None:
        return os.geteuid() != 0
    return owner == uid


class MarkerSource:
    """The registered command-line runs (`running`). Canceled with SIGTERM."""

    name = "run"
    """str: The `source` of this source's items, by which `cancel_all` finds the source that cancels one."""

    def items(self):
        """The registered runs: every marker of the running folder that is a plain file, parses, names a live process
        and is genuine (`marker_is_genuine`). The marker of a process that is gone is removed. The folder is opened once,
        never through a link, and each marker is looked at, read and removed through it (`log.opened_folder`, SEC.67): a
        link at the folder's name had the guard, root in update.sh, remove the JSON files of whatever folder it named."""
        found = []
        try:
            with log.opened_folder(running_dir(), make=False) as where:
                for name in sorted(os.listdir(where)):
                    try:
                        if not stat.S_ISREG(os.stat(name, dir_fd=where, follow_symlinks=False).st_mode):
                            continue            # a link, a pipe: not a marker, and never opened (a pipe would block the guard)
                        descriptor = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=where)
                        with os.fdopen(descriptor, "r", encoding="utf-8") as handle:
                            status = os.fstat(descriptor)
                            data = json.load(handle)
                    except (OSError, ValueError):
                        continue
                    if not isinstance(data, dict):
                        continue
                    if not pid_alive(data.get("pid")):
                        with contextlib.suppress(OSError):
                            os.unlink(name, dir_fd=where)       # the process is gone, so whoever wrote the marker, it names nothing to signal
                        continue
                    if not marker_is_genuine(name, status, data):
                        continue
                    found.append({"source": self.name, "kind": str(data.get("kind")), "id": str(data["pid"]),
                                  "title": str(data.get("title") or data.get("kind")), "started": data.get("since"),
                                  "holds": "a command-line run", "queued": False, "pid": data["pid"]})
        except OSError:
            pass                # no folder, or not a folder of its own: no registered run to see
        return found

    def cancel(self, item):
        """Leaves the stop reason for the run's process (`item["why"]`, or the guard's standard one) and sends it
        SIGTERM."""
        stop_reason.leave(item["pid"], item.get("why") or "the update guard canceled it, because an update or a cancel from the Stats page needs the machine")
        with contextlib.suppress(OSError):
            os.kill(item["pid"], signal.SIGTERM)
        return True


class GenerateJobSource:
    """The Generate page's job (`web/jobs.py`), running or just started. Canceled through the supervisor (`jobs.cancel_job`). Looks
    where the job directory is without creating it: an update on a new machine must not make it as root."""

    name = "generate-job"
    """str: The `source` of this source's items."""

    def items(self):
        """The active job of each job folder that exists: the configured one and the temporary folder's
        `planetgen-jobs`. Marked `protect`: an update that systemd started never cancels it."""
        from planetgen.web import jobs
        found = []
        for root in dict.fromkeys((jobs.configured_jobs_dir(), os.path.join(tempfile.gettempdir(), "planetgen-jobs"))):
            try:
                job = jobs.active_job(root) if os.path.isdir(root) else None
            except OSError:         # no Redis server answers: the lock is kept there, so no job holds it
                job = None
            if job is None:
                continue
            started = _iso(datetime.fromtimestamp(job["created_at"], timezone.utc)) if job.get("created_at") else None
            found.append({"source": self.name, "kind": job.get("kind") or "job", "id": job["id"],
                          "title": job.get("title") or "Generate job", "started": started,
                          "holds": "the Generate page's job lock", "queued": job["status"] == "starting",
                          "root": root, "protect": True})
        return found

    def cancel(self, item):
        """Cancels the job through its supervisor."""
        from planetgen.web import jobs
        return jobs.cancel_job(item["id"], item["root"])


class _RedisSource:
    """A source of update blockers read from Redis at `url` (the configured server when `None`)."""

    def __init__(self, url=None):
        self.url = url

    def _connection(self):
        """A connection that has answered a ping; raises the client's error when no server does."""
        from planetgen.queue import redisqueue
        connection = redisqueue.connect(self.url or redisqueue.redis_url())
        connection.ping()
        return connection


class QueuedJobSource(_RedisSource):
    """The site's light jobs (`queue/lightjobs.py`) that wait or run. A run's units belong to the run and are canceled with it (OPS.235: no job waits on a queue of its own any more, so there is
    no other job to list). Canceled with `lightjobs.request_stop`."""

    name = "queue-job"
    """str: The `source` of this source's items."""

    def items(self):
        """The light jobs that wait or run; none when no Redis server answers."""
        try:
            connection = self._connection()
        except Exception as exc:  # noqa: BLE001 -- no Redis server: nothing is queued
            log.swallowed("admin/updateguard", "QueuedJobSource.items", exc)
            return []
        return self._light_jobs(connection)

    def _light_jobs(self, connection):
        """The site's light jobs (`queue/lightjobs.py`) that wait or run: they are not on a queue."""
        from planetgen.queue import lightjobs
        try:
            return [{"source": self.name, "kind": "light", "id": item["id"], "title": item["function"] or item["id"], "started": _iso(datetime.fromtimestamp(item["started"], timezone.utc)) if item["started"] else None,
                     "holds": f"the {item['lane']} lane", "queued": item["state"] == "queued", "queue": "light", "protect": False} for item in lightjobs.live(connection)]
        except Exception as exc:  # noqa: BLE001 -- a list that cannot be read lists nothing
            log.swallowed("admin/updateguard", "QueuedJobSource._light_jobs", exc)
            return []

    def cancel(self, item):
        """Asks the light job to stop."""
        from planetgen.queue import lightjobs
        lightjobs.request_stop(self._connection(), item["id"])
        return True


class RunRecordSource(_RedisSource):
    """The runs whose record in Redis says they are live (`queue/runrecord.py`, PERF.96): a `planetgen` run from
    the command line, one a Generate job started, a check or a warm-up. Canceled through `runcontrol.cancel_run`
    (PERF.99), which takes the run's waiting units off the queue and stops the started ones."""

    name = "run-record"
    """str: The `source` of this source's items; `cancel_all` asks this source first."""

    def items(self):
        """The live runs of the run record. A generation run is marked `protect` (an update that systemd started
        never cancels it) and `drain` (any other update holds it and carries it on afterwards). A record that
        cannot be read is passed over with a warning; no Redis server means no runs."""
        from planetgen.queue import runrecord
        try:
            connection = self._connection()
        except Exception as exc:  # noqa: BLE001 -- no Redis server: no run records
            log.swallowed("admin/updateguard", "RunRecordSource.items", exc)
            return []
        found = []
        for run_id in runrecord.recent_runs(connection, limit=100_000):
            try:
                run = runrecord.read_run(connection, run_id)
            except Exception:  # noqa: BLE001 -- one malformed record never aborts the update
                log.warning("Skipped the unreadable run record %s.", run_id)
                continue
            if run is None or run["state"] not in runrecord.LIVE_STATES:
                continue
            started = run["started"] or run["created"]
            found.append({"source": self.name, "kind": run["kind"], "id": run_id, "title": run["title"],
                          "started": _iso(datetime.fromtimestamp(started, timezone.utc)) if started else None,
                          "holds": "the generation slot" if run["kind"] == runrecord.GENERATION else "a run slot",
                          "queued": False, "protect": run["kind"] == runrecord.GENERATION, "drain": run["kind"] == runrecord.GENERATION})
        return found

    def cancel(self, item):
        """A generation run is drained, not canceled (OPS.222): held "stopped for update", its units stop at their next piece, and the end of the update carries it on (`held.resume_after_update`)."""
        from planetgen.queue import held, runcontrol
        connection = self._connection()
        if item.get("drain"):
            return held.drain_run(connection, item["id"])
        return runcontrol.cancel_run(connection, item["id"], who="update") is not None


def default_sources(url=None):
    """The sources the guard looks at: Generate jobs, runs in the run record, queued jobs, registered runs."""
    return [GenerateJobSource(), RunRecordSource(url), QueuedJobSource(url), MarkerSource()]


# ---------------------------------------------------------------------
# Whether there is anybody to ask
# ---------------------------------------------------------------------

def _parent_names(pid=None):
    """The names of this process's ancestors, nearest first (Linux `/proc`; empty where there is none)."""
    names = []
    pid = os.getppid() if pid is None else pid
    while pid > 1 and len(names) < 32:
        try:
            with open(f"/proc/{pid}/stat", "rb") as handle:
                text = handle.read().decode("utf-8", "replace")
        except OSError:
            break
        names.append(text.partition("(")[2].rpartition(")")[0])
        fields = text.rpartition(")")[2].split()
        pid = int(fields[1]) if len(fields) > 1 else 0
    return names


def started_unattended(environ=None, parents=None, stdin_is_terminal=None):
    """
    Whether systemd or cron started this run, so nobody is at the keyboard (DB.29): it takes the answer to "cancel
    the running work?" as no unless `--yes` was given.

    systemd sets `JOURNAL_STREAM` for a service whose output goes to the journal, and `INVOCATION_ID` for every
    process of a unit (a terminal opened in a desktop session has that one too, and a terminal on its stdin);
    cron is the name of an ancestor process.

    Returns:
        str | None: `"systemd"`, `"cron"`, or `None` when a person may be there.
    """
    environ = os.environ if environ is None else environ
    if stdin_is_terminal is None:
        stdin_is_terminal = sys.stdin is not None and sys.stdin.isatty()
    if environ.get("JOURNAL_STREAM") or (environ.get("INVOCATION_ID") and not stdin_is_terminal):
        return "systemd"
    names = _parent_names() if parents is None else parents
    return "cron" if any(name in TIMER_PARENTS for name in names) else None


def answer_within(question, seconds=PROMPT_SECONDS, stdin=None):
    """
    Asks `question` on the terminal and waits `seconds` for a line.

    Returns:
        str | None: The reply, or `None` when none came in time (no answer is a no).
    """
    stdin = sys.stdin if stdin is None else stdin
    sys.stdout.write(question)
    sys.stdout.flush()
    ready, _, _ = select.select([stdin], [], [], seconds)
    if not ready:
        sys.stdout.write("\n")
        return None
    return stdin.readline()


def list_running(sources):
    """Every running or queued piece of work from `sources`, each as a dict (`source`, `kind`, `id`, `title`,
    `started`, `holds`, `queued`)."""
    found = []
    for source in sources:
        found.extend(source.items())
    return found


def describe(items):
    """The lines that list `items` for the operator."""
    lines = []
    for item in items:
        state = "queued" if item.get("queued") else "running"
        started = f", started {item['started']}" if item.get("started") else ""
        lines.append(f"  - {item['title']} ({item['kind']} {item['id']}, {state}{started}; holds {item['holds']})"
                     + (" -- held for the update, not canceled: it goes on after it" if item.get("drain") else ""))
    return lines


SYSTEMD_WHY = "the update guard canceled it: an update started by systemd needs the machine (it will not cancel generation)"
"""str: The stop reason left for a command-line run canceled by an update that systemd started."""


def protected(items):
    """The items that are generating new content (`protect`), which a systemd-started update never cancels."""
    return [item for item in items if item.get("protect")]


def cancel_all(sources, items, write=print, why=None):
    """Asks each source to stop `items` through its own cancel path (`why` is the stop reason left for a
    command-line run)."""
    by_name = {source.name: source for source in sources}
    for item in sorted(items, key=lambda item: item["source"] != "run-record"):     # OPS.222: a run is drained before the process that follows it is stopped, so that process cannot end the run
        if why:
            item = {**item, "why": why}
        try:
            by_name[item["source"]].cancel(item)
        except Exception as exc:  # noqa: BLE001 -- reported; the wait below decides whether it stopped
            log.swallowed("admin/updateguard", "cancel_all", exc)
            write(f"  could not ask {item['title']} ({item['kind']} {item['id']}) to stop: {exc}")


def wait_until_idle(sources, timeout=STOP_SECONDS, poll=POLL_SECONDS, write=print, clock=time.monotonic,
                    sleep=time.sleep, spare_generation=False, why=None):
    """
    Cancels everything running and waits until nothing is, looking again every `poll` seconds (work that appeared
    meanwhile is canceled too: only the first look asked the operator).

    Returns:
        list: What is still there after `timeout` seconds (empty when all stopped).
    """
    deadline = clock() + timeout
    asked = set()
    while True:
        items = list_running(sources)
        if spare_generation:
            items = [item for item in items if not item.get("protect")]      # begin() looks at those itself
        if not items:
            return []
        fresh = [item for item in items if (item["source"], item["id"]) not in asked]
        if fresh:
            cancel_all(sources, fresh, write, why)
            asked.update((item["source"], item["id"]) for item in fresh)
        if clock() >= deadline:
            return items
        sleep(poll)


# ---------------------------------------------------------------------
# Beginning and ending an update
# ---------------------------------------------------------------------

def begin(pid, by="update.sh", sources=None, interactive=False, yes=False, unattended=None,
          answer=None, write=print, timeout=STOP_SECONDS, poll=POLL_SECONDS):
    """
    Starts an update: lists what runs and gets the operator's word to cancel it, takes the lock, closes the site and
    stops the work, before the first change.

    Args:
        pid (int): The process that holds the lock for as long as it lives (`update.sh`'s shell).
        sources: What to look at (`default_sources`).
        interactive (bool): Whether there is a terminal to ask on.
        yes (bool): The operator already agreed (`--yes`).
        unattended (str | None): Who started this run with nobody at the keyboard (`started_unattended`): it asks
            nothing, and with running work and no `yes` the answer is no.
        answer (callable): Asks a question and returns the reply, `None` for none in time (default
            `answer_within`: `PROMPT_SECONDS` of silence is a no).

    Returns:
        bool: Whether the update may go on. `False` leaves everything as it was (nothing canceled that was not
        agreed, the site open, no lock).
    """
    sources = sources if sources is not None else default_sources()
    answer = answer_within if answer is None else answer
    existing = read_lock()
    if existing is not None and existing["pid"] != pid:
        write(f"error: an update is already running (process {existing['pid']}, since {existing['since']}).")
        return False
    items = list_running(sources)
    agreed = bool(yes)
    systemd = unattended == "systemd" and not yes       # nobody to ask: cancel all but generation (see the module doc)
    why = SYSTEMD_WHY if systemd else None
    if items:
        write("The update needs the machine to itself. Running or queued work:")
        for line in describe(items):
            write(line)
        asks = interactive and not unattended
        if systemd:
            generating = protected(items)
            if generating:
                write("This run was started by systemd, which cancels everything but generation, and new content is "
                      "being generated:")
                for line in describe(generating):
                    write(line)
                write("Not updating: nothing was changed and nothing was canceled. The next try runs when the "
                      "generation has finished.")
                return False
            agreed = True
        elif agreed:
            pass
        elif asks:
            reply = answer("Cancel these and go on with the update? [y/N] ")
            if reply is None:
                write(f"No answer in {format_duration_seconds(PROMPT_SECONDS)}: taking that as no.")
            agreed = str(reply or "").strip().lower() in ("y", "yes")
        elif unattended:
            write(f"This run was started by {unattended}, with nobody to ask: taking that as no.")
        if not agreed:
            write("Not updating: nothing was changed and nothing was canceled. "
                  + ("Run it again when the work has finished, or answer y to cancel it."
                     if asks else
                     "Run it again when the work has finished, or add --yes to cancel it."))
            return False
    state = maintenance.read()
    already_closed = state["enabled"] and state["cause"] != UPDATE_CAUSE    # an admin's own closing stays theirs
    try:
        _write_lock(pid, by, kept=already_closed)
        if not already_closed:
            maintenance.turn_on(by=by, reason=UPDATE_REASON, cause=UPDATE_CAUSE)
    except OSError as exc:
        _remove_lock()
        write(f"error: could not close the site for the update ({exc}); nothing was changed.")
        return False
    # Whatever appeared between the first look and the lock is canceled only with the same word.
    leftover = list_running(sources)
    if systemd and protected(leftover):
        return _not_updating(already_closed, write, "generation started while the update began:", protected(leftover),
                             "Run it again when it has finished.")
    if leftover and not agreed:
        return _not_updating(already_closed, write, "work started while the update began:", leftover,
                             "Run it again when it has finished.")
    if leftover:
        write("Canceling the work above and waiting for it to stop...")
        remaining = wait_until_idle(sources, timeout, poll, write, spare_generation=systemd, why=why)
        if systemd and not remaining:
            remaining = protected(list_running(sources))
        if remaining:
            return _not_updating(already_closed, write,
                                 f"this did not stop within {format_duration_seconds(timeout)}, and nothing was changed:", remaining)
        write("Everything stopped; the update has the machine to itself.")
    return True


def _abort(already_closed):
    """Undoes `begin`'s lock and, when the update closed the site, opens it again."""
    _remove_lock()
    if not already_closed:
        maintenance.turn_off_for(UPDATE_CAUSE, by="update")


def _not_updating(already_closed, write, why, items, tail=None):
    """`begin` gives up after taking the lock: undoes it (`_abort`), says why with the `items` in the way, and returns
    `False`."""
    _abort(already_closed)
    write(f"Not updating: {why}")
    for line in describe(items):
        write(line)
    if tail:
        write(tail)
    return False


def _resume_drained(write):
    """OPS.222, part A: the runs the update drained are carried on, and the output says what was queued (and which run stays held, and why)."""
    try:
        from planetgen.queue import held, redisqueue
        connection = redisqueue.connect()
        connection.ping()
        for line in held.resume_after_update(connection):
            write(line)
    except Exception as exc:  # noqa: BLE001 -- no Redis server, or nothing to resume: the update itself succeeded
        log.swallowed("admin/updateguard", "_resume_drained", exc)


def end(pid, ok, step=None, write=print):
    """
    Ends the update `pid` holds the lock for. A good run opens the site again (unless an admin had closed it
    before, or the sector-grid switch took the closing over: the Galaxy Map warm-up opens it then). A failed one
    leaves it closed, says which step failed and how to open it, and still releases the lock so the operator can run
    the update again.

    Returns:
        bool: Whether the site is open afterwards.
    """
    lock = read_lock()
    if lock is not None and lock["pid"] != pid:
        write(f"error: the update lock belongs to process {lock['pid']}, not {pid}; left alone.")
        return not maintenance.is_on()
    _remove_lock()
    state = maintenance.read()
    if ok:
        if lock is not None and not lock.get("kept"):
            maintenance.turn_off_for(UPDATE_CAUSE, by="update")
        _resume_drained(write)
        return not maintenance.is_on()
    failed = f"error: the update failed{f' at {step}' if step else ''}."
    if state["enabled"] and state["cause"] == UPDATE_CAUSE:
        write(f"{failed} The site stays closed (maintenance mode) because the database may be half migrated. Fix the "
              f"problem and run ./update.sh again; to open the site without updating: {TURN_OFF_HINT}")
    else:
        write(failed)
    return False
