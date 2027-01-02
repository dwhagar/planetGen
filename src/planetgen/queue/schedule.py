# planetgen/queue/schedule.py

"""
The engine's own calendar (OPS.442): the orbits, tiles and smoke timers of systemd, moved into the supervisor so that they have what a job of the engine has (the memory gate, the maintenance lane, a
record of how each ended) and what a systemd oneshot lacks.

Each `Entry` is one piece of upkeep: a calendar rule (a time of day, or a day of the month and a time), the command it runs, and, where it must wait for another, the one it follows. The `Schedule` duty
looks every `CHECK_SECONDS`: it reads what each entry last did from the control database's `engine_schedule` table, settles the light jobs it started (`api_jobs.submit` of `run_entry`, on the maintenance
lane) and starts what is due. What replaces what systemd gave:

- Catch-up (`Persistent=true`): the last start is stored, so an occurrence missed while the host or the engine was down is started when the engine is back.
- Order: tiles do not start while orbits of the same database is still going, and the warm-up starts when its tiles build has ended well, not at a clock time.
- One at a time: an entry that is still going is not started twice.
- A job lost with Redis (flushed, restored from the copy) is recorded as lost, and is started again.

The update (`update.sh`) stays a systemd unit: it restarts the engine, so it cannot be a job of it.
"""

import os
import shutil
import sys
import time
from dataclasses import dataclass

from planetgen.util import log

CHECK_SECONDS = 30.0
"""float: How often the duty looks at the calendar; it is a day's rule, not a second's."""

STATE_PATH = "/var/lib/planetGen"
"""str: The folder the smoke run leaves its last report in (the folder the old unit wrote to)."""

OUTPUT_TAIL = 2000
"""int: How many characters of a command's output the job keeps in its result."""

UNNAMED_SECONDS = 120.0
"""float: How long a start that never named its job (the engine was killed between the record and the queueing) is waited for before it counts as lost."""

DONE, FAILED, LOST = "done", "failed", "lost"
"""str: The results the table records for an entry that ended."""


@dataclass(frozen=True)
class Rule:
    """A calendar rule: `hour` and `minute` of the host's own clock, on `day` of the month (every day where `None`)."""
    hour: int
    minute: int
    day: int = None

    def latest(self, now):
        """The Unix time of the last occurrence at or before `now`."""
        here = time.localtime(now)
        year, month, day = here.tm_year, here.tm_mon, here.tm_mday
        if self.day is None:
            moment = time.mktime((year, month, day, self.hour, self.minute, 0, 0, 0, -1))
            return moment if moment <= now else time.mktime((year, month, day - 1, self.hour, self.minute, 0, 0, 0, -1))
        moment = time.mktime((year, month, self.day, self.hour, self.minute, 0, 0, 0, -1))
        if moment <= now:
            return moment
        return time.mktime((year, month - 1, self.day, self.hour, self.minute, 0, 0, 0, -1))


@dataclass(frozen=True)
class Entry:
    """
    One piece of upkeep.

    Args:
        name (str): The key in the table.
        module (str): The command's module (`python -m module`).
        rule (Rule | None): When it is due; `None` for one that only follows another.
        per_database (bool): Whether it runs once for each galaxy database, else once.
        limit_seconds (int): The time the job may take before it is ended (the `TimeoutStartSec` of the unit it replaces).
        after (str | None): The entry of the same database that must not be going when this one starts.
        follows (str | None): The entry whose good end starts this one.
        arguments (tuple): The command's arguments.
        accepted (tuple): The exit statuses that are not a failure.
    """
    name: str
    module: str
    rule: Rule = None
    per_database: bool = True
    limit_seconds: int = 3600
    after: str = None
    follows: str = None
    arguments: tuple = ()
    accepted: tuple = (0,)


ENTRIES = (
    Entry("orbits", "planetgen.cli.orbits", Rule(3, 30, day=1), limit_seconds=6 * 3600, accepted=(0, 75)),
    Entry("tiles", "planetgen.cli.tiles", Rule(5, 0), limit_seconds=12 * 3600, after="orbits"),
    Entry("warm", "planetgen.cli.generate", None, limit_seconds=6 * 3600, follows="tiles", arguments=("warm", "--progress")),
    Entry("smoke", "planetgen.cli.smoke", Rule(4, 30), per_database=False, limit_seconds=3 * 3600),
)
"""tuple: The upkeep, each of the five timers of `examples/maintenance` that the engine took over."""


def command(entry, database):
    """The argument list of `entry` for `database`: niced and at idle I/O where the host has the tools (the units' `Nice=10`, `IOSchedulingClass=idle`)."""
    argv = [sys.executable, "-m", entry.module, *entry.arguments]
    if entry.name == "smoke" and os.path.isdir(STATE_PATH):
        argv += ["--output", os.path.join(STATE_PATH, "smoke-last.json")]
    tools = []
    if shutil.which("nice"):
        tools += ["nice", "-n", "10"]
    if shutil.which("ionice"):
        tools += ["ionice", "-c", "3"]
    return tools + argv


MAINTENANCE_ENV = "/etc/planetgen/maintenance.env"
"""str: The file of the read-write database account the upkeep runs under (what the units' `EnvironmentFile=` read); `PLANETGEN_MAINTENANCE_ENV` names another."""


def maintenance_environment(path=None):
    """The `NAME=value` lines of the maintenance file as a dictionary (comments and blank lines skipped); empty where the file is missing or cannot be read. The engine itself does not run with
    this account: only the command of an entry gets it."""
    path = path or os.environ.get("PLANETGEN_MAINTENANCE_ENV", MAINTENANCE_ENV)
    found = {}
    try:
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line and not line.startswith("#") and "=" in line:
                    name, _, value = line.partition("=")
                    found[name.strip()] = value.strip().strip("\"'")
    except OSError as exc:
        log.swallowed("queue/schedule", "maintenance_environment", exc)
    return found


def run_entry(name, database=None):
    """
    The queued body of an entry (`allowlist.API_FUNCTIONS`): runs its command to the end in this job's process and returns `{"returncode", "ok", "tail"}`. The command is built here, from the table of
    entries, so that no credential travels through Redis.
    """
    from planetgen.queue import api_jobs
    entry = next(item for item in ENTRIES if item.name == name)
    env = {**os.environ, **maintenance_environment()}
    if database:
        env["PLANETGEN_MYSQL_DATABASE"] = database
    done = api_jobs.run_command(command(entry, database), env, None, entry.limit_seconds, merge_stderr=True)
    code = done["returncode"]
    return {"returncode": code, "ok": code in entry.accepted and not done["timed_out"] and done["error"] is None, "tail": (done["stdout"] or done["error"] or "")[-OUTPUT_TAIL:]}


class Schedule:
    """
    The supervisor's duty for the calendar (see the module).

    Args:
        connection (redis.Redis): The server the light jobs are on.
        control (callable): Returns a connection to the control database.
        databases (callable): Returns the names of the galaxy databases.
        submit (callable, optional): `submit(name, database)` queues the job and returns its id; `api_jobs.submit` of `run_entry` on the maintenance lane where left out.
        clock (callable): The time source.
        entries (tuple): The upkeep; `ENTRIES`.
    """

    def __init__(self, connection, control, databases, submit=None, clock=time.time, entries=ENTRIES):
        """Keeps the arguments; `supervisor` is set by `attach`."""
        self.connection, self.control, self.databases, self.clock, self.entries = connection, control, databases, clock, entries
        self._submit = submit or self._queue
        self.supervisor = None
        self.looked = 0.0

    def attach(self, running):
        """Takes the supervisor that runs this duty, so what it starts goes into its acts."""
        self.supervisor = running

    def _act(self, what, reason=""):
        """Says what this duty did in the supervisor's acts; nothing for a duty none took (a test)."""
        if self.supervisor is not None:
            self.supervisor.act(what, reason)

    def _queue(self, name, database):
        """Queues `run_entry` on the maintenance lane with the entry's own time limit."""
        from planetgen.queue import api_jobs, lightjobs
        entry = next(item for item in self.entries if item.name == name)
        return api_jobs.submit(run_entry, name, database, lane=lightjobs.LANE_MAINTENANCE, limit_seconds=entry.limit_seconds)

    def clear(self):
        """Nothing is held between turns but the time of the last look."""
        self.looked = 0.0

    def turn(self):
        """Settles the jobs that ended and starts what is due; returns how many it started. Looks every `CHECK_SECONDS`."""
        now = self.clock()
        if now - self.looked < CHECK_SECONDS:
            return 0
        self.looked = now
        conn = self.control()
        try:
            rows = {(row["name"], row["database_name"]): row for row in conn.execute("SELECT * FROM engine_schedule").fetchall()}
            self._settle(conn, rows, now)
            started = self._start(conn, rows, now)
            conn.commit()
            return started
        finally:
            conn.close()

    def _settle(self, conn, rows, now):
        """Records how each job that was started ended; a job Redis no longer knows is lost."""
        from planetgen.queue import lightjobs
        for key, row in rows.items():
            if row["ended_at"] is not None and row["ended_at"] >= (row["started_at"] or 0):
                continue
            if not row["job_id"]:
                if row["started_at"] is None or now - row["started_at"] < UNNAMED_SECONDS:
                    continue
                state = None
            else:
                state = lightjobs.status(self.connection, row["job_id"], ask=False)
            if state is not None and state["state"] in ("queued", "running"):
                continue
            if state is None:
                result = LOST
            elif state["state"] == "succeeded":
                result = DONE if (state["result"] or {}).get("ok") else FAILED
            else:
                result = FAILED
            began = 0.0 if result == LOST else row["started_at"]       # a job lost with Redis did not run to its end: its entry is due again
            conn.execute("UPDATE engine_schedule SET started_at = ?, ended_at = ?, result = ? WHERE name = ? AND database_name = ?", (began, now, result, *key))
            row["started_at"], row["ended_at"], row["result"] = began, now, result
            self._act(f"{key[0]} ended: {result}", key[1] or "")

    def _going(self, rows, name, database):
        """Whether `name` of `database` was started and has not ended."""
        row = rows.get((name, database))
        return bool(row and row["started_at"] is not None and (row["ended_at"] is None or row["ended_at"] < row["started_at"]))

    def _due(self, entry, rows, database, now):
        """Whether `entry` is due for `database` and may start."""
        row = rows.get((entry.name, database))
        started = row["started_at"] if row and row["started_at"] is not None else 0.0
        if self._going(rows, entry.name, database):
            return False
        if entry.after and self._going(rows, entry.after, database):
            return False
        if entry.follows:
            before = rows.get((entry.follows, database))
            return bool(before and before["result"] == DONE and before["ended_at"] is not None and before["ended_at"] > started)
        return started < entry.rule.latest(now)

    def _start(self, conn, rows, now):
        """Starts every entry that is due, in the order of `entries`."""
        from planetgen.queue import api_jobs
        started = 0
        names = None
        for entry in self.entries:
            if entry.per_database:
                names = self.databases() if names is None else names
                places = names
            else:
                places = [""]
            for database in places:
                if (entry.name, database) not in rows:
                    # Seen for the first time: nothing is made up (a timer that never ran is not started by `Persistent=true` either); it is due at its next time.
                    conn.execute("INSERT INTO engine_schedule (name, database_name, started_at, ended_at, result, job_id) VALUES (?, ?, ?, ?, 'new', NULL) "
                                 "ON DUPLICATE KEY UPDATE name = name", (entry.name, database, now, now))
                    conn.commit()
                    rows[(entry.name, database)] = {"name": entry.name, "database_name": database, "started_at": now, "ended_at": now, "result": "new", "job_id": None}
                    continue
                if not self._due(entry, rows, database, now):
                    continue
                # The start is written down before the job is queued (and committed), so an engine killed between the two does not queue the same upkeep twice after it comes back: the row
                # says it began, and `_settle` calls it lost, and starts it again, only when no job was ever named after `UNNAMED_SECONDS`.
                conn.execute("INSERT INTO engine_schedule (name, database_name, started_at, ended_at, result, job_id) VALUES (?, ?, ?, NULL, NULL, NULL) "
                             "ON DUPLICATE KEY UPDATE started_at = VALUES(started_at), ended_at = NULL, result = NULL, job_id = NULL", (entry.name, database, now))
                conn.commit()
                try:
                    job_id = self._submit(entry.name, database or None)
                except api_jobs.NoQueue as exc:                 # an update is running, or Redis is away: the next look tries again
                    log.get("queue").info(f"The schedule did not start {entry.name}: {exc}")
                    conn.execute("UPDATE engine_schedule SET started_at = ?, ended_at = ?, result = ? WHERE name = ? AND database_name = ?", (0.0, now, LOST, entry.name, database))
                    conn.commit()
                    rows[(entry.name, database)] = {"name": entry.name, "database_name": database, "started_at": 0.0, "ended_at": now, "result": LOST, "job_id": None}
                    continue
                conn.execute("UPDATE engine_schedule SET job_id = ? WHERE name = ? AND database_name = ?", (job_id, entry.name, database))
                conn.commit()
                rows[(entry.name, database)] = {"name": entry.name, "database_name": database, "started_at": now, "ended_at": None, "result": None, "job_id": job_id}
                started += 1
                self._act(f"{entry.name} started", database)
        return started
