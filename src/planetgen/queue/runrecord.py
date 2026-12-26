# planetgen/queue/runrecord.py

"""
A run's record in Redis (PERF.96, step 2 of the work queue rebuild, docs/design/operations/redis-and-the-work-queue.md 5.1
and 5.2): the one place a run lives. A library with no pages and no workers of its own; PERF.97 to 99 use it.

Keys (`PREFIX` is `planetgen`; the tests give it a prefix of their own):

* `<PREFIX>:run:<id>`            hash: title, who, database, argv, seed, state, the stage list (JSON), the current
                                  stage, times, and what a run needs to be finished later (PERF.182): the galaxy's seed
                                  and the build the run was started on, and the run it finishes, if it does. No expiry
                                  while live; `KEEP_SECONDS` after the run ends.
* `<PREFIX>:run:<id>:s<k>`       hash: stage k's counters (units, units done, predicted cost and cost done, seconds
                                  the units took, first and last finish) and the decayed sums the ETA reads.
* `<PREFIX>:run:<id>:s<k>:done`  set: the indexes of the units that finished; also the barrier.
* `<PREFIX>:run:<id>:s<k>:advanced`  string: set once, by the unit that completes the stage.
* `<PREFIX>:run:<id>:s<k>:ended`     string: how far the end of the stage got, `concluded` then `queued` (OPS.186); `:ending` is the lease of the
                                  process doing it, and `:opened` (OPS.187) says the stage's opening finished.
* `<PREFIX>:run:<id>:s<k>:results`   hash: unit -> the JSON result it returned (PERF.97), written before the unit
                                  joins the done set, so a unit found done has its result.
* `<PREFIX>:run:<id>:s<k>:progress`  hash: unit -> `"done,estimate"`, a unit's work so far while it runs (PERF.97).
  (The summary the stage's command gave when it was expanded into units is rows of the job ledger, `planrows`, OPS.216; the run's hash names its `engine_run`.)
* `<PREFIX>:run:<id>:banner`     string: the whole hours the site banner shows for the run (UX.3), so every visitor
                                  sees one figure; expires a day after it is written.
* `<PREFIX>:run:<id>:alive`      string: set with a time to live of `ALIVE_SECONDS` by the process that follows the run
                                  (`touch`, at every poll), so a run whose process was killed can be told from a live one.
* `<PREFIX>:run:<id>:events`     stream: the log and timeline, `XADD` with `MAXLEN ~ EVENTS_MAXLEN`.
* `<PREFIX>:job:<job id>:runs`   list: the ids of the runs a Generate page job started, in order (PERF.99), so the
                                  page that shows the job finds its runs; expires with them.
* `<PREFIX>:run:active`          string: the run that owns the machine, `SET NX`, so a second run gets "busy".
* `<PREFIX>:run:active:<kind>`   string: the same for a run of `MAINTENANCE` kind (the cache warm-up, PERF.127) or
                                  `CHECK` kind (the database check, PERF.126): it does not own the machine, so it
                                  neither blocks a generation run nor shows the galaxy-changing banner, and only one
                                  of each kind runs at a time.

A unit that finishes calls `unit_done`, one script run by Redis: it adds the index to the done set (a unit that
runs twice counts once), updates the counters and the decayed sums, and, for the unit that makes the set
complete, sets the `advanced` flag with `NX`, so exactly one unit moves the run on, even if a retried unit runs
twice. The decayed sums are `progress_rate.DecayingRate`'s (a ratio of two sums, each decayed with the time
constant `max(60 s, 20 x mean unit seconds / workers)`), so the live rate here and the terminal bar agree.

Every function takes `now` (Unix seconds, default the wall clock) so tests drive a fake clock. The ETA is a pure
function of what `read_run` returns: `planetgen.queue.runeta`.
"""

import json
import os
import re
import secrets
import socket
import threading
import time
from dataclasses import asdict, dataclass

from planetgen.util import log as debug_log
from planetgen.util import logrecord
from planetgen.util import log as planetgen_log
from planetgen.util import process

PREFIX = "planetgen"
"""str: Every key starts with this."""

KEEP_SECONDS = 30 * 86400
"""int: How long a finished run's keys are kept."""

EVENTS_MAXLEN = 100_000
"""int: The event stream's approximate length limit."""

GENERATION = "generation"
MAINTENANCE = "maintenance"
CHECK = "check"
KINDS = (GENERATION, MAINTENANCE, CHECK)
"""A run changes the galaxy (`GENERATION`, owns the machine), only keeps the site in order (`MAINTENANCE`, PERF.127:
building caches changes nothing a visitor reads) or only reads it (`CHECK`, PERF.126: the database check). Each kind has
one live run at a time, in a place of its own, so a check is never refused for a warm-up and neither holds up a
generation run."""

LIVE_STATES = ("running", "canceling")
FINAL_STATES = ("done", "failed", "canceled")
HELD = "held"
"""str: A run that cannot go on until a person looks (OPS.221): some unit failed for good, everything that did not depend on it has finished, and the run has given up the machine. It is neither live (it does not own
the line, no worker takes its units) nor over (it is kept, shown with what is held, and carried on by `held.retry_held` or ended by cancel or delete)."""

ALIVE_SECONDS = 120
"""int: How long a run's `alive` key lives after the last `touch`: the run's process is taken as gone when it has
run out (or, on the same host, when its process id is no longer running)."""

STALE_FLOOR_SECONDS = 120.0
"""float: A live run with no unit finished and no event for this long (and 3 times its longest unit) is stale."""


class Busy(RuntimeError):
    """Another run owns the machine (`active_run`)."""


@dataclass
class Stage:
    """One stage of a run, as declared when it starts.

    Attributes:
        key (str): The stage's name (`generation/stages.py`).
        label (str): What the pages call it.
        units (int): How many units it queues (1 for a one-shot stage).
        cost (float, optional): The predicted cost of all its units together, in the units of `prior_rate`
            (default `units`: every unit costs 1).
        expected_seconds (float, optional): How long earlier runs took this stage (PERF.32's recorded timing),
            the ETA's fallback while the stage reports nothing.
        prior_rate (float, optional): Cost units per second recorded for this kind of work (`R0`).
        worker_rate (float, optional): Cost units per worker second this server recorded for the stage's last runs
            (`stagetimes`), which `runeta` turns into a rate once the units are known (PERF.184).
        unit_seconds (float, optional): What the job profile says a unit of the stage's command takes on this machine (OPS.159, `profiletime`), which the untimed
            estimate (`roughtime`) uses in place of its typed 20 s.
        item_seconds (float, optional): What the job profile says one item of the stage's command takes on this machine (OPS.424, `profiletime.item_seconds`). The untimed estimate multiplies it by the unit's cost once the stage is cut, so a
            unit of a big sector is not taken for the median unit of the samples; `unit_seconds` stands where it is not known.
        workers (int): Workers the stage runs on, for the ETA's time constant.
        cap (int, optional): The most units of the stage that run at once, as the run was asked (`--workers`); none when it was not asked (the gate decides).
        row (dict, optional): The `generation_stage_runs` row the unit that completes the stage writes (PERF.106:
            `command`, `n`, `total`, `label` and `settings`; `generation.stages.hand_over_open_stage`); none for a
            stage that stores no row.
    """

    key: str
    label: str
    units: int = 1
    cost: float = None
    expected_seconds: float = None
    prior_rate: float = None
    worker_rate: float = None
    unit_seconds: float = None
    item_seconds: float = None
    workers: int = 1
    cap: int = None
    row: dict = None
    number: int = 0
    of: int = 0


def stage_place(declared, index):
    """
    `(number, of)`: where the stage at `index` of the run's declared stages stands in the numbering every page and log line uses, "Stage 11 of 23". A run queues only its stages with units, but the
    command's stage list (the one the command line and the Generate page count by) holds the inline ones too, so a stage's own `number` and the list's size `of` were recorded with it; a record
    that has none (a run begun by hand) counts its own stages.
    """
    stage = declared[index]
    return int(stage.get("number") or index + 1), int(stage.get("of") or len(declared))


RUN_ID_RE = re.compile(r"^\d{8}-\d{6}-[0-9a-f]{8}$")
LEDGER_JOB_ID_RE = re.compile(r"^[0-9]{1,15}$")
"""re.Pattern: A job of the ledger as a path names it (`engine_jobs.id`, OPS.224): plain ASCII digits; the routes take it as text because the site's id converters accept other scripts' digits."""
"""re.Pattern: A run's id (`new_run_id`), checked before an id from a URL is used."""


def _k(*parts):
    return ":".join([PREFIX, *map(str, parts)])


def run_key(run_id):
    return _k("run", run_id)


def stage_key(run_id, index):
    return _k("run", run_id, f"s{index}")


def done_key(run_id, index):
    return _k("run", run_id, f"s{index}", "done")


def advanced_key(run_id, index):
    return _k("run", run_id, f"s{index}", "advanced")


def ending_key(run_id, index):
    """OPS.186: the lease of the process that is ending stage `index` now, so a second attempt does not end it beside the first."""
    return _k("run", run_id, f"s{index}", "ending")


def lease_token():
    """What a process writes into a lease to say it is the one that holds it (OPS.336): `host:pid:identity`, its host, its process id and what tells it from a later process given the same id
    (`process.start_identity`, as in the claim to be starting the supervisor, OPS.319)."""
    return f"{socket.gethostname()}:{os.getpid()}:{process.start_identity(os.getpid())}"


def lease_holder_gone(held):
    """
    Whether the lease value `held` names a process of this host that no longer runs, or whose id another process has now (`process.same_process`): a process that was killed while it held the lease, which
    will never give it back. A holder on another host cannot be asked, and a value that is not a `lease_token` (an older version's, a test's) names nobody: neither is known to be gone, and such a lease ends
    by its own time.
    """
    text = _s(held)
    parts = text.rsplit(":", 2) if isinstance(text, str) else ()
    if len(parts) != 3 or parts[0] != socket.gethostname() or not (parts[1].isascii() and parts[1].isdigit()):
        return False
    return not process.same_process(int(parts[1]), parts[2])


def ending_held(conn, run_id, index):
    """Whether a process that may still be running holds the lease of the end of stage `index` (`ending_key`): there is a lease and its holder is not known to be gone (`lease_holder_gone`)."""
    held = conn.get(ending_key(run_id, index))
    return held is not None and not lease_holder_gone(held)


def opened_key(run_id, index):
    """OPS.187: set when the opening of stage `index` has cut it and queued what it queues, so a failure RQ reports after that does not fail the run."""
    return _k("run", run_id, f"s{index}", "opened")


def starter_gone_key(run_id):
    """OPS.253: set the first time the supervisor finds a live run whose starter's sign of life (`alive_key`) is gone, so it says so once."""
    return _k("run", run_id, "starter_gone")


def supervised_key(run_id):
    """OPS.210: set by the supervisor at each turn for each live run it watches, expiring a few turns later: while it is up, the run has a follower that is not the process that started it."""
    return _k("run", run_id, "supervised")


def events_key(run_id):
    return _k("run", run_id, "events")


def results_key(run_id, index):
    return _k("run", run_id, f"s{index}", "results")


def progress_key(run_id, index):
    return _k("run", run_id, f"s{index}", "progress")


def limit_key(run_id, index):
    """The key of the words that say what holds the units of stage `index` back (`launcher.Launcher._publish_limits`): the stage's own limit and the gate's reason."""
    return _k("run", run_id, f"s{index}", "limit")


def gaps_key(run_id):
    """The hash of the longest counter gap of each command the run ran, seconds (OPS.135: `commandgaps`)."""
    return _k("run", run_id, "gaps")


def rates_key(run_id):
    """The hash of the items and the seconds of work of the finished units of each command the run ran (PERF.147: `unitrates`), two fields to a command."""
    return _k("run", run_id, "rates")


def failures_key(run_id):
    """The hash of what the run has spent of its budget for running units again after a passing failure (OPS.220: `failures`): `retries` and `waited` seconds."""
    return _k("run", run_id, "failures")


def held_key(run_id, index):
    """The hash of the units of stage `index` that failed for good and wait for a person (OPS.221: `held`): unit to its ledger row."""
    return _k("run", run_id, f"s{index}", "held")


def stuck_key(run_id, index):
    """The hash of what the heartbeat action did to each unit of stage `index` (OPS.140: `unitstuck`), one JSON field to a unit."""
    return _k("run", run_id, f"s{index}", "stuck")


def unitstate_key(run_id, index):
    """The hash of the verdict on each running unit of stage `index` (OPS.138: `unitwatch`), one JSON field to a unit."""
    return _k("run", run_id, f"s{index}", "unitstate")


def debug_key(run_id):
    """The stream of debug lines the run's workers relay to the process that started it (`planetgen.util.log.relayed`)."""
    return _k("run", run_id, "debug")


def banner_key(run_id):
    return _k("run", run_id, "banner")


def job_runs_key(job_id):
    """The list of the runs the Generate page job `job_id` started (PERF.99)."""
    return _k("job", job_id, "runs")


def alive_key(run_id):
    return _k("run", run_id, "alive")


def active_key(kind=GENERATION):
    """The key that names the live run of `kind`."""
    return _k("run", "active") if kind == GENERATION else _k("run", "active", kind)


def new_run_id(now=None):
    """A run's id: the UTC date and time and eight hex digits, so ids sort by start."""
    return time.strftime("%Y%m%d-%H%M%S", time.gmtime(time.time() if now is None else now)) + "-" + secrets.token_hex(4)


def _keep(conn, run_id):
    """Writes the durable copy of the run's record (`runstore.persist`, OPS.284); best effort, and nothing for a run that has no rows in the ledger."""
    from planetgen.queue import runstore
    runstore.persist(conn, run_id)


def _now(now):
    return time.time() if now is None else float(now)


def _s(value):
    return value.decode("utf-8") if isinstance(value, bytes) else value


def text_hash(fields):
    """A Redis hash's `{field: value}` as text (`_s` on both)."""
    return {_s(key): _s(value) for key, value in fields.items()}


def declared_stages(conn, run_id):
    """The run's stage list as `start_run` stored it (and `set_stage_size` keeps it): `[]` for an unknown run."""
    return json.loads(_s(conn.hget(run_key(run_id), "stages")) or "[]")


def run_state(conn, run_id):
    """The run's state (`running`, `canceling`, `held`, `done`, `failed`, `canceled`), or `None` for an unknown run."""
    return _s(conn.hget(run_key(run_id), "state"))


_UNIT_DONE = """
local added = redis.call('SADD', KEYS[1], ARGV[1])
if added == 0 then return {0, 0, redis.call('SCARD', KEYS[1])} end
local cost, secs, now, workers = tonumber(ARGV[2]), tonumber(ARGV[3]), tonumber(ARGV[4]), tonumber(ARGV[5])
if ARGV[7] == '1' then
  -- a unit an earlier run did counts in the stage's done and cost only: no seconds, no place in the rate, no first or last end
  local c = redis.call('HMGET', KEYS[2], 'units', 'done', 'cost_done', 'carried', 'carried_cost')
  redis.call('HSET', KEYS[2], 'done', tonumber(c[2] or 0) + 1, 'cost_done', tonumber(c[3] or 0) + cost,
             'carried', tonumber(c[4] or 0) + 1, 'carried_cost', tonumber(c[5] or 0) + cost)
  redis.call('HSET', KEYS[4], 'updated', now)
  local carried_advance = 0
  if redis.call('SCARD', KEYS[1]) >= tonumber(c[1]) then
    if redis.call('SET', KEYS[3], ARGV[4], 'NX') then
      carried_advance = 1
      redis.call('HSET', KEYS[2], 'ended', now)
    end
  end
  return {1, carried_advance, redis.call('SCARD', KEYS[1])}
end
local d = redis.call('HMGET', KEYS[2], 'units', 'done', 'cost_done', 'seconds', 'last', 'u', 't', 'share',
                     'pending', 'longest_gap', 'longest_unit', 'peak_mb', 'carried')
local units = tonumber(d[1])
local done = tonumber(d[2] or 0) + 1
local seconds = tonumber(d[4] or 0) + secs
local last = tonumber(d[5] or now)
local u, t = tonumber(d[6] or 0), tonumber(d[7] or 0)
local share, pending, gap = tonumber(d[8] or 0), tonumber(d[9] or 0), tonumber(d[10] or 0)
local longest = math.max(tonumber(d[11] or 0), secs)
local peak = math.max(tonumber(d[12] or 0), tonumber(ARGV[6] or 0))
local tau = math.max(60, 20 * (seconds / math.max(done - tonumber(d[13] or 0), 1)) / math.max(workers, 1))
if now > last then
  local interval = now - last
  if interval > gap then gap = interval end
  local decay = math.exp(-interval / tau)
  local weight = tau * (1 - decay)
  share = weight / interval
  t = t * decay + weight
  u = u * decay + (pending + cost) * share
  pending = 0
  last = now
elseif share == 0 then
  pending = pending + cost
else
  u = u + cost * share
end
redis.call('HSET', KEYS[2], 'done', done, 'cost_done', tonumber(d[3] or 0) + cost, 'seconds', seconds,
           'last', last, 'last_end', now, 'u', u, 't', t, 'share', share, 'pending', pending, 'longest_gap', gap,
           'longest_unit', longest, 'peak_mb', peak)
redis.call('HSETNX', KEYS[2], 'first_end', now)
redis.call('HSET', KEYS[4], 'updated', now)
local advance = 0
if redis.call('SCARD', KEYS[1]) >= units then
  if redis.call('SET', KEYS[3], ARGV[4], 'NX') then
    advance = 1
    redis.call('HSET', KEYS[2], 'ended', now)
  end
end
return {1, advance, redis.call('SCARD', KEYS[1])}
"""

_RELEASE = """
if redis.call('GET', KEYS[1]) == ARGV[1] then return redis.call('DEL', KEYS[1]) end
return 0
"""

_TAKE_OVER = """
if redis.call('GET', KEYS[1]) == ARGV[1] then redis.call('SET', KEYS[1], ARGV[2], 'EX', ARGV[3]) return 1 end
return 0
"""
"""str: Gives the lease `KEYS[1]` to `ARGV[2]` for `ARGV[3]` seconds when `ARGV[1]` still holds it, so of two processes that both found its holder gone only one takes it (OPS.336)."""


def take_lease(conn, key, seconds):
    """
    Takes the lease `key` for this process for `seconds`. Returns the token it is held by (`lease_token`, what `release_lease` gives back), or `None` while a process that may still be running holds it. A
    lease whose holder is a process of this host that is gone (`lease_holder_gone`) is taken over at once and not waited out (OPS.336).
    """
    mine = lease_token()
    for _ in range(2):          # a lease given back between the two looks is free at the second
        if conn.set(key, mine, nx=True, ex=seconds):
            return mine
        held = conn.get(key)
        if held is not None:
            if lease_holder_gone(held) and conn.register_script(_TAKE_OVER)(keys=[key], args=[held, mine, int(seconds)]):
                return mine
            return None
    return None


def release_lease(conn, key, token):
    """Gives the lease `key` back when `token` (from `take_lease`) still holds it: a lease that ran out and went to another process is that process's, and is left alone."""
    conn.register_script(_RELEASE)(keys=[key], args=[token])


@dataclass
class UnitDone:
    """What `unit_done` found: `counted` (false for a unit that had already finished), `advance` (this unit
    completed the stage and is the one to start the next), `done` (units finished so far)."""

    counted: bool
    advance: bool
    done: int


def active_run(conn, kind=GENERATION):
    """The id of the live run of `kind` (by default the one that owns the machine), or `None`."""
    value = conn.get(active_key(kind))
    return _s(value) if value else None


def start_run(conn, title, stages, run_id=None, who=None, database=None, argv=None, seed=None, now=None,
              steps=None, kind=GENERATION, disregard_missing_data=False, debug="", job=None, galaxy_seed=None,
              build=None, finishes=None, owner=None, starter_only=False):
    """
    Records a new run and takes the machine for it (a `MAINTENANCE` or `CHECK` run takes only its own place, so a
    generation run and one of those may be live together).

    Args:
        kind (str): One of `KINDS`.
        stages (list[Stage]): The run's stages, in order (at least one).
        steps (list[dict], optional): The wrapper's step list (`queue.commands.Step.as_dict`), one per stage; the
            unit that completes a stage reads the next one from here (PERF.118).
        disregard_missing_data (bool): Whether the run was told to take a labelled fallback for a missing downloaded data
            file (GEN.599); every unit's worker is set the same (`queue.units.run_unit`).
        debug (str): `""` for an ordinary run; for a debug run, the areas it shows (`planetgen.util.log.parse_areas`,
            `"all"` for every one). Every unit's worker then relays the debug lines it writes to the stream
            `debug_key(run_id)`, and the process that started the run prints them (`planetgen.util.log.RelayReader`).
        job (str, optional): The Generate page job that started the run (PERF.99): kept in the record and appended to
            `job_runs_key(job)`.
        galaxy_seed (str, optional): The galaxy's seed as hex and `build` the version key of the code that started the
            run (PERF.182): what a later `Finish run` checks are still the same before it carries on.
        finishes (str, optional): The id of the run this one carries on from (`generation/finish_run.py`).
        owner (str, optional): Who follows the run (`host:process id`); the process that starts it where left out. The supervisor starts a run for the process that asked (OPS.211) and
            names that process here.
        starter_only (bool): Whether only the process that starts the run uses what it makes (a command that prints a system to its output): the supervisor ends the run when that process is gone
            (`Reconciler`, TEST.930) instead of carrying it on.

    Returns:
        str: The run id.

    Raises:
        Busy: Another run of that kind is running.
    """
    if not stages:
        raise ValueError("a run has at least one stage")
    if kind not in KINDS:
        raise ValueError(f"a run is one of {KINDS}")
    now = _now(now)
    run_id = run_id or new_run_id(now)
    touch(conn, run_id)         # before the machine is taken: a run that holds it always has a sign of life
    if not conn.set(active_key(kind), run_id, nx=True):
        if not (_free_dead_holder(conn, kind) and conn.set(active_key(kind), run_id, nx=True)):
            conn.delete(alive_key(run_id))
            raise Busy(busy_message(conn, active_run(conn, kind)))
    declared = [asdict(stage) for stage in stages]
    for stage in declared:
        stage["cost"] = float(stage["units"] if stage["cost"] is None else stage["cost"])
    pipe = conn.pipeline()
    pipe.hset(run_key(run_id), mapping={
        "title": title, "kind": kind, "who": who or "", "database": database or "", "argv": json.dumps(argv or []),
        "seed": "" if seed is None else str(seed), "state": "running", "stages": json.dumps(declared),
        "steps": json.dumps(steps or []), "disregard_missing_data": "1" if disregard_missing_data else "",
        "debug": debug or "", "current": 0, "created": now, "started": now, "updated": now,
        "finished": "", "error": "", "owner": owner or this_process(), "job": job or "", "galaxy_seed": galaxy_seed or "",
        "build": build or "", "finishes": finishes or "", "starter_only": "1" if starter_only else ""})
    if job:
        pipe.rpush(job_runs_key(job), run_id)
        pipe.expire(job_runs_key(job), KEEP_SECONDS)
    for index, stage in enumerate(declared):
        pipe.hset(stage_key(run_id, index), mapping={"units": stage["units"], "cost_total": stage["cost"], "done": 0,
                                                     "cost_done": 0, "seconds": 0})
    pipe.execute()
    log(conn, run_id, f"run started: {title}", kind="run.start", now=now)
    return run_id


def busy_message(conn, run_id):
    """
    What a refusal says about the run that holds the machine: `run <id> is running` and, from its record, what it is
    (title, kind, when it started) and who follows it, so the real blocker is named instead of an id alone.
    """
    if not run_id:
        return "another run is running"
    record = text_hash(conn.hgetall(run_key(run_id)) or {})
    if not record:
        return f"run {run_id} is running"
    started = record.get("started") or ""
    try:
        started = logrecord.local_text(float(started))
    except ValueError:
        started = "at an unknown time"
    return (f"run {run_id} is running ({record.get('title') or 'untitled'}, {record.get('kind') or GENERATION} kind, "
            f"started {started}, followed by {record.get('owner') or 'an unknown process'})")


def followed_here(conn, run_id):
    """Whether this very process follows the run `run_id` (a run started inside another run of the same process can
    only wait for itself)."""
    return (_s(conn.hget(run_key(run_id), "owner")) or "") == this_process() and not holder_is_dead(conn, run_id)


def this_process():
    """Who follows a run started here: `host:process id`."""
    return f"{socket.gethostname()}:{os.getpid()}"



def touch(conn, run_id):
    """The process that follows the run says it is alive (`ALIVE_SECONDS`); called at every poll."""
    conn.set(alive_key(run_id), "1", ex=ALIVE_SECONDS)


_pid_alive = process.pid_alive


def unit_json_hash(conn, key):
    """`{unit: value}` of the Redis hash `key` whose fields are unit numbers and values JSON (the stuck-unit records, the
    unit views); a field that is not a number or not JSON is left out."""
    out = {}
    for unit, raw in conn.hgetall(key).items():
        try:
            out[int(unit)] = json.loads(raw if isinstance(raw, str) else raw.decode())
        except (ValueError, TypeError):
            continue
    return out


def holder_is_dead(conn, run_id):
    """
    Whether nothing follows the run `run_id` any more, so the run can never end by itself (a run the supervisor watches is never one, OPS.210): its record is gone or already over; or
    its `alive` key has run out (the process that follows a run says so every few seconds while it does, `Heartbeat`), which also
    catches a process that is still running but no longer follows the run (a long-lived worker or a reused process id that left its
    run behind, ADM.136); or it started on this host and its process id is not running (found at once, without waiting for the
    `alive` key to run out).
    """
    state = run_state(conn, run_id) or ""
    if state and state not in LIVE_STATES:
        return True
    if conn.exists(supervised_key(run_id)) and supervisor_is_up(conn):
        return False        # OPS.210: the supervisor watches the run and carries it on whatever became of the process that started it, so a new run does not take it over
    return starter_is_gone(conn, run_id, state)


def supervisor_alive_key():
    """The hash the supervisor publishes its sign of life in (`queue/supervisor.py`); it expires a few turns after the supervisor's last."""
    return _k("supervisor", "alive")


def supervisor_is_up(conn):
    """Whether a supervisor is alive: its sign of life is up (TEST.930: the mark `supervised_key` says a run is watched only while it is)."""
    return bool(conn.exists(supervisor_alive_key()))


def starter_is_gone(conn, run_id, state=None):
    """
    Whether the process that started the run `run_id` and follows it is gone, whatever else watches the run: it started on this host and its process id is not running (found at once), or its
    `alive` key has run out (`Heartbeat`). `state` is the run's state where the caller read it already.
    """
    owner = _s(conn.hget(run_key(run_id), "owner")) or ""
    state = run_state(conn, run_id) or "" if state is None else state
    host, _, pid = owner.rpartition(":")
    if state and host == socket.gethostname() and pid.isdigit() and not _pid_alive(int(pid)):
        return True
    return not conn.exists(alive_key(run_id))


HEARTBEAT_SECONDS = ALIVE_SECONDS / 4
"""float: How often `Heartbeat` says the run is followed; a quarter of the time the `alive` key lives, so three beats can fail."""


class Heartbeat:
    """
    Says every `HEARTBEAT_SECONDS`, from a thread of its own, that this process follows the run `run_id` (`touch`), for as long as
    the `with` block lasts. The follower's own loop touches at every poll, but it does not while it is busy in a callback of its
    own (saving what a stage found, starting workers), and a run whose follower is only quiet must not be taken for a dead one now
    that `holder_is_dead` believes the `alive` key (ADM.136). When the block ends, the key runs out after `ALIVE_SECONDS` and a run
    left behind is freed by the next one.
    """

    def __init__(self, conn, run_id, interval=None):
        self.conn, self.run_id = conn, run_id
        self.interval = HEARTBEAT_SECONDS if interval is None else interval
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._beat, name=f"heartbeat-{run_id}", daemon=True)

    def _beat(self):
        while not self._stop.wait(self.interval):
            try:
                touch(self.conn, self.run_id)
            except Exception as exc:  # noqa: BLE001 -- a Redis that does not answer now costs a beat, never the run
                planetgen_log.swallowed("queue/runrecord", "Heartbeat._beat", exc)

    def start(self):
        self._thread.start()
        return self

    def stop(self):
        self._stop.set()
        if self._thread.is_alive():
            self._thread.join(timeout=5)

    def __enter__(self):
        return self.start()

    def __exit__(self, *exc_info):
        self.stop()
        return False


GONE_TEXT = "its process was gone (killed or restarted) before the run ended"
"""str: What a run whose process is gone says."""


def gone_text():
    """Why a run with no process ended: `GONE_TEXT`, or, when a drive is full (`diskgate.full_text`, OPS.288), that, so the record does not blame a process for a full disk."""
    from planetgen.queue import diskgate
    return diskgate.full_text() or GONE_TEXT


def _free_dead_holder(conn, kind):
    """
    If the run that holds the machine for `kind` is dead (`holder_is_dead`), ends it as failed (its waiting units
    then do nothing) and frees the machine. A run killed with `kill -9`, by the out-of-memory killer or by a restart
    never ended itself, and every new run was refused as busy for ever.

    Returns:
        bool: Whether the machine was held by a dead run and is free now.
    """
    holder = active_run(conn, kind)
    if holder is None or not holder_is_dead(conn, holder):
        return False
    finish_run(conn, holder, "failed", error=gone_text(), killed=True)
    conn.register_script(_RELEASE)(keys=[active_key(kind)], args=[holder])
    return True


def read_steps(conn, run_id):
    """The step list `start_run` stored (`[]` for a run started without one)."""
    return json.loads(_s(conn.hget(run_key(run_id), "steps")) or "[]")


def set_stage_size(conn, run_id, index, units, cost, now=None):
    """
    Records how many units stage `index` was cut into and their total predicted `cost` (PERF.118), for the stage's bar and the count that completes it. The plan itself, what
    the cut said of the stage, is rows (`planrows`, OPS.216). Called once, before the units are queued, so no unit can finish against the old count.
    """
    now = _now(now)
    declared = declared_stages(conn, run_id)
    declared[index]["units"] = int(units)
    declared[index]["cost"] = float(cost)
    pipe = conn.pipeline()
    pipe.hset(run_key(run_id), mapping={"stages": json.dumps(declared), "updated": now})
    pipe.hset(stage_key(run_id, index), mapping={"units": int(units), "cost_total": float(cost)})
    pipe.execute()
    _keep(conn, run_id)


def set_conclusion(conn, run_id, index, conclusion, now=None):
    """Stores what the end of stage `index` found (its `conclude` end command) and marks the stage concluded, for the
    process following the run (`conclusion`)."""
    conn.hset(stage_key(run_id, index), mapping={"conclusion": json.dumps(conclusion), "concluded": _now(now)})
    _keep(conn, run_id)


def conclusion(conn, run_id, index):
    """What `set_conclusion` stored for stage `index`, or `None` while the stage is not concluded."""
    raw = conn.hget(stage_key(run_id, index), "conclusion")
    return None if raw is None else json.loads(_s(raw))


def stored_conclusion(conn, run_id, key):
    """What the end of the stage `key` of run `run_id` found (`conclusion`), `None` when the run has no such stage or the stage
    was not concluded (a run carries on from a run's finished stages with theirs, PERF.182)."""
    declared = declared_stages(conn, run_id)
    for index, stage in enumerate(declared):
        if _s(stage["key"]) == key:
            return conclusion(conn, run_id, index)
    return None


OPENING_FIELD = "opening"
"""str: The field of the run's record that names the stage being opened (cut into its units), PERF.252: the process that opens a stage is
the work horse of the last unit of the stage before it, so a kill or a failure there belongs to the stage being opened, not to the unit."""


def begin_opening(conn, run_id, index):
    """Marks stage `index` as being opened (cut into its units), until `end_opening`."""
    conn.hset(run_key(run_id), OPENING_FIELD, index)


def end_opening(conn, run_id):
    """Clears the mark `begin_opening` set."""
    conn.hdel(run_key(run_id), OPENING_FIELD)


def opening(conn, run_id):
    """The index of the stage being opened, `None` when none is (or the record cannot say)."""
    try:
        found = conn.hget(run_key(run_id), OPENING_FIELD)
    except Exception as exc:  # noqa: BLE001 -- naming the stage must never hide the failure being reported
        planetgen_log.swallowed("queue/runrecord", "opening", exc)
        return None
    return None if found in (None, b"", "") else int(_s(found))


def begin_stage(conn, run_id, index, now=None):
    """Marks stage `index` as started now (the clock its ETA counts from)."""
    now = _now(now)
    pipe = conn.pipeline()
    pipe.hset(stage_key(run_id, index), mapping={"started": now, "last": now})
    pipe.hset(run_key(run_id), mapping={"current": index, "updated": now})
    pipe.execute()
    _keep(conn, run_id)
    declared = declared_stages(conn, run_id)
    number, of = stage_place(declared, index)
    log(conn, run_id, logrecord.stage_start(number, of, _s(declared[index]["label"])),
        kind=logrecord.STAGE_START, now=now, stage=index, stages=of)


def set_galaxy_seed(conn, run_id, galaxy_seed):
    """Records the galaxy's seed (hex) with run `run_id` where it has none: a run that began on an empty database planned the galaxy in its first stage, so the seed it started with was `None` and `planetgen finish-run` could not carry it on (OPS.284)."""
    if not _s(conn.hget(run_key(run_id), "galaxy_seed")):
        conn.hset(run_key(run_id), "galaxy_seed", galaxy_seed)
        _keep(conn, run_id)


def set_opened_clock(conn, run_id, index, clock):
    """Records the database's clock (as text) when stage `index` opened, for a stage a later step's parameter refers to
    (`wrapper.opened_by`, PERF.213)."""
    conn.hset(stage_key(run_id, index), "opened_clock", clock)
    _keep(conn, run_id)


def opened_clock(conn, run_id, index):
    """The database's clock when stage `index` opened (`set_opened_clock`), `None` for a stage that recorded none."""
    value = conn.hget(stage_key(run_id, index), "opened_clock")
    return _s(value) if value else None


def end_stage(conn, run_id, index, now=None):
    """Marks stage `index` as ended now: the end of a stage that had no unit to end it."""
    conn.hset(stage_key(run_id, index), mapping={"ended": _now(now)})
    _keep(conn, run_id)


def unit_done(conn, run_id, index, unit, cost=None, seconds=0.0, now=None, peak_mb=0.0, carried=False):
    """
    Records that unit `unit` of stage `index` finished (after `seconds` of work, at cost `cost`: default the
    stage's mean unit cost, and `peak_mb` the most resident memory the process that did it took, PERF.226: the stage keeps the
    largest). One atomic script; see the module docstring.

    `carried` is a unit the run this one carries on from did (`resumed.settle`, OPS.387): it counts in the stage's `done` and `cost_done` and in `carried` and `carried_cost`, and nowhere else, so it
    is no work done here in no time (the rate, the stage's seconds, its first and last end and its longest unit are the work done here).

    Returns:
        UnitDone: `advance` is true for the one unit that completed the stage.
    """
    now = _now(now)
    stage = declared_stages(conn, run_id)[index]
    if cost is None:
        cost = stage["cost"] / max(stage["units"], 1)
    script = conn.register_script(_UNIT_DONE)
    counted, advance, done = script(
        keys=[done_key(run_id, index), stage_key(run_id, index), advanced_key(run_id, index), run_key(run_id)],
        args=[unit, cost, seconds, now, max(int(stage.get("workers") or 1), 1), peak_mb, "1" if carried else ""])
    if counted:
        log(conn, run_id, f"unit {unit} done", kind="unit.done", now=now, stage=index, unit=unit)
    if advance:
        started = conn.hget(stage_key(run_id, index), "started")
        seconds_taken = max(now - float(_s(started)), 0.0) if started else 0.0
        declared = declared_stages(conn, run_id)
        peak = float(_s(conn.hget(stage_key(run_id, index), "peak_mb")) or 0.0)
        number, of = stage_place(declared, index)
        log(conn, run_id, logrecord.stage_finish(number, of, seconds_taken, peak_mb=peak),
            kind=logrecord.STAGE_FINISH, now=now, stage=index, stages=of, seconds=round(seconds_taken, 1),
            **({"peak_mb": round(peak)} if peak else {}))
        _record_stage_time(conn, run_id, index, stage["key"])
    return UnitDone(bool(counted), bool(advance), int(done))


def usage_key(run_id, index):
    """The hash of what each unit of a stage used (OPS.155): one JSON field per unit, kept with the run."""
    return _k(f"usage:{run_id}:{index}")


def _profile_stage(conn, run_id, index, key, wall_seconds):
    """OPS.155: the stage's row in `job_profiles`: its wall seconds and, from the units' usage, the longest and the mean unit and the peak and mean memory and processor."""
    from planetgen.queue import jobprofiles
    if not jobprofiles.enabled():
        return
    entries = [json.loads(_s(value)) for value in conn.hvals(usage_key(run_id, index))]
    jobprofiles.record(f"stage:{key}", seconds=wall_seconds, **jobprofiles.stage_figures(entries))


def _record_stage_time(conn, run_id, index, key):
    """Folds the stage that has just ended into what the server knows of its kind (`stagetimes`, PERF.184). Best
    effort: an estimate's memory is not worth failing a unit for."""
    from planetgen.queue import stagetimes
    try:
        counters = text_hash(conn.hgetall(stage_key(run_id, index)))
        started, ended = counters.get("started"), counters.get("ended")
        if started is None or ended is None:
            return
        carried_cost = float(counters.get("carried_cost") or 0.0)
        # OPS.387: a stage that carried units over from an earlier run is not a whole run of the stage: its rate is the work done here, and neither its seconds nor its profile are the stage's
        stagetimes.record(conn, key, float(ended) - float(started), float(counters.get("cost_done") or 0.0) - carried_cost,
                          float(counters.get("seconds") or 0.0), whole=not carried_cost)
        if not carried_cost:
            _profile_stage(conn, run_id, index, key, float(ended) - float(started))
    except Exception as exc:  # noqa: BLE001
        planetgen_log.swallowed("queue/runrecord", "_record_stage_time", exc)


def request_cancel(conn, run_id, now=None):
    """Marks a live run as canceling (the unit that completes a stage then queues no next stage). Returns
    whether it was live."""
    now = _now(now)
    if run_state(conn, run_id) not in LIVE_STATES:
        return False
    conn.hset(run_key(run_id), mapping={"state": "canceling", "updated": now})
    log(conn, run_id, "cancel requested", kind="run.canceling", now=now)
    return True


def is_canceling(conn, run_id):
    return run_state(conn, run_id) == "canceling"


KILLED_FIELD = "killed"
"""str: The run-record field that says the run was ended from outside its work (OPS.144): canceled, cleared, its process gone, a unit killed or ended by its time limit, or stopped by the heartbeat judge. It is what
the Queue page reads to offer Resume run, and `killed_reason` says why."""


def mark_killed(conn, run_id, reason):
    """
    Records that the run was ended from outside its work (`KILLED_FIELD`), with `reason`, on a live run or one already over. The judge's stop and fail paths (OPS.140) call this before they end the run; `finish_run` with `killed`
    calls it for the rest. A reason already recorded is kept.
    """
    if conn.hsetnx(run_key(run_id), KILLED_FIELD, "1"):
        conn.hset(run_key(run_id), "killed_reason", reason or "")


def finish_run(conn, run_id, state="done", error=None, now=None, killed=False, from_held=False, told=False):
    """
    Ends the run in `state` (`done`, `failed` or `canceled`): records it, frees the machine if this run owns
    it, and gives the run's keys `KEEP_SECONDS` to live. A run already over is left as it is, and so is a run held for a person (OPS.221) unless `from_held` (the cancel of a held run:
    its starter, which sees it stop, does not end it). A run that was `killed`
    (ended from outside its work, `mark_killed`) says so on its record; a canceled run always was. With `told` the run had ended before and the ledger says how (OPS.340: `runstore.settle_lost` puts back
    a record that came back one change behind its run): the ledger's row is left as it stands, with the time the run really ended, and nothing is learned from the run a second time.

    Returns:
        bool: Whether this call ended it.
    """
    if state not in FINAL_STATES:
        raise ValueError(f"a run ends as one of {FINAL_STATES}")
    now = _now(now)
    if run_state(conn, run_id) not in LIVE_STATES + ((HELD,) if from_held else ()):
        return False
    conn.hset(run_key(run_id), mapping={"state": state, "finished": now, "updated": now, "error": error or ""})
    if killed or state == "canceled":
        mark_killed(conn, run_id, error or state)
    kind = _s(conn.hget(run_key(run_id), "kind")) or GENERATION
    conn.register_script(_RELEASE)(keys=[active_key(kind)], args=[run_id])
    log(conn, run_id, error or f"run {state}", kind=f"run.{state}", level="error" if state == "failed" else "info",
        now=now)
    if state != "done":
        _log_unrun_dependents(conn, run_id, state, now)
    elif not told:
        from planetgen.queue import held
        held.mark_run(conn, run_id, "done", "")        # OPS.281: the ledger's run row says it is done and when (best effort, as for a cancel)
        try:
            from planetgen.queue import commandgaps
            commandgaps.fold(conn, run_id)          # OPS.135: what the commands learned about how long a counter stands still
            from planetgen.queue import unitrates
            unitrates.fold(conn, run_id)            # PERF.147: how fast their units work, for the ETA of a unit's bar
        except Exception as exc:   # noqa: BLE001 -- the history is for the next run; the end of this one does not wait on it
            planetgen_log.swallowed("queue/runrecord", "finish_run", exc)
    pipe = conn.pipeline()
    for key in _keys_of(conn, run_id):
        pipe.expire(key, KEEP_SECONDS)
    pipe.execute()
    _keep(conn, run_id)
    return True


def hold_run(conn, run_id, error, now=None):
    """
    Holds the live run (OPS.221): it cannot go on until a person looks, and everything that did not depend on the held unit has finished. The record keeps `error` (what is held and why), the machine is
    freed as for any end (`_RELEASE`), the keys live `KEEP_SECONDS`, and the log says so. Not a final state: `held.retry_held` makes the run live again.

    Returns:
        bool: Whether this call held it (`False` for a run that is not live).
    """
    now = _now(now)
    if run_state(conn, run_id) not in LIVE_STATES:
        return False
    conn.hset(run_key(run_id), mapping={"state": HELD, "updated": now, "error": error or ""})
    kind = _s(conn.hget(run_key(run_id), "kind")) or GENERATION
    conn.register_script(_RELEASE)(keys=[active_key(kind)], args=[run_id])
    log(conn, run_id, error or "run held", kind="run.held", level="warning", now=now)
    pipe = conn.pipeline()
    for key in _keys_of(conn, run_id):
        pipe.expire(key, KEEP_SECONDS)
    pipe.execute()
    _keep(conn, run_id)
    return True


def take_held_back(conn, run_id, now=None, forget=()):
    """
    Makes the held run live again (OPS.221, the start of `held.retry_held`): takes the machine for it and sets it `running` with its error cleared and `finished` empty. The fields of `forget` (what
    the hold was for, `held.HELD_FOR`) leave the record with the hold, before its durable copy is written (OPS.346).

    Raises:
        Busy: Another run of that kind owns the machine; the run stays held.

    Returns:
        bool: `False` when the run is not held.
    """
    now = _now(now)
    if run_state(conn, run_id) != HELD:
        return False
    kind = _s(conn.hget(run_key(run_id), "kind")) or GENERATION
    if not conn.set(active_key(kind), run_id, nx=True):
        if not (_free_dead_holder(conn, kind) and conn.set(active_key(kind), run_id, nx=True)):
            raise Busy(busy_message(conn, active_run(conn, kind)))
    pipe = conn.pipeline()
    for key in _keys_of(conn, run_id):
        pipe.persist(key)                    # the keys of a live run do not expire
    pipe.execute()
    touch(conn, run_id)
    conn.hset(run_key(run_id), mapping={"state": "running", "updated": now, "error": "", "finished": ""})
    if forget:
        conn.hdel(run_key(run_id), *forget)
    _keep(conn, run_id)
    return True


def _log_unrun_dependents(conn, run_id, state, now):
    """PERF.247: a stage that requires (`queue.needs.requires_of`) a stage the run did not finish is written to the log as not run, with
    the stage it waited for, so a failed or canceled run says what it left undone and why."""
    try:
        from planetgen.queue import commands
        steps = [commands.Step.from_dict(item) for item in read_steps(conn, run_id)]
        declared = declared_stages(conn, run_id)
        index_of = {_s(item["key"]): index for index, item in enumerate(declared)}
        for position, step in enumerate(steps):
            if step.key not in index_of or conn.hget(stage_key(run_id, index_of[step.key]), "started") is not None:
                continue
            unfinished = [key for key in commands.required_stage_keys(steps, position)
                          if key in index_of and conn.hget(stage_key(run_id, index_of[key]), "ended") is None
                          and conn.scard(done_key(run_id, index_of[key])) < int(_s(conn.hget(stage_key(run_id, index_of[key]), "units")) or 1)]
            if unfinished:
                log(conn, run_id, f"dropped: stage {_s(declared[index_of[step.key]]['label'])} did not run, the stage(s) it requires "
                    f"({', '.join(unfinished)}) did not finish ({state})", level="warning", kind="stage.dropped",
                    stage=index_of[step.key], now=now)
    except Exception as exc:  # noqa: BLE001 -- the account of what was left undone must never fail the end of a run
        planetgen_log.swallowed("queue/runrecord", "_log_unrun_dependents", exc)


def _keys_of(conn, run_id, every=False):
    """The keys the run keeps for `KEEP_SECONDS` once it is over (the stage count comes from the record), and with
    `every` the ones that expire by themselves too (the banner figure, the sign of life, the debug stream)."""
    stages = len(declared_stages(conn, run_id))
    keys = [run_key(run_id), events_key(run_id), gaps_key(run_id), rates_key(run_id), failures_key(run_id)]
    if every:
        keys += [banner_key(run_id), alive_key(run_id), debug_key(run_id)]
    for index in range(stages):
        keys += [stage_key(run_id, index), done_key(run_id, index), advanced_key(run_id, index), ending_key(run_id, index), opened_key(run_id, index),
                 results_key(run_id, index), progress_key(run_id, index), unitstate_key(run_id, index), stuck_key(run_id, index), held_key(run_id, index)]
    return keys


def delete_run(conn, run_id):
    """
    Removes a finished run's record, counters and events (the Queue page's delete). A run still live is left alone.

    Returns:
        bool: Whether it was deleted.
    """
    state = run_state(conn, run_id)
    if state is None or state in LIVE_STATES or state == HELD:           # a held run is canceled first: the ledger's row and its jobs say how it ended
        return False
    from planetgen.queue import runstore
    runstore.forget(conn, run_id)               # before the record goes: the control database is found from the run's steps
    conn.delete(*_keys_of(conn, run_id, every=True))
    return True


def log(conn, run_id, message, level="info", kind="log", now=None, **fields):
    """Appends a line to the run's event stream; returns its id."""
    entry = {"t": _now(now), "level": level, "kind": kind, "message": message,
             **{name: value for name, value in fields.items() if value is not None}}
    if debug_log.debug_log_active():
        debug_log.trace(f"run {run_id}: {message} ({kind}" + "".join(f", {name}={value}" for name, value in fields.items()
                                                                  if value is not None) + ")", area="queue")
    from planetgen.queue import events          # the engine's one stream (OPS.436) says it too, so a live page needs no run-by-run reading; events.py imports this file
    events.emit(conn, "run." + kind, message, run_id=run_id, level=level, now=entry["t"])
    return _s(conn.xadd(events_key(run_id), entry, maxlen=EVENTS_MAXLEN, approximate=True))


def log_said(conn, run_id, message, level="info", kind="log", now=None, **fields):
    """`log`, and the first line of the message in the job's own log too (OPS.268): what holds, stops or restarts a unit says so where the person who started the run reads, not only in the run's event stream
    (a run's log page), which a run that has ended may no longer have. Returns the event id."""
    from planetgen.util import log as job_log
    job_log.normal(f"{message.splitlines()[0] if message else message}")
    return log(conn, run_id, message, level, kind, now, **fields)


def read_events(conn, run_id, after="0", count=500):
    """The events after stream id `after` (`"0"` for all), oldest first: `[(id, {field: value})]` with text
    values. Follow a run by passing the last id seen."""
    rows = conn.xrange(events_key(run_id), min="(" + after if after != "0" else "-", max="+", count=count)
    return [(_s(entry_id), text_hash(fields)) for entry_id, fields in rows]


def last_events(conn, run_id, count):
    """
    The run's newest `count` events, oldest first, as `read_events` gives them: read from the stream's end (`XREVRANGE`),
    so a long run's page shows its last lines. `log` trims the stream only roughly to `EVENTS_MAXLEN` (whole stream
    nodes), so a run past it holds a few dozen events more, and reading `EVENTS_MAXLEN` from the start stopped short of
    the newest ones (OPS.394).
    """
    rows = conn.xrevrange(events_key(run_id), max="+", min="-", count=count)
    return [(_s(entry_id), text_hash(fields)) for entry_id, fields in reversed(rows)]


EVENT_FIELD_NAMES = ("stage", "stages", "unit", "seconds")
"""tuple: The fields of an event, beside its time, level, kind and message, that `event_record` carries into the record."""


def event_record(fields):
    """
    The logging layer's record (`logrecord.Record`) of an event `read_events` gave (UX.122): its time, its level as the
    severity, the component `queue`, its message, and the fields `event` (its kind), `stage` (the stage's number from 1),
    `stages` (how many the run has), `unit` and `seconds` where it has them.
    """
    level = fields.get("level", "info")
    named = {"event": fields.get("kind", "log")}
    if "stage" in fields:
        named["stage"] = int(fields["stage"]) + 1
    for name in ("stages", "unit"):
        if name in fields:
            named[name] = int(fields[name])
    if "seconds" in fields:
        named["seconds"] = float(fields["seconds"])
    return logrecord.Record.at(float(fields.get("t", 0)), level if level in logrecord.SYSLOG_CODES else "info", "queue",
                               fields.get("message", ""), **named)


def log_records(conn, run_id):
    """Every event of the run, oldest first, as records (`event_record`)."""
    records, after = [], "0"
    while True:
        rows = read_events(conn, run_id, after)
        if not rows:
            return records
        for entry_id, fields in rows:
            records.append(event_record(fields))
            after = entry_id


def log_text(conn, run_id):
    """The run's log as text: one file line (`logrecord.file_line`) to an event. What `write_log_file` writes and the
    admin run log shows, so the file and the page are the same lines."""
    return "".join(logrecord.file_line(record) + "\n" for record in log_records(conn, run_id))


def write_log_file(conn, run_id, directory, keep=20):
    """
    Writes the run's events to `<directory>/<run id>.log` (the live log, kept at the run's end), then removes
    the oldest `.log` files beyond the newest `keep`. Returns the path.
    """
    os.makedirs(directory, exist_ok=True)
    path = os.path.join(directory, f"{run_id}.log")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(log_text(conn, run_id))
    logs = sorted(name for name in os.listdir(directory) if name.endswith(".log"))
    for name in logs[:-keep] if keep else logs:
        os.remove(os.path.join(directory, name))
    return path


_STAGE_NUMBERS = ("units", "done", "cost_total", "cost_done", "seconds", "started", "ended", "last", "last_end",
                  "first_end", "u", "t", "longest_gap", "longest_unit", "peak_mb", "carried", "carried_cost")


def read_run(conn, run_id):
    """
    The run as one dict for pages and the ETA (`runeta.estimate`): the record (`id`, `title`, `kind`, `who`, `database`,
    `job`, `argv`, `state`, `current`, `created`, `started`, `updated`, `finished`, `error`) and `stages`, each the declared
    stage with its counters merged in (numbers, `None` where not set yet), and `galaxy_seed`, `build` and `finishes`
    (PERF.182: `None` for a run that recorded none), `killed` and `killed_reason` (OPS.144). `None` for an unknown run.
    """
    record = text_hash(conn.hgetall(run_key(run_id)))
    if not record:
        return None
    declared = json.loads(record.get("stages") or "[]")        # a partial or legacy hash has none: no stages, not a crash
    pipe = conn.pipeline()
    for index in range(len(declared)):
        pipe.hgetall(stage_key(run_id, index))
        pipe.hgetall(unitstate_key(run_id, index))
    run = {"id": run_id, "title": record.get("title") or run_id, "kind": record.get("kind") or GENERATION,
           "who": record.get("who") or "",
           "database": record.get("database") or "", "job": record.get("job") or None, "argv": json.loads(record.get("argv") or "[]"),
           "galaxy_seed": record.get("galaxy_seed") or None, "build": record.get("build") or None,
           "finishes": record.get("finishes") or None, "starter_only": record.get("starter_only") == "1",
           "killed": record.get(KILLED_FIELD) == "1", "killed_reason": record.get("killed_reason") or None,
           "state": record.get("state") or "", "error": record.get("error") or None,
           "current": int(float(record.get("current") or 0)),
           "stages": []}
    for name in ("created", "started", "updated", "finished"):
        run[name] = float(record[name]) if record.get(name) else None
    fetched = pipe.execute()
    for index, stage in enumerate(declared):
        counters = text_hash(fetched[2 * index])
        stage = dict(stage)
        stage["unit_states"] = _unit_states(fetched[2 * index + 1])
        for name in _STAGE_NUMBERS:
            stage[name] = float(counters[name]) if name in counters else None
        for name in ("units", "done", "carried"):
            stage[name] = int(stage[name] or 0)
        stage["worked"] = stage["done"] - stage["carried"]       # the units finished here: the rate and the stall are judged on these (OPS.387)
        stage["carried_cost"] = stage["carried_cost"] or 0.0
        stage["cost_total"] = stage["cost_total"] if stage["cost_total"] is not None else stage["cost"]
        stage["cost_done"] = stage["cost_done"] or 0.0
        run["stages"].append(stage)
    return run


def _unit_states(fields):
    """`{unit: state}` from the verdicts the follower published for a stage (`unitwatch`, OPS.138); a field that does not read is left out."""
    states = {}
    for unit, raw in fields.items():
        try:
            states[int(_s(unit))] = str(json.loads(_s(raw)).get("state") or "")
        except (ValueError, TypeError, AttributeError):
            continue
    return states


STUCK_STATES = ("dead", "quiet")
"""tuple: The unit states (`beatjudge`) that count as no sign of life for the run: the unit's process is gone, or it stands still far longer than its command ever has."""


def is_stale(run, now=None):
    """
    Whether a live run has shown no sign of life, so the Queue page offers to clear it (OPS.141). While the units of the run that are running have been judged by their
    beats (`unitwatch`: `stage["unit_states"]`), the run is stale when **every one of them is dead or quiet** and not otherwise: one long unit whose count moves, or that waits on
    a lock, keeps the run alive however long it goes without finishing a unit or logging an event. With no unit judged (none has started, or the run is followed by an older
    process) the old rule stands: no unit finished and no event for `max(120 s, 3 x its longest unit so far)`.
    """
    if run is None or run["state"] not in LIVE_STATES:
        return False
    judged = [state for stage in run["stages"] for state in (stage.get("unit_states") or {}).values()]
    if judged:
        return all(state in STUCK_STATES for state in judged)
    now = _now(now)
    longest = max([stage.get("longest_gap") or 0.0 for stage in run["stages"]] or [0.0])
    return now - (run["updated"] or run["started"] or now) > max(STALE_FLOOR_SECONDS, 3.0 * longest)


def event_handler(conn, run_id):
    """
    A handler (`log.callback_handler`) that writes what the process that follows a run logs at the normal level or above to the run's event
    stream, so the stream is the run's whole live log (PERF.99): the lines the console shows and the stage and unit events beside them.
    A Redis that does not answer costs the line, never the run. Add it with `log.attach`.
    """
    return debug_log.callback_handler(lambda message, level: log(conn, run_id, message, level=level))


def job_runs(conn, job_id):
    """The ids of the runs the Generate page job `job_id` started, oldest first."""
    return [_s(run_id) for run_id in conn.lrange(job_runs_key(job_id), 0, -1)]


def recent_runs(conn, limit=20):
    """Ids of the runs whose records exist, newest first (the ids sort by start time)."""
    prefix = _k("run") + ":"
    found = set()
    for key in conn.scan_iter(match=prefix + "*", count=500):
        rest = _s(key)[len(prefix):]
        if rest and rest[:2].isdigit() and ":" not in rest:
            found.add(rest)
    return sorted(found, reverse=True)[:limit]


__all__ = ["CHECK", "GENERATION", "KINDS", "MAINTENANCE", "Busy", "Stage", "UnitDone", "active_run", "begin_stage", "finish_run", "is_canceling", "is_stale",
           "event_handler", "job_runs", "last_events", "log", "new_run_id", "read_events", "read_run", "read_steps", "recent_runs", "request_cancel",
           "set_stage_size", "start_run", "stored_conclusion", "unit_done", "write_log_file", "log_text", "log_records", "event_record"]
