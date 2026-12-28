# planetgen/queue/soak.py

"""
`planetgen engine soak` (OPS.444): the job engine under semi-real conditions, with a report at the end.

It builds a private world (`queue/soakworld.py`: its own Redis, MySQL and engine, never the live site's) and runs the same mix of real jobs twice: once left alone (the twin) and once while a seeded schedule of faults is fired at the engine
and its servers (`queue/faults.py`, the injector the kill matrix of OPS.438 shares). The jobs are the real commands, `planetgen generate system ...` and, in a full run, a galaxy plan and a small galaxy, started from several submitters at once so the
fair-share scheduler has something to share; they run through the real engine, workers and ledger, under a memory limit the gate has to hold jobs back for (`memorygate.LIMIT_ENV`). The run ends by comparing what the disturbed world made with what the twin made,
cell for cell (the determinism rule), and writes the report: each fault and what it did, the work the engine lost and redid, any unit finished twice, the gate's holds, the fair-share split, and match or mismatch.

Sizes: `--quick` (minutes: a handful of system runs and each fault once) and the default (hours: many runs, more faults, a galaxy). The seed makes the job mix and the fault schedule repeatable.
"""

import hashlib
import json
import os
import random
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field

from planetgen.db import login
from planetgen.queue import faults, lightjobs, redisqueue, soakworld
from planetgen.util import log
from planetgen.util.format import format_duration_seconds

SUBMITTERS = ("ann", "ben", "cy")
"""tuple: The submitters the jobs are dealt to in turn; each is a thread that starts its jobs one after another, so there are as many runs asking at once as there are submitters (the fair-share scheduler's input)."""

QUICK = {"jobs": 6, "light": 12, "faults": 5, "spread": 240.0, "timeout": 1500.0}
"""dict: A quick soak: system runs, light jobs, faults, the seconds the faults are spread over, and the most seconds one world may take."""

MATRIX = {"jobs": 3, "light": 6, "faults": 1, "spread": 20.0, "timeout": 900.0}
"""dict: The size of one cell of the fault matrix (`matrix`): a few system runs and light jobs and one fault, fired about ten seconds in."""

FULL = {"jobs": 36, "light": 150, "faults": 20, "spread": 5400.0, "timeout": 4 * 3600.0}
"""dict: A full soak, which adds a galaxy."""

REFUSED = ("is running", "no Redis server answers")
"""tuple: What a command's refusal says when another run of its kind holds the machine (`generate system` runs one at a time) or Redis is not answering when it starts; the submitter waits `RETRY_SECONDS` and asks again, as a person would. A command that was running when Redis stopped and died of it is not here: that is a failure the report names."""

REFIRE_SECONDS = 3.0
"""float: How long the soak waits before it fires a fault again that hit nothing (a job process to kill, when none ran), and how many times it tries."""

REFIRE_TRIES = 20
"""int: The most times it fires such a fault again."""

RETRY_SECONDS = 3.0
"""float: How long a submitter waits before it asks again."""

SPIN = "import hashlib; h = b'%s'\nfor _ in range(%d): h = hashlib.sha256(h).digest()\nprint(h.hex())"
"""str: The body of a light job: a hash chain of fixed length from a key, so its result is the same whenever and wherever it runs, and a second or two of one core."""

SPIN_STEPS = 2_000_000
"""int: How long the chain is."""

POLL_SECONDS = 1.0
"""float: How often the soak looks at the world."""

PROGRESS_SECONDS = 15.0
"""float: How often a progress line is said."""


@dataclass
class Job:
    """
    One real piece of work the soak runs: its `label`, its `submitter`, the `argv` of the command (after `python -m`) and the `output` file it makes, if any. A `light` job is not a command of its own: it is queued as the site queues an API
    job (`lightjobs`), runs `argv` (a whole command line) and its `result` is what it printed. `refused` counts the times the engine turned the command away because another run of its kind was running (a person would try again).
    """

    label: str
    submitter: str
    argv: list
    output: str = None
    light: bool = False
    refused: int = 0
    result: str = None
    started: float = None
    ended: float = None
    code: int = None
    error: str = ""


@dataclass
class Outcome:
    """What one world made: its `seconds`, the `jobs` as they ended, the faults that `fired`, the tallies read from its ledger, the `digests` of what is compared (the galaxy) and which one-off outputs were `written`."""

    seconds: float = 0.0
    jobs: list = field(default_factory=list)
    fired: list = field(default_factory=list)
    digests: dict = field(default_factory=dict)
    written: dict = field(default_factory=dict)
    ledger: dict = field(default_factory=dict)
    holds: int = 0
    engine_starts: int = 0
    timed_out: bool = False


def galaxy_seed(seed):
    """The galaxy's own seed, 32 hex digits, drawn from the soak's `seed`: the twin and the disturbed world plan the same galaxy."""
    return f"{random.Random(f'soak-galaxy:{seed}').getrandbits(128):032x}"


def job_mix(seed, size, folder, galaxy=False):
    """
    The jobs of a soak: `size["jobs"]` one-off system runs dealt to the submitters in turn (`planetgen generate system`: each draws its own seed, so what it writes is not compared, only that it was written), and with `galaxy` a plan and a
    shell of sectors from the soak's galaxy seed for the first submitter (the one output that is compared cell for cell). The system outputs go into `folder`.
    """
    mix = []
    for number in range(size["jobs"]):
        out = os.path.join(folder, f"system-{number:03d}.txt")
        mix.append(Job(f"system {number + 1}", SUBMITTERS[number % len(SUBMITTERS)], ["planetgen.cli.generate", "system", "--output", out, "--quiet"], out))
    for number in range(size["light"]):
        key = f"soak-light:{seed}:{number}"
        mix.append(Job(f"light {number + 1}", SUBMITTERS[number % len(SUBMITTERS)], [sys.executable, "-c", SPIN % (key, SPIN_STEPS)], light=True))
    if galaxy:
        mix.append(Job("galaxy plan", SUBMITTERS[0], ["planetgen.cli.generate", "plan", "--seed", galaxy_seed(seed), "--reach-shells", "2"]))
        mix.append(Job("small galaxy", SUBMITTERS[0], ["planetgen.cli.generate", "sectors", "--shell", "1", "--num-systems", "2"]))
    return mix


def _run_command_job(world, job, say, deadline):
    """Runs the command of `job` as its submitter would at a terminal: when the engine turns it away because another run of its kind holds the machine, it waits `RETRY_SECONDS` and asks again, until `deadline`."""
    while time.monotonic() < deadline:
        process = subprocess.run([sys.executable, "-m", *job.argv], env={**world.env(), "PLANETGEN_SUBMITTER": job.submitter}, cwd=soakworld.SRC,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        last = process.stdout.strip().splitlines()[-1][:300] if process.returncode and process.stdout and process.stdout.strip() else ""
        if process.returncode and any(words in last for words in REFUSED):
            job.refused += 1
            time.sleep(RETRY_SECONDS)
            continue
        job.code = process.returncode
        job.error = last
        return


def _run_light_job(world, job, say, deadline):
    """Queues `job` the way the site queues an API job (`lightjobs.add_job` of `api_jobs:run_command`) and waits for its end; a Redis that does not answer is tried again, as the site's own page would. `job.result` is what the command printed."""
    job_id = None
    while time.monotonic() < deadline:
        try:
            connection = redisqueue.connect(world.redis_url)
            if job_id is None:
                job_id = lightjobs.add_job(connection, "planetgen.queue.api_jobs:run_command", [job.argv, None, None, 600, False], expected_seconds=5.0, url=world.redis_url)
            found = lightjobs.status(connection, job_id, ask=False)
        except Exception as exc:  # noqa: BLE001 -- Redis stopped by a fault: ask again in a moment
            log.swallowed("queue.soak", "asking a light job's state", exc)
            time.sleep(1.0)
            continue
        if found is None:
            job.code, job.error = 1, "the job's record is gone"
            return
        if found["state"] == "succeeded":
            result = found["result"] or {}
            job.code = result.get("returncode", 1)
            job.result = (result.get("stdout") or "").strip()
            job.error = (result.get("stderr") or "").strip()[-300:] if job.code else ""
            return
        if found["state"] == "failed":
            job.code, job.error = 1, found["error"] or "the job failed"
            return
        time.sleep(1.0)


def _submit(world, jobs, say, deadline):
    """Starts two threads per submitter, one for the commands they type and one for the jobs their browser queues, each running its jobs in order, so a command that is stuck does not hide the light jobs behind it. Returns the threads."""
    def work(mine):
        for job in mine:
            job.started = time.monotonic()
            (_run_light_job if job.light else _run_command_job)(world, job, say, deadline)
            job.ended = time.monotonic()
            if job.code is None:
                continue
            say(f"{job.label} (submitter {job.submitter}) ended with exit code {job.code} after {format_duration_seconds(job.ended - job.started)}"
                + (f", turned away {job.refused} times first" if job.refused else "") + (f": {job.error}" if job.error else ""))

    threads = [threading.Thread(target=work, args=([job for job in jobs if job.submitter == who and job.light == light],), daemon=True) for who in SUBMITTERS for light in (False, True)]
    for thread in threads:
        thread.start()
    return threads


def _ledger_counts(world):
    """What the private ledger holds now: jobs by state, the attempts that did not end `done`, units finished twice, and the reasons jobs wait. `{}` while the database does not answer."""
    import pymysql
    try:
        connection = login.connect(host="127.0.0.1", port=world.mysql_port, user="root", password="", database=soakworld.CONTROL_DATABASE, connect_timeout=2, cursorclass=pymysql.cursors.DictCursor)
    except Exception as exc:  # noqa: BLE001 -- a stopped server is a state the soak is meant to cause
        log.swallowed("queue.soak", "reading the engine ledger", exc)
        return {}
    try:
        with connection.cursor() as cursor:
            cursor.execute("SELECT state, COUNT(*) AS n FROM engine_jobs GROUP BY state")
            states = {row["state"]: row["n"] for row in cursor.fetchall()}
            cursor.execute("SELECT outcome, COUNT(*) AS n FROM engine_attempts GROUP BY outcome")
            attempts = {row["outcome"] or "open": row["n"] for row in cursor.fetchall()}
            cursor.execute("SELECT COUNT(*) AS n FROM (SELECT job_id FROM engine_attempts WHERE outcome = 'done' GROUP BY job_id HAVING COUNT(*) > 1) twice")
            twice = cursor.fetchone()["n"]
            cursor.execute("SELECT id, waited FROM engine_jobs WHERE waited IS NOT NULL AND waited <> ''")
            waits = {row["id"]: row["waited"] for row in cursor.fetchall()}
        return {"states": states, "attempts": attempts, "finished_twice": twice, "waits": waits}
    except Exception as exc:  # noqa: BLE001 -- the tables may not exist yet
        log.swallowed("queue.soak", "counting the ledger", exc)
        return {}
    finally:
        connection.close()


def _made(path):
    """Whether the file `path` was written and holds something."""
    return bool(path) and os.path.exists(path) and os.path.getsize(path) > 0


def _galaxy_digest(world):
    """The galaxy the world made, as `db/galaxy_digest` digests it, or `None` when its database cannot be read."""
    from planetgen.db import galaxy_digest, store
    try:
        return json.dumps(galaxy_digest.digest_of_galaxy(store.MySQLConfig(host="127.0.0.1", port=world.mysql_port, user="root", password="", database=soakworld.DATABASE)), sort_keys=True)
    except Exception as exc:  # noqa: BLE001 -- a galaxy that cannot be read is a mismatch the report names
        log.swallowed("queue.soak", "reading the galaxy digest", exc)
        return f"unreadable: {type(exc).__name__}"


def run_world(root, jobs, schedule, memory_mb, timeout, say, compare_galaxy=False):
    """
    Runs `jobs` in a new world under `root`, firing `schedule` (`[(delay_seconds, name)]`, empty for the twin), and returns the `Outcome`. The world is always stopped, whatever happens.
    """
    world = soakworld.World(root, memory_mb=memory_mb)
    outcome = Outcome(jobs=jobs)
    began = time.monotonic()
    try:
        world.start()
        say(f"world ready: Redis on port {world.redis_port}, MySQL on port {world.mysql_port}, the engine's state in {world.root}/state")
        threads = _submit(world, jobs, say, began + timeout)
        pending = list(schedule)
        next_fault = time.monotonic() + (pending[0][0] if pending else 0)
        holding = False
        tries = 0
        said = time.monotonic()
        seen_waits = {}
        rng = random.Random(f"soak-faults:{root}")
        while any(thread.is_alive() for thread in threads):
            now = time.monotonic()
            if now - began > timeout:
                outcome.timed_out = True
                say(f"the world ran out of its {format_duration_seconds(timeout)}; the jobs still running are left unfinished")
                break
            world.keep_engine_up(holding)
            if pending and now >= next_fault:
                _delay, name = pending.pop(0)
                fired = faults.FAULTS[name](world, rng)
                fired.name = name
                if not fired.hit and tries < REFIRE_TRIES:
                    tries += 1
                    pending.insert(0, (REFIRE_SECONDS, name))          # nothing to hurt yet: look again in a moment instead of counting a fault that did nothing
                    next_fault = time.monotonic() + REFIRE_SECONDS
                else:
                    tries = 0
                    outcome.fired.append((now - began, fired))
                    say(f"fault {len(outcome.fired)} of {len(schedule)}: {name}: {fired.detail}")
                    next_fault = time.monotonic() + (pending[0][0] if pending else 0)
            counts = _ledger_counts(world)
            if counts:
                outcome.ledger = counts
                seen_waits.update({job: reason for job, reason in counts["waits"].items()})
            if now - said >= PROGRESS_SECONDS:
                said = now
                states = counts.get("states", {})
                done = sum(1 for job in jobs if job.code is not None)
                say(f"{format_duration_seconds(now - began)}: commands {done} of {len(jobs)} ended; units {states.get('done', 0)} done, {states.get('running', 0)} running, "
                    f"{states.get('ready', 0)} ready; faults fired {len(outcome.fired)} of {len(schedule)}; engine starts {world.engine_starts}; held by the gate {len(seen_waits)}")
            time.sleep(POLL_SECONDS)
        for thread in threads:
            thread.join(timeout=1)
        outcome.holds = len(seen_waits)
        outcome.engine_starts = world.engine_starts
        outcome.written = {job.label: _made(job.output) for job in jobs if job.output}
        outcome.digests.update({job.label: hashlib.sha256((job.result or "").encode()).hexdigest() for job in jobs if job.light})
        if compare_galaxy:
            outcome.digests["galaxy"] = _galaxy_digest(world)
    finally:
        outcome.seconds = time.monotonic() - began
        world.stop()
    return outcome


def compare(twin, disturbed):
    """The labels whose digest differs between the twin and the disturbed world (a missing one counts as different), sorted; empty when they match."""
    labels = set(twin.digests) | set(disturbed.digests)
    return sorted(label for label in labels if twin.digests.get(label) is None or twin.digests.get(label) != disturbed.digests.get(label))


def report_text(seed, size_name, twin, disturbed, differing):
    """The report: one text, in plain words."""
    lines = [f"Engine soak report (seed {seed}, {size_name})", ""]
    lines.append(f"The twin (no faults) took {format_duration_seconds(twin.seconds)}; the disturbed world took {format_duration_seconds(disturbed.seconds)}.")
    for name, outcome in (("twin", twin), ("disturbed", disturbed)):
        ended = sum(1 for job in outcome.jobs if job.code == 0)
        failed = sum(1 for job in outcome.jobs if job.code not in (None, 0))
        lines.append(f"In the {name} world {ended} of {len(outcome.jobs)} commands ended well, {failed} failed, {len(outcome.jobs) - ended - failed} did not end"
                     + (" (the world ran out of time)." if outcome.timed_out else "."))
    for name, outcome in (("twin", twin), ("disturbed", disturbed)):
        for job in outcome.jobs:
            if job.code not in (None, 0):
                lines.append(f"- {name}: {job.label} failed with exit code {job.code}" + (f": {job.error}" if job.error else ""))
    lines += ["", "Faults fired in the disturbed world:"]
    for at, fired in disturbed.fired:
        lines.append(f"- at {format_duration_seconds(at)}: {fired.name}: {fired.detail}" + ("" if fired.hit else " (it hit nothing)"))
    if not disturbed.fired:
        lines.append("- none")
    counts = disturbed.ledger
    lines += ["", f"Engine starts in the disturbed world: {disturbed.engine_starts} (the first is the start of the world).",
              f"Attempts by how they ended: {json.dumps(counts.get('attempts', {}), sort_keys=True)}. An attempt that did not end done is work the engine lost and did again.",
              f"Units finished twice (each is a bug to file): {counts.get('finished_twice', 'unknown')}.",
              f"Jobs the memory and load gate held back at some time (twin {twin.holds}, disturbed {disturbed.holds}).", "", "Fair share, by submitter (time from start to the end of its last command):"]
    for who in SUBMITTERS:
        mine = [job for job in disturbed.jobs if job.submitter == who and job.ended is not None]
        lines.append(f"- {who}: {len(mine)} commands" + (f", the last ended {format_duration_seconds(max(job.ended for job in mine) - min(job.started for job in mine))} after the first began" if mine else ""))
    lines += ["", "Against the undisturbed twin, cell for cell:"]
    lights = sum(1 for label in twin.digests if label.startswith("light"))
    what = f"the results of the {lights} light jobs" + (" and the galaxy" if "galaxy" in twin.digests else "")
    lines.append(f"- {what}: " + ("all match." if not differing else "these differ or are missing: " + ", ".join(differing)))
    if "galaxy" not in twin.digests:
        lines.append("- a quick soak makes no galaxy; a full one compares the galaxy of the seed.")
    missing = [label for label, made in disturbed.written.items() if not made]
    lines.append("- every system run wrote its output." if not missing else "- no output was written by: " + ", ".join(missing))
    refused = sum(job.refused for job in disturbed.jobs)
    lines.append(f"- a one-off system run draws its own seed, so only that it wrote its output is checked. The engine turned a command away {refused} times because another run of its kind held the machine (each was asked again).")
    return "\n".join(lines) + "\n"


def soak(root, seed, quick, memory_mb, report_path, say=soakworld.say):
    """Runs the twin and the disturbed world under `root`, writes the report to `report_path` and returns the exit code: 0 when every output matches, no unit finished twice and every command ended well, else 1."""
    size = QUICK if quick else FULL
    schedule = faults.plan_delays(seed, size["faults"], size["spread"])
    say(f"soak seed {seed}: {size['jobs']} system runs{'' if quick else ' and a seeded galaxy of one shell'}, {len(schedule)} faults over about {format_duration_seconds(size['spread'])}")
    mixes = []
    outcomes = []
    for name, plan in (("twin", []), ("disturbed", schedule)):
        folder = os.path.join(root, name)
        os.makedirs(folder, exist_ok=True)
        jobs = job_mix(seed, size, folder, galaxy=not quick)
        mixes.append(jobs)
        say(f"the {name} world starts")
        outcomes.append(run_world(os.path.join(folder, "world"), jobs, plan, memory_mb, size["timeout"], say, compare_galaxy=not quick))
    twin, disturbed = outcomes
    differing = compare(twin, disturbed)
    text = report_text(seed, "quick" if quick else "full", twin, disturbed, differing)
    os.makedirs(os.path.dirname(os.path.abspath(report_path)), exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as handle:
        handle.write(text)
    say(f"report written to {report_path}")
    failed = [job for job in disturbed.jobs if job.code != 0]
    twice = disturbed.ledger.get("finished_twice", 0)
    unwritten = [label for label, made in disturbed.written.items() if not made]
    return 0 if not differing and not failed and not twice and not unwritten and not twin.timed_out and not disturbed.timed_out else 1


def matrix(root, seed, memory_mb, report_path, say=soakworld.say):
    """
    The fault matrix (OPS.438): each fault of `faults.FAULTS` fired once, alone, in a world of its own with the same small mix of real jobs, against one twin that is left alone. A fault is held when every
    command ended well, no unit finished twice and every light job gave the twin's result. Writes the report (a line for each fault) to `report_path` and returns 0 when every fault was held, else 1.
    """
    size = MATRIX
    lines = [f"Engine fault matrix (seed {seed})", ""]
    held_all = True
    twin = None
    for name in (None, *faults.FAULTS):
        folder = os.path.join(root, name or "twin")
        os.makedirs(folder, exist_ok=True)
        jobs = job_mix(seed, size, folder, galaxy=False)
        plan = [(10.0, name)] if name else []
        say(f"matrix: {'the twin (no fault)' if name is None else name}")
        outcome = run_world(os.path.join(folder, "world"), jobs, plan, memory_mb, size["timeout"], say)
        if name is None:
            twin = outcome
            continue
        differing = compare(twin, outcome)
        failed = [job.label for job in outcome.jobs if job.code != 0]
        twice = outcome.ledger.get("finished_twice", 0)
        fired = [fired.detail for _at, fired in outcome.fired]
        problems = []
        if not fired:
            problems.append("the fault never fired")
        if failed:
            problems.append(f"did not end well: {', '.join(failed)}")
        if twice:
            problems.append(f"{twice} unit(s) finished twice")
        if differing:
            problems.append(f"results differ from the twin: {', '.join(differing)}")
        if outcome.timed_out:
            problems.append("ran out of time")
        held_all = held_all and not problems
        lines.append(f"- {name}: " + ("held" if not problems else "NOT HELD: " + "; ".join(problems)) + (f" ({fired[0]}; took {format_duration_seconds(outcome.seconds)})" if fired else ""))
    os.makedirs(os.path.dirname(os.path.abspath(report_path)), exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    say(f"report written to {report_path}")
    return 0 if held_all and not twin.timed_out else 1
