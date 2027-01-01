#!/usr/bin/env python3
"""
The merge train's gate: the test files a train must pass, run one file at a time on one or more machines.

    python scripts/train_gate.py files [--base origin/main] [--out gate-files.txt]
    python scripts/train_gate.py shard --files gate-files.txt --of 3             print the three shards, balanced by last durations
    python scripts/train_gate.py run --files gate-files.txt --shard 2/3 --results gate-results.txt
    python scripts/train_gate.py run --files gate-files.txt --claims DIR --results gate-results-<lane>.txt     any number of lanes
    python scripts/train_gate.py status --files gate-files.txt --claims DIR [--results r1.txt r2.txt ...]       what is done and running
    python scripts/train_gate.py reds --results gate-results.txt                 reds that the known-red list does not explain
    python scripts/train_gate.py learn --results gate-results.txt                keep each file's duration for the next shard split
    python scripts/train_gate.py learn --replace --results r*.txt                set each file's duration to its longest pass (OPS.259)
    python scripts/train_gate.py known --add tests/test_x.py "red on main since 6.2, TEST.123"
    python scripts/train_gate.py refresh --results r*.txt [--write] [--label "full run 12-31"]   bring the known-red list up to a main run

* `files` lists the test files a train's changes reach: the tests the branch changed, those that name a module the branch changed
  (modules that nearly every test reaches are left to the fixed list below), the one named list of guard tests (`scripts/data/guard_tests.txt`, TEST.895: every static check that reads the tree, run whatever the change) and the two pre-gate set files (`scripts/data/pregate_set.txt`, `train_fast_set.txt`), so a guard the
  lanes' pre-gate runs is in every train's gate too (TEST.826: Trains 58 and 59 merged with two guards red that no gate ran). It replaces the per-train script that used to live in a scratchpad.
* `shard` splits a file list over `--of N` machines so that each has about the same total time (longest first onto the lightest
  shard), from `scripts/data/gate_durations.json`; a file it has no time for counts as the median.
* `run` is resumable: a file already named in the results file is skipped, so a restart (the container is reclaimed about every
  three hours) only needs the same command again. Each line is `PASS file seconds` or `FAIL file seconds rc=N last-line`. Every
  shard may write its own results file; `reds` and `learn` read any number of them.
* `run --claims DIR` is the gate across lanes from the start (OPS.259): there is no split to agree on. Every lane runs the same
  command with a `DIR` on a folder all lanes see (the shared project folder), and each takes the next unclaimed file, longest first
  (`mkdir` of `DIR/<file>.claim` is the claim, and it either works or tells the lane another one has it), so a lane that is fast or
  idle takes more files and a lane that dies leaves one claim to release (`status --release-older SECONDS`). A lane writes its own
  results file; `status`, `reds` and `learn` read all of them.
* A file's pytest runs in a session of its own (TEST.847). Past `--limit` seconds the gate ends it and every process it started (code 124); when no process of it has used processor time and it has written
  nothing for `STALL_S` (600 s) the gate writes what each process is doing (py-spy stacks) into the file's log and ends it (code 125), so a controller left idle by workers that are gone no longer holds the gate for 50 minutes.
* `reds` prints only the failures that `scripts/data/known_reds.json` does not list (a red that is red on a clean main is known and
  is not the train's), and says which known reds passed (their entry is stale).
* `refresh` is `reds --record` the other way too (the prevention of the 12-31 red analysis): from the results of a full suite run on `main`
  it adds every file that failed and takes off every listed file that passed, so a pull request's check is red only for a red that main does
  not have. A listed file the run did not reach (a shard that was canceled) is left alone. Without `--write` it only prints the change.
  `ci.yml` runs it after a full suite run on main and opens a pull request with the new list.
* `known` records a clean-main red with the reason; run the gate once from a clean `origin/main` worktree and `reds` from that
  results file with `--record` to make the list.

Run the services first with `scripts/lane_up.sh`. The gate never starts a second pytest on a machine unless each is given its own `--slot`
(TEST.724): without one, a second process shares the machine's Redis databases and fails the queue tests (RunStopped). `run --slot N` (0 to 4)
takes the three Redis databases of slot N (the test server's URL must name database 0) and at most three workers, so up to five gates share one
machine's Redis without meeting.
"""

import argparse
import json
import os
import re
import signal
import statistics
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SRC = os.path.join(ROOT, "src")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import pregate  # noqa: E402  (the pre-gate's set-file reader and the two set files, reused so the gate holds the same guards)
DURATIONS = os.path.join(ROOT, "scripts", "data", "gate_durations.json")
KNOWN = os.path.join(ROOT, "scripts", "data", "known_reds.json")
NEEDS_ROOT = os.path.join(ROOT, "scripts", "data", "needs_root.txt")

BIG_MODULES = frozenset((
    "__init__", "tuning", "store", "models", "system", "planet", "planets", "query", "sheet", "build", "units", "draw", "config",
    "constants", "fetch", "settings", "edits", "generate", "catalogue", "components", "equipment", "mathcheck"))
"""frozenset: Modules that almost every test reaches: a change to one does not pull in every file that mentions it."""


SAMPLE_TESTS = (
    "test_sheet_fill", "test_bring_to_epoch", "test_field_bring_to_epoch", "test_starless_host", "test_web_fresh_after_cli",
    "test_climate_draws", "test_sweep_classes", "test_bughunt_serialization_fuzz", "test_orbit_elements", "test_radius_valley_sweep",
    "test_surface_air", "test_deferred_sectors", "test_bright_star_scatter", "test_earth_analog", "test_surface_air_start_independence")
"""tuple: Tests that draw a few seeded bodies or sectors and count what they find, so any change to generated output can move
them even when they name no changed module (trains 13 to 15 each met several of them red); the gate runs them when the branch
changes a file under `generation/` or `physics/` (TEST.681). `test_earth_analog` runs the generator through `scripts/earth_analog.py`, so it names no
planetgen module: Trains 45 to 54 moved its baseline without the gate running it (TEST.819). `test_surface_air_start_independence` counts the air bodies of 24 generated systems whose answer
depends on the start: GEN.1493 slice 3 (Release 4717) moved its count over the limit and no gate ran it (TEST.823)."""

SLOW_CENSUS = ("test_prevalence", "test_fuzz_system_generation", "test_fuzz_planet_inputs", "test_generation_mix",
               "test_gen_kind_factors", "test_web_browser", "test_js_unit", "test_systems.py")
"""tuple: Name parts of the files the gate leaves to the census run and the end-of-version bug hunt."""

DEFAULT_LIMIT_S = 3400
STALL_S = 600
"""int: Seconds a file's pytest may show no output and use no processor (the whole tree of its processes) before the gate takes it to be stalled, dumps what each process is doing into the file's log and ends it (TEST.847)."""
POLL_S = 10.0
"""float: How often the gate looks at a running file."""
"""int: Seconds one file may take before the gate gives up on it."""


def _git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout


def _load(path, default):
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return default


def _save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=1, sort_keys=True)
        handle.write("\n")


def gate_files(base="origin/main"):
    """The test files a train's changes reach, as paths under `src/` (`tests/test_x.py`), sorted."""
    names = _git("diff", "--name-only", base, "HEAD").split()
    chosen = {"tests/" + os.path.basename(n) for n in names if n.startswith("src/tests/test_") and n.endswith(".py")}
    modules = [os.path.basename(n)[:-3] for n in names
               if n.startswith("src/planetgen/") and n.endswith(".py") and "/migrations/" not in n]
    patterns = []
    for module in modules:
        if module in BIG_MODULES:
            continue
        stem = re.escape(module)
        patterns.append(re.compile(rf"(from\s+planetgen[\w.]*\s+import\s+[^\n]*\b{stem}\b|planetgen\.[\w.]*\b{stem}\b|import\s+{stem}\b)"))
    tests_dir = os.path.join(SRC, "tests")
    for name in sorted(os.listdir(tests_dir)):
        if not (name.startswith("test_") and name.endswith(".py")):
            continue
        with open(os.path.join(tests_dir, name), encoding="utf-8", errors="ignore") as handle:
            text = handle.read()
        if any(pattern.search(text) for pattern in patterns):
            chosen.add("tests/" + name)
    guards = {path[len("src/"):] for path in pregate._lines(pregate.GUARD_FILE)}
    chosen.update(guards)
    chosen.update(path[len("src/"):] for path in pregate._lines(pregate.SET_FILE) + pregate._lines(pregate.TRAIN_SET_FILE))
    if any(n.startswith(("src/planetgen/generation/", "src/planetgen/physics/")) and n.endswith(".py") for n in names):
        chosen.update(f"tests/{name}.py" for name in SAMPLE_TESTS)
    chosen = {path for path in chosen if os.path.exists(os.path.join(SRC, path))}
    return sorted(path for path in chosen if path in guards or not any(part in path for part in SLOW_CENSUS))   # a guard is never left to the census (TEST.895)


def shards(files, count, durations=None):
    """`count` lists of files with about the same total time: the longest file goes onto the lightest list each time."""
    durations = _load(DURATIONS, {}) if durations is None else durations
    known = [v for v in durations.values() if v > 0]
    typical = statistics.median(known) if known else 60.0
    weight = {f: float(durations.get(f, typical)) for f in files}
    lists = [[] for _ in range(count)]
    totals = [0.0] * count
    for f in sorted(files, key=lambda x: -weight[x]):
        lightest = totals.index(min(totals))
        lists[lightest].append(f)
        totals[lightest] += weight[f]
    return [sorted(lst, key=lambda x: -weight[x]) for lst in lists], totals


def read_results(paths):
    """`{file: (status, seconds, detail)}` from any number of results files; a later line for a file replaces an earlier one."""
    found = {}
    for path in paths:
        try:
            lines = open(path, encoding="utf-8").read().splitlines()
        except OSError:
            continue
        for line in lines:
            match = re.match(r"^(PASS|FAIL) (\S+)(?: (\d+(?:\.\d+)?))?(?: (.*))?$", line)
            if match:
                found[match.group(2)] = (match.group(1), float(match.group(3) or 0.0), match.group(4) or "")
    return found


def _claim_path(claims, path):
    return os.path.join(claims, path.replace("/", "_") + ".claim")


def claim(claims, path, owner):
    """True when this lane now holds the claim on `path` (`mkdir` works for one lane only), False when another one holds it.
    A lane restarted under the same `--owner` name takes back its own claims, so a killed file runs again."""
    os.makedirs(claims, exist_ok=True)
    try:
        os.mkdir(_claim_path(claims, path))
    except FileExistsError:
        try:
            mine = open(os.path.join(_claim_path(claims, path), "owner"), encoding="utf-8").read().split()[0] == owner
        except (OSError, IndexError):
            mine = False
        return mine
    with open(os.path.join(_claim_path(claims, path), "owner"), "w", encoding="utf-8") as handle:
        handle.write(f"{owner} {time.time():.0f}\n")
    return True


def release_stale(claims, files, finished, older_than):
    """Removes the claims older than `older_than` seconds on files that have no result (a lane that died); returns those files."""
    freed = []
    for path in files:
        directory = _claim_path(claims, path)
        if path in finished or not os.path.isdir(directory):
            continue
        if time.time() - os.path.getmtime(directory) > older_than:
            for name in os.listdir(directory):
                os.remove(os.path.join(directory, name))
            os.rmdir(directory)
            freed.append(path)
    return freed


def status(files, claims, results):
    """`{"done": [...], "failed": [...], "running": [...], "waiting": [...]}` over `files`, from the results files and the claims."""
    found = read_results(results)
    out = {"done": [], "failed": [], "running": [], "waiting": []}
    for path in files:
        if path in found:
            out["done" if found[path][0] == "PASS" else "failed"].append(path)
        elif claims and os.path.isdir(_claim_path(claims, path)):
            out["running"].append(path)
        else:
            out["waiting"].append(path)
    return out


def _tree(pid):
    """`pid` and every descendant of it, and the members of its process group, from /proc (empty where /proc is not there)."""
    parents, groups = {}, {}
    try:
        names = os.listdir("/proc")
    except OSError:
        return [pid]
    for name in names:
        if not name.isdigit():
            continue
        try:
            with open(f"/proc/{name}/stat", "rb") as handle:
                text = handle.read().decode("utf-8", "replace")
            fields = text[text.rindex(")") + 2:].split()
            parents[int(name)], groups[int(name)] = int(fields[1]), int(fields[2])      # ppid, pgrp
        except (OSError, ValueError, IndexError):
            continue
    found = {pid}
    grew = True
    while grew:
        grew = False
        for child, parent in parents.items():
            if child not in found and (parent in found or groups.get(child) == pid):
                found.add(child)
                grew = True
    return sorted(found)


def _cpu_ticks(pids):
    """The processor time, in clock ticks, the processes in `pids` have used so far (user and system, themselves and their finished children)."""
    total = 0
    for pid in pids:
        try:
            with open(f"/proc/{pid}/stat", "rb") as handle:
                text = handle.read().decode("utf-8", "replace")
            fields = text[text.rindex(")") + 2:].split()
            total += sum(int(fields[index]) for index in (11, 12, 13, 14))               # utime, stime, cutime, cstime
        except (OSError, ValueError, IndexError):
            continue
    return total


def _dump(pids, handle):
    """Writes what each process in `pids` is doing to `handle`: its command line, the kernel's wait channel and, where py-spy is installed, its Python stacks."""
    import shutil
    spy = shutil.which("py-spy")
    for pid in pids:
        try:
            with open(f"/proc/{pid}/cmdline", "rb") as source:
                command = source.read().replace(b"\0", b" ").decode("utf-8", "replace")[:300]
            with open(f"/proc/{pid}/wchan", "rb") as source:
                wait = source.read().decode("utf-8", "replace")
        except OSError:
            continue
        handle.write(f"\n--- process {pid} (waiting in {wait or 'nothing'}): {command}\n")
        handle.flush()
        if spy and "python" in command:
            try:
                result = subprocess.run([spy, "dump", "--pid", str(pid)], capture_output=True, text=True, timeout=60, check=False)
                handle.write(result.stdout + result.stderr)
            except (OSError, subprocess.SubprocessError) as error:
                handle.write(f"(py-spy failed: {error})\n")
    handle.flush()


def _end(process, pids):
    """Ends the pytest of a file and everything it started: its group, and each descendant that left the group."""
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except OSError:
        pass
    for pid in pids:
        try:
            os.kill(pid, signal.SIGKILL)
        except OSError:
            pass
    process.wait()


def run_pytest(command, cwd, env, handle, limit, stall=STALL_S, poll=POLL_S):
    """
    Runs one file's pytest, writing its output to `handle`, and returns its exit code: 124 when it ran past `limit` seconds, 125 when it stalled.

    TEST.847: `subprocess.run(timeout=limit)` ended only the pytest controller after `limit` seconds, left its xdist workers running, and waited the whole
    `limit` on a run whose workers were gone or stuck (the controller sat idle for 50 minutes past the 1500 s test limit in two trains). The run is in a session
    of its own now, looked at every `poll` seconds: when `stall` seconds pass with no new output and no processor time used by any process of it, the stacks of
    every process (py-spy) are written to the log, so the next stall names what it waits on, and the whole tree is ended.
    """
    process = subprocess.Popen(command, cwd=cwd, env=env, stdout=handle, stderr=subprocess.STDOUT, start_new_session=True)
    started = time.monotonic()
    seen = (-1, -1)
    last_move = started
    while True:
        try:
            return process.wait(timeout=poll)
        except subprocess.TimeoutExpired:
            pass
        now = time.monotonic()
        pids = _tree(process.pid)
        if now - started >= limit:
            _dump(pids, handle)
            _end(process, pids)
            handle.write(f"\nthe gate gave up after {limit} s\n")
            return 124
        handle.flush()
        state = (os.fstat(handle.fileno()).st_size, _cpu_ticks(pids))
        if state != seen:
            seen, last_move = state, now
        elif now - last_move >= stall:
            handle.write("\nWhat each process of this run was doing when the gate stopped it:\n")
            _dump(pids, handle)
            _end(process, pids)
            handle.write(f"\nthe gate stopped this run: no output and no processor time in any of its {len(pids)} processes for {stall:.0f} s (TEST.847)\n")
            return 125


def needs_root(path, listed=None):
    """Whether a file's pytest runs as root when the gate itself does not (Boss, 12-28, TEST.966): the files of `scripts/data/needs_root.txt`, which test the deploy
    scripts as the user that runs them on a server. A hosted runner's user is not root, so the log folder check of `rootpaths.py` warned there. Never true for root itself."""
    if os.geteuid() == 0:
        return False
    if listed is None:
        try:
            with open(NEEDS_ROOT, encoding="utf-8") as handle:
                listed = {line.split()[0] for line in handle if line.strip() and not line.startswith("#")}
        except OSError:
            listed = set()
    return path in listed


def pytest_command(path, workers, limit, test_limit, as_root=False, env=None):
    """The command of one file's pytest. As root it runs under `sudo env NAME=value ...` with every variable of the job's environment `env` set again after sudo
    (sudo on a hosted runner dropped some: the datasets folder of the job was not found), is root for pytest's own temporary folder (`/tmp/pytest-of-<user>`, which the runner's own earlier runs own), and writes no bytecode, so the checkout keeps no file the runner cannot remove."""
    command = [sys.executable, "-m", "pytest", path, "-n", str(workers), "--dist", "worksteal", "--tb=short", "-rfE",
               "-o", f"timeout={min(limit, test_limit)}", "-p", "no:cacheprovider", "-q"]
    if not as_root:
        return command
    carried = [f"{name}={value}" for name, value in sorted((env or {}).items()) if name and "=" not in name and "\0" not in value]
    return ["sudo", "env"] + carried + ["USER=root", "LOGNAME=root", "PYTHONDONTWRITEBYTECODE=1"] + command


def run(files, results, shard=(1, 1), workers=3, limit=DEFAULT_LIMIT_S, logdir=None, say=print, claims=None, owner=None, slot=None, test_limit=1500):
    """Runs the files of `shard` (k, n) one at a time, appending a line per file to `results`; files already there are skipped.

    With `claims` (a folder every lane sees) the lane takes the next file nobody holds, longest first, until none is left."""
    durations = _load(DURATIONS, {})
    if claims:
        known = [v for v in durations.values() if v > 0]
        typical = statistics.median(known) if known else 60.0
        mine = sorted(files, key=lambda f: -float(durations.get(f, typical)))
    else:
        mine = shards(files, shard[1], durations)[0][shard[0] - 1] if shard[1] > 1 else list(files)
    owner = owner or f"{os.uname().nodename}:{os.getpid()}"
    logdir = logdir or os.path.join(os.path.dirname(os.path.abspath(results)), "gate-logs")
    os.makedirs(logdir, exist_ok=True)
    done = read_results([results])
    env = dict(os.environ, PYTHONPATH=SRC)
    if slot is not None:
        sys.path.insert(0, SRC)
        try:
            from tests import private_redis
        finally:
            sys.path.pop(0)
        if not 0 <= slot < private_redis.SLOTS:
            raise SystemExit(f"train_gate: --slot is a number from 0 to {private_redis.SLOTS - 1}")
        env[private_redis.SLOT_ENVIRONMENT] = str(slot)
        workers = min(workers, private_redis.SLOT_WIDTH)
    env.setdefault("PLANETGEN_DATA_DIR", "/tmp/claude/data_base")
    for index, path in enumerate(mine, 1):
        if path in done:
            continue
        if claims and not claim(claims, path, owner):
            continue
        say(f"[{index}/{len(mine)}] {path}")
        log = os.path.join(logdir, path.replace("/", "_") + ".log")
        started = time.monotonic()
        with open(log, "w", encoding="utf-8") as handle:
            code = run_pytest(pytest_command(path, workers, limit, test_limit, as_root=needs_root(path), env=env), SRC, env, handle, limit)
        seconds = time.monotonic() - started
        with open(log, encoding="utf-8", errors="replace") as handle:
            last = (handle.read().strip().splitlines() or [""])[-1][:100]
        line = f"PASS {path} {seconds:.0f}" if code in (0, 5) else f"FAIL {path} {seconds:.0f} rc={code} {last}"
        with open(results, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
        say(line)
    with open(results, "a", encoding="utf-8") as handle:
        handle.write("done claims\n" if claims else f"done {shard[0]}/{shard[1]}\n")


def reds(paths, record=False):
    """`(new, known, stale)`: failures the known-red list does not explain, failures it does, and its entries that passed."""
    results = read_results(paths)
    known = _load(KNOWN, {})
    failed = sorted(f for f, (status, _s, _d) in results.items() if status == "FAIL")
    new = [f for f in failed if f not in known]
    explained = [f for f in failed if f in known]
    stale = sorted(f for f in known if f in results and results[f][0] == "PASS")
    if record:
        for f in new:
            known[f] = results[f][2] or "red on a clean main"
        _save(KNOWN, known)
    return new, explained, stale


def refresh(paths, label="a full run on main"):
    """`(known, added, dropped)`: the known-red list as a run on a clean main leaves it, the files it adds and the files it takes off.

    A file that failed is listed with the run's last line; a listed file that passed is dropped; a listed file the run never reached
    stays (its shard was canceled or ran out of time). The list's other entries are kept word for word."""
    results = read_results(paths)
    known = _load(KNOWN, {})
    added, dropped = [], []
    for f, (status, _seconds, detail) in sorted(results.items()):
        if not f.startswith("tests/test_"):
            continue
        if status == "FAIL" and f not in known:
            known[f] = f"red on main in {label}" + (f": {detail}" if detail else "")
            added.append(f)
        elif status == "PASS" and f in known:
            del known[f]
            dropped.append(f)
    return known, added, dropped


def learn(paths, replace=False):
    """Keeps each file's seconds: the new time, or the mean of the old and new one, so one odd run does not move a shard.

    With `replace` each file's time becomes its longest passing time over every line of every results file, the old time
    dropped: a run without the database skips its database tests in seconds, so the longest pass is the run that did the work."""
    durations = _load(DURATIONS, {})
    if replace:
        longest = {}
        for path in paths:
            for line in open(path, encoding="utf-8", errors="ignore").read().splitlines():
                match = re.match(r"^PASS (\S+) (\d+(?:\.\d+)?)", line)
                if match and match.group(1).startswith("tests/test_"):
                    longest[match.group(1)] = max(longest.get(match.group(1), 0.0), float(match.group(2)))
        for f, seconds in longest.items():
            durations[f] = round(seconds, 1)
        _save(DURATIONS, durations)
        return len(durations)
    for f, (_status, seconds, _detail) in read_results(paths).items():
        if seconds > 0:
            old = durations.get(f)
            durations[f] = round(seconds if old is None else (old + seconds) / 2.0, 1)
    _save(DURATIONS, durations)
    return len(durations)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("files")
    p.add_argument("--base", default="origin/main")
    p.add_argument("--out")
    p = sub.add_parser("shard")
    p.add_argument("--files", required=True)
    p.add_argument("--of", type=int, required=True)
    p = sub.add_parser("run")
    p.add_argument("--files", required=True)
    p.add_argument("--results", required=True)
    p.add_argument("--shard", default="1/1")
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--limit", type=int, default=DEFAULT_LIMIT_S)
    p.add_argument("--test-limit", type=int, default=1500, help="the seconds one test may take (pytest-timeout); the full suite on hosted machines allows three times the lane machines' 1500")
    p.add_argument("--claims", help="a folder every lane sees: the lanes share the files by claiming them, longest first")
    p.add_argument("--owner", help="the name written in a claim (default: this machine and process)")
    p.add_argument("--slot", type=int, default=None, metavar="N", help="TEST.724: the Redis slot (0 to 4) this gate runs on, so another gate can run beside it")
    p = sub.add_parser("status")
    p.add_argument("--files", required=True)
    p.add_argument("--claims", required=True)
    p.add_argument("--results", nargs="*", default=[])
    p.add_argument("--release-older", type=int, metavar="SECONDS", help="release the claims this old on files with no result")
    p = sub.add_parser("reds")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--record", action="store_true", help="add the new reds to the known list (a run from a clean main)")
    p = sub.add_parser("refresh")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--write", action="store_true", help="write the new list (without it the change is only printed)")
    p.add_argument("--label", default="a full run on main", help="how the run is named in the reason of each new entry")
    p = sub.add_parser("learn")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--replace", action="store_true", help="set each file's time to its longest pass in these results")
    p = sub.add_parser("known")
    p.add_argument("--add", nargs=2, metavar=("FILE", "WHY"))
    p.add_argument("--remove", metavar="FILE")
    args = parser.parse_args(argv)

    if args.command == "files":
        files = gate_files(args.base)
        text = "\n".join(files) + "\n"
        if args.out:
            with open(args.out, "w", encoding="utf-8") as handle:
                handle.write(text)
        else:
            sys.stdout.write(text)
        print(f"{len(files)} files", file=sys.stderr)
    elif args.command == "shard":
        files = open(args.files, encoding="utf-8").read().split()
        lists, totals = shards(files, args.of)
        for index, (lst, total) in enumerate(zip(lists, totals), 1):
            print(f"# shard {index}/{args.of}: {len(lst)} files, about {total / 60:.0f} min")
            print("\n".join(lst))
    elif args.command == "run":
        files = open(args.files, encoding="utf-8").read().split()
        k, n = (int(x) for x in args.shard.split("/"))
        run(files, args.results, (k, n), args.workers, args.limit, claims=args.claims, owner=args.owner, slot=args.slot, test_limit=args.test_limit)
    elif args.command == "status":
        files = open(args.files, encoding="utf-8").read().split()
        if args.release_older:
            finished = set(read_results(args.results))
            for f in release_stale(args.claims, files, finished, args.release_older):
                print(f"released {f}")
        found = status(files, args.claims, args.results)
        print(f"{len(files)} files: {len(found['done'])} passed, {len(found['failed'])} failed, "
              f"{len(found['running'])} running, {len(found['waiting'])} waiting")
        for key in ("failed", "running"):
            for f in found[key]:
                print(f"  {key}: {f}")
    elif args.command == "reds":
        new, explained, stale = reds(args.results, args.record)
        print(f"new reds: {len(new)}")
        for f in new:
            print("  " + f)
        print(f"known reds that failed again: {len(explained)}")
        if stale:
            print("known reds that passed (take them off the list): " + ", ".join(stale))
        return 1 if new else 0
    elif args.command == "refresh":
        known, added, dropped = refresh(args.results, args.label)
        print(f"added to the known reds: {len(added)}")
        for f in added:
            print("  " + f)
        print(f"taken off (passed on main): {len(dropped)}")
        for f in dropped:
            print("  " + f)
        print(f"{len(known)} known reds" + ("" if args.write else " (not written; add --write)"))
        if args.write:
            _save(KNOWN, known)
    elif args.command == "learn":
        print(f"{learn(args.results, args.replace)} durations kept")
    elif args.command == "known":
        known = _load(KNOWN, {})
        if args.add:
            known[args.add[0]] = args.add[1]
        if args.remove:
            known.pop(args.remove, None)
        _save(KNOWN, known)
        for f, why in sorted(known.items()):
            print(f"{f}: {why}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
