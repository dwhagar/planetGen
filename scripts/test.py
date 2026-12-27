#!/usr/bin/env python3
"""
Picks and runs a slice of the test suite (TEST.139, docs/design/operations/test-suite-rebuild.md).

    scripts/test.py quick                 not database, browser or heavy tests (the fast loop)
    scripts/test.py area web db           the tests of those areas (src/tests/areas.py)
    scripts/test.py browser               the headless-browser tests alone
    scripts/test.py changed [--base REF]  only the tests the changes since REF can affect (a fast loop, not a gate)
    scripts/test.py failed [--base REF]   after a fix: the tests that failed in the last run, and the tests the changes since REF can
                                          affect, within `--limit` minutes of wall clock on the workers asked for (default 20); the
                                          rest is left to the end-of-version run
    scripts/test.py budget                the big-galaxy query budget (opt-in, builds 2,000,000 systems once; not a gate)
    scripts/test.py env                   only the check below, and the repairs it makes; runs no test
    scripts/test.py full                  everything: the end-of-version run (TEST.261, SEC.33, GEN.301), not the gate of an
                                          ordinary merge (that is `changed`, with `--resume` after an interruption); it
                                          also refreshes the map `changed` reads
    scripts/test.py full --check          ... and lists failing tests `changed` would not have selected
    scripts/test.py full -- -x -k login   anything after `--` goes to pytest as it is
    scripts/test.py <command> --console   a line per test as it finishes and every failure's full report at once, on this terminal (a run in a VM)
    scripts/test.py <command> --global-docs  also the freshness tests of the generated global documents (TODO's and the stamp's)
    scripts/test.py <command> --slot N    TEST.724: run on slot N (0 to 4) of the machine's Redis, so up to five runs share one machine without meeting:
                                          the run takes only that slot's three Redis databases, has at most three workers and ends only its own
                                          stray workers (PLANETGEN_TEST_REDIS_URL must name database 0)
    scripts/test.py <command> --resume    continue an earlier run: skip the tests that passed in it (same build) or in
                                          an earlier run whose environment is the same and whose files that test
                                          used have not changed since (TEST.208)

Every command except `quick`, `browser` and `budget` (`changed` and `full` included) runs in three phases (TEST.126, TEST.344;
`area` has the browser phase only when `web` is one of its areas):
the tests that need no browser and no real queue worker on every core, then the `real_queue` tests (they start real
worker processes and read the shared queues by name, so two at once kill each other's workers) on one worker, then the
browser tests on `--browser-workers` workers (default 2). Software WebGL needs the CPU the other workers would have,
and running both at once is what timed the browser tests out.

The two parallel phases are also capped by what the machine has free when the phase starts (`cap_workers`): at most one
worker per `--worker-mb` MB of available memory (browser workers: `--browser-worker-mb`) and, for the first phase, no
more than the cores the current load leaves idle, never fewer than one. A lane machine that is also running other
lanes' gates then gets fewer workers instead of timeouts and OOM kills; the phase line says when it capped. `--no-worker-cap` turns the cap off.

Containers (TEST.376): before every run, `src/tests/lane_services.py` loads the `PLANETGEN_TEST_*` variables from
/etc/profile.d/planetgen-test.sh when they are missing, starts MySQL and Redis when they do not answer, purges the
MySQL binlogs when the disk is nearly full, checks `argon2-cffi` and (for the browser tests) `playwright` (the release whose Chromium the machine has) and fetches the
white-dwarf data a fresh machine lacks;
what it cannot repair stops the run before it starts (exit 2, `--no-preflight` skips the check). While a phase runs a
watchdog asks MySQL and Redis every 15 seconds; one that is gone is restarted at once, the phase's pytest is stopped and
started again without the tests that already passed (the progress log, as `--resume` does), up to 5 times a phase, so a
container kill costs the tests that were in flight and not the run. The closing line says how many times it happened.

Failures: every failing test's full report (traceback, worker, machine load) is kept in `.test-failures.jsonl`,
and when the run ends the failed tests are run again alone, on one worker, each with the verdict "passes alone"
(it only failed under load or beside other tests) or "fails alone" (a real failure). `--no-rerun` skips that.

Resuming (TEST.148, TEST.208): every run keeps `.test-progress/<build id>.jsonl`, a line per finished test and, for
a test that passed, the files it used. After a run was killed or stopped, the same command with `--resume` skips the
tests that passed in the same build, and the tests that passed in an earlier run (any command) of the same
environment (packages, Python, MySQL and Redis versions, PLANETGEN_* variables, day) when none of the files that
changed since is one the test used (the rules of `changed`), so a merge of main after a canceled gate reruns only
what it touched. A different environment reuses nothing and every test runs. It says RESUMING first and RESUMED on
its last line, with how many tests were reused and from which runs. Never automatic, and not part of the merge gate.

The first line printed is the start time and how long this command took last
time on this checkout; the last line is `PASS` or `FAIL` with the duration and the counts, or `INTERRUPTED` when the
run was stopped (Ctrl-C, or a stop from outside) -- a run whose output ends with none of the three was killed
without a chance to say so. The duration is stored in `.test-runs.json` (not tracked by git) for the next run.
(The checks before the run can print lines ahead of the first one, a line about the stray queue workers the run
ended can follow an `INTERRUPTED` or a `FAIL` for lost services, a resumed run stores no duration, and a failing
run does not replace the time of a passing one.)

Exit status: 0 when every phase passed (pytest's 5, nothing collected, counts as a pass), else the code of the first
phase that failed (124 for one stopped as hung); 2 when the arguments are wrong, the preflight fails or a resume
cannot be made, 3 when the services were lost, 130 when the run was stopped.

Needs the same setup as plain pytest (docs/reference/testing.md): the `test` extra, a
MySQL or MariaDB server and Redis through the PLANETGEN_TEST_* variables.
"""

import argparse
import contextlib
import datetime
import json
import os
import re
import signal
import subprocess
import sys
import threading
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
"""str: The checkout whose tests this runs (the folder above `scripts/`)."""
RUNS_FILE = os.path.join(ROOT, ".test-runs.json")
"""str: How long each command's last run took, for the first line of the next (not tracked by git)."""
FAILURES_FILE = os.environ.get("PLANETGEN_TEST_FAILURES_FILE") or os.path.join(ROOT, ".test-failures.jsonl")
"""str: The failure log the test plugin writes, one full report a line; every run starts it empty."""
FAILED_NODEIDS_FILE = os.path.join(ROOT, ".test-progress", "failed-nodeids.txt")
"""str: The node ids the last run's failure log held, written by `failed` before its own run clears the log (TEST.722)."""
PROGRESS_DIR = os.path.join(ROOT, ".test-progress")
"""str: The folder of the progress logs (`<build id>.jsonl`, a line per finished test) and their skip lists."""
KEEP_PROGRESS_SECONDS = 24 * 3600
"""int: The age past which a new run removes a progress log or a skip list: a day."""
AREAS = ("web", "api", "db", "generation", "physics", "names", "ops", "other")
"""tuple: The areas `area` takes, each the marker `area_<name>` (`src/tests/areas.py`)."""


WORKER_MB = 1000
"""int: What one non-browser test worker may need (MB): its Python process, its share of the MySQL server and its
database. An estimate (a test process peaked at 260 to 460 MB), tunable with `--worker-mb`."""

BROWSER_WORKER_MB = 2500
"""int: What one browser test worker may need (MB): its Python process plus Chromium with software WebGL. An estimate,
tunable with `--browser-worker-mb`."""


def available_memory_mb():
    """The memory the kernel says is available (MB), or None where /proc/meminfo is not readable."""
    try:
        with open("/proc/meminfo") as meminfo:
            for line in meminfo:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) // 1024
    except (OSError, ValueError):
        pass
    return None


def cap_workers(requested, available_mb, load, cores, worker_mb):
    """
    The worker count for a phase: `requested`, but no more than the memory available allows (`worker_mb` each) and no
    more than the cores the 1-minute `load` leaves idle, and never fewer than one. A reading that is `None` limits
    nothing.

    Returns:
        tuple: `(workers, why)`: the count and a short reason it was cut, or `""` when it was not.
    """
    requested = max(requested, 1)
    limits = []
    if available_mb is not None:
        limits.append((max(available_mb // worker_mb, 1), f"{available_mb} MB free at {worker_mb} MB a worker"))
    if load is not None and cores:
        limits.append((max(cores - round(load), 1), f"load {load:.1f} on {cores} cores"))
    workers, why = min(limits, key=lambda limit: limit[0], default=(requested, ""))
    return (workers, why) if workers < requested else (requested, "")


@contextlib.contextmanager
def host_gate(label, workers, per_worker_mb):
    """
    PERF.254: the phase's claim on the host's memory and load gate (`planetgen.queue.memorygate`), the one every job of the work queue takes:
    `workers` test workers at `per_worker_mb` each, one core each, so a gate or a test run starts when the host has room beside a generation run
    or a warm-up and not on top of it, and a run that starts meanwhile counts it. The wait is bounded by the gate. Without a Redis server or the
    library the phase runs as it always did.
    """
    try:
        from planetgen.queue import memorygate, redisqueue
        conn = redisqueue.connect()
        conn.ping()
    except Exception as exc:  # noqa: BLE001 -- no gate to take: the phase runs on the worker cap alone
        print(f"scripts/test.py: no memory gate ({type(exc).__name__}); the {label} phase runs on the worker cap alone", flush=True)
        yield
        return
    claim = memorygate.Claim(f"test-gate:{label}", float(workers * per_worker_mb), float(workers), memorygate.LANE_OTHER)

    def waiting(decision, waited):
        if int(waited) % 60 < memorygate.POLL_SECONDS:
            print(f"scripts/test.py: the {label} phase waits at the memory gate: {decision.reason}", flush=True)

    with memorygate.hold(conn, claim, on_wait=waiting):
        yield


def build_phases(command, areas, workers, browser_workers):
    """The pytest runs for a command: a list of (label, marker expression, worker count)."""
    if command == "quick":
        return [("quick", "not db and not browser and not heavy", workers)]
    if command == "browser":
        return [("browser", "browser", browser_workers)]
    if command == "budget":
        return [("budget", "budget", 1)]
    selected = ""
    if command == "area":
        selected = " or ".join("area_" + area for area in areas)
    parts = []
    if selected:
        parts = [("non-browser", f"({selected}) and not browser and not real_queue", workers),
                 ("real-queue", f"({selected}) and real_queue and not browser", 1)]
        if "web" in areas:  # the browser tests are all `test_web_*` files
            parts.append(("browser", f"({selected}) and browser", browser_workers))
    else:
        parts = [("non-browser", "not browser and not real_queue", workers), ("real-queue", "real_queue and not browser", 1),
                 ("browser", "browser", browser_workers)]
    return parts


DEFAULT_LIMIT_MINUTES = 20
"""int: How long, in minutes of wall clock, `failed` lets the tests it adds to the failed ones run (TEST.722): the map gets that
many minutes of test time for each worker asked for."""


def write_failed_nodeids(path=FAILED_NODEIDS_FILE, failures=FAILURES_FILE):
    """Saves the node ids of the last run's failure log for `failed`, and returns how many (0 and no file yet: none was ever recorded)."""
    found = list(failed_tests(failures))
    if not found and not os.path.exists(path):
        return 0        # no failure was ever recorded here: nothing to rerun and nothing to compare with
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:     # a clean last run empties the list, so an old failure is not rerun for ever
        f.write("".join(nodeid + "\n" for nodeid in found))
    return len(found)


def depmap_options(command, base, check, limit_seconds=0):
    """The dependency-map options for a command: `changed` selects, `full` refreshes the map (and, with `--check`,
    lists the failures `changed` would have missed). Others leave the map alone. `failed` selects too, adding the failures of
    the last run (`FAILED_NODEIDS_FILE`) and holding the rest to `limit_seconds` of test time."""
    if command == "changed":
        return ["--changed", base]
    if command == "failed":
        return ["--changed", base, "--also-run", FAILED_NODEIDS_FILE, "--time-limit", str(limit_seconds)]
    if command == "full":
        return ["--record-deps"] + (["--deps-check", base] if check else [])
    return []


MAX_WORKER_RESTARTS = 1000
"""int: How many crashed xdist workers a phase replaces (TEST.694). xdist's own limit is four times the workers, after which it stops replacing and the
rest of the run is left to the workers that survived: in the bug hunt 12 workers were killed by the memory killer and two ran the tail alone for hours."""


def pytest_command(marker, workers, extra):
    """
    The pytest command of one phase: the marker expression, no cache, work stealing, and with more than one worker xdist's `-n`
    and `MAX_WORKER_RESTARTS`; `extra` goes last.
    """
    command = [sys.executable, "-m", "pytest", "-m", marker, "-p", "no:cacheprovider", "--dist", "worksteal"]
    if workers and workers > 1:
        command += ["-n", str(workers), "--max-worker-restart", str(MAX_WORKER_RESTARTS)]
    return command + list(extra)


SUMMARY_COUNT = re.compile(r"(\d+) (passed|failed|errors?|skipped|xfailed|xpassed|deselected)")
"""re.Pattern: One count of a pytest summary line, such as `15419 passed`."""


def summary_counts(line):
    """{word: count} from a pytest summary line such as `=== 3 failed, 15419 passed, 22 skipped in 1081.44s ===`,
    or {} when the line is not one."""
    if not (line.startswith("=") and re.search(r" in [\d.]+s", line)):
        return {}
    counts = {}
    for number, word in SUMMARY_COUNT.findall(line):
        counts["errors" if word.startswith("error") else word] = int(number)
    return counts


IDLE_LIMIT_S = 7200.0
"""float: Seconds a phase may print nothing before it is called hung (TEST.621). A test is held to its own limit by
`tests/hang_guard.py` (900 s and a grace of 120 s by default, and the run goes on), so a phase that is quiet for two hours is
waiting on something no test limit reaches. `PLANETGEN_TEST_IDLE_LIMIT_S` changes it; 0 turns it off."""

HUNG_EXIT_CODE = 124
"""int: The exit code of a phase stopped for printing nothing for `IDLE_LIMIT_S` (the code `timeout` uses)."""


def idle_limit():
    """`IDLE_LIMIT_S`, or `PLANETGEN_TEST_IDLE_LIMIT_S` when that is set to a number (0 turns the watch off)."""
    try:
        return float(os.environ.get("PLANETGEN_TEST_IDLE_LIMIT_S", IDLE_LIMIT_S))
    except ValueError:
        return IDLE_LIMIT_S


class IdleWatch:
    """Stops `child` when `touch()` has not been called for `limit_s` seconds: says so on stdout, ends the child (its xdist
    workers go with it), and sets `hung`."""

    def __init__(self, child, limit_s, poll_s=5.0):
        self.child = child
        self.limit_s = limit_s
        self.poll_s = poll_s
        self.last = time.monotonic()
        """float: When the phase last printed a line (`touch`), on the monotonic clock."""
        self.hung = False
        """bool: Set when the watch stopped the child for being quiet too long."""
        self._done = threading.Event()
        self._thread = threading.Thread(target=self._run, daemon=True)

    def start(self):
        """Starts watching, unless the limit is 0 or less (off)."""
        if self.limit_s > 0:
            self._thread.start()

    def touch(self):
        """Notes that the phase printed a line."""
        self.last = time.monotonic()

    def stop(self):
        """Ends the watch."""
        self._done.set()

    def _run(self):
        """
        The watch: every `poll_s` seconds (or the limit, when that is shorter) it checks how long the phase has been quiet; past the
        limit it says so, ends the child (killing it when it has not ended 30 seconds later) and returns.
        """
        while not self._done.wait(min(self.poll_s, self.limit_s)):
            quiet = time.monotonic() - self.last
            if quiet < self.limit_s:
                continue
            self.hung = True
            sys.stdout.write(f"\nHUNG RUN: pytest printed nothing for {minutes(quiet)}, past the {minutes(self.limit_s)} a phase may be "
                             f"quiet (TEST.621). Stopping it; the tests that did not finish are the ones the progress log has no line "
                             f"for, and a test past its own limit is named by a 'HUNG TEST' line above.\n")
            sys.stdout.flush()
            self.child.terminate()
            try:
                self.child.wait(timeout=30)
            except subprocess.TimeoutExpired:
                self.child.kill()
            return


TEST_LINE = re.compile(r"::\S.*\b(PASSED|FAILED|SKIPPED|ERROR|XFAIL|XPASS)\b|\b(PASSED|FAILED|SKIPPED|ERROR|XFAIL|XPASS)\b \S+::")
"""re.Pattern: A `pytest -v` line that reports one finished test (`[gw3] [ 50%] PASSED path::test`, or `path::test PASSED [ 50%]` without xdist)."""
ITEMS_LINE = re.compile(r"(?:\d+ workers? \[(\d+) items?\]|collected (\d+) items?)")
"""re.Pattern: The line where pytest says how many tests the phase holds (xdist's `2 workers [120 items]`, or `collected 120 items`)."""
CONSOLE_LINE_SECONDS = 30
"""int: `--console` without a terminal leaves a progress line at most this often (the log cadence, OPS.99) and only after ten more percentage points."""


class Tee:
    """`--log FILE`: stands in for `sys.stdout`. Every line goes to the terminal and, as plain text, to the log file; while the live bars are drawn
    the terminal copy is printed above them (rich's `Console.out`), so the bars stay at the foot and the log never holds a bar's control codes."""

    def __init__(self, real, log):
        self.real, self.log = real, log

    def write(self, text):
        self.log.write(text)
        bars = CONSOLE.bars if CONSOLE else None
        if bars:
            bars.console.out(text, end="", highlight=False)
        else:
            self.real.write(text)
        return len(text)

    def flush(self):
        self.log.flush()
        self.real.flush()

    def isatty(self):
        return self.real.isatty()

    def fileno(self):
        return self.real.fileno()


class ConsoleProgress:
    """
    The `--console` progress, by the system's progress rules (docs/design/operations/work-queue-audit.md; `cli/warm_progress.py` states them, OPS.88/OPS.99): real counts
    (tests done of tests in the phase, and phases done of phases), the time elapsed and the time left in the standard HMS form, never a bare decimal.
    With a terminal attached `rich` draws two live bars (the phases, and the tests of the phase in progress) and the test lines scroll above them. Without one (a pipe,
    a log file, `tee`) a line is written when 30 seconds and ten percentage points have both passed since the last, and one closing line for the phase.
    """

    def __init__(self, phases):
        self.phases = phases          # how many phases this run has
        self.phase_index = 0
        self.label = ""
        self.total = 0
        self.done = 0
        self.failed = 0
        self.started = time.time()
        self.phase_started = self.started
        self.last_line = (0.0, 0)     # (time, percent) of the last progress line
        self.bars = None
        self.phase_task = self.all_task = None
        try:
            if sys.stdout.isatty():
                from rich.progress import BarColumn, MofNCompleteColumn, Progress, TextColumn, TimeElapsedColumn, TimeRemainingColumn
                from rich.console import Console
                real = getattr(sys.stdout, "real", sys.stdout)
                self.bars = Progress(TextColumn("{task.description}"), BarColumn(), MofNCompleteColumn(), TimeElapsedColumn(), TextColumn("left"),
                                     TimeRemainingColumn(), console=Console(file=real), redirect_stdout=False)
                self.bars.start()
                self.all_task = self.bars.add_task("phases", total=max(1, phases))
        except Exception:             # no rich on this machine: the lines still say everything
            self.bars = None

    def begin(self, label, index):
        """A phase starts: its position among the phases."""
        self.finish_phase()
        self.label, self.phase_index = label, index
        self.total = self.done = self.failed = 0
        self.phase_started = time.time()
        self.last_line = (self.phase_started, 0)
        if self.bars:
            if self.phase_task is not None:
                self.bars.remove_task(self.phase_task)
            self.phase_task = self.bars.add_task(f"{label} tests", total=None)

    def feed(self, line):
        """One output line of pytest: the phase's size, or a finished test."""
        found = ITEMS_LINE.search(line)
        if found and not self.total:
            self.total = int(found.group(1) or found.group(2))
            if self.bars:
                self.bars.update(self.phase_task, total=self.total)
            return
        if not TEST_LINE.search(line):
            return
        self.done += 1
        if " FAILED" in line or " ERROR" in line:
            self.failed += 1
        if self.bars:
            self.bars.update(self.phase_task, completed=self.done)
            return
        percent = int(100 * self.done / self.total) if self.total else 0
        now = time.time()
        if now - self.last_line[0] >= CONSOLE_LINE_SECONDS and percent - self.last_line[1] >= 10:
            self.last_line = (now, percent)
            print(self.line(), flush=True)

    def line(self):
        """`non-browser 16% (2,310 of 14,400 tests, 3 failed), 1m 56s elapsed, about 10m 12s left (phase 1 of 3)`."""
        elapsed = time.time() - self.phase_started
        share = min(1.0, self.done / self.total) if self.total else 0
        left = f", about {minutes(elapsed * (1 - share) / share)} left" if share >= 0.02 else ""
        failed = f", {self.failed} failed" if self.failed else ""
        return (f"--- progress: {self.label} {int(100 * share)}% ({self.done:,} of {self.total:,} tests{failed}), {minutes(elapsed)} elapsed{left} "
                f"(phase {self.phase_index} of {self.phases}, run so far {minutes(time.time() - self.started)})")

    def finish_phase(self):
        """The closing line of a phase without a terminal, and the phases bar one step on."""
        if self.label and self.done:
            if self.bars:
                self.bars.update(self.all_task, completed=self.phase_index)
            else:
                print(self.line().replace("--- progress:", "--- phase done:"), flush=True)

    def stop(self):
        self.finish_phase()
        self.label = ""
        if self.bars:
            self.bars.stop()


CONSOLE = None
"""ConsoleProgress: the `--console` progress of this run, or None."""


def run_phase(command, environment, on_child=None):
    """Runs one pytest command, passing its output through line by line. Returns (exit code, counts from its
    summary line). If this process is interrupted the child is stopped first and the interrupt goes on. A phase that
    prints nothing for `idle_limit()` seconds is stopped and returns `HUNG_EXIT_CODE` (TEST.621)."""
    counts = {}
    child = subprocess.Popen(command, cwd=ROOT, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, errors="replace", bufsize=1)
    if on_child:
        on_child(child)
    watch = IdleWatch(child, idle_limit())
    watch.start()
    try:
        for line in child.stdout:
            watch.touch()
            sys.stdout.write(line)
            sys.stdout.flush()
            if CONSOLE:
                CONSOLE.feed(line)
            counts = summary_counts(line.strip()) or counts
        code = child.wait()
        return (HUNG_EXIT_CODE if watch.hung else code), counts
    except BaseException:
        child.terminate()
        try:
            child.wait(timeout=30)
        except subprocess.TimeoutExpired:
            child.kill()
        raise
    finally:
        watch.stop()


def describe_counts(counts):
    """The counts as words, in pytest's order (`5 passed, 1 failed`), or `no tests ran`."""
    order = ("passed", "failed", "errors", "skipped", "xfailed", "xpassed", "deselected")
    return ", ".join(f"{counts[word]} {word}" for word in order if counts.get(word)) or "no tests ran"


def _services():
    """`src/tests/lane_services.py` (the preflight and the services watchdog), imported from this checkout."""
    sys.path.insert(0, os.path.join(ROOT, "src"))
    try:
        from tests import lane_services
    finally:
        sys.path.pop(0)
    return lane_services


NO_REAP_ENVIRONMENT = "PLANETGEN_TEST_RUNNER_NO_REAP"
"""str: When set, `reap_strays` ends nothing. The test session's conftest sets it for every test (TEST.948): a test that calls `main()` runs
the runner inside a pytest worker, and the sweep of Redis databases 1 to 15 (no `--slot`) ended the queue workers of the tests running on
the neighboring workers ("HostError: the template ended before it answered")."""


def reap_strays(databases=None):
    """
    TEST.393: ends the queue workers the run left behind (tests start real ones in sessions of their own, and a test that
    was stopped never tells them to stop; each keeps about 300 MB until it is idle) and returns the sentence that says
    how many and how old, or "" when there were none. `databases`: only the workers on those Redis databases (a `--slot` run's own,
    TEST.724), so a run never ends another run's workers on the same machine.
    """
    if os.environ.get(NO_REAP_ENVIRONMENT):
        return ""
    try:
        sys.path.insert(0, os.path.join(ROOT, "src"))
        try:
            from tests import stray_workers
        finally:
            sys.path.pop(0)
        found = stray_workers.reap_all(databases)
    except Exception as exc:  # noqa: BLE001 -- the report must never fail a run
        return f"no stray worker check ({exc})"
    if not found:
        return ""
    oldest = max(worker["seconds"] for worker in found)
    return (f"{len(found)} queue worker process(es) a test started and did not stop (the oldest had run "
            f"{minutes(oldest)}); a test that starts real workers has to stop them")


MAX_RESTARTS = 5
"""int: How many times one phase is started again after a service was restarted under it."""


class ServicesLost(RuntimeError):
    """A service could not be brought back, or kept dying; the run stops with the reason."""


def passed_nodeids(progress_path):
    """The ids of the tests the progress log records as passed (so far)."""
    return {nodeid for nodeid, line in _progress_modules()[1].read(progress_path)[1].items()
            if line.get("outcome") == "passed"}


def skipping(extra, passed, path):
    """`extra` (pytest options) with `--skip-passed` naming a list of the tests it already named plus `passed`, written
    to `path`."""
    extra = list(extra)
    names = set(passed)
    if "--skip-passed" in extra:
        at = extra.index("--skip-passed")
        try:
            with open(extra[at + 1], encoding="utf-8") as earlier:
                names |= set(json.load(earlier))
        except (OSError, ValueError, IndexError):
            pass
        del extra[at:at + 2]
    with open(path, "w", encoding="utf-8") as skip:
        json.dump(sorted(names), skip)
    return extra + ["--skip-passed", path]


def run_watched(label, marker, workers, extra, environment, progress_path, say=print):
    """
    Runs one phase under the services watchdog. A MySQL or Redis that went away is restarted by the watchdog, which
    stops the phase; it is then started again without the tests that passed so far, at most `MAX_RESTARTS` times.

    Returns:
        tuple: `(exit code, counts, restarts)`, the counts adding the tests that passed in the stopped attempts.

    Raises:
        ServicesLost: A service could not be restarted, or the phase kept being cut short.
    """
    services = _services()
    totals, restarts = {}, []
    while True:
        child = []
        watchdog = services.Watchdog(environment, on_trip=lambda found, started=child: started and started[0].terminate())
        before = len(passed_nodeids(progress_path))
        watchdog.start()
        try:
            code, counts = run_phase(pytest_command(marker, workers, extra), environment, on_child=child.append)
        finally:
            watchdog.stop()
        if not watchdog.tripped.is_set() or counts:     # a phase that printed its summary was over before the stop
            restarts += watchdog.events
            for word, number in counts.items():
                totals[word] = totals.get(word, 0) + number
            return code, totals, restarts
        restarts += watchdog.events
        done = len(passed_nodeids(progress_path)) - before
        totals["passed"] = totals.get("passed", 0) + done
        if watchdog.failed:
            raise ServicesLost(f"{watchdog.what}; the {label} phase cannot go on")
        if len(restarts) > MAX_RESTARTS:
            raise ServicesLost(f"the services were restarted {len(restarts)} times in the {label} phase "
                               f"({'; '.join(restarts)}); something keeps killing them")
        say(f"--- {label}: {watchdog.what}; the phase is stopped and started again without the {done} tests that "
            f"passed in it (restart {len(restarts)} of at most {MAX_RESTARTS})")
        extra = skipping(extra, passed_nodeids(progress_path), progress_path + ".restart.skip")


def _progress_modules():
    """The test modules the progress log needs (`buildid`, `progress_log`, `redis_cleanup`, `reuse`), imported from this checkout."""
    sys.path.insert(0, os.path.join(ROOT, "src"))
    try:
        from tests import buildid, progress_log, redis_cleanup, reuse
    finally:
        sys.path.pop(0)
    return buildid, progress_log, redis_cleanup, reuse


def check_without_changes(base):
    """The refusal for `full --check` when nothing differs from `base`, else "". The check lists the failures the
    changed-only selection would have missed, so with no changes it would list every failure (TEST.294: a check on a
    checkout that is already main compares main with itself)."""
    sys.path.insert(0, os.path.join(ROOT, "src"))
    try:
        from tests import depmap
    finally:
        sys.path.pop(0)
    changed = depmap.changed_files(base)
    if changed is None or changed:
        return ""
    return ("no file differs from " + (base or "where this branch left origin/main") + ", so every failure would "
            "read as one the selection misses. Pass --base <the commit before the change>, e.g. the parent of the "
            "merge you are checking.")


def clear_test_redis():
    """Removes what earlier runs left on the test Redis (TEST.152, src/tests/redis_cleanup.py); the sentence to print, or ""."""
    return _progress_modules()[2].clean()[1]


def explain_no_resume(buildid, progress_log, directory, command_key, parts):
    """Why there is nothing to resume from: that no earlier run of `command_key` left a log, or the newest one and the
    parts of the build that differ from it."""
    newest = None
    for name in os.listdir(directory):
        if not name.endswith(".jsonl"):
            continue
        path = os.path.join(directory, name)
        header, _ = progress_log.read(path)
        if header.get("command") == command_key and (newest is None or os.path.getmtime(path) > newest[0]):
            newest = (os.path.getmtime(path), header)
    if newest is None:
        return f"no earlier run of `{command_key}` has left a progress log in {os.path.relpath(directory, ROOT)}"
    header = newest[1]
    changed = buildid.differences(header.get("parts", {}), parts)
    return (f"the last `{command_key}` run (build {header.get('build')}, started {header.get('started')}) was another "
            f"build: {', '.join(changed) or 'no part differs, but it recorded no passed test'} changed since")


class Progress:
    """The progress log of one run (TEST.150) and, when `resume` is asked for, what earlier runs had passed that this
    one may skip (TEST.151, TEST.208). `problem` says why a resume cannot be made; `reused` lists, per earlier run,
    `(build id, start time, tests)`; `note` says what kept tests from being reused."""

    def __init__(self, identifier, path, parts, skip_file=None, passed=0, earlier_started="", problem=None,
                 reused=(), note=""):
        self.identifier, self.path, self.parts = identifier, path, parts
        self.skip_file, self.passed, self.earlier_started, self.problem = skip_file, passed, earlier_started, problem
        self.reused, self.note = list(reused), note


def resume_sources(progress):
    """Where a resumed run's skipped tests passed: `N in the run started T`, and for another build, which one."""
    return "; ".join(f"{count} in the run started {when}" + ("" if build == progress.identifier else f" of build {build}")
                     for build, when, count in progress.reused)


def _write_lines(path, lines, mode="a"):
    """Writes each of `lines` to `path` as one JSON line, appending unless `mode` says otherwise."""
    with open(path, mode, encoding="utf-8") as f:
        for line in lines:
            f.write(json.dumps(line) + "\n")


def start_progress_log(command_key, extra, base, directory=None, now=None, resume=False):
    """Starts the progress log of this run: works out the build id, removes logs older than a day, and writes
    the header of the log of that id (emptying one an earlier run of the same build left, unless `resume`).
    `src/tests/progress_log.py` appends a line for every test that finishes.

    With `resume`, the node ids to leave out are written to a skip list for pytest (`--skip-passed`): the tests that
    passed in the log of the same build, and the tests that passed in an earlier run of the same environment whose
    files they used have not changed since (`src/tests/reuse.py`, TEST.208). Those are carried into this run's log, so
    a second resume counts them too. When no earlier run of this command left a log, the result's `problem` says so
    and nothing is written; when there are logs but nothing can be reused, the run goes on with every test and `note`
    says what kept them out."""
    buildid, progress_log, _, reuse = _progress_modules()
    directory = directory or PROGRESS_DIR
    now = now or datetime.datetime.now(datetime.timezone.utc)
    parts = buildid.build_parts(ROOT, command_key, extra, base, now=now)
    identifier = buildid.build_id(parts)
    os.makedirs(directory, exist_ok=True)
    cutoff = time.time() - KEEP_PROGRESS_SECONDS
    for name in os.listdir(directory):
        old = os.path.join(directory, name)
        try:
            if name.endswith((".jsonl", ".skip")) and os.path.getmtime(old) < cutoff:
                os.remove(old)
        except OSError:
            pass
    path = os.path.join(directory, identifier + ".jsonl")
    started = now.strftime("%Y-%m-%dT%H:%M:%SZ")
    current = reuse.manifest(ROOT)
    header = {"kind": "header", "build": identifier, "command": command_key, "parts": parts, "started": started,
              "manifest": current}
    if not resume:
        _write_lines(path, [header], "w")
        return Progress(identifier, path, parts)
    earlier, tests = progress_log.read(path)
    same = {nodeid for nodeid, line in tests.items() if line.get("outcome") == "passed"}
    across, _looked, blocked = reuse.reusable(directory, parts, current, skip=path, at=now)
    across = {nodeid: found for nodeid, found in across.items() if nodeid not in same}
    if not earlier and not across:
        if not any(progress_log.read(os.path.join(directory, name))[0].get("command") == command_key
                   for name in os.listdir(directory) if name.endswith(".jsonl") and name != identifier + ".jsonl"):
            return Progress(identifier, path, parts, problem=explain_no_resume(buildid, progress_log, directory,
                                                                               command_key, parts))
        why = (f"the environment changed since the earlier runs ({', '.join(blocked)})" if blocked
               else "no earlier pass is left whose files are unchanged")
        _write_lines(path, [header], "w")
        return Progress(identifier, path, parts, note=why)
    if earlier and not same and not across:
        return Progress(identifier, path, parts, problem=f"the log of build {identifier} records no test that passed")
    wanted = sorted(same | set(across))
    skip_file = os.path.join(directory, identifier + ".skip")
    with open(skip_file, "w", encoding="utf-8") as f:
        json.dump(wanted, f)
    carried = []
    for nodeid, found in sorted(across.items()):
        carried += [dict(found["test"], reused_from=found["build"]), dict(found["deps"], reused_from=found["build"])]
    sources = {}
    if same:
        sources[(identifier, earlier.get("started", ""))] = len(same)
    for found in across.values():
        key = (found["build"], found["started"])
        sources[key] = sources.get(key, 0) + 1
    if earlier:
        _write_lines(path, [{"kind": "resume", "at": started, "skipped": len(wanted), "reused": len(across)}] + carried)
    else:
        _write_lines(path, [header, {"kind": "resume", "at": started, "skipped": len(wanted), "reused": len(across)}]
                     + carried, "w")
    reused = [(build, when, count) for (build, when), count in sorted(sources.items(), key=lambda item: item[0][1])]
    return Progress(identifier, path, parts, skip_file, len(wanted), reused[0][1] if reused else "", reused=reused)


def load_runs():
    """The durations of earlier runs (`RUNS_FILE`), or {} when there is none or it cannot be read."""
    try:
        with open(RUNS_FILE, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def save_run(key, seconds, ok):
    """Records how long `key` took and whether it passed; a file that cannot be written is left as it is."""
    runs = load_runs()
    if not ok and runs.get(key, {}).get("ok"):
        return  # a run that stopped early says nothing about how long the command usually takes
    runs[key] = {"seconds": round(seconds), "ok": ok,
                 "at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")}
    try:
        with open(RUNS_FILE, "w", encoding="utf-8") as f:
            json.dump(runs, f, indent=1)
    except OSError:
        pass


def failed_tests(path=FAILURES_FILE):
    """The distinct node ids in the failure log, in the order they first failed, and each one's first report."""
    found = {}
    try:
        with open(path, encoding="utf-8") as f:
            for line in f:
                try:
                    record = json.loads(line)
                except ValueError:
                    continue
                found.setdefault(record["nodeid"], record)
    except OSError:
        pass
    return found


TIMEOUT_TEXT = "from pytest-timeout"
"""str: What pytest-timeout writes when it stops a test (`Failed: Timeout (>900.0s) from pytest-timeout.`)."""


def timed_out_tests(path=FAILURES_FILE):
    """The node ids in the failure log that pytest-timeout stopped (TEST.153), in the order they failed."""
    return [nodeid for nodeid, record in failed_tests(path).items() if TIMEOUT_TEXT in record.get("text", "")]


def rerun_failures(environment):
    """Runs each failed test again alone (one process, no other tests, no xdist) and prints the verdicts."""
    failed = failed_tests()
    if not failed:
        return
    print(f"--- failures: {len(failed)} test(s) failed; running each again alone", flush=True)
    verdicts = {}
    for nodeid, record in failed.items():
        command = [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-q", "-x", nodeid]
        result = subprocess.run(command, cwd=ROOT, env=dict(environment, PLANETGEN_FAILURE_LOG=os.devnull, PLANETGEN_PROGRESS_LOG=""),
                                capture_output=True, text=True)
        verdicts[nodeid] = "passes alone" if result.returncode == 0 else "FAILS ALONE"
    print("--- verdicts (full reports in .test-failures.jsonl)")
    for nodeid, record in failed.items():
        load = f", load {record['load']}" if record.get("load") is not None else ""
        print(f"  {verdicts[nodeid]:13} {nodeid}  [{record['when']} {record['seconds']}s on {record['worker']}{load}]")


def minutes(seconds):
    """OPS.396: a number of seconds in the standard HMS form (`2h 0m 0s`, `55m 12s`, `9s`); floats are rounded to whole seconds."""
    whole = int(round(seconds))
    hours, rest = divmod(whole, 3600)
    mins, secs = divmod(rest, 60)
    if hours:
        return f"{hours}h {mins}m {secs}s"
    return f"{mins}m {secs}s" if mins else f"{secs}s"


def main(argv=None):
    """The command line (see the module text); returns the exit status."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command", choices=("quick", "area", "browser", "budget", "changed", "failed", "full", "env"))
    parser.add_argument("areas", nargs="*", help="for `area`: " + ", ".join(AREAS))
    parser.add_argument("-n", "--workers", type=int, default=os.cpu_count() or 1,
                        help="workers for the non-browser tests (default: every core)")
    parser.add_argument("--no-rerun", action="store_true", help="do not run the failed tests again alone")
    parser.add_argument("--browser-workers", type=int, default=2, help="workers for the browser tests (default 2)")
    parser.add_argument("--worker-mb", type=int, default=WORKER_MB,
                        help=f"memory one non-browser worker may need, for the worker cap (default {WORKER_MB})")
    parser.add_argument("--browser-worker-mb", type=int, default=BROWSER_WORKER_MB,
                        help=f"memory one browser worker may need, for the worker cap (default {BROWSER_WORKER_MB})")
    parser.add_argument("--no-worker-cap", action="store_true",
                        help="run the phases on exactly the workers asked for, whatever memory and load say")
    parser.add_argument("--base", default="", help="for `changed` and `--check`: the commit to compare with "
                        "(default: where this branch left origin/main)")
    parser.add_argument("--resume", action="store_true",
                        help="continue the last run of this same build: skip the tests that passed in it (never "
                        "automatic; the last line says the run was resumed)")
    parser.add_argument("--no-preflight", action="store_true",
                        help="do not check (and repair) MySQL, Redis, the test variables and the packages first, and "
                        "do not watch the servers during the run (TEST.376)")
    parser.add_argument("--limit", type=float, default=DEFAULT_LIMIT_MINUTES, metavar="MINUTES",
                        help=f"for `failed`: the most test time, in minutes of wall clock on the workers asked for, the selection may "
                        f"carry besides the failed tests (default {DEFAULT_LIMIT_MINUTES:g}); what does not fit is left to the end-of-version run")
    parser.add_argument("--slot", type=int, default=None, metavar="N",
                        help="TEST.724: run on slot N of the machine's Redis (0 to 4) so up to five runs can share one machine: the run takes only that "
                        "slot's three databases, ends only its own stray workers and has at most three workers. Needs PLANETGEN_TEST_REDIS_URL on "
                        "database 0")
    parser.add_argument("--console", action="store_true",
                        help="stay on this terminal and show everything live: one line per test as it finishes (name and outcome), and every failure's full "
                        "report the moment it happens, not at the end of the phase; the run log and this console then say the same")
    parser.add_argument("--log", default="", metavar="FILE",
                        help="with --console: also write everything this command prints, as plain text, to FILE (the terminal keeps its live bars; "
                        "scripts/run-full-suite.sh --console uses it)")
    parser.add_argument("--check", action="store_true",
                        help="for `full`: list the failing tests `changed` would not have selected")
    parser.add_argument("--global-docs", action="store_true",
                        help="also run the tests that compare the generated global documents with their sources "
                        "(PLANETGEN_GLOBAL_DOCS=1; the TODO thread's and the release stamp's, DOC.69)")
    argv = sys.argv[1:] if argv is None else list(argv)
    extra = []
    if "--" in argv:  # everything after `--` is pytest's, whatever it looks like
        split = argv.index("--")
        argv, extra = argv[:split], argv[split + 1:]
    args = parser.parse_args(argv)
    # `area` needs known areas, and no other command takes any
    if args.command == "area":
        unknown = [a for a in args.areas if a not in AREAS]
        if not args.areas or unknown:
            parser.error("`area` needs one or more of: " + ", ".join(AREAS))
    elif args.areas:
        parser.error(f"`{args.command}` takes no areas")
    # `failed` keeps the last run's failures before this run empties the failure log
    if args.command == "failed":
        write_failed_nodeids()
        if not os.path.exists(FAILED_NODEIDS_FILE):
            parser.error("`failed` reruns what failed in the last run, and no failure is recorded (.test-failures.jsonl is empty "
                         "or absent): run `changed` first")
    # --slot: this run's Redis slot, its databases (the stray-worker sweep ends workers there only) and at most SLOT_WIDTH workers
    stray_databases = None
    if args.slot is not None:
        sys.path.insert(0, os.path.join(ROOT, "src"))
        try:
            from tests import private_redis
        finally:
            sys.path.pop(0)
        if not 0 <= args.slot < private_redis.SLOTS:
            parser.error(f"`--slot` is a number from 0 to {private_redis.SLOTS - 1}")
        os.environ[private_redis.SLOT_ENVIRONMENT] = str(args.slot)
        stray_databases = private_redis.slot_databases(args.slot)
        args.workers = min(args.workers, private_redis.SLOT_WIDTH)
        args.browser_workers = min(args.browser_workers, private_redis.SLOT_WIDTH)
    if args.check and args.command != "full":
        parser.error("`--check` goes with `full`")
    if args.check:
        refusal = check_without_changes(args.base)
        if refusal:
            # TEST.694: on main there is nothing to compare, but the full run itself is wanted: run it, without the list of failures the selection misses
            print(f"scripts/test.py full --check: {refusal} Running the full run without the check.", flush=True)
            args.check = False
    # the preflight, with its repairs; `env` ends after it
    if args.command == "env" or not args.no_preflight:
        problems = _services().preflight(os.environ, browser=args.command != "quick",
                                         say=lambda text: print(f"scripts/test.py {args.command}: {text}", flush=True))
        if problems:
            for problem in problems:
                print(f"scripts/test.py {args.command}: PREFLIGHT FAILED: {problem}", flush=True)
            print(f"scripts/test.py {args.command}: Nothing was run (--no-preflight runs anyway).", flush=True)
            return 2
        if args.command == "env":
            print("scripts/test.py env: MySQL, Redis, the test variables and the packages are in order.", flush=True)
            return 0
    if args.global_docs:
        os.environ["PLANETGEN_GLOBAL_DOCS"] = "1"
    # the map's options go ahead of what came after `--`; `failed` gets its limit as seconds of test time: minutes x 60 x workers
    if args.log:
        if not args.console:
            parser.error("`--log` goes with `--console`")
        sys.stdout = Tee(sys.stdout, open(args.log, "a", encoding="utf-8", errors="replace", buffering=1))
    if args.console:    # one line per test (-v) ahead of whatever came after `--`, which can still say -q; failures are echoed by tests/failure_capture.py
        extra = ["-v"] + extra
        os.environ["PLANETGEN_CONSOLE_ECHO"] = "1"
        global CONSOLE
        CONSOLE = ConsoleProgress(len(build_phases(args.command, args.areas, args.workers, args.browser_workers)))
    extra = depmap_options(args.command, args.base, args.check, round(args.limit * 60 * max(1, args.workers))) + extra

    key = args.command + (" " + " ".join(args.areas) if args.areas else "")  # the name of the command in the duration file and the log
    previous = load_runs().get(key)
    started = time.time()
    progress = start_progress_log(key, extra, args.base, resume=args.resume)
    identifier, progress_path = progress.identifier, progress.path
    if progress.problem:
        print(f"scripts/test.py {key}: cannot resume build {identifier}: {progress.problem}. Nothing was run; start the "
              "run again without --resume.", flush=True)
        return 2
    print(f"scripts/test.py {key}: started {datetime.datetime.now(datetime.timezone.utc):%H:%M}Z"
          + (f", last time {minutes(previous['seconds'])}" if previous else ", no earlier run recorded")
          + f", build {identifier}", flush=True)
    if args.resume and progress.skip_file:
        print(f"scripts/test.py {key}: RESUMING build {identifier}: the {progress.passed} tests that passed earlier are "
              f"skipped ({resume_sources(progress)}), the rest run now", flush=True)
        extra_for_pytest = extra + ["--skip-passed", progress.skip_file]
    elif args.resume:
        print(f"scripts/test.py {key}: RESUMING build {identifier}: nothing from the earlier runs can be reused "
              f"({progress.note}); every test runs", flush=True)
        extra_for_pytest = extra
    else:
        extra_for_pytest = extra
    said = clear_test_redis()
    if said:
        print(f"scripts/test.py {key}: {said}", flush=True)

    status = 0  # the first failing phase's exit code
    totals = {}  # the counts of every phase, added up
    restarts = []  # what each service restart under a phase was
    try:
        os.remove(FAILURES_FILE)
    except OSError:
        pass
    environment = dict(os.environ, PLANETGEN_FAILURE_LOG=FAILURES_FILE, PLANETGEN_PROGRESS_LOG=progress_path,
                       PLANETGEN_FILE_RESULTS="1")    # tests/file_results.py: one line per test file the moment its last test is done
    environment.setdefault("PLANETGEN_FILE_RESULTS_LOG", os.path.join(os.path.dirname(progress_path), f"{identifier}.files.txt"))   # and the same line, kept, in a file
    # TEST.694: the census and sweep tests write their `*-latest.md` reports where they are told, not into the tracked `.test-reports/` (a run left the
    # tree dirty); a report to keep is copied from here
    environment.setdefault("PLANETGEN_REPORT_DIR", os.path.join(ROOT, ".test-progress", "reports"))
    if args.command == "budget":
        environment["PLANETGEN_BUDGET"] = "1"
    if args.command != "quick":     # TEST.723: `quick` runs no database test; every other command must fail, not skip, when the MySQL test server cannot be reached
        environment["PLANETGEN_REQUIRE_MYSQL"] = "1"
    if args.command == "full":
        environment["PLANETGEN_VERSION_GATE"] = "1"   # the end-of-version run also builds the pinned galaxy at four workers
    phase = "before the first phase"
    first_phase = True

    def interrupted(signum, frame):
        raise KeyboardInterrupt(signal.Signals(signum).name)

    previous_handler = signal.signal(signal.SIGTERM, interrupted)  # a stop from outside ends like Ctrl-C: with the INTERRUPTED line
    try:
        stale = reap_strays(*([stray_databases] if stray_databases else []))   # TEST.398: a worker an earlier run left (even one running old code) would take this run's units
        if stale:
            print(f"scripts/test.py {key}: before the run, ended {stale}", flush=True)
        for number, (label, marker, workers) in enumerate(build_phases(args.command, args.areas, args.workers, args.browser_workers), 1):
            phase = label
            if CONSOLE:
                CONSOLE.begin(label, number)
            capped = ""
            if workers > 1 and not args.no_worker_cap:
                # the load at the start is other people's work; later it is this run's own previous phase still fading
                load = os.getloadavg()[0] if first_phase and hasattr(os, "getloadavg") else None
                per_worker = args.browser_worker_mb if label == "browser" else args.worker_mb
                workers, why = cap_workers(workers, available_memory_mb(), load, os.cpu_count() or 1, per_worker)
                capped = f" (capped: {why})" if why else ""
            first_phase = False
            print(f"--- {label}: -m {marker!r}, {workers} worker(s){capped}", flush=True)
            if label == "browser":      # TEST.693: a browser that will not start fails the phase instead of skipping every test
                environment["PLANETGEN_REQUIRE_BROWSER"] = "1"
            else:
                environment.pop("PLANETGEN_REQUIRE_BROWSER", None)
            # the phase waits at the host's memory gate for room for its workers
            with host_gate(label, workers, args.browser_worker_mb if label == "browser" else args.worker_mb):
                if args.no_preflight:
                    code, counts = run_phase(pytest_command(marker, workers, extra_for_pytest), environment)
                else:
                    refused = _services().preflight(environment, browser=label == "browser", say=lambda text: print(
                        f"scripts/test.py {key}: {text}", flush=True))   # a server that fell over between two phases
                    if refused:
                        raise ServicesLost("; ".join(refused))
                    code, counts, found = run_watched(label, marker, workers, extra_for_pytest, environment, progress_path)
                    restarts += found
            for word, number in counts.items():
                totals[word] = totals.get(word, 0) + number
            if code not in (0, 5):  # 5: nothing collected in this phase
                status = status or code
        # a failed run: each failed test again alone, after a last look at the servers
        if status and not args.no_rerun:
            if not args.no_preflight:
                _services().preflight(environment, browser=False, say=lambda text: print(
                    f"scripts/test.py {key}: {text}", flush=True))
            rerun_failures(environment)
    except ServicesLost as lost:
        seconds = round(time.time() - started)
        print(f"scripts/test.py {key}: FAIL in {minutes(seconds)}: {lost}. Stopped in the {phase} phase; build "
              f"{identifier} keeps what passed, and the same command with --resume continues it once the "
              "services are back.", flush=True)
        return 3
    except KeyboardInterrupt as stop:
        seconds = round(time.time() - started)
        _, logged = _progress_modules()[1].read(progress_path)
        done = sum(1 for line in logged.values() if line.get("outcome") == "passed")
        print(f"scripts/test.py {key}: INTERRUPTED ({stop.args[0] if stop.args else 'Ctrl-C'}) in the {phase} phase "
              f"after {minutes(seconds)}; not finished, {done} tests had passed (build {identifier}; the same command "
              "with --resume continues it)", flush=True)
        return 130
    finally:
        if CONSOLE:
            CONSOLE.stop()
        signal.signal(signal.SIGTERM, previous_handler)
        left = reap_strays(*([stray_databases] if stray_databases else []))
        if left:
            print(f"scripts/test.py {key}: ended {left}", flush=True)
    seconds = time.time() - started
    if not args.resume:  # a resumed run is short because it skipped tests; it says nothing about the usual time
        save_run(key, seconds, status == 0)
    timed_out = timed_out_tests()
    if timed_out:
        print(f"--- TIMED OUT: {len(timed_out)} test(s) ran past the per-test limit and were stopped:", flush=True)
        for nodeid in timed_out:
            print(f"  {nodeid}", flush=True)
    resumed = (f" (RESUMED build {identifier}: {progress.passed} more passed earlier, {resume_sources(progress)})"
               if args.resume and progress.skip_file else
               f" (RESUMED build {identifier}: 0 more passed earlier, {progress.note})" if args.resume else "")
    print(f"scripts/test.py {key}: {'PASS' if status == 0 else 'FAIL'} in {minutes(round(seconds))}: "
          f"{describe_counts(totals)}" + (f" ({len(timed_out)} TIMED OUT)" if timed_out else "")
          + (f" ({len(restarts)} service restart(s): {'; '.join(restarts)})" if restarts else "") + resumed, flush=True)
    return status


if __name__ == "__main__":
    sys.exit(main())
