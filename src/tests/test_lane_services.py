# tests/test_lane_services.py

"""
The check before a test run and the watchdog during it (TEST.376, `tests/lane_services.py`, `scripts/test.py`). The
servers are fakes here: no test stops or starts the MySQL or Redis the other tests are using.
"""

import json
import pathlib
import socket
import threading
import types

import pytest

from tests import lane_services as services
from tests.test_test_runner import runner

ENVIRON = {"PLANETGEN_TEST_MYSQL_USER": "pgtest", "PLANETGEN_TEST_MYSQL_PASSWORD": "x",
           "PLANETGEN_TEST_REDIS_URL": "redis://127.0.0.1:6379/0"}


@pytest.fixture(autouse=True)
def _runner_in_a_throwaway_footing(tmp_path, monkeypatch):
    """`runner.main` writes a progress log, clears the test Redis and, here, would look at the real servers: it does not."""
    monkeypatch.setattr(runner, "PROGRESS_DIR", str(tmp_path / "progress"))
    monkeypatch.setattr(runner, "clear_test_redis", lambda: "")
    monkeypatch.setattr(runner, "_services", lambda: _Quiet)


class _Quiet:
    """Services that are in order and never trip."""

    class Watchdog:
        def __init__(self, environ, on_trip, **options):
            self.events, self.what, self.failed, self.tripped = [], "", False, threading.Event()

        def start(self):
            pass

        def stop(self):
            pass

    @staticmethod
    def preflight(environ, browser=True, say=print):
        return []


@pytest.fixture
def ordinary(monkeypatch):
    """Everything in order: the servers answer, the disk has room, the packages are there."""
    monkeypatch.setattr(services, "mysql_state", lambda environ: "up")
    monkeypatch.setattr(services, "redis_state", lambda environ: "up")
    monkeypatch.setattr(services, "free_mb", lambda path="/": 50_000)
    monkeypatch.setattr(services, "package_problems", lambda browser: [])
    monkeypatch.setattr(services, "dataset_problems", lambda say=print, run=None: [])
    monkeypatch.setattr(services, "load_profile", lambda environ, path=services.PROFILE: [])


# --- the variables ---------------------------------------------------------------------

def test_the_profile_supplies_the_variables_that_are_missing_and_only_those(tmp_path):
    profile = tmp_path / "planetgen-test.sh"
    profile.write_text("# written by setup\nexport PLANETGEN_TEST_MYSQL_HOST=127.0.0.1\n"
                       "export PLANETGEN_TEST_MYSQL_PASSWORD='s3 cret'\nexport PLANETGEN_TEST_MYSQL_USER=root\n"
                       "export PIP_BREAK_SYSTEM_PACKAGES=1\nnot an export\n")
    environ = {"PLANETGEN_TEST_MYSQL_USER": "pgtest"}
    loaded = services.load_profile(environ, str(profile))
    assert environ["PLANETGEN_TEST_MYSQL_PASSWORD"] == "s3 cret" and environ["PLANETGEN_TEST_MYSQL_HOST"] == "127.0.0.1"
    assert environ["PLANETGEN_TEST_MYSQL_USER"] == "pgtest"                  # what is set stays
    assert sorted(loaded) == ["PIP_BREAK_SYSTEM_PACKAGES", "PLANETGEN_TEST_MYSQL_HOST", "PLANETGEN_TEST_MYSQL_PASSWORD"]
    assert services.load_profile({}, str(tmp_path / "missing")) == []


def test_without_the_test_variables_the_run_does_not_start(monkeypatch):
    monkeypatch.setattr(services, "load_profile", lambda environ, path=services.PROFILE: [])
    problems = services.preflight({}, say=lambda text: None)
    assert len(problems) == 1 and "PLANETGEN_TEST_MYSQL_USER" in problems[0] and "wrong account" in problems[0]


def test_an_empty_password_is_a_password_but_an_empty_user_is_not(ordinary):
    assert services.preflight({**ENVIRON, "PLANETGEN_TEST_MYSQL_PASSWORD": ""}, say=lambda text: None) == []
    problems = services.preflight({**ENVIRON, "PLANETGEN_TEST_MYSQL_USER": ""}, say=lambda text: None)
    assert len(problems) == 1 and "PLANETGEN_TEST_MYSQL_USER" in problems[0]


# --- the check ---------------------------------------------------------------------------

def test_servers_that_answer_leave_nothing_to_say(ordinary):
    said = []
    assert services.preflight(dict(ENVIRON), say=said.append) == [] and said == []


def test_a_dead_mysql_and_a_dead_redis_are_started(ordinary, monkeypatch):
    states = {"mysql": ["down"], "redis": ["down"]}
    started = []
    monkeypatch.setattr(services, "mysql_state", lambda environ: states["mysql"][0])
    monkeypatch.setattr(services, "redis_state", lambda environ: states["redis"][0])
    monkeypatch.setattr(services, "start_mysql", lambda environ: started.append("mysql") or states["mysql"].__setitem__(0, "up") or True)
    monkeypatch.setattr(services, "start_redis", lambda environ: started.append("redis") or states["redis"].__setitem__(0, "up") or True)
    said = []
    assert services.preflight(dict(ENVIRON), say=said.append) == []
    assert started == ["mysql", "redis"]
    assert any("MySQL is up again" in line for line in said) and any("Redis is up again" in line for line in said)


def test_a_server_that_cannot_be_started_is_a_problem(ordinary, monkeypatch):
    monkeypatch.setattr(services, "mysql_state", lambda environ: "down")
    monkeypatch.setattr(services, "start_mysql", lambda environ: False)
    monkeypatch.setattr(services, "redis_state", lambda environ: "down")
    monkeypatch.setattr(services, "start_redis", lambda environ: False)
    problems = services.preflight(dict(ENVIRON), say=lambda text: None)
    assert len(problems) == 2 and "MySQL does not answer" in problems[0] and "Redis does not answer" in problems[1]


def test_a_refused_login_is_reported_and_the_server_is_left_alone(ordinary, monkeypatch):
    monkeypatch.setattr(services, "mysql_state", lambda environ: "denied")
    monkeypatch.setattr(services, "start_mysql", lambda environ: pytest.fail("restarted a server that is up"))
    problems = services.preflight(dict(ENVIRON), say=lambda text: None)
    assert len(problems) == 1 and "refused" in problems[0]


def test_a_nearly_full_disk_has_the_binlogs_purged(ordinary, monkeypatch):
    free = [800]
    purged = []
    monkeypatch.setattr(services, "free_mb", lambda path="/": free[0])
    monkeypatch.setattr(services, "purge_binlogs", lambda environ: purged.append(1) or free.__setitem__(0, 20_000) or True)
    assert services.preflight(dict(ENVIRON), say=lambda text: None) == [] and purged == [1]
    free[0] = 800
    monkeypatch.setattr(services, "purge_binlogs", lambda environ: True)
    problems = services.preflight(dict(ENVIRON), say=lambda text: None)
    assert len(problems) == 1 and "free space" in problems[0]


def test_packages_are_checked_by_version(monkeypatch):
    versions = {"argon2-cffi": "25.1.0", "playwright": "1.63.0"}

    def version(name):
        if name not in versions:
            raise services.importlib.metadata.PackageNotFoundError(name)
        return versions[name]

    missing = [None]
    monkeypatch.setattr(services.importlib.metadata, "version", version)
    monkeypatch.setattr(services, "chromium_missing", lambda: missing[0])
    monkeypatch.setattr(services, "installed_chromium_builds", lambda: ["1243"])
    assert services.package_problems(browser=True) == []
    missing[0] = "/opt/pw-browsers/chromium_headless_shell-1194/chrome-headless-shell"      # TEST.693: a Playwright whose Chromium is not there
    assert services.package_problems(browser=False) == []                    # not needed without browser tests
    problem, = services.package_problems(browser=True)
    assert "1.63.0" in problem and "chromium_headless_shell-1194" in problem and "1243: playwright==1.63.0" in problem and "playwright install" in problem
    versions.pop("playwright")
    assert any("playwright is not installed" in text for text in services.package_problems(browser=True))
    del versions["argon2-cffi"]
    assert any("argon2-cffi is not installed" in text for text in services.package_problems(browser=False))


# --- the watchdog ------------------------------------------------------------------------

def _watchdog(mysql=("up",), redis=("up",), restart=True, **options):
    answers = {"mysql": list(mysql), "redis": list(redis)}
    restarted = []

    def ask(name):
        return lambda environ: answers[name].pop(0) if len(answers[name]) > 1 else answers[name][0]

    def restart_mysql(environ):
        restarted.append("mysql")
        return restart

    def restart_redis(environ):
        restarted.append("redis")
        return restart

    tripped = []
    dog = services.Watchdog({}, tripped.append, interval=0.01, mysql=ask("mysql"), redis=ask("redis"),
                            restart_mysql=restart_mysql, restart_redis=restart_redis, say=lambda text: None, **options)
    return dog, restarted, tripped


def test_a_server_that_answers_is_left_alone():
    dog, restarted, _ = _watchdog()
    assert dog.check() == "" and restarted == [] and dog.events == []


def test_a_mysql_that_is_gone_is_restarted_at_once():
    dog, restarted, _ = _watchdog(mysql=("down",))
    found = dog.check()
    assert restarted == ["mysql"] and "MySQL stopped answering and was restarted" in found and not dog.failed


def test_a_mysql_that_only_holds_its_port_must_miss_several_answers_before_it_is_restarted():
    dog, restarted, _ = _watchdog(mysql=("hung",))
    for _ in range(services.HUNG_AFTER - 1):
        assert dog.check() == ""
    assert restarted == []
    assert "restarted" in dog.check() and restarted == ["mysql"]
    dog, restarted, _ = _watchdog(mysql=("hung", "hung", "up", "hung", "hung"))
    assert [dog.check() for _ in range(5)] == [""] * 5 and restarted == []     # a good answer starts the count over


def test_redis_is_restarted_too_and_a_failed_restart_is_remembered():
    dog, restarted, _ = _watchdog(redis=("down",), restart=False)
    found = dog.check()
    assert restarted == ["redis"] and "Redis stopped answering and was NOT restarted" in found and dog.failed


def test_the_loop_trips_once_and_tells_the_runner():
    dog, restarted, tripped = _watchdog(mysql=("up", "up", "down"))
    dog.start()
    assert dog.tripped.wait(5)
    dog.stop()
    assert restarted == ["mysql"] and len(tripped) == 1 and "MySQL" in dog.what


# --- what the watchdog reads from MySQL's answer (TEST.946) -----------------------------

class _Server:
    """
    A stand-in for MySQL on a free local port that takes every connection and then does `how`: `"silent"` says nothing
    (a server stalled before its greeting), `"close"` hangs up at once. It never speaks MySQL's protocol.
    """

    def __init__(self, how):
        self.listener = socket.create_server(("127.0.0.1", 0))
        self.port = self.listener.getsockname()[1]
        self.how = how
        self.held = []
        threading.Thread(target=self._serve, daemon=True).start()

    def _serve(self):
        while True:
            try:
                conn, _ = self.listener.accept()
            except OSError:         # the listener is closed
                return
            if self.how == "close":
                conn.close()
            else:
                self.held.append(conn)

    def environ(self):
        return {**ENVIRON, "PLANETGEN_TEST_MYSQL_HOST": "127.0.0.1", "PLANETGEN_TEST_MYSQL_PORT": str(self.port)}

    def close(self):
        self.listener.close()
        for conn in self.held:
            conn.close()


@pytest.fixture
def quick_timeouts(monkeypatch):
    """`mysql_state`'s own `pymysql.connect`, with its ten-second limits cut to half a second."""
    import pymysql
    connect = pymysql.connect
    monkeypatch.setattr(pymysql, "connect", lambda **options: connect(**{**options, "connect_timeout": 0.5, "read_timeout": 0.5}))


@pytest.mark.parametrize("how, state", [
    pytest.param("silent", "hung", id="it takes the connection and is late with its greeting: hung"),
    pytest.param("close", "down", id="it takes the connection and hangs up: down"),
])
def test_a_server_that_takes_the_connection_is_read_by_what_it_does_next(quick_timeouts, how, state):
    """The first case is the bug: a greeting that came late was read as a server that is gone, and the watchdog stopped
    the phase at once."""
    server = _Server(how)
    try:
        assert services.mysql_state(server.environ()) == state
    finally:
        server.close()


def test_a_port_nothing_listens_on_is_down(quick_timeouts):
    server = _Server("close")
    environ = server.environ()
    server.close()                  # nothing listens there now: the connection is refused
    assert services.mysql_state(environ) == "down"


@pytest.mark.parametrize("error, state", [
    pytest.param((1045, "Access denied for user 'pgtest'"), "denied", id="1045 the account is refused"),
    pytest.param((1040, "Too many connections"), "up", id="1040 the server answered"),
    pytest.param((2003, "Can't connect to MySQL server on '127.0.0.1' (timed out)"), "hung", id="2003 the connection timed out"),
    pytest.param((2013, "Lost connection to MySQL server during query (timed out)"), "hung", id="2013 the greeting timed out"),
    pytest.param((2003, "Can't connect to MySQL server on '127.0.0.1' ([Errno 111] Connection refused)"), "down",
                 id="2003 the connection was refused"),
    pytest.param((2013, "Lost connection to MySQL server during query"), "down", id="2013 the server hung up"),
    pytest.param((2006, "MySQL server has gone away (timed out)"), "down", id="2006 any other lost server"),
    pytest.param((), "down", id="an error with no code"),
])
def test_each_failure_to_connect_reads_as_the_state_it_shows(monkeypatch, error, state):
    import pymysql

    def refuse(**options):
        raise pymysql.err.OperationalError(*error)

    monkeypatch.setattr(pymysql, "connect", refuse)
    assert services.mysql_state(ENVIRON) == state


@pytest.mark.parametrize("error", [ConnectionResetError(104, "Connection reset by peer"), OSError("no route")])
def test_a_connection_that_fails_below_mysql_is_down(monkeypatch, error):
    import pymysql

    def fail(**options):
        raise error

    monkeypatch.setattr(pymysql, "connect", fail)
    assert services.mysql_state(ENVIRON) == "down"


@pytest.mark.parametrize("answer, state", [
    pytest.param(None, "up", id="SELECT 1 answered"),
    pytest.param("timed out", "hung", id="SELECT 1 timed out"),
    pytest.param("gone", "hung", id="SELECT 1 lost the server"),
])
def test_a_connected_server_is_up_only_when_it_answers_select_1(monkeypatch, answer, state):
    import pymysql
    closed = []

    class Cursor:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def execute(self, sql):
            assert sql == "SELECT 1"
            if answer == "timed out":
                raise pymysql.err.OperationalError(2013, "Lost connection to MySQL server during query (timed out)")
            if answer == "gone":
                raise ConnectionResetError(104, "Connection reset by peer")

    class Conn:
        def cursor(self):
            return Cursor()

        def close(self):
            closed.append(True)

    monkeypatch.setattr(pymysql, "connect", lambda **options: Conn())
    assert services.mysql_state(ENVIRON) == state and closed == [True]


def test_a_server_late_with_its_greeting_must_miss_several_answers_before_it_is_restarted(quick_timeouts):
    """The watchdog itself on the stand-in server: before the fix the first late greeting restarted MySQL and stopped the phase."""
    server = _Server("silent")
    restarted = []
    try:
        dog = services.Watchdog(server.environ(), lambda found: None, interval=0.01, mysql=services.mysql_state,
                                redis=lambda environ: "up", restart_mysql=lambda environ: restarted.append("mysql") or True,
                                restart_redis=lambda environ: True, say=lambda text: None)
        assert [dog.check() for _ in range(services.HUNG_AFTER - 1)] == [""] * (services.HUNG_AFTER - 1)
        assert restarted == []
        assert "MySQL stopped answering and was restarted" in dog.check() and restarted == ["mysql"]
    finally:
        server.close()


# --- a phase under the watchdog ---------------------------------------------------------

class _Fake:
    """`scripts/test.py` with the watchdog and the pytest run replaced: attempt N does what `attempts[N]` says."""

    def __init__(self, monkeypatch, tmp_path, attempts, passed_per_attempt):
        self.commands, self.dogs, self.skips = [], [], []
        self.progress = tmp_path / "progress.jsonl"
        self.progress.write_text(json.dumps({"kind": "header"}) + "\n")
        self.attempts, self.passed_per_attempt = list(attempts), list(passed_per_attempt)
        fake = self

        class Dog:
            def __init__(self, environ, on_trip, **options):
                self.on_trip, self.events, self.what, self.failed = on_trip, [], "", False
                self.tripped = threading.Event()
                fake.dogs.append(self)

            def start(self):
                pass

            def stop(self):
                pass

        class Services:
            Watchdog = Dog

        monkeypatch.setattr(runner, "_services", lambda: Services)
        monkeypatch.setattr(runner, "run_phase", self.run_phase)

    def run_phase(self, command, environment, on_child=None):
        self.commands.append(command)
        if "--skip-passed" in command:      # the list is rewritten for each attempt: keep what this one was given
            with open(command[command.index("--skip-passed") + 1], encoding="utf-8") as skip:
                self.skips.append(json.load(skip))
        dog = self.dogs[-1]
        outcome = self.attempts.pop(0)
        with open(self.progress, "a", encoding="utf-8") as log:
            log.writelines(json.dumps({"kind": "test", "nodeid": nodeid, "outcome": "passed"}) + "\n"
                           for nodeid in self.passed_per_attempt.pop(0))
        if outcome == "restarted":
            dog.events.append("MySQL stopped answering and was restarted at 01:02:03Z")
            dog.what = dog.events[-1]
            dog.tripped.set()
            return -15, {}
        if outcome == "unrestartable":
            dog.events.append("MySQL stopped answering and was NOT restarted at 01:02:03Z")
            dog.what, dog.failed = dog.events[-1], True
            dog.tripped.set()
            return -15, {}
        return 0, {"passed": 4}


def test_a_phase_cut_short_by_a_restart_goes_on_without_the_tests_that_passed(monkeypatch, tmp_path):
    fake = _Fake(monkeypatch, tmp_path, ["restarted", "restarted", "done"],
                 [["a::t1", "a::t2"], ["a::t3"], ["a::t4"]])
    said = []
    code, counts, restarts = runner.run_watched("non-browser", "not browser", 2, ["--changed", "main"], {},
                                                str(fake.progress), say=said.append)
    assert code == 0 and len(restarts) == 2
    assert counts == {"passed": 4 + 2 + 1}                      # this attempt's, plus the two that passed in each stopped one
    assert fake.commands[0][-2:] == ["--changed", "main"]
    assert all("--changed" in command and command.count("--skip-passed") == 1 for command in fake.commands[1:])
    assert fake.skips == [["a::t1", "a::t2"], ["a::t1", "a::t2", "a::t3"]]
    assert len(said) == 2 and "restart 1 of at most" in said[0] and "without the 2 tests" in said[0]


def test_an_earlier_skip_list_is_kept_when_the_phase_starts_again(monkeypatch, tmp_path):
    earlier = tmp_path / "earlier.skip"
    earlier.write_text(json.dumps(["old::t0"]))
    fake = _Fake(monkeypatch, tmp_path, ["restarted", "done"], [["a::t1"], []])
    runner.run_watched("p", "m", 1, ["--skip-passed", str(earlier)], {}, str(fake.progress), say=lambda text: None)
    assert fake.skips == [["old::t0"], ["a::t1", "old::t0"]]


def test_a_phase_that_finished_before_the_stop_is_not_run_again(monkeypatch, tmp_path):
    fake = _Fake(monkeypatch, tmp_path, ["done"], [[]])
    original = fake.run_phase

    def finishing(command, environment, on_child=None):
        result = original(command, environment, on_child)
        fake.dogs[-1].tripped.set()                             # the stop came after the summary line was printed
        return result

    monkeypatch.setattr(runner, "run_phase", finishing)
    code, counts, _ = runner.run_watched("p", "m", 1, [], {}, str(fake.progress), say=lambda text: None)
    assert (code, counts) == (0, {"passed": 4}) and len(fake.commands) == 1


def test_a_server_that_cannot_be_restarted_ends_the_run_with_the_reason(monkeypatch, tmp_path):
    _Fake(monkeypatch, tmp_path, ["unrestartable"], [[]])
    with pytest.raises(runner.ServicesLost, match="NOT restarted"):
        runner.run_watched("p", "m", 1, [], {}, str(tmp_path / "progress.jsonl"), say=lambda text: None)


def test_a_phase_that_keeps_being_cut_short_is_given_up(monkeypatch, tmp_path):
    attempts = ["restarted"] * (runner.MAX_RESTARTS + 2)
    _Fake(monkeypatch, tmp_path, attempts, [[] for _ in attempts])
    with pytest.raises(runner.ServicesLost, match="something keeps killing them"):
        runner.run_watched("p", "m", 1, [], {}, str(tmp_path / "progress.jsonl"), say=lambda text: None)


# --- the command ---------------------------------------------------------------------------

def test_a_run_whose_preflight_fails_is_not_started_and_says_why(monkeypatch, capsys):
    class Broken:
        @staticmethod
        def preflight(environ, browser=True, say=print):
            return ["MySQL does not answer and could not be started"]

    ran = []
    monkeypatch.setattr(runner, "_services", lambda: Broken)
    monkeypatch.setattr(runner, "run_phase", lambda *args, **kwargs: ran.append(args) or (0, {}))
    assert runner.main(["quick"]) == 2 and ran == []
    out = capsys.readouterr().out
    assert "PREFLIGHT FAILED: MySQL does not answer" in out and "Nothing was run" in out


def test_the_env_command_only_checks(monkeypatch, capsys):
    ran = []
    monkeypatch.setattr(runner, "run_phase", lambda *args, **kwargs: ran.append(args) or (0, {}))
    assert runner.main(["env"]) == 0 and ran == []
    assert "in order" in capsys.readouterr().out


def test_no_preflight_runs_without_the_check_and_without_the_watchdog(monkeypatch):
    class Never:
        @staticmethod
        def preflight(*args, **kwargs):
            pytest.fail("checked")

        Watchdog = None

    seen = []
    monkeypatch.setattr(runner, "_services", lambda: Never)
    monkeypatch.setattr(runner, "run_phase", lambda command, environment, **options: seen.append(command) or (0, {"passed": 1}))
    monkeypatch.setattr(runner, "save_run", lambda *args: None)
    assert runner.main(["quick", "--no-preflight"]) == 0 and len(seen) == 1


def test_the_closing_line_counts_the_restarts(monkeypatch, capsys):
    monkeypatch.setattr(runner, "run_watched", lambda *args, **kwargs: (0, {"passed": 3}, ["MySQL stopped answering and was restarted at 01:02:03Z"]))
    monkeypatch.setattr(runner, "save_run", lambda *args: None)
    assert runner.main(["quick"]) == 0
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert last.startswith("scripts/test.py quick: PASS") and "1 service restart(s): MySQL stopped answering" in last


def test_a_lost_service_stops_the_run_with_a_resume_hint(monkeypatch, capsys):
    def lost(*args, **kwargs):
        raise runner.ServicesLost("MySQL stopped answering and was NOT restarted")

    monkeypatch.setattr(runner, "run_watched", lost)
    assert runner.main(["quick"]) == 3
    out = capsys.readouterr().out
    assert "FAIL" in out and "NOT restarted" in out and "--resume" in out


# --- the downloaded data ---------------------------------------------------------------

def test_a_dataset_the_machine_lacks_is_fetched_and_one_that_cannot_be_is_a_problem(monkeypatch):
    from types import SimpleNamespace
    calls, present = [], {"now": False}
    monkeypatch.setattr(services, "TEST_DATASETS", ("white_dwarf_models",))

    def run(command):
        calls.append(command[-2:])
        if command[-2] == "fetch":
            present["now"] = True
        return SimpleNamespace(returncode=0 if present["now"] else 1)

    said = []
    assert services.dataset_problems(said.append, run) == []
    assert calls == [["status", "white_dwarf_models"], ["fetch", "white_dwarf_models"], ["status", "white_dwarf_models"]]
    assert "white_dwarf_models" in said[0]
    calls.clear()
    assert services.dataset_problems(said.append, run) == [] and calls == [["status", "white_dwarf_models"]]     # there: left alone
    problem, = services.dataset_problems(lambda text: None, lambda command: SimpleNamespace(returncode=1))
    assert "white_dwarf_models" in problem and "datasets fetch white_dwarf_models" in problem


def test_the_preflight_fetches_every_dataset_the_math_check_reads():
    """OPS.119: a fresh machine fetched only the white-dwarf data, and the math check then stopped the run with 16 DataMissing failures."""
    assert {"white_dwarf_models", "isochrones", "stellar_spectra", "hhe_eos", "hyg_stars", "mamajek_dwarf_sequence"} <= set(services.TEST_DATASETS)

# --- a browser that will not start fails the browser phase (TEST.693) -------------------------------------------------

def _run_report_hook(monkeypatch, reason, required):
    from tests import conftest

    class Report:
        skipped = True
        outcome = "skipped"
        longrepr = ("file.py", 10, f"Skipped: {reason}")

    report = Report()
    if required:
        monkeypatch.setenv("PLANETGEN_REQUIRE_BROWSER", "1")
    else:
        monkeypatch.delenv("PLANETGEN_REQUIRE_BROWSER", raising=False)
    hook = conftest.pytest_runtest_makereport.__wrapped__ if hasattr(conftest.pytest_runtest_makereport, "__wrapped__") else conftest.pytest_runtest_makereport
    generator = hook(None, None)
    next(generator)
    outcome = types.SimpleNamespace(get_result=lambda: report)
    try:
        generator.send(outcome)
    except StopIteration:
        pass
    return report


def test_a_browser_that_will_not_start_fails_the_browser_phase_only(monkeypatch):
    report = _run_report_hook(monkeypatch, "Playwright could not start (Playwright Sync API inside the asyncio loop)", required=True)
    assert report.outcome == "failed" and "browser could not start" in report.longrepr
    assert _run_report_hook(monkeypatch, "No Chromium for Playwright (Executable doesn't exist)", required=True).outcome == "failed"
    assert _run_report_hook(monkeypatch, "Playwright could not start (x)", required=False).outcome == "skipped"       # other phases still skip
    assert _run_report_hook(monkeypatch, "no WebGL in this Chromium", required=True).outcome == "skipped"            # an ordinary skip stays one


def _run_mysql_hook(monkeypatch, reason, required):
    from tests import conftest

    class Report:
        skipped = True
        outcome = "skipped"
        longrepr = ("file.py", 10, f"Skipped: {reason}")

    report = Report()
    monkeypatch.delenv("PLANETGEN_REQUIRE_BROWSER", raising=False)
    if required:
        monkeypatch.setenv("PLANETGEN_REQUIRE_MYSQL", "1")
    else:
        monkeypatch.delenv("PLANETGEN_REQUIRE_MYSQL", raising=False)
    hook = conftest.pytest_runtest_makereport.__wrapped__ if hasattr(conftest.pytest_runtest_makereport, "__wrapped__") else conftest.pytest_runtest_makereport
    generator = hook(None, None)
    next(generator)
    outcome = types.SimpleNamespace(get_result=lambda: report)
    try:
        generator.send(outcome)
    except StopIteration:
        pass
    return report


def test_a_database_test_skipped_for_no_mysql_login_fails_when_the_run_requires_mysql(monkeypatch):
    """TEST.723: a refused login or a dead server must not turn a gate's database tests into skips."""
    reason = "No MySQL test server reachable ((1045, \"Access denied for user 'lane'@'localhost'\")) -- set PLANETGEN_TEST_MYSQL_HOST"
    report = _run_mysql_hook(monkeypatch, reason, required=True)
    assert report.outcome == "failed" and "MySQL test server could not be reached" in report.longrepr and "Access denied" in report.longrepr
    assert _run_mysql_hook(monkeypatch, reason, required=False).outcome == "skipped"                       # a contributor without MySQL still skips
    assert _run_mysql_hook(monkeypatch, "no Redis server (PLANETGEN_TEST_REDIS_URL is not set)", required=True).outcome == "skipped"   # another skip stays one


def test_scripts_test_sets_the_mysql_requirement_for_every_command_but_quick():
    text = (pathlib.Path(__file__).resolve().parents[2] / "scripts" / "test.py").read_text(encoding="utf-8")
    assert 'if args.command != "quick":' in text and 'environment["PLANETGEN_REQUIRE_MYSQL"] = "1"' in text


def test_a_data_check_that_could_not_run_is_not_read_as_a_missing_dataset(monkeypatch):
    """OPS.341: the status command exits 1 for a missing dataset and 2 when it could not check; the preflight fetched and then said "could not be downloaded" for all seven."""
    from types import SimpleNamespace
    monkeypatch.setattr(services, "TEST_DATASETS", ("white_dwarf_models",))
    calls = []

    def run(command):
        calls.append(command[-2])
        return SimpleNamespace(returncode=2, stdout="starting\nThe data check could not run: the control database does not answer\n")

    problem, = services.dataset_problems(lambda text: None, run)
    assert calls == ["status"]                                  # nothing was fetched
    assert "could not run (exit 2: The data check could not run: the control database does not answer)" in problem
    assert "could not be downloaded" not in problem
