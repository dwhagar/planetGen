# tests/test_stray_supervisor_net.py

"""
TEST.881: a real supervisor a test started ends with that test.

A command a test runs in a process of its own (`generate.py system`, `reset`, a galaxy run) asks for a supervisor, and the stand-in the suite puts in place of `supervisor._spawn` is only in the
test's process, so a real one starts, detached, and stays for five idle minutes on the worker's Redis database and the session's control database. Every 30 s its `LostRuns` duty takes the live
runs of that control database that it does not find in Redis (each test keeps its keys under a prefix of its own), ends them as lost and cancels their ledger rows. In the gate of PR 7653 the
supervisor `test_generate_py_system_output_writes_a_file_and_no_database` left ended the run of `test_a_run_goes_through_all_of_a_windowed_stage_one_window_after_another` five minutes later,
on the same worker, and that test waited 900 s for units nothing would hand out.

Here: `conftest.real_supervisors` finds a supervisor by the url it names or the one in its environment, `conftest.stop_real_supervisors` ends it with what it started and never the test's own
process, the `ends_its_supervisor` fixture does so where the test ends, and the net after every test (`conftest.end_stray_supervisors`) ends what a test left, names the test, and costs one read
of Redis where there is nothing. The supervisors here are stand-ins: a sleeping process with the command line the product gives a real one (`supervisor.supervisor_argv`).
"""

import os
import signal
import subprocess
import sys
import time
import warnings
from urllib.parse import urlsplit, urlunsplit

import psutil
import pytest
import redis

from planetgen.queue import runrecord, supervisor
from tests import conftest, stray_workers

SLEEP = "import time; time.sleep(120)"
PARENT = ("import subprocess, sys, time; child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(120)']); "
          "print(child.pid, flush=True); time.sleep(120)")
"""str: A stand-in that starts a process of its own, as a supervisor starts its template and its jobs, and says its pid."""


@pytest.fixture
def database(redis_server):
    """The Redis url of this test worker, when it is one of the test databases (the helpers leave the machine's own alone)."""
    if conftest._redis_database(redis_server) not in stray_workers.TEST_DATABASES:
        pytest.skip("the Redis url of this run names no test database")
    return redis_server


def _other(url):
    """A url of the same server that names another test database."""
    parts = urlsplit(url)
    number = conftest._redis_database(url)
    return urlunsplit(parts._replace(path=f"/{number % 15 + 1}"))


def _gone(pid):
    try:
        return psutil.Process(pid).status() == psutil.STATUS_ZOMBIE
    except psutil.Error:
        return True


def _wait_gone(pid, seconds=10):
    deadline = time.monotonic() + seconds
    while not _gone(pid) and time.monotonic() < deadline:
        time.sleep(0.05)
    return _gone(pid)


def _engine_argv(url=None):
    """The command line that runs the engine (OPS.434: `python -m planetgen.cli.engine run`), naming the Redis url or not."""
    return [sys.executable, "-m", "planetgen.cli.engine", "run", *(["--url", url] if url else [])]


def _start(url, named=True, detached=True, script=SLEEP):
    """A stand-in supervisor on `url`: a sleeping process whose command line is the product's own for a supervisor that names the url (`named`) or reads it from its environment."""
    words = _engine_argv(url if named else None)[1:]
    assert words[:2] == ["-m", stray_workers.SUPERVISOR_COMMAND], "the stand-in carries the words a real supervisor's command line has"
    process = subprocess.Popen([sys.executable, "-c", script, *words], env={**os.environ, "PLANETGEN_REDIS_URL": url}, start_new_session=detached,
                               stdout=subprocess.PIPE if script is PARENT else subprocess.DEVNULL, stderr=subprocess.DEVNULL, text=True)
    _wait_for_word(process, stray_workers.SUPERVISOR_COMMAND)
    return process


def _wait_for_word(process, word, seconds=10):
    """Waits until the process shows `word` in its command line: until it has replaced itself, the command line is still that of the test run it was forked from."""
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        try:
            if word in psutil.Process(process.pid).cmdline():
                return
        except psutil.Error:
            pass
        time.sleep(0.02)
    raise AssertionError(f"process {process.pid} never showed {word!r} in its command line")


def _end(process, detached=True):
    if process.poll() is None:
        try:
            (os.killpg if detached else os.kill)(process.pid, signal.SIGKILL)
        except OSError:
            pass
    process.wait()


@pytest.fixture
def stand_in():
    """Starts stand-in supervisors (`_start`); all of them are ended with the test."""
    started = []

    def start(url, named=True, detached=True, script=SLEEP):
        process = _start(url, named, detached, script)
        started.append((process, detached))
        return process

    yield start
    for process, detached in started:
        _end(process, detached)


@pytest.fixture
def signs(database):
    """A Redis client on the test's database with nothing of a supervisor on it, before and after."""
    client = redis.Redis.from_url(database)

    def clear():
        for key in client.scan_iter(match=f"{conftest.REAL_KEY_PREFIX}:supervisor:*"):
            client.delete(key)

    clear()
    yield client
    clear()


def supervisor_key(name):
    return f"{conftest.REAL_KEY_PREFIX}:supervisor:{name}"


# --- Which processes are the supervisors of a database -----------------------------------------------------------------------------------------------

def test_the_signs_the_net_reads_are_the_keys_the_supervisor_writes(monkeypatch):
    import inspect
    assert f'\nPREFIX = "{conftest.REAL_KEY_PREFIX}"\n' in inspect.getsource(runrecord), "the prefix the product has when no test has patched it"
    monkeypatch.setattr(runrecord, "PREFIX", conftest.REAL_KEY_PREFIX)
    assert conftest.SUPERVISOR_SIGNS == (supervisor.alive_key(),)


@pytest.mark.parametrize("named", [True, False], ids=["named on the command line", "named in the environment only"])
def test_a_supervisor_is_found_by_the_url_it_names_or_the_one_in_its_environment(database, stand_in, named):
    process = stand_in(database, named=named)
    assert conftest.real_supervisors(database) == [process.pid]
    if not named:
        assert process.pid not in [found["pid"] for found in stray_workers.strays()], "the one `stray_workers` cannot see: its command line names no url"


def _listed(pid, line, environment=None):
    """A process as `psutil.process_iter` lists one, for the cases that must not start a process on a database another test worker may be using."""
    return type("Listed", (), {"info": {"pid": pid, "cmdline": line}, "environ": lambda self: dict(environment or {})})()


def test_a_supervisor_of_another_database_is_not_this_ones(database, monkeypatch):
    """Each test worker ends its own: the one beside it has a database of its own and supervisors of its own."""
    other = _other(database)
    words = ["python", *_engine_argv(None)[1:]]
    monkeypatch.setattr(psutil, "process_iter", lambda attrs=None: [
        _listed(2 ** 22 + 1, [*words, "--url", other]),
        _listed(2 ** 22 + 2, words, {"PLANETGEN_REDIS_URL": other}),
        _listed(2 ** 22 + 3, [*words, "--url", other], {"PLANETGEN_REDIS_URL": database}),       # the command line is what the supervisor goes by, whatever its environment says
        _listed(2 ** 22 + 4, words, {}),
        _listed(2 ** 22 + 5, words, {"PLANETGEN_REDIS_URL": "redis://127.0.0.1:6379/0"}),
        _listed(2 ** 22 + 6, [*words, "--url"], {"PLANETGEN_REDIS_URL": other}),                 # a `--url` with nothing after it names nothing
    ])
    assert conftest.real_supervisors(database) == []
    assert sorted(conftest.real_supervisors(other)) == [2 ** 22 + 1, 2 ** 22 + 2, 2 ** 22 + 3, 2 ** 22 + 6]


@pytest.mark.parametrize("url", ["redis://127.0.0.1:6379/0", "redis://127.0.0.1:6379", "redis://127.0.0.1:6379/abc", "", None])
def test_the_machines_own_database_and_a_url_that_names_none_have_no_tests_supervisor(stand_in, url):
    """Database 0 is the machine's: a supervisor on it is the machine's own and is never looked for, ended or cleared."""
    process = stand_in("redis://127.0.0.1:6379/0") if url else None
    assert conftest.real_supervisors(url) == []
    assert conftest.stop_real_supervisors(url) == []
    assert process is None or process.poll() is None


def test_a_process_that_only_mentions_the_supervisor_is_not_one(database):
    """The module is a word of its own in a supervisor's command line: a process that has the name inside another word (a search, this test run's `-k`) is not taken for one."""
    process = subprocess.Popen([sys.executable, "-c", SLEEP, f"--about={stray_workers.SUPERVISOR_COMMAND}", "--url", database], start_new_session=True)
    try:
        _wait_for_word(process, "--url")
        assert conftest.real_supervisors(database) == []
    finally:
        _end(process)


def test_the_test_process_itself_is_never_one(database, monkeypatch):
    """Whatever the test run's own command line says."""
    monkeypatch.setattr(psutil, "process_iter", lambda attrs=None: [_listed(os.getpid(), ["python", *_engine_argv(database)[1:]])])
    assert conftest.real_supervisors(database) == []


def test_a_process_that_cannot_be_read_is_passed_over(database, monkeypatch):
    """One that ended between the listing and the read of its environment, or another user's."""
    class Unreadable:
        info = {"pid": 2 ** 22 + 7, "cmdline": ["python", "-m", stray_workers.SUPERVISOR_COMMAND]}

        def environ(self):
            raise psutil.AccessDenied(self.info["pid"])

    class Ended(Unreadable):
        info = {"pid": 2 ** 22 + 8, "cmdline": None}

    monkeypatch.setattr(psutil, "process_iter", lambda attrs=None: [Unreadable(), Ended()])
    assert conftest.real_supervisors(database) == []


# --- Ending them ---------------------------------------------------------------------------------------------------------------------------------------

def test_stopping_ends_a_detached_supervisor_with_the_processes_it_started_and_clears_what_it_published(database, stand_in, signs):
    process = stand_in(database, script=PARENT)
    child = int(process.stdout.readline())
    signs.hset(supervisor_key("alive"), mapping={"pid": process.pid, "turns": 3})
    signs.set(supervisor_key("starting"), "someone")
    signs.lpush(supervisor_key("recent"), "{}")
    signs.set(f"{conftest.REAL_KEY_PREFIX}:run:kept", "a run's record is not the supervisor's")
    try:
        assert conftest.stop_real_supervisors(database) == [process.pid]
        assert process.wait(timeout=10) == -signal.SIGKILL
        assert _wait_gone(child), "what it started is in its process group and ends with it"
        assert conftest.real_supervisors(database) == []
        assert list(signs.scan_iter(match=f"{conftest.REAL_KEY_PREFIX}:supervisor:*")) == []
        assert signs.exists(f"{conftest.REAL_KEY_PREFIX}:run:kept") == 1
    finally:
        signs.delete(f"{conftest.REAL_KEY_PREFIX}:run:kept")
        if not _gone(child):
            os.kill(child, signal.SIGKILL)


def test_stopping_is_over_when_the_processes_are_gone(database, stand_in):
    """The next test starts with no supervisor left, not one that is about to go: the call waits for the kill to land (and not much longer than that)."""
    processes = [stand_in(database), stand_in(database, named=False)]
    began = time.monotonic()
    assert sorted(conftest.stop_real_supervisors(database)) == sorted(process.pid for process in processes)
    assert all(_gone(process.pid) for process in processes)
    assert time.monotonic() - began < conftest.SUPERVISOR_GONE_SECONDS


def test_a_supervisor_in_the_tests_own_process_group_is_ended_alone(database, stand_in):
    """One a test started as a plain child shares the test's process group: killing the group would kill the test run. It is killed alone and its neighbors go on."""
    neighbor = subprocess.Popen([sys.executable, "-c", SLEEP])
    try:
        process = stand_in(database, detached=False)
        assert os.getpgid(process.pid) == os.getpgid(os.getpid()) == os.getpgid(neighbor.pid)
        assert conftest.stop_real_supervisors(database) == [process.pid]
        assert process.wait(timeout=10) == -signal.SIGKILL
        assert neighbor.poll() is None, "the group was not killed"
    finally:
        neighbor.kill()
        neighbor.wait()


def test_stopping_where_there_is_none_ends_nothing_and_still_clears_a_stale_record(database, signs):
    """As the helper did where it began (tests/test_interrupted_galaxy_run.py): each case starts as a first run does."""
    signs.set(supervisor_key("starting"), "a claim whose process is gone")
    assert conftest.stop_real_supervisors(database) == []
    assert signs.exists(supervisor_key("starting")) == 0


# --- The fixture of a test that starts one --------------------------------------------------------------------------------------------------------------

def test_the_fixture_ends_the_supervisor_where_its_test_ends(request, database):
    """What is registered first is undone last: the check below runs after the fixture's own end, and nothing but the fixture has ended the supervisor by then."""
    held = {}

    def after():
        process = held["process"]
        left, ended = conftest.real_supervisors(database), process.poll()
        _end(process)
        assert left == [] and ended == -signal.SIGKILL, "the fixture ended the supervisor its test started"

    request.addfinalizer(after)
    request.getfixturevalue("ends_its_supervisor")
    held["process"] = _start(database)
    assert conftest.real_supervisors(database) == [held["process"].pid], "alive while the test runs"


# --- The net after every test ----------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("sign", ["alive", "starting"])
def test_the_net_ends_a_supervisor_a_test_left_and_names_the_test(database, stand_in, signs, sign):
    process = stand_in(database)
    signs.set(supervisor_key(sign), "1")
    with pytest.warns(conftest.StraySupervisor) as caught:
        assert conftest.end_stray_supervisors(database, "tests/test_x.py::test_that_left_one") == [process.pid]
    text = str(caught[0].message)
    assert "tests/test_x.py::test_that_left_one" in text and str(process.pid) in text and "ends_its_supervisor" in text and "TEST.881" in text
    assert process.wait(timeout=10) == -signal.SIGKILL
    assert signs.exists(*conftest.SUPERVISOR_SIGNS) == 0, "so the test that follows reads no sign"


def test_the_net_reads_redis_once_and_no_process_list_where_no_supervisor_shows_a_sign(database, signs, monkeypatch):
    """What every test pays: one read."""
    reads = []
    client = conftest._sign_clients.setdefault(database, redis.Redis.from_url(database))
    real = client.exists
    monkeypatch.setattr(client, "exists", lambda *keys: reads.append(keys) or real(*keys))
    monkeypatch.setattr(conftest, "real_supervisors", lambda url: pytest.fail("the processes are not listed for a test that started no supervisor"))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert conftest.end_stray_supervisors(database, "tests/test_x.py::test_quiet") == []
    assert reads == [conftest.SUPERVISOR_SIGNS]


def test_a_sign_with_no_process_behind_it_is_left_as_it_is(database, signs):
    """A claim the test's own process made through the `_spawn` stand-in, a record a page test wrote for the Queue page: nothing is ended, nothing is cleared, nobody is named."""
    signs.set(supervisor_key("starting"), "this test's own claim")
    signs.lpush(supervisor_key("recent"), "{}")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert conftest.end_stray_supervisors(database, "tests/test_x.py::test_with_a_record") == []
    assert signs.exists(supervisor_key("starting")) == 1 and signs.llen(supervisor_key("recent")) == 1


@pytest.mark.parametrize("url", [None, "", "redis://127.0.0.1:1/3"])
def test_the_net_does_nothing_without_a_redis_that_answers(url):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert conftest.end_stray_supervisors(url, "tests/test_x.py::test_no_redis") == []


def test_the_net_is_on_every_test_and_the_session_ends_the_ones_its_command_line_does_not_name():
    """The net is an autouse fixture of every test, and the session's start and end call the helper too (`_worker_redis_database`): `stray_workers.reap_database` reads command lines only."""
    import inspect
    source = inspect.getsource(conftest)
    assert "@pytest.fixture(autouse=True)\ndef _no_supervisor_outlives_its_test(request):" in source
    session = source[source.index("def _worker_redis_database("):source.index("def queue_command_env(")]
    assert session.count("stop_real_supervisors(url)") == 2, "before the session's tests and after them"


def test_the_tests_known_to_start_a_supervisor_end_it_themselves():
    """The three of tests/test_web_generate.py whose commands ask for a run in a process of their own (the gate of PR 7653 saw each start one), and the galaxy run of tests/test_interrupted_galaxy_run.py."""
    import ast
    tests = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(tests, "test_web_generate.py"), encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    marked = {node.name for node in ast.walk(tree) if isinstance(node, ast.FunctionDef)
              and any("ends_its_supervisor" in ast.unparse(decorator) for decorator in node.decorator_list)}
    assert {"test_reset_job_empties_a_real_database", "test_generate_py_system_output_writes_a_file_and_no_database",
            "test_generate_py_system_takes_the_weirdness_dial_and_forced_oddities"} <= marked
    with open(os.path.join(tests, "test_interrupted_galaxy_run.py"), encoding="utf-8") as handle:
        assert "stop_real_supervisors(redis_server)" in handle.read()
