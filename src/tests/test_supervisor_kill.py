"""OPS.213: the supervisor with real processes: a real supervisor process, real Redis, and a real kill (SIGKILL) of the supervisor and of the process that started a run.

The stage 0 skeleton and the simulator (`tests/supervisor_sim.py`, OPS.212) cover every order of faults on a fake clock; these show the same promises hold with the operating system's own
processes, the host lock and the sign of life that runs out in real seconds. They start no workers and generate no galaxy, so they run on a small box; the kill of a unit's process in the
conclusion, and the comparison of a galaxy with an undisturbed run, are the next test (a galaxy run needs the gate machine).
"""

import os
import signal
import subprocess
import sys
import threading
import time

import pytest

from planetgen.queue import redisqueue, runline, runrecord, supervisor

SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


@pytest.fixture
def host(redis_server, tmp_path, monkeypatch):
    """A state folder of this test's own (so its supervisor's lock is not the machine's), and the processes it starts, which end with the test."""
    monkeypatch.setenv("PLANETGEN_STATE_DIR", str(tmp_path))
    monkeypatch.setattr(runrecord, "PREFIX", "planetgen")        # the processes started here know no other prefix than the real one: the suite's private prefix is not theirs
    env = {**os.environ, "PLANETGEN_STATE_DIR": str(tmp_path), "PYTHONPATH": os.pathsep.join([SRC, *sys.path])}
    processes = []

    class Host:
        url = redis_server
        conn = redisqueue.connect(redis_server)

        @staticmethod
        def start():
            """The engine as a process (what `planetgen-engine.service` runs); it ends with the test."""
            process = subprocess.Popen([sys.executable, "-m", "planetgen.cli.engine", "run", "--url", redis_server], env=env, cwd=SRC)
            processes.append(process)
            return process

        @staticmethod
        def ask():
            """The test's stand-in for systemd's `Restart=always`: starts the engine when none is alive and none was started that still runs (nothing in the product starts one, OPS.434)."""
            if Host.supervisor_pid() is None and not any(process.poll() is None for process in processes):
                Host.start()

        @staticmethod
        def supervisor_pid():
            fields = Host.conn.hget(supervisor.alive_key(), "pid")
            return int(runrecord._s(fields)) if fields else None

    for key in Host.conn.scan_iter(match="planetgen:*"):
        Host.conn.delete(key)
    yield Host
    pid = Host.supervisor_pid()
    if pid:
        try:
            os.kill(pid, signal.SIGKILL)         # one a starter of the test started, detached: it is not in `processes`
        except ProcessLookupError:
            pass
    for process in processes:
        if process.poll() is None:
            process.kill()
        process.wait()
    for key in Host.conn.scan_iter(match="planetgen:*"):
        Host.conn.delete(key)


def _start(title):
    return {"title": title, "stages": [{"key": "mass", "label": "Mass"}]}


def _wait_until(check, seconds, what):
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        found = check()
        if found:
            return found
        time.sleep(0.2)
    raise AssertionError(f"{what} did not happen within {seconds} seconds")


def test_a_real_engine_starts_the_run_that_asks_and_a_second_one_waits_for_the_lock(host):
    run_id = runline.start_when_free(host.conn, _start("First"), 60, host.ask)
    assert runrecord.active_run(host.conn) == run_id
    pid = _wait_until(host.supervisor_pid, 10, "the supervisor's sign of life")
    second = host.start()
    time.sleep(4)
    assert second.poll() is None, "a second engine does not end: it waits for the host's lock (OPS.434)"
    assert host.supervisor_pid() == pid, "a second engine leaves the first the host"
    second.terminate()
    assert second.wait(timeout=30) == 0, "and a stop request ends it cleanly while it waits"
    runrecord.finish_run(host.conn, run_id, "done")


def test_a_run_waiting_for_the_machine_is_started_by_the_next_supervisor_when_the_first_is_killed(host):
    holder = runrecord.start_run(host.conn, "Holder", [runrecord.Stage("mass", "Mass")])
    host.ask()
    first = _wait_until(host.supervisor_pid, 10, "the first supervisor's sign of life")
    results = {}

    def waiter():
        results["run_id"] = runline.start_when_free(redisqueue.connect(host.url), _start("Waits"), 120, host.ask)

    thread = threading.Thread(target=waiter, daemon=True)
    thread.start()
    _wait_until(lambda: runline.of_type(host.conn, runline.RUN), 10, "the run's place in the line")
    os.kill(first, signal.SIGKILL)                                      # the supervisor dies with a run waiting, without a word
    runrecord.finish_run(host.conn, holder, "done")                     # the machine is free, and nobody is there to start the waiting run
    thread.join(timeout=90)
    assert not thread.is_alive() and results.get("run_id"), "the waiting run was started by a supervisor that took the place of the dead one"
    assert host.supervisor_pid() not in (None, first)
    assert runrecord.active_run(host.conn) == results["run_id"]
    runrecord.finish_run(host.conn, results["run_id"], "done")


def test_a_run_whose_starter_is_killed_is_carried_on_and_the_supervisor_says_so_once(host):
    code = ("import sys, time\nfrom planetgen.queue import runline, redisqueue, supervisor\nconn = redisqueue.connect(sys.argv[1])\n"
            "rid = runline.start_when_free(conn, {'title': 'Starter', 'stages': [{'key': 'mass', 'label': 'Mass'}]}, 60,\n"
            "                              lambda: None)\nprint(rid, flush=True)\ntime.sleep(600)\n")
    host.ask()
    starter = subprocess.Popen([sys.executable, "-c", code, host.url], stdout=subprocess.PIPE, text=True, cwd=SRC,
                               env={**os.environ, "PYTHONPATH": SRC, "PLANETGEN_STATE_DIR": os.environ["PLANETGEN_STATE_DIR"]})
    try:
        run_id = starter.stdout.readline().strip()
        assert run_id and runrecord.active_run(host.conn) == run_id
        os.kill(starter.pid, signal.SIGKILL)                            # the process that started the run is gone, and nothing follows the run any more
        starter.wait()
        host.conn.delete(runrecord.alive_key(run_id))
        said = _wait_until(lambda: [fields for _id, fields in runrecord.read_events(host.conn, run_id) if fields.get("kind") == "run.starter_stopped"], 30,
                           "the supervisor's line about the starter")
        time.sleep(6)
        said = [fields for _id, fields in runrecord.read_events(host.conn, run_id) if fields.get("kind") == "run.starter_stopped"]
        assert len(said) == 1 and "carries the run on" in said[0]["message"]
        assert runrecord.read_run(host.conn, run_id)["state"] == "running" and not runrecord.holder_is_dead(host.conn, run_id)
    finally:
        if starter.poll() is None:
            starter.kill()
        host.conn.hset(runrecord.run_key(run_id), "state", "done") if run_id else None


def test_a_run_only_its_starter_uses_is_ended_at_once_when_its_starter_is_killed(host):
    """TEST.930: the command that prints a system to its output was killed (a test's time limit) and its run stayed live: the supervisor ends it, so the next command is not refused for the minutes it would take."""
    code = ("import sys, time\nfrom planetgen.queue import runline, redisqueue, runrecord, supervisor\nconn = redisqueue.connect(sys.argv[1])\n"
            "rid = runline.start_when_free(conn, {'title': 'Starter', 'stages': [{'key': 'mass', 'label': 'Mass'}], 'starter_only': True, 'owner': runrecord.this_process()}, 60,\n"
            "                              lambda: None)\nprint(rid, flush=True)\ntime.sleep(600)\n")
    host.ask()
    starter = subprocess.Popen([sys.executable, "-c", code, host.url], stdout=subprocess.PIPE, text=True, cwd=SRC,
                               env={**os.environ, "PYTHONPATH": SRC, "PLANETGEN_STATE_DIR": os.environ["PLANETGEN_STATE_DIR"]})
    run_id = None
    try:
        run_id = starter.stdout.readline().strip()
        assert run_id and runrecord.active_run(host.conn) == run_id
        os.kill(starter.pid, signal.SIGKILL)
        starter.wait()                              # its sign of life (`alive_key`) is left to run out: the supervisor finds the starter gone from its process id
        _wait_until(lambda: runrecord.read_run(host.conn, run_id)["state"] == "canceled", 30, "the end of the run")
        assert runrecord.active_run(host.conn) is None
        said = [fields for _id, fields in runrecord.read_events(host.conn, run_id) if fields.get("kind") == "run.starter_stopped"]
        assert len(said) == 1 and "ends the run" in said[0]["message"]
    finally:
        if starter.poll() is None:
            starter.kill()
        host.conn.hset(runrecord.run_key(run_id), "state", "done") if run_id else None
