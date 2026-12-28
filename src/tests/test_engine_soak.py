# tests/test_engine_soak.py

"""
The engine soak (OPS.444, `planetgen engine soak`): its seeded schedule and job mix, the faults it fires, its report and the whole quick soak run against a simulated world (no Redis, MySQL or engine is started). The real-process test, which starts a
private Redis, MySQL and engine and hurts them, runs with `PLANETGEN_SOAK_TESTS=1` (it needs `redis-server` and `mysqld` installed; the box that runs the soak needs them too).
"""

import os
import signal
import subprocess
import sys
import time

import pytest

from planetgen.queue import faults, memorygate, soak, soakworld


class FakeWorld:
    """A world that starts nothing: the soak's calls land here and are written down."""

    def __init__(self, root, memory_mb=None):
        self.root = root
        self.memory_mb = memory_mb
        self.calls = []
        self.engine_starts = 1
        self.mysql_port = 1
        self.jobs = []

    def start(self):
        self.calls.append("start")

    def stop(self):
        self.calls.append("stop")

    def env(self):
        return dict(os.environ)

    redis_port = 2

    def keep_engine_up(self, holding=False):
        return False

    def engine_pid(self):
        return 99

    def job_pids(self):
        return list(self.jobs)

    def unit_pids(self):
        return list(self.jobs)

    def stop_engine(self, kill=False):
        self.calls.append("stop-engine-kill" if kill else "stop-engine")

    def start_engine(self):
        self.calls.append("start-engine")

    def stop_redis(self, kill=False):
        self.calls.append("stop-redis")

    def start_redis(self):
        self.calls.append("start-redis")

    def stop_mysql(self, kill=False):
        self.calls.append("stop-mysql")

    def start_mysql(self):
        self.calls.append("start-mysql")


def test_the_same_seed_gives_the_same_schedule_and_every_kind_of_fault_comes_up_before_one_repeats():
    one = faults.plan_delays(7, 10, 600.0)
    assert one == faults.plan_delays(7, 10, 600.0) and one != faults.plan_delays(8, 10, 600.0)
    assert {name for _delay, name in one[:5]} == set(faults.FAULTS) and {name for _delay, name in one[5:]} == set(faults.FAULTS)
    assert all(delay > 0 for delay, _name in one) and sum(delay for delay, _name in one) == pytest.approx(600.0, rel=0.5)


def test_a_quick_job_mix_is_system_runs_for_each_submitter_and_a_full_one_adds_a_seeded_plan_and_sectors(tmp_path):
    quick = soak.job_mix(3, soak.QUICK, str(tmp_path))
    assert len(quick) == soak.QUICK["jobs"] + soak.QUICK["light"] and {job.submitter for job in quick} == set(soak.SUBMITTERS)
    assert sum(1 for job in quick if job.light) == soak.QUICK["light"] and all(job.argv[1] == "system" for job in quick if not job.light)
    assert len({tuple(job.argv) for job in quick if job.light}) == soak.QUICK["light"], "each light job has a key of its own"
    full = soak.job_mix(3, soak.QUICK, str(tmp_path), galaxy=True)
    plan, sectors = full[-2:]
    assert plan.argv[1:3] == ["plan", "--seed"] and plan.argv[3] == soak.galaxy_seed(3) and len(plan.argv[3]) == 32 and sectors.argv[1] == "sectors"
    assert soak.galaxy_seed(3) == soak.galaxy_seed(3) != soak.galaxy_seed(4)


def test_a_worker_fault_kills_one_running_job_process_and_hits_nothing_when_none_runs():
    import random
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        world = FakeWorld("x")
        world.jobs = [child.pid]
        fired = faults.kill_worker(world, random.Random(1))
        child.wait(timeout=10)
        assert fired.hit and child.returncode == -signal.SIGKILL
        world.jobs = []
        assert not faults.kill_worker(world, random.Random(1)).hit
    finally:
        child.kill()


def test_the_engine_and_server_faults_stop_and_start_the_right_things_and_the_drain_asks_instead_of_killing(monkeypatch):
    import random
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    world = FakeWorld("x")
    for name in faults.FAULTS:
        if name != "kill-worker":
            assert faults.FAULTS[name](world, random.Random(2)).hit
    assert world.calls == ["stop-engine-kill", "stop-redis", "start-redis", "stop-mysql", "start-mysql", "stop-engine", "start-engine"]  # kill-worker is not here: no job runs


def test_the_report_names_each_fault_the_work_redone_the_units_finished_twice_and_what_differs():
    twin = soak.Outcome(seconds=100.0, jobs=[soak.Job("system 1", "ann", [], code=0)], digests={"galaxy": "a", "light 1": "x"})
    disturbed = soak.Outcome(seconds=250.0, jobs=[soak.Job("system 1", "ann", [], started=1.0, ended=9.0, code=0, refused=2)], digests={"galaxy": "b", "light 1": "x"},
                             fired=[(30.0, faults.Fired("kill-engine", True, "killed the engine (process 5)"))], engine_starts=2,
                             ledger={"attempts": {"done": 8, "killed_memory": 1}, "finished_twice": 0}, holds=3, written={"system 1": True})
    text = soak.report_text(1, "full", twin, disturbed, soak.compare(twin, disturbed))
    for needle in ("kill-engine", "killed the engine (process 5)", "30s", "1m 40s", "4m 10s", "killed_memory", "Units finished twice (each is a bug to file): 0", "held back", "ann: 1 commands", "light jobs and the galaxy: these differ or are missing: galaxy", "turned a command away 2 times"):
        assert needle in text, needle
    assert soak.compare(twin, soak.Outcome(digests={"galaxy": "a", "light 1": "x"})) == []


def test_a_quick_soak_in_a_simulated_world_runs_both_worlds_fires_every_fault_and_reports_success(tmp_path, monkeypatch):
    monkeypatch.setattr(soakworld, "World", FakeWorld)
    monkeypatch.setattr(soak, "QUICK", {"jobs": 3, "light": 3, "faults": 5, "spread": 0.0, "timeout": 60.0})
    monkeypatch.setattr(soak, "POLL_SECONDS", 0.01)
    monkeypatch.setattr(soak, "REFIRE_TRIES", 0)
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    monkeypatch.setattr(soak, "_ledger_counts", lambda world: {"states": {"done": 2}, "attempts": {"done": 2}, "finished_twice": 0, "waits": {1: "the gate holds it"}})

    def fake_run(argv, **kwargs):
        out = argv[argv.index("--output") + 1]
        with open(out, "w", encoding="utf-8") as handle:
            handle.write("a system")
        return subprocess.CompletedProcess(argv, 0, "", None)

    def fake_light(world, job, say, deadline):
        job.code, job.result = 0, "same result for " + job.label

    fired = []

    class Busy:
        """The submitters of the disturbed world, at work until every fault has been fired (the twin's have nothing to wait for)."""

        def __init__(self, waits):
            self.waits = waits

        def is_alive(self):
            return self.waits and len(fired) < 5

        def join(self, timeout=None):
            return None

    def submit(world, jobs, say, deadline):
        for job in jobs:
            job.started = job.ended = time.monotonic()
            (fake_light if job.light else soak._run_command_job)(world, job, say, deadline)
        return [Busy("disturbed" in world.root)]

    for name, real in list(faults.FAULTS.items()):
        monkeypatch.setitem(faults.FAULTS, name, (lambda real: lambda world, rng: (fired.append(1), real(world, rng))[1])(real))
    monkeypatch.setattr(soak.subprocess, "run", fake_run)
    monkeypatch.setattr(soak, "_submit", submit)
    said = []
    code = soak.soak(str(tmp_path), 5, True, None, str(tmp_path / "report.txt"), say=said.append)
    text = (tmp_path / "report.txt").read_text(encoding="utf-8")
    assert code == 0 and "every system run wrote its output" in text and "the results of the 3 light jobs: all match" in text
    assert sum(1 for line in said if line.startswith("fault ")) == 5 and text.count("\n- at ") == 5 and "disturbed 1)" in text


def test_a_fault_that_hit_nothing_is_fired_again_a_few_seconds_later_and_counted_once_when_it_hits(tmp_path, monkeypatch):
    monkeypatch.setattr(soakworld, "World", FakeWorld)
    monkeypatch.setattr(soak, "REFIRE_SECONDS", 0.0)
    monkeypatch.setattr(soak, "POLL_SECONDS", 0.01)
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    monkeypatch.setattr(soak, "_ledger_counts", lambda world: {})
    calls = []

    def kill_when_it_can(world, rng):
        calls.append(1)
        return faults.Fired("kill-worker", len(calls) >= 3, "killed a job" if len(calls) >= 3 else "no job process was running")

    class Busy:
        """A submitter that is still at work until the fault has hit."""

        def is_alive(self):
            return len(calls) < 3

        def join(self, timeout=None):
            return None

    monkeypatch.setattr(soak, "_submit", lambda world, jobs, say, deadline: [Busy()])
    monkeypatch.setitem(faults.FAULTS, "kill-worker", kill_when_it_can)
    job = soak.Job("system 1", "ann", [], code=0)
    outcome = soak.run_world(str(tmp_path / "w"), [job], [(0.0, "kill-worker")], None, 60.0, lambda text: None)
    assert len(calls) == 3 and len(outcome.fired) == 1 and outcome.fired[0][1].hit


def test_a_command_turned_away_for_another_run_of_its_kind_asks_again_and_a_light_job_waits_for_its_result(tmp_path, monkeypatch):
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    answers = iter([subprocess.CompletedProcess([], 1, "error: The system could not be generated: run 5 is running (x)", None), subprocess.CompletedProcess([], 0, "", "")])
    monkeypatch.setattr(soak.subprocess, "run", lambda argv, **kwargs: next(answers))
    job = soak.Job("system 1", "ann", ["m"], output=None)
    soak._run_command_job(FakeWorld(str(tmp_path)), job, lambda text: None, time.monotonic() + 60)
    assert job.code == 0 and job.refused == 1
    states = iter([{"state": "queued"}, {"state": "running"}, {"state": "succeeded", "result": {"returncode": 0, "stdout": "abc\n", "stderr": ""}}])
    monkeypatch.setattr(soak.redisqueue, "connect", lambda url: object())
    monkeypatch.setattr(soak.lightjobs, "add_job", lambda *args, **kwargs: "job1")
    monkeypatch.setattr(soak.lightjobs, "status", lambda connection, job_id, ask=True: next(states))
    light = soak.Job("light 1", "ann", ["x"], light=True)
    world = FakeWorld(str(tmp_path))
    world.redis_url = "redis://x"
    soak._run_light_job(world, light, lambda text: None, time.monotonic() + 60)
    assert light.code == 0 and light.result == "abc"


def test_a_unit_finished_twice_or_a_command_that_failed_makes_the_soak_fail(tmp_path, monkeypatch):
    monkeypatch.setattr(soakworld, "World", FakeWorld)
    monkeypatch.setattr(soak, "QUICK", {"jobs": 1, "light": 0, "faults": 0, "spread": 0.0, "timeout": 60.0})
    monkeypatch.setattr(time, "sleep", lambda seconds: None)
    monkeypatch.setattr(soak, "_ledger_counts", lambda world: {"states": {}, "attempts": {}, "finished_twice": 1, "waits": {}})
    monkeypatch.setattr(soak.subprocess, "run", lambda argv, **kwargs: subprocess.CompletedProcess(argv, 0))
    assert soak.soak(str(tmp_path), 1, True, None, str(tmp_path / "r.txt"), say=lambda text: None) == 1


def test_the_fault_matrix_fires_each_fault_alone_and_says_for_each_whether_the_engine_held(tmp_path, monkeypatch):
    """OPS.438: one world for each fault and a twin; a fault is held when every command ended well, nothing finished twice and the light jobs match the twin."""
    worlds = []

    def fake_world(root, jobs, schedule, memory_mb, timeout, say, compare_galaxy=False):
        name = schedule[0][1] if schedule else None
        worlds.append(name)
        for job in jobs:
            job.code = 1 if name == "kill-engine" and job.label == "system 1" else 0
        fired = [(10.0, faults.Fired(name, True, f"{name} fired"))] if name else []
        twice = 1 if name == "restart-mysql" else 0
        return soak.Outcome(seconds=60.0, jobs=jobs, fired=fired, digests={job.label: "x" for job in jobs if job.light}, ledger={"finished_twice": twice})

    monkeypatch.setattr(soak, "run_world", fake_world)
    report = tmp_path / "matrix.txt"
    code = soak.matrix(str(tmp_path), 1, 6000, str(report), say=lambda text: None)
    text = report.read_text()
    assert worlds == [None, *faults.FAULTS], "the twin first, then each fault alone"
    assert code == 1
    assert "- kill-worker: held" in text and "- drain-restart: held" in text
    assert "- kill-engine: NOT HELD: did not end well: system 1" in text and "- restart-mysql: NOT HELD: 1 unit(s) finished twice" in text


def test_the_gate_sees_a_smaller_machine_when_the_limit_is_set_and_the_machines_own_when_it_is_not(monkeypatch):
    monkeypatch.delenv(memorygate.LIMIT_ENV, raising=False)
    own = memorygate.read_host()
    monkeypatch.setenv(memorygate.LIMIT_ENV, "512")
    monkeypatch.setattr(memorygate, "held_mb", lambda pid: 200.0)
    squeezed = memorygate.read_host()
    assert squeezed.total_mb == 512.0 and squeezed.available_mb == pytest.approx(312.0) and own.total_mb >= squeezed.total_mb
    monkeypatch.setenv(memorygate.LIMIT_ENV, "not a number")
    assert memorygate.read_host().total_mb == pytest.approx(own.total_mb, rel=0.01)


@pytest.mark.skipif(os.environ.get("PLANETGEN_SOAK_TESTS") != "1", reason="starts a private Redis, MySQL and engine (PLANETGEN_SOAK_TESTS=1)")
def test_a_real_world_starts_answers_and_has_a_killed_engine_started_again_after_systemds_delay(tmp_path, monkeypatch):
    monkeypatch.setattr(soakworld, "RESTART_SECONDS", 1.0)
    world = soakworld.World(str(tmp_path))
    try:
        world.start()
        assert world.redis_answers() and world.mysql_answers() and world.engine_pid()
        first = world.engine_pid()
        assert faults.kill_engine(world, None).hit and world.engine_pid() is None
        deadline = time.monotonic() + 30
        while world.engine_pid() is None and time.monotonic() < deadline:
            world.keep_engine_up()
            time.sleep(0.2)
        assert world.engine_pid() not in (None, first) and world.engine_starts == 2
    finally:
        world.stop()
