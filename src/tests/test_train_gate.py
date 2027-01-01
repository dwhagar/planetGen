# tests/test_train_gate.py

"""The merge train's gate script splits a file list by time, resumes from its results file and tells a red the train caused from a known one."""

import importlib.util
import os
import pathlib
import sys
import time

import pytest

SCRIPT = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "train_gate.py"
spec = importlib.util.spec_from_file_location("train_gate", SCRIPT)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def test_shards_hold_every_file_once_and_balance_the_time():
    durations = {f"tests/test_{n}.py": float(t) for n, t in enumerate([900, 600, 500, 400, 300, 200, 100, 50, 50, 10])}
    files = sorted(durations) + ["tests/test_unknown.py"]
    lists, totals = gate.shards(files, 3, durations)
    assert sorted(f for lst in lists for f in lst) == sorted(files)
    assert max(totals) - min(totals) <= max(durations.values())


def test_a_results_file_names_what_passed_and_what_failed(tmp_path):
    path = tmp_path / "results.txt"
    path.write_text("PASS tests/test_a.py 12\nFAIL tests/test_b.py 90 rc=1 1 failed\ndone 1/1\n")
    found = gate.read_results([str(path)])
    assert found["tests/test_a.py"] == ("PASS", 12.0, "")
    assert found["tests/test_b.py"][0] == "FAIL" and "1 failed" in found["tests/test_b.py"][2]


def test_a_known_red_is_not_new(tmp_path, monkeypatch):
    path = tmp_path / "results.txt"
    path.write_text("FAIL tests/test_known.py 5 rc=1 x\nFAIL tests/test_new.py 5 rc=1 y\nPASS tests/test_stale.py 5\n")
    known = tmp_path / "known.json"
    known.write_text('{"tests/test_known.py": "red on main", "tests/test_stale.py": "was red"}')
    monkeypatch.setattr(gate, "KNOWN", str(known))
    new, explained, stale = gate.reds([str(path)])
    assert new == ["tests/test_new.py"] and explained == ["tests/test_known.py"] and stale == ["tests/test_stale.py"]


def test_the_sampling_tests_are_real_files_and_join_when_generation_changes(monkeypatch):
    """TEST.681: tests that count what a few seeded bodies do name no changed module, so the gate lists them by name."""
    tests_dir = pathlib.Path(__file__).resolve().parent
    for name in gate.SAMPLE_TESTS:
        assert (tests_dir / f"{name}.py").exists(), name
    monkeypatch.setattr(gate, "_git", lambda *args: "src/planetgen/physics/surface_air.py\n")
    assert {f"tests/{name}.py" for name in gate.SAMPLE_TESTS} <= set(gate.gate_files())
    monkeypatch.setattr(gate, "_git", lambda *args: "docs/TODO.md\n")
    assert "tests/test_sheet_fill.py" not in gate.gate_files()


def test_the_gate_holds_every_file_of_the_pregate_set_and_the_train_fast_set(monkeypatch):
    """TEST.826: Trains 58 and 59 merged with two guards red because no gate ran them; every file of both pre-gate set files is in the gate list."""
    monkeypatch.setattr(gate, "_git", lambda *args: "docs/TODO.md\n")
    listed = set(gate.gate_files())
    heavy_or_census = [part for part in gate.SLOW_CENSUS]
    wanted = {path[len("src/"):] for path in gate.pregate._lines(gate.pregate.SET_FILE) + gate.pregate._lines(gate.pregate.TRAIN_SET_FILE)}
    wanted = {path for path in wanted if not any(part in path for part in heavy_or_census)}
    assert wanted and wanted <= listed
    assert "tests/test_no_todo_codes_shown.py" in listed and "tests/test_constants_completeness.py" in listed


def test_lanes_share_the_files_by_claiming_them_and_a_restarted_lane_takes_back_its_own(tmp_path):
    claims = str(tmp_path / "claims")
    assert gate.claim(claims, "tests/test_a.py", "lane-05")
    assert not gate.claim(claims, "tests/test_a.py", "lane-06")
    assert gate.claim(claims, "tests/test_a.py", "lane-05")
    assert gate.claim(claims, "tests/test_b.py", "lane-06")


def test_the_status_counts_done_failed_running_and_waiting_and_a_dead_lanes_claim_is_released(tmp_path):
    claims = str(tmp_path / "claims")
    results = tmp_path / "r.txt"
    results.write_text("PASS tests/test_a.py 5\nFAIL tests/test_b.py 5 rc=1 x\n")
    files = ["tests/test_a.py", "tests/test_b.py", "tests/test_c.py", "tests/test_d.py"]
    gate.claim(claims, "tests/test_c.py", "lane-07")
    found = gate.status(files, claims, [str(results)])
    assert found == {"done": ["tests/test_a.py"], "failed": ["tests/test_b.py"], "running": ["tests/test_c.py"], "waiting": ["tests/test_d.py"]}
    assert gate.release_stale(claims, files, {"tests/test_a.py", "tests/test_b.py"}, 3600) == []
    old = os.path.getmtime(gate._claim_path(claims, "tests/test_c.py")) - 7200
    os.utime(gate._claim_path(claims, "tests/test_c.py"), (old, old))
    assert gate.release_stale(claims, files, {"tests/test_a.py", "tests/test_b.py"}, 3600) == ["tests/test_c.py"]
    assert gate.status(files, claims, [str(results)])["waiting"] == ["tests/test_c.py", "tests/test_d.py"]


def test_two_lanes_running_on_one_claims_folder_run_each_file_once(tmp_path, monkeypatch):
    ran = []

    monkeypatch.setattr(gate, "run_pytest", lambda command, cwd, env, handle, limit: ran.append(command[3]) or 0)
    monkeypatch.setattr(gate, "DURATIONS", str(tmp_path / "d.json"))
    files = ["tests/test_a.py", "tests/test_b.py", "tests/test_c.py"]
    claims = str(tmp_path / "claims")
    gate.run(files, str(tmp_path / "r1.txt"), claims=claims, owner="one", say=lambda line: None)
    gate.run(files, str(tmp_path / "r2.txt"), claims=claims, owner="two", say=lambda line: None)
    assert sorted(ran) == files
    assert gate.status(files, claims, [str(tmp_path / "r1.txt"), str(tmp_path / "r2.txt")])["done"] == files


def test_learning_with_replace_keeps_the_longest_pass_so_a_skipped_database_run_does_not_win(tmp_path, monkeypatch):
    durations = tmp_path / "d.json"
    durations.write_text('{"tests/test_db.py": 6.0}')
    monkeypatch.setattr(gate, "DURATIONS", str(durations))
    first, second = tmp_path / "a.txt", tmp_path / "b.txt"
    first.write_text("PASS tests/test_db.py 2400\nFAIL tests/test_x.py 9 rc=1 y\n")
    second.write_text("PASS tests/test_db.py 30\nPASS tests/test_y.py 12\n")
    gate.learn([str(first), str(second)], replace=True)
    kept = gate._load(str(durations), {})
    assert kept == {"tests/test_db.py": 2400.0, "tests/test_y.py": 12.0}


def test_a_gate_with_a_slot_runs_its_pytest_on_that_slots_databases_with_at_most_three_workers(tmp_path, monkeypatch):
    """TEST.724: two gates on one machine each take a slot, so they never share a Redis database."""
    seen = []

    monkeypatch.setattr(gate, "run_pytest", lambda command, cwd, env, handle, limit: seen.append((command, env)) or 0)
    monkeypatch.setattr(gate, "DURATIONS", str(tmp_path / "d.json"))
    gate.run(["tests/test_a.py"], str(tmp_path / "r.txt"), workers=8, slot=2, say=lambda line: None)
    command, env = seen[0]
    assert env["PLANETGEN_TEST_REDIS_SLOT"] == "2" and command[command.index("-n") + 1] == "3"
    with pytest.raises(SystemExit):
        gate.run(["tests/test_a.py"], str(tmp_path / "r2.txt"), slot=9, say=lambda line: None)


def _spawn_log(tmp_path):
    return open(tmp_path / "log.txt", "w+", encoding="utf-8")


def test_a_run_that_ends_by_itself_gives_its_exit_code(tmp_path):
    with _spawn_log(tmp_path) as handle:
        code = gate.run_pytest([sys.executable, "-c", "print('done'); raise SystemExit(3)"], str(tmp_path), dict(os.environ), handle, limit=60, stall=60, poll=0.2)
    assert code == 3 and "done" in (tmp_path / "log.txt").read_text()


def test_a_run_whose_processes_all_sit_idle_is_stopped_with_what_each_was_waiting_on(tmp_path):
    """TEST.847: a controller idle with its workers gone or stuck is ended after the stall time, the processes it started with it, and the log says so."""
    marker = tmp_path / "child.pid"
    program = ("import subprocess, sys, time\n"
               f"child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(600)'])\n"
               f"open({str(marker)!r}, 'w').write(str(child.pid))\n"
               "time.sleep(600)\n")
    started = time.monotonic()
    with _spawn_log(tmp_path) as handle:
        code = gate.run_pytest([sys.executable, "-c", program], str(tmp_path), dict(os.environ), handle, limit=300, stall=2.0, poll=0.3)
    assert code == 125 and time.monotonic() - started < 60
    text = (tmp_path / "log.txt").read_text()
    assert "gate stopped this run" in text and "process" in text
    child = int(marker.read_text())
    time.sleep(0.5)
    assert not pathlib.Path(f"/proc/{child}").exists() or "Z" in pathlib.Path(f"/proc/{child}/stat").read_text().rsplit(")", 1)[1].split()[0]


def test_a_busy_run_is_not_stalled_and_one_past_its_limit_is_ended_with_its_children(tmp_path):
    program = "while True:\n    sum(range(10000))\n"
    with _spawn_log(tmp_path) as handle:
        code = gate.run_pytest([sys.executable, "-c", program], str(tmp_path), dict(os.environ), handle, limit=3, stall=1.0, poll=0.3)
    assert code == 124 and "gave up after 3 s" in (tmp_path / "log.txt").read_text()


def test_a_file_of_the_needs_root_list_runs_under_sudo_only_when_the_gate_is_not_root(monkeypatch):
    """TEST.966: the deploy-script tests expect the user a server runs them as; the gate runs them as root when it is not root itself."""
    assert gate.needs_root("tests/test_deploy_scripts.py", listed={"tests/test_deploy_scripts.py"}) is (os.geteuid() != 0)
    monkeypatch.setattr(gate.os, "geteuid", lambda: 1001)
    assert gate.needs_root("tests/test_deploy_scripts.py", listed={"tests/test_deploy_scripts.py"})
    assert not gate.needs_root("tests/test_other.py", listed={"tests/test_deploy_scripts.py"})
    assert gate.needs_root("tests/test_deploy_scripts.py"), "the shipped list names the file"
    monkeypatch.setattr(gate.os, "geteuid", lambda: 0)
    assert not gate.needs_root("tests/test_deploy_scripts.py", listed={"tests/test_deploy_scripts.py"})
    plain = gate.pytest_command("tests/test_x.py", 3, 5400, 1500)
    rooted = gate.pytest_command("tests/test_x.py", 3, 5400, 1500, as_root=True, env={"PLANETGEN_DATA_DIR": "/d", "HOME": "/home/u"})
    assert rooted[:2] == ["sudo", "env"] and rooted[-len(plain):] == plain
    assert "PLANETGEN_DATA_DIR=/d" in rooted and "HOME=/home/u" in rooted and "PYTHONDONTWRITEBYTECODE=1" in rooted
    assert "USER=root" in rooted and "LOGNAME=root" in rooted and rooted.index("USER=root") > rooted.index("HOME=/home/u")


def test_refresh_follows_a_run_on_main(tmp_path, monkeypatch):
    path = tmp_path / "r.txt"
    path.write_text("FAIL tests/test_new.py 5 rc=1 boom\nFAIL tests/test_known.py 5 rc=1 x\nPASS tests/test_stale.py 5\nPASS tests/test_other.py 5\n")
    known = tmp_path / "known.json"
    known.write_text('{"tests/test_known.py": "kept word for word", "tests/test_stale.py": "was red", "tests/test_not_run.py": "no result"}')
    monkeypatch.setattr(gate, "KNOWN", str(known))
    result, added, dropped = gate.refresh([str(path)], "the full run of 12-31")
    assert added == ["tests/test_new.py"] and dropped == ["tests/test_stale.py"]
    assert result["tests/test_known.py"] == "kept word for word" and "tests/test_not_run.py" in result
    assert result["tests/test_new.py"] == "red on main in the full run of 12-31: rc=1 boom"
    assert gate._load(str(known), {}) == {"tests/test_known.py": "kept word for word", "tests/test_stale.py": "was red", "tests/test_not_run.py": "no result"}
