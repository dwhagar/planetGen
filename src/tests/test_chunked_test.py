# tests/test_chunked_test.py
"""The chunked runner (`scripts/chunked_test.py`): a restart of the box costs the chunk in flight, not the chunks that finished."""
import importlib.util
import json
import os
import subprocess

import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "..", "scripts", "chunked_test.py")


@pytest.fixture()
def chunked(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("chunked_test", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "CHUNK_DIR", str(tmp_path))
    return module


class Fake:
    """A stand-in for `subprocess.run`: the exit code each chunk's command gets, and the commands it was asked to run."""

    def __init__(self, codes=None):
        self.codes, self.calls, self.environments = codes or {}, [], []

    def __call__(self, command, cwd=None, env=None, stdout=None, stderr=None, text=None):
        key = " ".join(command[2:5])
        self.calls.append(command)
        self.environments.append(env)
        code = next((c for k, c in self.codes.items() if k in key), 0)
        return subprocess.CompletedProcess(command, code, stdout=f"line\nPASS {key}\n", stderr=None)


def test_every_area_then_the_browser_is_a_chunk_and_each_runs_resumed_on_a_slot(chunked):
    assert chunked.default_chunks() == [f"area:{a}" for a in chunked.AREAS] + ["browser"]
    command = chunked.command_of("area:db", 3)
    assert command[2:] == ["area", "db", "--resume", "--slot", "3"]
    assert chunked.command_of("area:nothing", 0) is None and chunked.command_of("pytest", 0) is None


def test_a_second_run_skips_the_chunks_that_finished_and_runs_the_rest(chunked):
    first = Fake()
    assert chunked.run("r", ["area:web", "area:db"], runner=first) == 0
    assert len(first.calls) == 2
    # the box restarted before the third chunk was kept: only it is run again
    second = Fake()
    assert chunked.run("r", ["area:web", "area:db", "area:ops"], runner=second) == 0
    assert [c[2:4] for c in second.calls] == [["area", "ops"]]
    assert all("--resume" in c for c in second.calls)


def test_a_failed_chunk_counts_as_finished_and_makes_the_run_red(chunked):
    fake = Fake({"area web": 1})
    assert chunked.run("r", ["area:web", "area:db"], runner=fake) == 1
    again = Fake()
    assert chunked.run("r", ["area:web", "area:db"], runner=again) == 1 and again.calls == []
    assert chunked.finished("r")["area:web"]["rc"] == 1
    assert chunked.status("r", ["area:web", "area:db"]).splitlines()[0].startswith("FAIL  area:web")


def test_a_chunk_that_was_stopped_is_not_kept_and_runs_again(chunked):
    assert chunked.run("r", ["area:web", "area:db"], runner=Fake({"area web": 130})) == 3
    assert "area:web" not in chunked.finished("r") and "area:db" in chunked.finished("r")
    retry = Fake()
    assert chunked.run("r", ["area:web", "area:db"], runner=retry) == 0
    assert [c[2:4] for c in retry.calls] == [["area", "web"]]


def test_chunks_at_once_each_take_a_slot_of_their_own_and_a_failure_log_of_their_own(chunked):
    fake = Fake()
    assert chunked.run("r", ["area:web", "area:db", "browser"], parallel=3, runner=fake) == 0
    slots = sorted(int(c[c.index("--slot") + 1]) for c in fake.calls)
    assert slots == [0, 1, 2]
    logs = {env["PLANETGEN_TEST_FAILURES_FILE"] for env in fake.environments}
    assert len(logs) == 3


def test_fresh_forgets_what_finished(chunked):
    chunked.run("r", ["area:web"], runner=Fake())
    again = Fake()
    chunked.run("r", ["area:web"], fresh=True, runner=again)
    assert len(again.calls) == 1


def test_a_half_written_record_line_is_ignored(chunked):
    os.makedirs(chunked.CHUNK_DIR, exist_ok=True)
    with open(chunked.record_path("r"), "w", encoding="utf-8") as handle:
        handle.write(json.dumps({"chunk": "area:web", "rc": 0, "seconds": 1, "last": "PASS"}) + "\n" + '{"chunk": "area:d')
    assert list(chunked.finished("r")) == ["area:web"]
