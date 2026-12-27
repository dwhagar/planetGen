"""OPS.435: an update starts the job engine again only when the pull changed what the engine runs.

`engine_needs_restart` (scripts/deploy-common.sh) reads one list, `scripts/data/engine_unaffected_paths.txt` (pages, notes and tests), and answers yes for any other changed file, for a change it
cannot read, and no for a pull that changed nothing. The engine's `status` command is what the update asks before it starts an engine of its own for the warm-up.
"""

import os
import pathlib
import subprocess

import pytest

from planetgen.cli import engine
from planetgen.queue import runrecord, supervisor

REPO = pathlib.Path(__file__).resolve().parents[2]
LIST = REPO / "scripts" / "data" / "engine_unaffected_paths.txt"


def _git(repo, *args):
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True, text=True).stdout.strip()


def _checkout(tmp_path):
    """A small git checkout with the real list in place and one commit."""
    (tmp_path / "scripts" / "data").mkdir(parents=True)
    (tmp_path / "scripts" / "data" / LIST.name).write_text(LIST.read_text())
    for name in ("docs/design/a.md", "src/planetgen/queue/units.py", "src/planetgen/web/templates/index.html", "src/planetgen/web/app.py", "examples/systemd/planetgen-engine.service", "CHANGELOG.md"):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("one\n")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "-c", "user.name=t", "-c", "user.email=t@t", "add", "-A")
    _git(tmp_path, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "base")
    return _git(tmp_path, "rev-parse", "HEAD")


def _needs(tmp_path, before, after):
    """The status of `engine_needs_restart before after` (0 yes, 1 no)."""
    script = f'SCRIPT_DIR="{tmp_path}"; source "{REPO}/scripts/deploy-common.sh"; engine_needs_restart "{before}" "{after}"'
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, cwd="/").returncode


def _change(tmp_path, *names):
    for name in names:
        (tmp_path / name).write_text("two\n")
    _git(tmp_path, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qam", "change")
    return _git(tmp_path, "rev-parse", "HEAD")


@pytest.mark.parametrize("names", [("docs/design/a.md",), ("src/planetgen/web/templates/index.html",), ("CHANGELOG.md", "docs/design/a.md")])
def test_a_pull_of_pages_and_notes_leaves_the_engine_running(tmp_path, names):
    before = _checkout(tmp_path)
    assert _needs(tmp_path, before, _change(tmp_path, *names)) == 1


@pytest.mark.parametrize("names", [("src/planetgen/queue/units.py",), ("src/planetgen/web/app.py",), ("examples/systemd/planetgen-engine.service",),
                                   ("docs/design/a.md", "src/planetgen/queue/units.py")])
def test_a_pull_that_changed_what_the_engine_runs_restarts_it(tmp_path, names):
    before = _checkout(tmp_path)
    assert _needs(tmp_path, before, _change(tmp_path, *names)) == 0


def test_a_pull_that_brought_nothing_restarts_nothing_and_a_change_it_cannot_read_restarts(tmp_path):
    before = _checkout(tmp_path)
    assert _needs(tmp_path, before, before) == 1
    assert _needs(tmp_path, before, "0" * 40) == 0


def test_every_path_the_list_names_exists_so_it_cannot_go_stale():
    prefixes = [line.strip() for line in LIST.read_text().splitlines() if line.strip() and not line.startswith("#")]
    assert prefixes
    for prefix in prefixes:
        assert (REPO / prefix).exists(), f"{prefix} is on scripts/data/engine_unaffected_paths.txt and is not in the checkout"


def test_update_sh_stops_the_engine_after_the_drain_and_starts_it_before_the_guard_ends():
    text = (REPO / "update.sh").read_text()
    assert text.index("stop_engine_service") < text.index("run_warm_stage 1 2")
    assert text.index("start_engine_service") < text.index('update_guard end --pid "$$" && UPDATE_GUARD_HELD=0')
    assert "ENGINE_NOTE" in text.split("log_summary \"Update\"")[1].split("\n")[0]


def test_status_says_whether_an_engine_is_alive(redis_server, monkeypatch, capsys):
    connection = supervisor.redisqueue.connect(redis_server)
    connection.delete(runrecord.supervisor_alive_key())
    assert engine.main(["status", "--url", redis_server]) == 1
    connection.hset(runrecord.supervisor_alive_key(), mapping={"pid": os.getpid()})
    connection.expire(runrecord.supervisor_alive_key(), 30)
    try:
        assert engine.main(["status", "--url", redis_server]) == 0
    finally:
        connection.delete(runrecord.supervisor_alive_key())
