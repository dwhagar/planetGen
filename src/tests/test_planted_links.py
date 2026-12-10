# tests/test_planted_links.py

"""
SEC.62: root (update.sh, a backup, a warm-up run as root) writes in folders that belong to the web server's user, and
whoever took over that user can leave a link under any name there. Each path below meets one: a link planted under the
name it opens (a lock, a fixed temporary name), or a link swapped in for each new temporary file the moment it is made.
The link's target must be neither made nor changed: a lock refuses the link, and a file is written under a new name
whose mode and owner are set through its descriptor, never by its name. The parity restore's own case is in
`test_backup_parity_part.py`.
"""

import json
import os
import pathlib
import sys
import tempfile
import threading
import types

import pytest

from planetgen import backup
from planetgen.admin import maintenance, updateguard
from planetgen.galaxy import field_job
from planetgen.generation import battery_digest_cache
from planetgen.queue import stopall
from planetgen.util import logpaths, settings, settings_writer
from planetgen.web.lib import tilecache

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "scripts"))

import build_fudge_table as builder  # noqa: E402

ROOT_ONLY = "root only\n"
"""str: What the swapped-in target holds (mode 0600): a file of root's alone."""


@pytest.fixture
def state(tmp_path, monkeypatch):
    """The state folder (the web user's on a server) with config.json in it; the targets go in `outside`, beside it."""
    folder = tmp_path / "state"
    folder.mkdir()
    (folder / "config.json").write_text('{"site_name": "Mine"}\n')
    (tmp_path / "outside").mkdir()
    monkeypatch.setenv("PLANETGEN_STATE_DIR", str(folder))
    monkeypatch.delenv(maintenance.FILE_ENV, raising=False)
    monkeypatch.delenv(updateguard.LOCK_ENV, raising=False)
    monkeypatch.setattr(logpaths, "CONFIG_PATH", str(folder / "config.json"))
    for variable in settings.env_names():
        monkeypatch.delenv(variable, raising=False)
    settings.reset_cache()
    yield folder
    settings.reset_cache()


@pytest.fixture
def swapped(tmp_path, monkeypatch):
    """`tempfile.mkstemp` as the web user would leave it while root writes: each new temporary name is swapped for a link to
    an existing file of root's alone the moment it is made (the descriptor still holds the file made). Yields that file."""
    target = tmp_path / "outside" / "root-only"
    target.parent.mkdir(exist_ok=True)
    target.write_text(ROOT_ONLY)
    target.chmod(0o600)
    made = tempfile.mkstemp

    def mkstemp(*args, **kwargs):
        descriptor, name = made(*args, **kwargs)
        os.unlink(name)
        os.symlink(target, name)
        return descriptor, name

    monkeypatch.setattr(tempfile, "mkstemp", mkstemp)
    return target


def _dangling(link, tmp_path):
    """A link at `link` to a file that does not exist yet, outside the folder: where root must make nothing. Returns the target."""
    target = tmp_path / "outside" / f"made-through-{os.path.basename(link)}"
    os.symlink(target, link)
    return target


def _untouched(target):
    """The swapped-in file holds what it held, with its mode."""
    assert target.read_text() == ROOT_ONLY and target.stat().st_mode & 0o777 == 0o600


# --- A link planted under the name that is opened ----------------------------------------

def test_root_taking_the_settings_lock_never_makes_what_a_planted_link_names(state, tmp_path):
    made = _dangling(state / "config.json.lock", tmp_path)
    with pytest.raises(settings_writer.SettingsWriteError, match="can't be used"):
        settings_writer.retire("update.sh", retired=())         # update.sh's `config retire`, which takes the lock at every update
    assert not os.path.lexists(made)


def test_root_taking_the_backup_lock_never_makes_what_a_planted_link_names(state, tmp_path):
    (state / "backups").mkdir(mode=0o700)
    made = _dangling(state / "backups" / ".lock", tmp_path)
    with pytest.raises(backup.BackupError, match="can't be used"):
        backup.take(["settings"], who="update.sh", reason="probe")
    assert not os.path.lexists(made)


def _raised_at_once(call, fifo):
    """What `call` (root taking a lock whose name holds a FIFO) raised, when it ended at once: the FIFO is never waited on
    (SEC.73). A call that waits is let go by opening the FIFO to read, so the test ends either way."""
    outcome = []

    def run():
        try:
            call()
        except Exception as exc:  # noqa: BLE001 -- what was raised is the test's to look at
            outcome.append(exc)
        else:
            outcome.append(None)

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    worker.join(10)
    waited = worker.is_alive()
    if waited:
        reader = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)         # the waiting open goes on
        worker.join(10)
        os.close(reader)
    assert not waited, "root waited on the FIFO planted under the lock's name"
    return outcome[0]


def test_root_taking_the_settings_lock_never_waits_on_a_planted_fifo(state):
    os.mkfifo(state / "config.json.lock")
    raised = _raised_at_once(lambda: settings_writer.retire("update.sh", retired=()), state / "config.json.lock")
    assert isinstance(raised, settings_writer.SettingsWriteError) and "can't be used" in str(raised)


def test_root_taking_the_backup_lock_never_waits_on_a_planted_fifo(state):
    (state / "backups").mkdir(mode=0o700)
    os.mkfifo(state / "backups" / ".lock")
    raised = _raised_at_once(lambda: backup.take(["settings"], who="update.sh", reason="probe"), state / "backups" / ".lock")
    assert isinstance(raised, backup.BackupError) and "can't be used" in str(raised)


def test_the_fudge_table_record_is_not_written_through_a_link_under_its_old_temporary_name(state, tmp_path):
    made = _dangling(state / "fudge-table.json.tmp", tmp_path)
    assert builder.record_inputs(True, ["a line"]) == str(state / "fudge-table.json")
    assert not os.path.lexists(made)
    assert not os.path.islink(state / "fudge-table.json")
    assert json.loads((state / "fudge-table.json").read_text())["lines"] == ["a line"]


def test_the_update_lock_is_not_written_through_a_link_under_its_old_temporary_name(state, tmp_path):
    made = _dangling(state / f"{updateguard.LOCK_NAME}.{os.getpid()}.tmp", tmp_path)
    updateguard._write_lock(os.getpid(), "update.sh", kept=False)
    assert not os.path.lexists(made)
    assert not os.path.islink(updateguard.lock_path()) and updateguard.read_lock()["pid"] == os.getpid()


def test_a_field_file_is_not_written_through_a_link_under_its_old_temporary_name(state, tmp_path):
    path = field_job.part_path("sig", 1)
    os.makedirs(os.path.dirname(path))
    made = _dangling(f"{path}.{os.getpid()}.tmp", tmp_path)
    field_job._write_atomic(path, b"{}")
    assert not os.path.lexists(made)
    assert open(path, "rb").read() == b"{}" and os.stat(path).st_mode & 0o777 == 0o644


# --- A link swapped in for each new temporary file ----------------------------------------

def test_atomic_write_sets_mode_and_owner_through_the_descriptor(state, swapped):
    backup.atomic_write(str(state / "written.json"), b"{}", mode=0o644)       # config.json's write, the update lock, the fudge record
    _untouched(swapped)


def test_a_backup_archive_is_written_through_its_descriptor(state, swapped):
    backup.take(["settings"], who="update.sh", reason="probe")
    _untouched(swapped)


def test_the_maintenance_switch_gets_its_mode_through_the_descriptor(state, swapped):
    maintenance.turn_on(by="update.sh")
    _untouched(swapped)


def test_the_stop_all_hold_gets_its_mode_through_the_descriptor(state, swapped):
    assert stopall._write_hold("update.sh")
    _untouched(swapped)


def test_the_kept_battery_digest_gets_its_mode_through_the_descriptor(state, swapped, tmp_path, monkeypatch):
    monkeypatch.setenv(battery_digest_cache.ENV, str(tmp_path / "digests"))
    result = types.SimpleNamespace(overall="digest", cases={})
    assert battery_digest_cache.digest(lambda: result, None, None) is result
    _untouched(swapped)


def test_a_tile_built_ahead_gets_its_mode_through_the_descriptor(tmp_path, swapped):
    assert tilecache._write_bytes(str(tmp_path / "tiles" / "node.bin"), b"tile", ahead=True)
    _untouched(swapped)
