# tests/test_unit_debug_links.py

"""
SEC.65 and SEC.66: the `unit-debug` folder (`planetgen.queue.attemptlog`) is inside the log folder, which the web server's group may change
(2770), and the stack file an attempt leaves is named in its ledger row, which the web user can write (it has the database password). A
process that keeps a stack, prunes the folder or writes a restarted attempt's debug log, root's included, must never write, truncate or
remove what a link there points at, never work in a folder swapped for a link, and never copy into a debug log a file a row names.

Each test plants the link (or the row) and checks that the file beside the log folder, one only its owner may read and write, is left as
it was; the last two check what must not change (a stack is still kept, the folder still keeps only its newest files).
"""

import os
import pathlib
import stat
from types import SimpleNamespace
from unittest import mock

import pytest

from planetgen.queue import attemptlog


@pytest.fixture
def logs(tmp_path, monkeypatch):
    """The log folder (`PLANETGEN_LOG_DIR`) and, beside it, `outside` holding `secret`, a file only its owner may read and write."""
    folder = tmp_path / "logs"
    folder.mkdir()
    monkeypatch.setenv("PLANETGEN_LOG_DIR", str(folder))
    outside = tmp_path / "outside"
    outside.mkdir()
    secret = outside / "secret"
    secret.write_text("only root's\n")
    os.chmod(secret, 0o600)
    return folder, outside, secret


def _untouched(outside, secret, also=()):
    assert secret.read_text() == "only root's\n"
    assert stat.S_IMODE(os.stat(secret).st_mode) == 0o600
    assert sorted(os.listdir(outside)) == sorted(["secret", *also]), "nothing was made or removed there"


def _restarted(row, number=2, before=None):
    return SimpleNamespace(row=row, number=number, previous=lambda: before)


def _capture(attempt):
    with attemptlog.capture(mock.MagicMock(), attempt, "run-1", 3, "u0", "retry") as written:
        return written


def test_a_stack_file_is_never_written_through_a_link_at_its_name(logs):
    folder, outside, secret = logs
    (folder / "unit-debug").mkdir()
    os.symlink(secret, folder / "unit-debug" / "job7-attempt2-stack.txt")
    assert attemptlog.keep_stack(7, 2, "Traceback: the stack of attempt 2") is None
    _untouched(outside, secret)


def test_a_stack_file_is_never_written_into_a_folder_swapped_for_a_link(logs):
    folder, outside, secret = logs
    os.symlink(outside, folder / "unit-debug")
    assert attemptlog.keep_stack(8, 2, "a stack") is None
    _untouched(outside, secret)


def test_the_prune_never_removes_the_files_of_a_folder_swapped_for_a_link(logs, monkeypatch):
    folder, outside, secret = logs
    monkeypatch.setattr(attemptlog, "KEEP_FILES", 1)
    names = [f"program{number}" for number in range(4)]
    for name in names:
        (outside / name).write_text("root's\n")
    os.symlink(outside, folder / "unit-debug")
    attemptlog.keep_stack(9, 2, "a stack")
    _untouched(outside, secret, also=names)


def test_a_restarted_attempts_debug_log_never_goes_into_a_folder_swapped_for_a_link(logs, monkeypatch):
    folder, outside, secret = logs
    monkeypatch.setattr(attemptlog, "KEEP_FILES", 1)
    os.symlink(outside, folder / "unit-debug")
    assert _capture(_restarted(7)) is None
    _untouched(outside, secret)


def test_a_restarted_attempts_debug_log_never_copies_a_file_its_row_names(logs):
    folder, outside, secret = logs
    row = {"outcome": "failed", "ended_at": None, "error_kind": "crash", "error_text": "boom", "stack_file": str(secret)}
    written = _capture(_restarted(7, before=row))
    text = pathlib.Path(written).read_text()
    assert "only root's" not in text
    assert "attempt 1 ended failed" in text, "the row's own words are still there"


def test_a_restarted_attempts_debug_log_still_opens_with_the_stack_the_attempt_before_it_kept(logs):
    folder, outside, secret = logs
    kept = attemptlog.keep_stack(8, 1, "Traceback: the stack of attempt 1")
    assert kept == str(folder / "unit-debug" / "job8-attempt1-stack.txt")
    row = {"outcome": "failed", "ended_at": None, "error_kind": "crash", "error_text": "boom", "stack_file": kept}
    text = pathlib.Path(_capture(_restarted(8, before=row))).read_text()
    assert f"=== its stack ({kept}):\nTraceback: the stack of attempt 1" in text


def test_the_folder_still_keeps_only_its_newest_files_and_a_link_goes_without_its_target(logs, monkeypatch):
    folder, outside, secret = logs
    monkeypatch.setattr(attemptlog, "KEEP_FILES", 2)
    debug = folder / "unit-debug"
    debug.mkdir()
    os.symlink(secret, debug / "job1-attempt1-stack.txt")
    os.utime(debug / "job1-attempt1-stack.txt", (1, 1), follow_symlinks=False)
    for number in (2, 3):
        assert attemptlog.keep_stack(number, 1, f"stack {number}") == str(debug / f"job{number}-attempt1-stack.txt")
    assert sorted(os.listdir(debug)) == ["job2-attempt1-stack.txt", "job3-attempt1-stack.txt"]
    assert (debug / "job3-attempt1-stack.txt").read_text() == "stack 3"
    _untouched(outside, secret)
