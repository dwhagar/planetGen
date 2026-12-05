"""The one named list of guard tests (TEST.895): `scripts/data/guard_tests.txt`.

A guard test is a static check that reads the source tree, the docs or the data as text (spelling, citations, wiring, registries, units). No list of
changed files selects one, yet any change can turn it red, so a train whose gate left one out merged it red (TEST.826, TEST.902). The list
is run whatever the change by `pytest --changed` (so `scripts/test.py changed`), by `scripts/train_gate.py files` and by `scripts/pick_tests.py`,
and never cut by a time limit. These tests keep the list whole: a test file that walks the tree must be on it.
"""

import os
import pathlib
import re
import sys

import pytest

import tests.depmap as depmap

TESTS = pathlib.Path(__file__).resolve().parent
ROOT = TESTS.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import pick_tests  # noqa: E402
import pregate  # noqa: E402
import train_gate  # noqa: E402

WALKS_THE_TREE = re.compile(r"rglob\(|os\.walk\(|\.glob\(|ls-files")
"""re.Pattern: How a test file shows that it reads the files of the tree: a directory walk, a glob or `git ls-files`."""


def _listed():
    return {name[len("src/"):] for name in pregate._lines(pregate.GUARD_FILE)}


def test_every_listed_guard_is_a_real_test_file():
    listed = _listed()
    assert listed, "the guard list is empty or missing"
    for name in sorted(listed):
        assert (TESTS.parent / name).exists(), f"{name} is on scripts/data/guard_tests.txt but is not a file"
    assert len(listed) == len(pregate._lines(pregate.GUARD_FILE)), "a file is listed twice"


def test_every_test_file_that_walks_the_tree_is_on_the_guard_list():
    listed = _listed()
    missing = sorted(f"tests/{path.name}" for path in TESTS.glob("test_*.py")
                     if WALKS_THE_TREE.search(path.read_text(encoding="utf-8", errors="ignore")) and f"tests/{path.name}" not in listed)
    assert not missing, f"add these to scripts/data/guard_tests.txt (a guard is never left to a list of changed files): {missing}"


def test_the_pregate_set_and_the_old_fixed_guards_are_on_the_list():
    listed = _listed()
    for name in pregate._lines(pregate.SET_FILE):
        assert name[len("src/"):] in listed, name
    for name in ("test_wiring_guard", "test_references", "test_golden_seed", "test_db_schema_current", "test_storage_checksum"):
        assert f"tests/{name}.py" in listed, name


def test_the_train_gate_holds_every_guard_even_one_the_census_would_leave_out(monkeypatch):
    monkeypatch.setattr(train_gate, "_git", lambda *args: "docs/TODO.md\n")
    held = set(train_gate.gate_files())
    assert _listed() <= held


def test_the_picker_names_every_guard_that_the_pregate_does_not_run():
    picked = {name[len("src/"):] for name, _reason in pick_tests.pick([], guards=pregate._lines(pregate.GUARD_FILE))}
    pregate_set = {name[len("src/"):] for name in pregate._lines(pregate.SET_FILE)}
    assert _listed() - pregate_set <= picked


def test_the_changed_selection_keeps_a_guard_whatever_changed_and_whatever_the_limit(tmp_path):
    guards = depmap.guard_files()
    assert "src/tests/test_wiring_guard.py" in guards
    nodeids = ["src/tests/test_wiring_guard.py::test_a", "src/tests/test_other.py::test_b"]
    data = {"format": depmap.FORMAT, "files": [], "tests": {n: {"f": [], "o": False, "s": 500.0} for n in nodeids}}
    chosen, _reason = depmap.select(data, {"docs/readme.md"}, nodeids)
    assert chosen == set()
    guard_ids = {n for n in nodeids if n.split("::", 1)[0] in guards}
    kept, left = depmap.limit_selection(data, nodeids, set(nodeids), guard_ids, 10)
    assert guard_ids <= kept and left == {"src/tests/test_other.py::test_b"}


def test_a_missing_guard_file_leaves_the_selection_empty_not_failed(tmp_path):
    assert depmap.guard_files(str(tmp_path / "none.txt")) == set()
