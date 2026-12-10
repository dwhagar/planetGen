# tests/test_depmap.py

"""The change-based test selection (TEST.139): the map, the selection rules, and a real recording."""

import json
import os
import subprocess
import sys
import textwrap

import pytest

from tests import depmap


def _map(tests, files):
    return {"format": depmap.FORMAT, "files": files,
            "tests": {nodeid: {"f": [files.index(f) for f in used], "o": opaque, "s": 1.0}
                      for nodeid, (used, opaque) in tests.items()}}


FILES = ["src/planetgen/a.py", "src/planetgen/b.py", "src/tests/test_a.py", "src/tests/test_b.py", "src/html/x.html"]
DATA = _map({
    "src/tests/test_a.py::test_one": (["src/tests/test_a.py", "src/planetgen/a.py"], False),
    "src/tests/test_b.py::test_two": (["src/tests/test_b.py", "src/planetgen/b.py", "src/html/x.html"], False),
    "src/tests/test_b.py::test_cli": (["src/tests/test_b.py"], True),
}, FILES)
ALL = list(DATA["tests"])


def test_a_change_selects_the_tests_that_used_the_file():
    chosen, _ = depmap.select(DATA, {"src/planetgen/a.py"}, ALL)
    assert chosen == {"src/tests/test_a.py::test_one", "src/tests/test_b.py::test_cli"}  # the second is opaque


def test_a_template_a_test_opened_selects_it():
    chosen, _ = depmap.select(DATA, {"src/html/x.html"}, ALL)
    assert "src/tests/test_b.py::test_two" in chosen and "src/tests/test_a.py::test_one" not in chosen


def test_a_changed_test_file_selects_all_its_tests():
    chosen, _ = depmap.select(DATA, {"src/tests/test_b.py"}, ALL)
    assert chosen == {"src/tests/test_b.py::test_two", "src/tests/test_b.py::test_cli"}


def test_a_test_that_starts_a_subprocess_depends_on_the_program():
    chosen, _ = depmap.select(DATA, {"src/planetgen/unrelated.py"}, ALL)
    assert chosen == {"src/tests/test_b.py::test_cli"}
    assert depmap.select(DATA, {"docs/readme.md"}, ALL)[0] == set()


def test_a_test_the_map_has_not_seen_is_always_selected():
    chosen, _ = depmap.select(DATA, {"docs/readme.md"}, ALL + ["src/tests/test_new.py::test_x"])
    assert chosen == {"src/tests/test_new.py::test_x"}


def test_a_change_to_the_test_setup_or_no_map_selects_everything():
    for name in ("src/tests/conftest.py", "pytest.ini", "src/tests/fixtures/old_schemas/v60.sql", "src/tests/db_support.py"):
        assert depmap.select(DATA, {name}, ALL)[0] == set(ALL), name
    assert depmap.select(None, {"docs/readme.md"}, ALL)[0] == set(ALL)


def test_merging_keeps_unrun_tests_and_drops_deleted_files():
    old = _map({"src/tests/test_a.py::test_one": (["src/planetgen/a.py"], False),
                "src/tests/gone.py::test_old": (["src/planetgen/b.py"], False)}, FILES)
    merged = depmap.merge_map(old, {"src/tests/test_b.py::test_two": ({"src/planetgen/c.py"}, True, 2.5)},
                              lambda name: name != "src/tests/gone.py")
    assert set(merged["tests"]) == {"src/tests/test_a.py::test_one", "src/tests/test_b.py::test_two"}
    entry = merged["tests"]["src/tests/test_b.py::test_two"]
    assert entry["o"] is True and [merged["files"][i] for i in entry["f"]] == ["src/planetgen/c.py"]


def test_the_importers_of_a_changed_module_are_found_through_import_statements():
    found = depmap.importers_of({"src/planetgen/util/draw.py"})
    assert any(name.startswith("src/planetgen/") for name in found["src/planetgen/util/draw.py"])
    assert all(name.endswith(".py") for name in found["src/planetgen/util/draw.py"])


def test_a_changed_package_init_reaches_whatever_imports_inside_the_package():
    found = depmap.importers_of({"src/planetgen/names/__init__.py"})
    assert "src/tests/test_names.py" in found["src/planetgen/names/__init__.py"]


GATE_LOGS = ("PLANETGEN_PROGRESS_LOG", "PLANETGEN_FAILURE_LOG")
"""tuple[str]: The variables by which `scripts/test.py` names its run's logs to the tests it starts. A pytest run that a test starts for a project of its own is not part of that run."""


@pytest.mark.parametrize("under_a_gate", [False, True], ids=["run alone", "inside a run of scripts/test.py"])
def test_a_recorded_run_lists_the_files_the_test_used(tmp_path, monkeypatch, under_a_gate):
    """Runs a three-test project (one fails) with --record-deps in a child pytest and reads the map it wrote: the
    failing test is not in it (a file outside the repository is not listed, so this proves that the plugin
    loads, records and writes, not what it lists).

    TEST.894: the child is a run of its own project, so it is started without the logs of the run this test is part of. Inside a run of `scripts/test.py` it inherited `PLANETGEN_PROGRESS_LOG`, and the
    plugin, which adds the passes that log carries to the map it writes (`depmap._carried`, TEST.694), wrote every test the gate had passed so far into the child's map: the test failed in every gate
    whose list held this file and passed when run alone. The second case names such a log in the environment."""
    if not hasattr(sys, "monitoring"):
        pytest.skip("recording needs Python 3.12 or later")
    if under_a_gate:
        gate_log = tmp_path / "gate-progress.jsonl"
        gate_log.write_text("".join(json.dumps(line) + "\n" for line in (
            {"kind": "test", "nodeid": "src/tests/test_of_the_gate.py::test_passed_earlier", "outcome": "passed", "seconds": 1.5, "worker": "gw0"},
            {"kind": "deps", "nodeid": "src/tests/test_of_the_gate.py::test_passed_earlier", "files": ["src/planetgen/util/draw.py"], "opaque": False})))
        monkeypatch.setenv("PLANETGEN_PROGRESS_LOG", str(gate_log))
        assert "src/tests/test_of_the_gate.py::test_passed_earlier" in depmap._carried(), "the case needs a log whose pass the plugin would carry"
    else:
        monkeypatch.delenv("PLANETGEN_PROGRESS_LOG", raising=False)
    (tmp_path / "helper.py").write_text("def twice(x):\n    return 2 * x\n")
    (tmp_path / "data.txt").write_text("hi")
    (tmp_path / "test_sample.py").write_text(textwrap.dedent("""
        import helper
        def test_calls_the_helper():
            assert helper.twice(2) == 4
        def test_reads_a_file():
            assert open(__file__.replace("test_sample.py", "data.txt")).read() == "hi"
        def test_fails():
            assert helper.twice(2) == 5
        """))
    (tmp_path / "conftest.py").write_text(
        "import sys\nsys.path.insert(0, %r)\npytest_plugins = ('tests.depmap',)\n" % str(depmap.ROOT + "/src"))
    out = tmp_path / "map.json"
    subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(tmp_path), "--record-deps",
                    "--deps-file", str(out), "--rootdir", str(tmp_path)], cwd=tmp_path, check=False,
                   capture_output=True, env={name: value for name, value in os.environ.items() if name not in GATE_LOGS})
    data = json.loads(out.read_text())
    assert data["format"] == depmap.FORMAT
    assert sorted(name.split("::")[1] for name in data["tests"]) == ["test_calls_the_helper", "test_reads_a_file"]


def test_the_time_limit_keeps_the_earlier_failures_then_whole_files_in_order_and_counts_what_it_leaves_out(tmp_path):
    """TEST.722: the failed tests always run; the rest of the selection is taken in collection order while the recorded seconds fit."""
    timed = {"src/tests/test_a.py::a1": 10.0, "src/tests/test_a.py::a2": 10.0, "src/tests/test_b.py::b1": 30.0,
             "src/tests/test_c.py::c1": 1.0, "src/tests/test_d.py::d1": 5.0}
    data = {"format": depmap.FORMAT, "files": [], "tests": {nodeid: {"f": [], "o": False, "s": seconds} for nodeid, seconds in timed.items()}}
    ordered = list(timed)
    kept, left = depmap.limit_selection(data, ordered, set(ordered), {"src/tests/test_d.py::d1"}, 30.0)
    assert kept == {"src/tests/test_d.py::d1", "src/tests/test_a.py::a1", "src/tests/test_a.py::a2"}      # 5 + 10 + 10; b1 (30) does not fit
    assert left == {"src/tests/test_b.py::b1", "src/tests/test_c.py::c1"}     # c1 would fit, but the list ends at the first one that does not
    kept, left = depmap.limit_selection(data, ordered, {"src/tests/test_b.py::b1"}, {"src/tests/test_b.py::b1"}, 1.0)
    assert kept == {"src/tests/test_b.py::b1"} and not left      # a failure stays whatever it costs
    kept, left = depmap.limit_selection(None, ["x::1", "x::2", "x::3"], {"x::1", "x::2", "x::3"}, set(), 2.0)
    assert len(kept) == 2 and len(left) == 1     # no map: a test counts one second
    nodeids = tmp_path / "nodeids.txt"
    nodeids.write_text("a::one\n\nb::two\n")
    assert depmap.read_also_run(str(nodeids)) == {"a::one", "b::two"} and depmap.read_also_run(str(tmp_path / "absent")) == set()


def test_changed_with_also_run_and_a_time_limit_runs_the_failures_and_leaves_out_what_does_not_fit(tmp_path):
    """TEST.722, end to end: a real pytest session with `--changed`, `--also-run` and `--time-limit`."""
    (tmp_path / "test_x.py").write_text("def test_failed_before():\n    pass\n\ndef test_other():\n    pass\n")
    (tmp_path / "conftest.py").write_text(
        "import sys\nsys.path.insert(0, %r)\npytest_plugins = ('tests.depmap',)\n" % str(depmap.ROOT + "/src"))
    mapfile = tmp_path / "map.json"
    mapfile.write_text(json.dumps({"format": depmap.FORMAT, "files": ["test_x.py"], "tests": {
        "test_x.py::test_failed_before": {"f": [0], "o": False, "s": 50.0}, "test_x.py::test_other": {"f": [0], "o": False, "s": 50.0}}}))
    also = tmp_path / "also.txt"
    also.write_text("test_x.py::test_failed_before\n")
    out = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(tmp_path), "--changed", "HEAD",
                          "--also-run", str(also), "--time-limit", "10", "--deps-file", str(mapfile), "--rootdir", str(tmp_path)],
                         cwd=tmp_path, check=False, capture_output=True, text=True).stdout
    assert "1 passed" in out and "1 deselected" in out, out


def test_a_resumed_run_keeps_the_map_entries_of_the_tests_it_skipped():
    """TEST.152: a resumed run runs only the tests that had not passed, so the map it writes holds the old entries of the
    rest and the fresh entry of what ran now."""
    old = _map({"src/tests/test_a.py::test_one": (["src/planetgen/a.py"], False),
                "src/tests/test_a.py::test_two": (["src/planetgen/a.py"], False),
                "src/tests/test_b.py::test_two": (["src/planetgen/b.py"], False)}, FILES)
    merged = depmap.merge_map(old, {"src/tests/test_b.py::test_two": ({"src/planetgen/a.py"}, False, 3.0)}, lambda name: True)
    assert set(merged["tests"]) == set(old["tests"])
    assert merged["tests"]["src/tests/test_a.py::test_one"] == old["tests"]["src/tests/test_a.py::test_one"]
    assert [merged["files"][i] for i in merged["tests"]["src/tests/test_b.py::test_two"]["f"]] == ["src/planetgen/a.py"]


def test_the_check_of_a_resumed_run_says_it_covers_only_the_tests_that_ran(tmp_path, monkeypatch):
    skip = tmp_path / "x.skip"
    skip.write_text(json.dumps(["a::one", "a::two", "b::three"]))

    class Config:
        def __init__(self, path):
            self.path = path

        def getoption(self, name, default=None):
            return self.path if name == "--skip-passed" else default

    assert depmap._resumed_count(Config(str(skip))) == 3
    assert depmap._resumed_count(Config(None)) == 0
    assert depmap._resumed_count(Config(str(tmp_path / "missing.skip"))) == 0
    note = depmap.resumed_note(3)
    assert "resumed" in note and "3 tests" in note and "only the tests that ran now" in note
    monkeypatch.setattr(depmap, "PROOF_PATH", str(tmp_path / "proof.json"))
    depmap._record_proof(10, 1, ["a::one"], resumed=True)
    depmap._record_proof(10, 0, [])
    runs = json.loads((tmp_path / "proof.json").read_text())["runs"]
    assert runs[0]["resumed"] is True and "resumed" not in runs[1]
