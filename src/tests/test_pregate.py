"""TEST.720: the pre-gate quick lane (`scripts/pregate.py`) finds what it is there to find."""

import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import pregate  # noqa: E402


def _git(repo, *args):
    return subprocess.run(["git", *args], cwd=repo, check=True, capture_output=True, text=True).stdout


def _repo(tmp_path):
    _git(tmp_path, "init", "-q", "-b", "main")
    _git(tmp_path, "config", "user.email", "t@example.com")
    _git(tmp_path, "config", "user.name", "t")
    (tmp_path / "a.txt").write_text("one\n")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-q", "-m", "base")


def test_a_function_defined_twice_in_a_changed_file_is_named(tmp_path, monkeypatch):
    (tmp_path / "m.py").write_text("def _duration(x):\n    return x\n\n\ndef other():\n    pass\n\n\ndef _duration(y):\n    return y\n")
    monkeypatch.setattr(pregate, "ROOT", tmp_path)
    found = pregate.duplicate_definitions(["m.py"])
    assert found == ["m.py: _duration at lines 1 and 9"]


def test_overloads_property_setters_and_registered_functions_are_not_duplicates(tmp_path, monkeypatch):
    (tmp_path / "m.py").write_text(
        "import typing\n\n\n@typing.overload\ndef f(a): ...\n\n\n@typing.overload\ndef f(a, b): ...\n\n\n"
        "class C:\n    @property\n    def v(self):\n        return 1\n\n    @v.setter\n    def v(self, x):\n        pass\n"
    )
    monkeypatch.setattr(pregate, "ROOT", tmp_path)
    assert pregate.duplicate_definitions(["m.py"]) == []


def test_a_conflict_with_the_base_is_found_and_a_clean_merge_is_not(tmp_path, monkeypatch):
    _repo(tmp_path)
    monkeypatch.setattr(pregate, "ROOT", tmp_path)
    _git(tmp_path, "checkout", "-q", "-b", "feature")
    (tmp_path / "a.txt").write_text("feature\n")
    _git(tmp_path, "commit", "-q", "-am", "feature")
    _git(tmp_path, "checkout", "-q", "main")
    assert pregate.merges_cleanly("main") == (True, [])
    (tmp_path / "a.txt").write_text("main\n")
    _git(tmp_path, "commit", "-q", "-am", "main moves")
    _git(tmp_path, "checkout", "-q", "feature")
    clean, files = pregate.merges_cleanly("main")
    assert clean is False and files == ["a.txt"]


def test_generated_files_stale_only_in_the_merge_are_found(tmp_path, monkeypatch):
    _repo(tmp_path)
    monkeypatch.setattr(pregate, "ROOT", tmp_path)
    script = tmp_path / "scripts" / "regenerate_generated.py"
    script.parent.mkdir()
    script.write_text(
        "import pathlib, sys\n"
        "root = pathlib.Path(__file__).resolve().parents[1]\n"
        "total = sum(int(p.read_text()) for p in sorted(root.glob('src_*.txt')))\n"
        "ok = (root / 'copy.txt').read_text().strip() == str(total)\n"
        "sys.exit(0 if ok else 1)\n")
    (tmp_path / "src_a.txt").write_text("1\n")
    (tmp_path / "copy.txt").write_text("1\n")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-q", "-m", "generator")
    _git(tmp_path, "checkout", "-q", "-b", "feature")
    (tmp_path / "src_b.txt").write_text("1\n")
    (tmp_path / "copy.txt").write_text("2\n")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-q", "-m", "feature adds a source")
    _git(tmp_path, "checkout", "-q", "main")
    (tmp_path / "src_c.txt").write_text("1\n")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-q", "-m", "main adds another source, copy not touched")
    _git(tmp_path, "checkout", "-q", "feature")
    ok, _ = pregate.merged_generated_check("main")
    assert ok is False
    (tmp_path / "copy.txt").write_text("3\n")
    _git(tmp_path, "commit", "-q", "-am", "regenerate for the merge")
    assert pregate.merged_generated_check("main")[0] is True
    assert _git(tmp_path, "worktree", "list").count("\n") == 1


def test_the_set_files_name_real_test_files_and_the_prs_own_tests_are_added():
    fixed = pregate.test_files([])
    assert fixed and all((ROOT / name).exists() for name in fixed)
    assert "src/tests/test_american_spelling.py" in fixed
    added = pregate.test_files(["src/tests/test_pregate.py", "src/planetgen/util/log.py", "src/tests/test_does_not_exist.py"])
    assert "src/tests/test_pregate.py" in added and "src/tests/test_does_not_exist.py" not in added
    assert len(added) == len(set(added))


def test_the_schema_files_of_this_tree_pass_the_schema_step():
    """TEST.918: the body tables are what the declaration writes and every statement of both schema files is whole."""
    assert pregate.schema_problems() == []


def test_a_schema_that_does_not_load_is_named_with_the_servers_own_words(monkeypatch):
    """TEST.918, DB.139: the step loads the files the way the store does, so what it reports is what the server said."""
    monkeypatch.setattr(pregate, "SCHEMA_LOAD", "import sys\nsys.stderr.write('(1064, \"You have an error in your SQL syntax near and more\")')\nsys.exit(1)\n")
    found = [text for text in pregate.schema_problems() if text.startswith("the schema files did not load")]
    assert len(found) == 1 and "1064" in found[0] and "and more" in found[0]


def test_no_database_skips_the_load_and_says_so(monkeypatch, capsys):
    """TEST.918: a machine with no MySQL still gets the body-table check and is told the load was not done, not that it passed."""
    monkeypatch.setattr(pregate, "SCHEMA_LOAD", "print('NO-DATABASE refused')\nraise SystemExit(3)\n")
    assert [text for text in pregate.schema_problems() if "scratch database" in text] == []
    assert "were not loaded" in capsys.readouterr().out


def test_a_body_table_that_differs_from_the_declaration_is_named(tmp_path):
    """TEST.918: `build_body_tables.py --check` failing is reported by the step, with its own words."""
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts" / "build_body_tables.py").write_text("import sys\nprint('schema.sql differs from the declaration')\nsys.exit(1)\n")
    found = pregate.schema_problems(tmp_path)
    assert found and found[0].startswith("build_body_tables.py --check: schema.sql differs")


def test_a_no_release_pr_is_not_asked_for_a_note(monkeypatch):
    """OPS.423: `--allow-no-fragment` reaches `bump_version.py --check-pr`, and without it the note is required."""
    seen = []

    def fake(args, **kwargs):
        seen.append(list(args))
        return subprocess.CompletedProcess(args, 0, "", "")

    monkeypatch.setattr(pregate, "_run", fake)
    assert pregate.release_note_check("origin/main")[0] is True
    assert pregate.release_note_check("origin/main", allow_no_fragment=True)[0] is True
    assert "--allow-no-fragment" not in seen[0] and "--allow-no-fragment" in seen[1]
    assert seen[0][1:4] == ["scripts/bump_version.py", "--check-pr", "origin/main"]


def test_the_release_note_step_is_skipped_on_request_and_asked_otherwise(monkeypatch, capsys):
    """OPS.423: pr-tests.yml leaves the note to release-note.yml (which reads the `no-release` label), so `--skip-release-note` runs no note check."""
    calls = []
    monkeypatch.setattr(pregate, "release_note_check", lambda base, allow=False: calls.append((base, allow)) or (True, ""))
    monkeypatch.setattr(pregate, "changed_files", lambda base: [])
    monkeypatch.setattr(pregate, "merges_cleanly", lambda base: (True, []))
    monkeypatch.setattr(pregate, "duplicate_definitions", lambda files: [])
    monkeypatch.setattr(pregate, "merged_generated_check", lambda base: (True, ""))
    monkeypatch.setattr(pregate, "schema_problems", lambda *a, **k: [])
    monkeypatch.setattr(pregate, "_run", lambda args, **kwargs: subprocess.CompletedProcess(args, 0, "", ""))
    pregate.main(["--no-tests", "--skip-release-note"])
    assert calls == []
    assert "release-note" in capsys.readouterr().out
    pregate.main(["--no-tests", "--allow-no-fragment", "--base", "main"])
    assert calls == [("main", True)]


def test_the_pull_request_workflow_leaves_the_release_note_to_its_own_check():
    """OPS.423: the `pregate` job of pr-tests.yml passes `--skip-release-note`; release-note.yml reads the label."""
    text = (ROOT / ".github" / "workflows" / "pr-tests.yml").read_text(encoding="utf-8")
    assert "scripts/pregate.py --base origin/main --skip-release-note" in text
    assert "no-release" in (ROOT / ".github" / "workflows" / "release-note.yml").read_text(encoding="utf-8")


def test_a_red_main_already_has_does_not_fail_the_lane(tmp_path, monkeypatch):
    known = tmp_path / "known.json"
    known.write_text('{"tests/test_on_main.py": "red on main"}')
    monkeypatch.setattr(pregate, "KNOWN_REDS", known)
    output = "FAILED src/tests/test_on_main.py::test_a - boom\nERROR src/tests/test_on_main.py::test_b\nFAILED src/tests/test_mine.py::test_c - boom\n"
    assert pregate.new_reds(output) == (["tests/test_mine.py"], ["tests/test_on_main.py"])
    assert pregate.new_reds("FAILED src/tests/test_on_main.py::test_a") == ([], ["tests/test_on_main.py"])
    assert pregate.new_reds("no failures named") == ([], [])
