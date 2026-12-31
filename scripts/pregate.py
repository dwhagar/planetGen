#!/usr/bin/env python3
"""
The pre-gate quick lane (TEST.720): the checks that turned most PRs red this week, in minutes, before the long gate run.

    python scripts/pregate.py                     the lane against origin/main
    python scripts/pregate.py --base REF          against another base
    python scripts/pregate.py --no-tests          only the static checks (seconds)
    python scripts/pregate.py --allow-no-fragment for a `no-release` PR: the release-note step does not ask for a note
    python scripts/pregate.py --skip-release-note leave the release-note step to the check that owns it (release-note.yml)
    python scripts/pregate.py --workers 2         fewer test workers on a machine that is busy
    python scripts/pregate.py --list              the checks and the test files the lane runs

The author runs it before pushing and the gate runs it before the long run. It needs no database. Steps, each printed as `ok`
or `FAIL`, and the exit status is 1 when any failed:

1. merges: the PR head merges with the base without a conflict (`git merge-tree`); when every conflicted file is a generated
   one, it names `scripts/regenerate_generated.py --resolve` as the repair.
2. release-note: `bump_version.py --check-pr` (the note exists and is well formed). A `no-release` PR has no note by design (OPS.423):
   run it with `--allow-no-fragment`. The pull request check of `pr-tests.yml` passes `--skip-release-note` instead, because the
   `release-note.yml` check already makes this one check, reads the PR's `no-release` label and re-runs when the label changes.
3. duplicate-definitions: no module-level `def` or `class` defined twice in a changed file (the second silently replaces the first;
   OPS.142 shadowed `_duration` of the Queue page this way). pyflakes' F811 is not used: it flags every pytest fixture import.
4. ruff: undefined names and syntax errors (`F821`, `F822`, `F823`, `E9`) in the changed Python files.
5. generated: `scripts/regenerate_generated.py --check`, where the script exists, on the PR head and (TEST.738) on the merge of the PR head
   with the base: a generated file can be current on both sides and stale in the merge, because two PRs each changed a source the file is built from.
6. schema.sql (TEST.918): `scripts/build_body_tables.py --check`, and every statement of `schema.sql` and `control_schema.sql`, cut as the store
   cuts them, begins with a statement word and closes its parentheses.
7. tests: the files of `scripts/data/pregate_set.txt` (the reds that kept recurring: spelling, citations, settings, own log
   formatting, constants, docs links and index, wiring guard, architecture map, the release-note tool, TODO codes shown) plus the test files the PR
   edits, on every free core (with `--train` also the train fast set); a test that needs a database is skipped here. Tests that need MySQL, a browser
   or a real queue worker are the gate's long run.

The Train Manager's train pre-gate shares the lane: `--train` adds `scripts/data/train_fast_set.txt` (slower: it holds database tests,
which are skipped here for want of a database).
"""

import argparse
import ast
import collections
import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
"""pathlib.Path: The checkout the lane checks; every git command and test runs in it."""
SET_FILE = ROOT / "scripts" / "data" / "pregate_set.txt"
"""pathlib.Path: The test files the lane always runs (step 7)."""
TRAIN_SET_FILE = ROOT / "scripts" / "data" / "train_fast_set.txt"
"""pathlib.Path: The Train Manager's train fast set, added with `--train`."""
GUARD_FILE = ROOT / "scripts" / "data" / "guard_tests.txt"
"""pathlib.Path: The one named list of guard tests (TEST.895) that every selection runs whatever the change."""
GENERATED = ("docs/generated/", "docs/REFERENCES.", "docs/reference/references-data.json", "docs/references/",
             "docs/design/research/stand-in-values.md")
"""tuple: Path prefixes of files a script rebuilds, so a conflict in them is repaired by regenerating, not by hand."""


def _run(args, **kwargs):
    """Runs a command in the checkout; the finished process, its output kept as text."""
    return subprocess.run(args, cwd=ROOT, capture_output=True, text=True, **kwargs)


def _lines(path):
    """The test files a set file lists (blank lines and `#` comments skipped), repo-relative under `src/`."""
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.append(line if line.startswith("src/") else "src/" + line)
    return out


def changed_files(base):
    """Files changed on this branch since it left `base`, as repo-relative paths (deleted files left out)."""
    result = _run(["git", "diff", "--name-only", "--diff-filter=d", f"{base}...HEAD"])
    return [line for line in result.stdout.splitlines() if line]


def merges_cleanly(base):
    """`(ok, conflicted files)`: whether HEAD merges with `base` without a conflict."""
    result = _run(["git", "merge-tree", "--write-tree", "--name-only", base, "HEAD"])
    if result.returncode == 0:
        return True, []
    # With `--name-only`, a failed merge prints the tree, then the conflicted files, then a blank line and the messages.
    names = []
    for line in result.stdout.splitlines()[1:]:
        if not line.strip():
            break
        names.append(line.strip())
    return False, names


def merged_generated_check(base):
    """
    `(ok, text)`: whether the generated files are up to date in the merge of HEAD with `base` (TEST.738).

    The merge is built in a temporary detached worktree (`git merge-tree` writes the merged tree, `git commit-tree` makes it a commit) and the merged tree's own
    `scripts/regenerate_generated.py --check` runs there, so a stale copy that neither side shows is found before the train head is. A merge with a conflict is
    not checked here (step 1 reports it) and counts as ok.
    """
    tree = _run(["git", "merge-tree", "--write-tree", base, "HEAD"])
    if tree.returncode != 0:
        return True, "merge has conflicts, not checked"
    commit = _run(["git", "-c", "user.name=pregate", "-c", "user.email=pregate@localhost", "commit-tree", tree.stdout.split()[0], "-p", "HEAD", "-p", base, "-m", "pregate merge"])
    if commit.returncode != 0:
        return False, commit.stderr[-300:]
    with tempfile.TemporaryDirectory(prefix="pregate-merge-") as folder:
        work = pathlib.Path(folder) / "tree"
        added = _run(["git", "worktree", "add", "--detach", str(work), commit.stdout.strip()])
        if added.returncode != 0:
            return False, added.stderr[-300:]
        try:
            script = work / "scripts" / "regenerate_generated.py"
            if not script.exists():
                return True, "no script in the merge"
            gen = subprocess.run([sys.executable, str(script), "--check"], cwd=work, capture_output=True, text=True)
            return gen.returncode == 0, (gen.stdout + gen.stderr)[-600:]
        finally:
            _run(["git", "worktree", "remove", "--force", str(work)])


def release_note_check(base, allow_no_fragment=False):
    """`bump_version.py --check-pr` against the base: (ok, the end of its output). A `no-release` PR passes `allow_no_fragment`, so it is
    not asked for a note it is labelled not to have (OPS.423)."""
    command = [sys.executable, "scripts/bump_version.py", "--check-pr", base]
    if allow_no_fragment:
        command.append("--allow-no-fragment")
    note = _run(command)
    return note.returncode == 0, (note.stdout + note.stderr)[-600:]


def duplicate_definitions(files):
    """`['path: name at lines 91 and 332']` for each module-level def or class defined more than once in a changed file."""
    found = []
    for name in files:
        if not name.endswith(".py"):
            continue
        try:
            tree = ast.parse((ROOT / name).read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError):
            continue
        seen = collections.defaultdict(list)
        for node in tree.body:
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                continue
            # A definition decorated this way may repeat a name on purpose (a property setter, `typing.overload`, a
            # `register`ed dispatch case), so it is not counted.
            decorated = any(isinstance(d, ast.Attribute) or getattr(d, "id", "") in ("overload", "register") or getattr(getattr(d, "func", None), "id", "") == "register"
                            for d in node.decorator_list)
            if not decorated:
                seen[node.name].append(node.lineno)
        for key, lines in seen.items():
            if len(lines) > 1:
                found.append("%s: %s at lines %s" % (name, key, " and ".join(str(n) for n in lines)))
    return found


SCHEMA_LOAD = r"""
import os, sys, uuid
import pymysql
from planetgen.db import store

def setting(name, default):
    return os.environ.get("PLANETGEN_TEST_MYSQL_" + name, os.environ.get("PLANETGEN_MYSQL_" + name, default))

server = dict(host=setting("HOST", "127.0.0.1"), port=int(setting("PORT", 3306)), user=setting("USER", "planetgen"), password=setting("PASSWORD", ""))
name = "planetgen_pregate_" + uuid.uuid4().hex[:12]
try:
    admin = pymysql.connect(**server)
except pymysql.err.OperationalError as error:
    print("NO-DATABASE " + str(error))
    sys.exit(3)
try:
    admin.cursor().execute("CREATE DATABASE `%s`" % name)
    config = store.MySQLConfig(database=name, **server)
    try:
        store.get_connection(config).close()
        store.get_control_connection(config, ensure_schema=True).close()
    finally:
        store.close_pool(config)
finally:
    admin.cursor().execute("DROP DATABASE IF EXISTS `%s`" % name)
    admin.close()
"""
"""str: What loads both schema files the way the store does (`Connection.executescript`, which the server splits, DB.139) into a database of its own and drops it."""


def schema_problems(root=None):
    """`['what is wrong']` with the schema files of the tree at `root` (TEST.918), found before any gate: `scripts/build_body_tables.py --check`
    (the body tables `schema.sql` holds are what `body_fields.py` writes), then `schema.sql` and `control_schema.sql` loaded into a scratch
    database by the store's own code, the code that loads them on every real database (DB.139: the server cuts the script, so a check that cut it
    here would test a splitter nothing uses). Train 73's first head passed the pre-gate with a `;` inside a column comment and every database
    test failed in setup. When no database answers, the load is skipped and the step says so; the body-table check still runs."""
    root = pathlib.Path(root) if root else ROOT
    problems = []
    check = subprocess.run([sys.executable, str(root / "scripts" / "build_body_tables.py"), "--check"], cwd=root, capture_output=True, text=True)
    if check.returncode != 0:
        problems.append("build_body_tables.py --check: " + (check.stdout + check.stderr).strip()[-400:])
    load = subprocess.run([sys.executable, "-c", SCHEMA_LOAD], cwd=root, env=dict(os.environ, PYTHONPATH=str(root / "src")), capture_output=True, text=True)
    if load.returncode == 3:
        print("schema.sql: no database answered, so the schema files were not loaded (%s)" % load.stdout.strip()[:200])
    elif load.returncode != 0:
        problems.append("the schema files did not load into a scratch database: " + (load.stderr.strip() or load.stdout.strip())[-500:])
    return problems


def step(label, ok, detail=""):
    """Prints one step's line, `ok` or `FAIL` (with `detail` under a failed one), and gives `ok` back."""
    print("%-22s %s%s" % (label, "ok" if ok else "FAIL", ("\n" + detail.rstrip()) if detail and not ok else ""))
    return ok


def test_files(changed, train=False):
    """The pytest files this lane runs: the fixed set, with `train` the train fast set, and the PR's own edited test files."""
    wanted = _lines(SET_FILE) + (_lines(TRAIN_SET_FILE) if train else [])
    wanted += [name for name in changed if name.startswith("src/tests/test_") and name.endswith(".py")]
    out, seen = [], set()
    for name in wanted:
        if name not in seen and (ROOT / name).exists():
            seen.add(name)
            out.append(name)
    return out


KNOWN_REDS = ROOT / "scripts" / "data" / "known_reds.json"
"""pathlib.Path: The test files that are red on a clean main (train_gate.py refresh keeps it from the full run on main)."""


def failing_files(output):
    """The test files (`tests/test_x.py`, as the known-red list names them) that pytest's `FAILED` and `ERROR` lines name."""
    found = set()
    for line in output.splitlines():
        match = re.match(r"^(?:FAILED|ERROR) (?:src/)?(tests/test_\w+\.py)", line)
        if match:
            found.add(match.group(1))
    return sorted(found)


def new_reds(output):
    """`(new, known)`: the failing test files the known-red list does not name, and those it does. A red that main has is not this change's."""
    try:
        listed = json.loads(KNOWN_REDS.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        listed = {}
    failing = failing_files(output)
    return [f for f in failing if f not in listed], [f for f in failing if f in listed]


def main(argv=None):
    """Runs the steps against the base and prints a line for each; with `--list` prints the changed files' count and the
    test files instead. Gives 1 when a step failed, 0 otherwise."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--base", default="origin/main", help="the branch to compare with (default origin/main)")
    parser.add_argument("--no-tests", action="store_true", help="only the static checks")
    parser.add_argument("--workers", default="auto", help="pytest-xdist workers for the tests step (default auto)")
    parser.add_argument("--train", action="store_true", help="also the Train Manager's train fast set (slower: it holds database tests)")
    parser.add_argument("--allow-no-fragment", action="store_true", help="a `no-release` PR: the release-note step does not require a note (OPS.423)")
    parser.add_argument("--skip-release-note", action="store_true",
                        help="leave the release-note step to release-note.yml, which reads the `no-release` label (used by pr-tests.yml)")
    parser.add_argument("--list", action="store_true", help="print the checks and the test files, run nothing")
    args = parser.parse_args(argv)
    changed = changed_files(args.base)
    tests = test_files(changed, args.train)
    if args.list:
        print("changed files: %d\n%s" % (len(changed), "\n".join(tests)))
        return 0
    results = []

    clean, conflicted = merges_cleanly(args.base)
    hint = ""
    if not clean:
        generated = [name for name in conflicted if name.startswith(GENERATED)]
        hint = "conflicts in: %s" % ", ".join(conflicted)
        if conflicted and len(generated) == len(conflicted):
            hint += "\nall generated: python scripts/regenerate_generated.py --resolve"
    results.append(step("merges with " + args.base, clean, hint))

    if args.skip_release_note:
        print("%-22s skipped (release-note.yml checks it and reads the no-release label)" % "release-note")
    else:
        ok, text = release_note_check(args.base, args.allow_no_fragment)
        results.append(step("release-note", ok, text))

    dups = duplicate_definitions(changed)
    results.append(step("duplicate-definitions", not dups, "\n".join(dups)))

    py = [name for name in changed if name.endswith(".py")]
    if py:
        flags = ["check", "--select", "F821,F822,F823,E9", "--no-cache", "--output-format", "concise", *py]
        ruff = _run([sys.executable, "-m", "ruff", *flags])
        if "No module named" in ruff.stderr:
            try:
                ruff = _run(["ruff", *flags])
            except FileNotFoundError:
                ruff = None
        if ruff is None:
            print("%-22s skipped (ruff is not installed: pip install ruff)" % "ruff (names, syntax)")
        else:
            results.append(step("ruff (names, syntax)", ruff.returncode == 0, ruff.stdout[-800:] + ruff.stderr[-300:]))

    regenerate = ROOT / "scripts" / "regenerate_generated.py"
    if regenerate.exists():
        gen = _run([sys.executable, str(regenerate), "--check"])
        results.append(step("generated files", gen.returncode == 0, (gen.stdout + gen.stderr)[-600:]))
        ok, text = merged_generated_check(args.base)
        results.append(step("generated (merged)", ok, text + "\nrepair: merge %s, then python scripts/regenerate_generated.py, commit" % args.base))

    problems = schema_problems()
    results.append(step("schema.sql", not problems, "\n".join(problems)))

    if not args.no_tests and tests:
        # Without `PLANETGEN_REQUIRE_MYSQL` a test that needs the database skips instead of failing.
        env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
        env.pop("PLANETGEN_REQUIRE_MYSQL", None)
        run = subprocess.run([sys.executable, "-m", "pytest", *tests, "-n", args.workers, "-q", "-p", "no:cacheprovider", "--no-header", "-rfE", "--maxfail=25"],
                             cwd=ROOT, env=env, capture_output=True, text=True)
        tail = "\n".join(run.stdout.splitlines()[-25:])
        ok = run.returncode == 0
        if not ok:
            # A guard that main itself fails is main's red, not this change's: only a file the known-red list does not name fails the lane.
            new, known = new_reds(run.stdout)
            if known and not new:
                ok = True
                tail = "red on main already (scripts/data/known_reds.json), not this change's: " + ", ".join(known)
        results.append(step("tests (%d files)" % len(tests), ok, tail))
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
