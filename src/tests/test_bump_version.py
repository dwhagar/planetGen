# tests/test_bump_version.py

"""
Tests for `scripts/bump_version.py`, which stamps `changes/` release notes
into a real version after merge (see `changes/README.md`). Each test builds
a tiny stand-in repo in `tmp_path` holding just the three places a version
lives, so nothing here touches the real checkout's files.
"""

import importlib.util
import io
import json
import os
import re
import shutil
import subprocess

import pytest

# Same two-levels-up convention test_version_sync.py uses (src layout).
REPO_ROOT = os.path.join(os.path.dirname(__file__), "..", "..")

_spec = importlib.util.spec_from_file_location(
    "bump_version", os.path.join(REPO_ROOT, "scripts", "bump_version.py"))
bump_version = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bump_version)

@pytest.fixture(autouse=True)
def _no_revision_hold(monkeypatch):
    """The tests below describe the normal scheme; the hold has its own."""
    monkeypatch.setattr(bump_version, "REVISION_HOLD", False)


HEADLINE = "**Headline:** A thing works better.\n\n"
FIXED_NOTE = HEADLINE + "### Fixed\n- Fixed a thing.\n"
ADDED_NOTE = HEADLINE + "### Added\n- Added a thing.\n"


def _make_repo(root, version="1.2.3"):
    os.makedirs(os.path.join(root, os.path.dirname(bump_version.VERSION_FILE)))
    os.makedirs(os.path.join(root, "changes"))
    with open(os.path.join(root, bump_version.VERSION_FILE), "w") as f:
        f.write(f'"""Docstring."""\n\n__version__ = "{version}"\n\nREPO_URL = "x"\n')
    with open(os.path.join(root, "README.md"), "w") as f:
        f.write(f"# Title\n\n**Version:** {version} &middot; [Changelog](CHANGELOG.md)\n")
    with open(os.path.join(root, "CHANGELOG.md"), "w") as f:
        f.write(f"# Changelog\n\n## [{version}] - 2026-01-01\n\n### Fixed\n- Old fix.\n")
    with open(os.path.join(root, "changes", "README.md"), "w") as f:
        f.write("# Pending release notes\n")
    _make_suffix_sources(root)
    return root


SUFFIX = "+db7.gen1.api2"
"""str: The local suffix the stand-in repo's sources make (OPS.64)."""


def _make_suffix_sources(root):
    """The three places the suffix is read from: a migration revision (its id is the schema version), the epochs and the API version."""
    for path, text in ((bump_version.MIGRATIONS_DIR + "/0006_a.py", ""), (bump_version.MIGRATIONS_DIR + "/0007_b.py", ""),
                       (bump_version.EPOCHS_FILE, json.dumps({"epochs": [{"epoch": 1}]})),
                       (bump_version.API_VERSION_FILE, "API_VERSION = 2\n")):
        full = os.path.join(root, path)
        if not os.path.exists(full):
            os.makedirs(os.path.dirname(full), exist_ok=True)
            with open(full, "w") as f:
                f.write(text)


def _note(root, name, body):
    with open(os.path.join(root, "changes", name), "w") as f:
        f.write(body)


def _git(root, *args):
    subprocess.run(["git", *args], cwd=root, check=True, capture_output=True)


def _init_git(root):
    _git(root, "init", "-q", "-b", "main")
    _git(root, "config", "user.email", "t@example.com")
    _git(root, "config", "user.name", "t")
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "base")


def _read(root, path):
    with open(os.path.join(root, path)) as f:
        return f.read()


needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git not installed")


@pytest.mark.parametrize("level, expected", [
    ("patch", "1.3.4"), ("minor", "1.3.4"), ("major", "2.0.4"),
])
def test_next_version(level, expected):
    assert bump_version.next_version("1.2.3", level) == expected


def test_stamp_updates_all_three_places_and_removes_the_note(tmp_path):
    root = _make_repo(str(tmp_path))
    _note(root, "thing.patch.md", FIXED_NOTE)

    assert bump_version.stamp(root, date="2026-02-02") == ["1.3.4"]

    assert f'__version__ = "1.3.4{SUFFIX}"' in _read(root, bump_version.VERSION_FILE)
    assert f"**Version:** 1.3.4{SUFFIX} &middot;" in _read(root, "README.md")
    changelog = _read(root, "CHANGELOG.md")
    assert changelog.startswith(
        f"# Changelog\n\n## [1.3.4{SUFFIX}] - 2026-02-02\n\n**Headline:** A thing works better.\n\n### Fixed\n- Fixed a thing.\n\n## [1.2.3]")
    assert not os.path.exists(os.path.join(root, "changes", "thing.patch.md"))
    assert os.path.exists(os.path.join(root, "changes", "README.md"))
    assert bump_version.current_versions(root) == {
        bump_version.VERSION_FILE: "1.3.4" + SUFFIX, "README.md": "1.3.4" + SUFFIX, "CHANGELOG.md": "1.3.4" + SUFFIX}


def test_each_note_gets_its_own_release(tmp_path):
    root = _make_repo(str(tmp_path))
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    _note(root, "b-feature.minor.md", ADDED_NOTE)

    # No git here, so filename order decides.
    assert bump_version.stamp(root, date="2026-02-02") == ["1.3.4", "1.4.5"]
    changelog = _read(root, "CHANGELOG.md")
    assert changelog.index("## [1.4.5") < changelog.index("## [1.3.4") < changelog.index("## [1.2.3]")


def test_no_notes_is_a_no_op(tmp_path):
    root = _make_repo(str(tmp_path))
    before = _read(root, "CHANGELOG.md")
    assert bump_version.stamp(root) == []
    assert _read(root, "CHANGELOG.md") == before


def test_dry_run_changes_nothing(tmp_path):
    root = _make_repo(str(tmp_path))
    _note(root, "thing.patch.md", FIXED_NOTE)
    assert bump_version.stamp(root, dry_run=True) == ["1.3.4"]
    assert '__version__ = "1.2.3"' in _read(root, bump_version.VERSION_FILE)
    assert os.path.exists(os.path.join(root, "changes", "thing.patch.md"))


@pytest.mark.parametrize("name, body, complaint", [
    ("thing.md", FIXED_NOTE, "isn't named"),
    ("thing.bugfix.md", FIXED_NOTE, "isn't named"),
    ("thing.patch.md", "", "is empty"),
    ("thing.patch.md", "- no heading\n", "must start with a Headline"),
    ("thing.patch.md", "### Fixed\n- no headline\n", "must start with a Headline"),
    ("thing.patch.md", "**Headline:**\n### Fixed\n- empty headline\n", "must start with a Headline"),
    ("thing.patch.md", HEADLINE + "- no heading\n", "must start with a section heading"),
    ("thing.patch.md", HEADLINE + "### Fixes\n- typo'd section\n", "use one of"),
    ("thing.patch.md", HEADLINE + "## [9.9.9] - 2026-01-01\n### Fixed\n- x\n", "'#'/'##' heading"),
])
def test_bad_notes_are_rejected_before_anything_is_stamped(tmp_path, name, body, complaint):
    root = _make_repo(str(tmp_path))
    _note(root, "good.patch.md", FIXED_NOTE)
    _note(root, name, body)
    with pytest.raises(bump_version.BumpError, match=complaint):
        bump_version.stamp(root)
    assert '__version__ = "1.2.3"' in _read(root, bump_version.VERSION_FILE)


def test_refuses_to_stamp_when_the_three_places_already_disagree(tmp_path):
    root = _make_repo(str(tmp_path))
    with open(os.path.join(root, "README.md"), "w") as f:
        f.write("**Version:** 1.2.2\n")
    _note(root, "thing.patch.md", FIXED_NOTE)
    with pytest.raises(bump_version.BumpError, match="disagree"):
        bump_version.stamp(root)


@needs_git
def test_notes_are_released_in_merge_order_and_committed(tmp_path):
    root = _make_repo(str(tmp_path))
    _init_git(root)
    # "z-..." merges first, so it must get the lower version despite sorting last by name.
    _note(root, "z-first.patch.md", FIXED_NOTE)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "first")
    _note(root, "a-second.minor.md", ADDED_NOTE)
    _git(root, "add", "-A")
    env_date = {**os.environ, "GIT_COMMITTER_DATE": "2030-01-01T00:00:00Z"}
    subprocess.run(["git", "commit", "-q", "-m", "second"], cwd=root, check=True, env=env_date)

    assert bump_version.stamp(root, date="2026-02-02", commit=True) == ["1.3.4", "1.4.5"]

    log = subprocess.run(["git", "log", "--format=%s", "-2"], cwd=root,
                         check=True, capture_output=True, text=True).stdout.split("\n")
    assert log[:2] == ["Release 1.4.5 (a-second)", "Release 1.3.4 (z-first)"]
    status = subprocess.run(["git", "status", "--porcelain"], cwd=root,
                            check=True, capture_output=True, text=True).stdout
    assert status == ""


@needs_git
def test_check_pr_passes_a_pr_that_only_adds_a_note(tmp_path):
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    _note(root, "feature.patch.md", FIXED_NOTE)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "feature")
    assert bump_version.check_pr(root, "main") == []


@needs_git
def test_check_pr_rejects_a_major_note_while_the_revision_is_on_hold(tmp_path, monkeypatch):
    monkeypatch.setattr(bump_version, "REVISION_HOLD", True)
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    _note(root, "feature.major.md", ADDED_NOTE)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "feature")
    problems = bump_version.check_pr(root, "main")
    assert any("'major' note" in p and "on hold" in p for p in problems)


@needs_git
def test_check_pr_rejects_a_hand_bumped_version(tmp_path):
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    _note(root, "feature.patch.md", FIXED_NOTE)
    bump_version.apply_release(root, "1.3.4", "2026-02-02", FIXED_NOTE)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "old-style bump")
    problems = bump_version.check_pr(root, "main")
    assert len(problems) == 3
    assert all("no longer bump the version" in p for p in problems)


@needs_git
def test_check_pr_requires_a_note_unless_allowed(tmp_path):
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    with open(os.path.join(root, "other.txt"), "w") as f:
        f.write("x")
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "no note")
    assert any("adds no release note" in p for p in bump_version.check_pr(root, "main"))
    assert bump_version.check_pr(root, "main", allow_no_fragment=True) == []


def test_real_pending_notes_are_valid():
    """Catches a malformed note in a PR during the normal test run, before merge."""
    bump_version.find_fragments(REPO_ROOT)


# -- BUILD counts releases; the TODO counters only allocate IDs ------------------------------

def _todo_map(root, next_free, todo_ids=()):
    """A stand-in docs/plan/todo-number-map.md (and docs/TODO.md)."""
    os.makedirs(os.path.join(root, "docs", "plan"), exist_ok=True)
    rows = "".join(f"| {cat} | {cat}.{n} |\n" for cat, n in next_free.items())
    with open(os.path.join(root, bump_version.TODO_MAP_FILE), "w") as f:
        f.write("# Map\n\n## Next free IDs\n\n| Category | Next free ID |\n|---|---|\n" + rows)
    with open(os.path.join(root, bump_version.TODO_FILE), "w") as f:
        f.write("# TODO\n\n" + "".join(f"- [ ] **{i} Something**\n" for i in todo_ids))


def _all_next_free(**overrides):
    table = {cat: 1 for cat in bump_version.TODO_CATEGORIES}
    table.update(overrides)
    return table


def test_build_goes_up_by_one_on_every_release_and_never_resets(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _todo_map(root, _all_next_free(UX=5, API=9, DB=13))  # the counters no longer matter
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    _note(root, "b-feature.minor.md", ADDED_NOTE)
    _note(root, "c-break.major.md", ADDED_NOTE)
    assert bump_version.stamp(root, date="2026-02-02") == ["1.3.4", "1.4.5", "2.0.6"]
    assert f'__version__ = "2.0.6{SUFFIX}"' in _read(root, bump_version.VERSION_FILE)


def test_a_stale_next_free_table_is_rejected(tmp_path):
    root = _make_repo(str(tmp_path))
    _todo_map(root, _all_next_free(MAP=5), ["MAP.5"])
    _note(root, "thing.patch.md", FIXED_NOTE)
    with pytest.raises(bump_version.BumpError, match="next free MAP ID is MAP.5"):
        bump_version.todo_counters(root)


def test_a_missing_category_row_is_rejected(tmp_path):
    root = _make_repo(str(tmp_path))
    table = _all_next_free()
    del table["POP"]
    _todo_map(root, table)
    with pytest.raises(bump_version.BumpError, match="no row for POP"):
        bump_version.todo_counters(root)


def test_real_todo_counters_are_consistent():
    """The real 'Next free IDs' table covers every category and is ahead of docs/TODO.md."""
    assert sum(bump_version.todo_counters(REPO_ROOT).values()) > 0


def test_revision_hold_keeps_the_revision_and_treats_major_as_minor(tmp_path, monkeypatch):
    monkeypatch.setattr(bump_version, "REVISION_HOLD", True)
    assert bump_version.next_version("8.0.711", "patch") == "8.0.712"
    assert bump_version.next_version("8.0.711", "minor") == "8.0.712"
    assert bump_version.next_version("8.0.711", "major") == "8.0.712"

    root = _make_repo(str(tmp_path), version="8.0.711")
    _note(root, "a-feature.minor.md", ADDED_NOTE)
    _note(root, "b-fix.patch.md", FIXED_NOTE)
    assert bump_version.stamp(root, date="2026-02-02") == ["8.0.712", "8.0.713"]
    changelog = _read(root, "CHANGELOG.md")
    assert changelog.index("## [8.0.713") < changelog.index("## [8.0.712") < changelog.index("## [8.0.711")
    assert f'__version__ = "8.0.713{SUFFIX}"' in _read(root, bump_version.VERSION_FILE)


def test_merge_bodies_puts_new_bullets_first_in_each_section():
    merged = bump_version.merge_bodies(
        "### Added\n- New.\n### Fixed\n- New fix.\n",
        "\n\n### Fixed\n- Old fix.\n### Changed\n- Old change.\n")
    assert merged == ("### Added\n- New.\n\n### Fixed\n- New fix.\n- Old fix.\n\n"
                      "### Changed\n- Old change.")


def test_a_headline_line_leads_the_note_and_lands_under_the_release_heading(tmp_path):
    root = _make_repo(str(tmp_path))
    _note(root, "thing.minor.md", "**Headline:** The map opens on the biggest group.\n\n### Added\n- Added a thing.\n")
    bump_version.stamp(root, date="2026-02-02")
    changelog = _read(root, bump_version.CHANGELOG_FILE)
    assert (f"## [1.3.4{SUFFIX}] - 2026-02-02\n\n**Headline:** The map opens on the biggest group.\n\n### Added"
            in changelog)


@pytest.mark.parametrize("body, complaint", [
    ("**Headline:** Only a headline.\n", "no section"),
    ("**Headline:** Then bullets.\n- no heading\n", "must start with a section heading"),
    ("**Headline:**\n### Fixed\n- x\n", "must start with a Headline"),
])
def test_a_headline_still_needs_a_section_after_it(tmp_path, body, complaint):
    root = _make_repo(str(tmp_path))
    _note(root, "thing.patch.md", body)
    with pytest.raises(bump_version.BumpError, match=complaint):
        bump_version.stamp(root)


def test_merge_bodies_keeps_the_newest_headline():
    merged = bump_version.merge_bodies(
        "**Headline:** New one.\n\n### Added\n- New.\n",
        "\n\n**Headline:** Old one.\n\n### Added\n- Old.\n")
    assert merged == "**Headline:** New one.\n\n### Added\n- New.\n- Old."
    assert bump_version.merge_bodies("### Added\n- New.\n", "\n**Headline:** Old one.\n### Added\n- Old.\n") \
        .startswith("**Headline:** Old one.\n\n### Added")


# -- the generator epoch (OPS.56) ----------------------------------------------------------------

GENERATION_NOTE = FIXED_NOTE.rstrip("\n") + "\ngeneration-output: changed\n"


def _epochs(root, count, pending=False):
    os.makedirs(os.path.join(root, bump_version.GOLDEN_DIR), exist_ok=True)
    entries = [{"epoch": n, "first_release": None, "reason": "r"} for n in range(1, count + 1)]
    if pending:
        entries[-1]["pending"] = True
    with open(os.path.join(root, bump_version.EPOCHS_FILE), "w") as f:
        json.dump({"epochs": entries}, f, indent=2)


def _golden(root, text):
    with open(os.path.join(root, bump_version.GOLDEN_DIR, "sector.txt"), "w") as f:
        f.write(text)


def _epoch_repo(tmp_path):
    root = _make_repo(str(tmp_path))
    _epochs(root, 1)
    _golden(root, "one")
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    return root


def _commit(root, note=None):
    if note:
        _note(root, "feature.patch.md", note)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "change")


@needs_git
def test_check_pr_passes_golden_epoch_and_note_line_together(tmp_path):
    root = _epoch_repo(tmp_path)
    _golden(root, "two")
    _epochs(root, 2, pending=True)
    _commit(root, GENERATION_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
def test_check_pr_passes_a_pr_that_touches_none_of_them(tmp_path):
    root = _epoch_repo(tmp_path)
    _commit(root, FIXED_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
@pytest.mark.parametrize("golden, epoch, line", [
    (True, False, False),
    (True, True, False),
    (True, False, True),
    (False, True, True),
    (False, True, False),
    (False, False, True),
])
def test_check_pr_no_longer_pairs_the_golden_files_the_epoch_and_the_note_line(tmp_path, golden, epoch, line):
    """OPS.258, testing mode: a PR may say `generation-output: changed` with no golden files and no epoch bump, and any other
    mix; the golden files are renewed once at the 8.1 release gate."""
    root = _epoch_repo(tmp_path)
    if golden:
        _golden(root, "two")
    if epoch:
        _epochs(root, 2, pending=True)
    _commit(root, GENERATION_NOTE if line else FIXED_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
def test_check_pr_rejects_a_jump_of_two_epochs(tmp_path):
    root = _epoch_repo(tmp_path)
    _golden(root, "two")
    _epochs(root, 3, pending=True)
    _commit(root, GENERATION_NOTE)
    assert any("by one at most" in p for p in bump_version.check_pr(root, "main"))


def _no_golden_repo(tmp_path):
    root = _make_repo(str(tmp_path))
    _epochs(root, 1)
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    return root


@needs_git
def test_the_pr_that_adds_the_first_golden_files_needs_no_epoch_bump(tmp_path):
    root = _no_golden_repo(tmp_path)
    _golden(root, "one")
    _commit(root, FIXED_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
def test_the_pr_that_adds_the_counter_is_not_held_to_the_rule(tmp_path):
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    _epochs(root, 1)
    _golden(root, "one")
    _commit(root, FIXED_NOTE)
    assert bump_version.check_pr(root, "main") == []


def test_stamping_a_generation_note_names_the_release_of_the_pending_epoch(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _epochs(root, 2, pending=True)
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    _note(root, "b-change.patch.md", GENERATION_NOTE)
    bump_version.stamp(root, date="2026-02-02", out=io.StringIO())
    epochs = json.load(open(os.path.join(root, bump_version.EPOCHS_FILE)))["epochs"]
    assert epochs[1]["first_release"] == "1.4.5" and "pending" not in epochs[1]   # the second note's release
    assert epochs[0]["first_release"] is None


def test_the_real_epoch_file_is_well_formed_and_the_accessor_reads_it():
    from planetgen.util import generator_epoch

    assert generator_epoch.generator_epoch() == len(generator_epoch.epoch_history()) >= 1
    assert generator_epoch.first_release(1) is None
    with pytest.raises(ValueError):
        generator_epoch.first_release(0)


# -- the stages an epoch changed (GEN.764) ------------------------------------------------------

def _epochs_with_stages(root, affects):
    """Epoch 2 pending, as a change would leave it, in a file that lists the stages."""
    entries = [{"epoch": 1, "first_release": None, "reason": "r", "affects": []},
               {"epoch": 2, "first_release": None, "pending": True, "reason": "r"}]
    if affects is not None:
        entries[1]["affects"] = affects
    with open(os.path.join(root, bump_version.EPOCHS_FILE), "w") as f:
        json.dump({"stages": ["plan", "scatter", "fill", "population"], "epochs": entries}, f, indent=2)


@needs_git
def test_an_epoch_names_the_stages_it_changed(tmp_path):
    root = _epoch_repo(tmp_path)
    _epochs_with_stages(root, ["fill"])
    _golden(root, "two")
    _commit(root, GENERATION_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
@pytest.mark.parametrize("affects", [None, [], ["nonsense"], ["fill", "sky"]])
def test_an_epoch_without_a_valid_affects_list_is_refused(tmp_path, affects):
    root = _epoch_repo(tmp_path)
    _epochs_with_stages(root, affects)
    _golden(root, "two")
    _commit(root, GENERATION_NOTE)
    problems = bump_version.check_pr(root, "main")
    assert len(problems) == 1 and "epoch 2" in problems[0] and "affects" in problems[0], problems


# -- the API version (API.4) ---------------------------------------------------------------------

API_NOTE = FIXED_NOTE.rstrip("\n") + "\napi-version: changed\n"


def _api(root, version, rows, pending=False):
    """Writes `API_VERSION = version` and a history of `rows` rows (the last one `pending` when asked)."""
    os.makedirs(os.path.join(root, os.path.dirname(bump_version.API_VERSION_FILE)), exist_ok=True)
    os.makedirs(os.path.join(root, os.path.dirname(bump_version.API_VERSIONS_FILE)), exist_ok=True)
    with open(os.path.join(root, bump_version.API_VERSION_FILE), "w") as f:
        f.write(f'"""Docstring."""\n\nAPI_VERSION = {version}\n')
    entries = [{"version": n, "first_release": "1.0.%d" % n, "items": ["API.1"], "summary": "s", "changes": []}
               for n in range(1, rows + 1)]
    if pending:
        entries[-1].update({"first_release": None, "pending": True})
    with open(os.path.join(root, bump_version.API_VERSIONS_FILE), "w") as f:
        json.dump({"versions": entries}, f, indent=2)


def _api_repo(tmp_path):
    root = _make_repo(str(tmp_path))
    _api(root, 3, 3)
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    return root


@needs_git
def test_check_pr_passes_an_api_bump_with_its_row_and_note_line(tmp_path):
    root = _api_repo(tmp_path)
    _api(root, 4, 4, pending=True)
    _commit(root, API_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
def test_check_pr_passes_a_pr_that_leaves_the_api_alone(tmp_path):
    root = _api_repo(tmp_path)
    _commit(root, FIXED_NOTE)
    assert bump_version.check_pr(root, "main") == []


@needs_git
@pytest.mark.parametrize("raised, row, line, missing", [
    (True, False, False, "must end at the API version 4"),
    (True, True, False, "api-version: changed"),
    (False, False, True, "API_VERSION raised"),
])
def test_check_pr_rejects_a_partial_api_change(tmp_path, raised, row, line, missing):
    root = _api_repo(tmp_path)
    if raised or row:
        _api(root, 4 if raised else 3, 4 if row else 3, pending=row)
    _commit(root, API_NOTE if line else FIXED_NOTE)
    problems = bump_version.check_pr(root, "main")
    assert problems and missing in " ".join(problems)


@needs_git
def test_check_pr_rejects_a_history_that_does_not_end_at_the_api_version(tmp_path):
    root = _api_repo(tmp_path)
    _api(root, 5, 4, pending=True)
    _commit(root, API_NOTE)
    assert "must end at the API version 5" in " ".join(bump_version.check_pr(root, "main"))


@needs_git
def test_check_pr_requires_the_new_api_row_to_be_pending(tmp_path):
    root = _api_repo(tmp_path)
    _api(root, 4, 4, pending=False)
    _commit(root, API_NOTE)
    assert "pending" in " ".join(bump_version.check_pr(root, "main"))


def test_stamping_an_api_note_names_the_release_of_the_pending_row(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _api(root, 3, 3, pending=True)
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    _note(root, "b-api.patch.md", API_NOTE)
    bump_version.stamp(root, date="2026-02-02", out=io.StringIO())
    rows = json.load(open(os.path.join(root, bump_version.API_VERSIONS_FILE)))["versions"]
    assert rows[2]["first_release"] == "1.4.5" and "pending" not in rows[2]   # the second note's release
    assert rows[1]["first_release"] == "1.0.2"


def _compatibility_builder():
    """`scripts/build_api_compatibility.py`, the builder `test_api_compatibility.py` holds the committed page to."""
    spec = importlib.util.spec_from_file_location("build_api_compatibility_for_the_stamp", os.path.join(REPO_ROOT, "scripts", "build_api_compatibility.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _compatibility_page(root, page=None):
    """Writes the page `root`'s history gives (or `page`) where the stamp keeps it, and returns the builder."""
    builder = _compatibility_builder()
    with open(os.path.join(root, bump_version.API_COMPATIBILITY_FILE), "w", encoding="utf-8") as handle:
        handle.write(page if page is not None else builder.render(builder.load(os.path.join(root, bump_version.API_VERSIONS_FILE))))
    return builder


def test_a_stamp_that_names_the_release_of_an_api_row_leaves_the_compatibility_page_current(tmp_path):
    """OPS.383: the page names each row's first release, so naming one without rebuilding it left the page saying `next release`."""
    root = _make_repo(str(tmp_path), version="1.2.3")
    _api(root, 3, 3, pending=True)
    builder = _compatibility_page(root)
    page = os.path.join(root, bump_version.API_COMPATIBILITY_FILE)
    assert "next release" in open(page, encoding="utf-8").read()
    _note(root, "b-api.patch.md", API_NOTE)
    bump_version.stamp(root, date="2026-02-02", out=io.StringIO())
    text = open(page, encoding="utf-8").read()
    assert text == builder.render(builder.load(os.path.join(root, bump_version.API_VERSIONS_FILE)))
    assert "next release" not in text and "| **3** | 1.3.4 |" in text


def test_a_stamp_with_no_api_note_leaves_the_compatibility_page_alone(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _api(root, 3, 3, pending=True)
    _compatibility_page(root, page="kept as it was\n")
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    bump_version.stamp(root, date="2026-02-02", out=io.StringIO())
    assert open(os.path.join(root, bump_version.API_COMPATIBILITY_FILE), encoding="utf-8").read() == "kept as it was\n"


@needs_git
def test_a_committed_stamp_carries_the_rebuilt_compatibility_page(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _api(root, 3, 3, pending=True)
    builder = _compatibility_page(root)
    _note(root, "b-api.patch.md", API_NOTE)
    _init_git(root)
    bump_version.stamp(root, date="2026-02-02", commit=True, out=io.StringIO())
    status = subprocess.run(["git", "status", "--porcelain"], cwd=root, check=True, capture_output=True, text=True).stdout
    assert status == ""          # the page is in the release commit, not left behind in the work tree
    committed = subprocess.run(["git", "show", f"HEAD:{bump_version.API_COMPATIBILITY_FILE}"], cwd=root, check=True, capture_output=True, text=True).stdout
    assert committed == builder.render(builder.load(os.path.join(root, bump_version.API_VERSIONS_FILE)))


def test_the_suffix_is_read_from_the_schema_epoch_and_api_sources(tmp_path):
    """OPS.64: the three numbers come from their own sources at stamp time, never typed."""
    root = _make_repo(str(tmp_path))
    assert bump_version.version_suffix(root) == SUFFIX
    open(os.path.join(root, bump_version.MIGRATIONS_DIR, "0134_c.py"), "w").close()
    with open(os.path.join(root, bump_version.EPOCHS_FILE), "w") as f:
        json.dump({"epochs": [{"epoch": 1}, {"epoch": 62}]}, f)
    with open(os.path.join(root, bump_version.API_VERSION_FILE), "w") as f:
        f.write("API_VERSION = 5\n")
    assert bump_version.version_suffix(root) == "+db134.gen62.api5"
    _note(root, "thing.patch.md", FIXED_NOTE)
    bump_version.stamp(root, date="2026-02-02")
    assert '__version__ = "1.3.4+db134.gen62.api5"' in _read(root, bump_version.VERSION_FILE)


def test_a_stamped_version_is_the_start_of_the_next_release_without_its_suffix():
    assert bump_version.release_of("8.2.2100+db134.gen62.api5") == "8.2.2100"
    assert bump_version.parse_version("8.2.2100+db134.gen62.api5") == (8, 2, 2100)
    assert bump_version.next_version("1.2.3+db7.gen1.api2", "patch") == "1.3.4"


@needs_git
def test_check_pr_rejects_a_hand_set_suffix(tmp_path):
    """OPS.64: a PR that sets the +db/gen/api suffix by hand (the release number the same) is refused in each place it shows."""
    root = _make_repo(str(tmp_path))
    _init_git(root)
    _git(root, "checkout", "-q", "-b", "feature")
    _note(root, "feature.patch.md", FIXED_NOTE)
    for path in (bump_version.VERSION_FILE, "README.md", "CHANGELOG.md"):
        text = _read(root, path).replace("1.2.3", "1.2.3+db9.gen9.api9", 1)
        with open(os.path.join(root, path), "w") as f:
            f.write(text)
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "hand-set suffix")
    problems = bump_version.check_pr(root, "main")
    assert len([p for p in problems if "+db/gen/api suffix" in p]) == 3


BUILDER = (
    "import os\n"
    "root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))\n"
    "version = [l for l in open(os.path.join(root, 'src', 'planetgen', '_version.py')) if l.startswith('__version__')][0]\n"
    "os.makedirs(os.path.join(root, %(folder)r), exist_ok=True)\n"
    "open(os.path.join(root, %(page)r), 'w').write('built for ' + version)\n"
)


def _version_page_builders(root):
    """Stand-ins of the two builders: each writes the version `_version.py` holds into its page."""
    os.makedirs(os.path.join(root, "scripts"), exist_ok=True)
    for script, outputs in bump_version.VERSION_PAGE_BUILDERS:
        page = outputs[0] if outputs[0].endswith(".html") and "site" not in outputs[0] else outputs[0] + "/nav.json"
        with open(os.path.join(root, script), "w", encoding="utf-8") as handle:
            handle.write(BUILDER % {"folder": os.path.dirname(page), "page": page})


def test_a_stamp_rebuilds_the_pages_that_print_the_version(tmp_path):
    """OPS.391: the README badge and `_version.py` change in a release, and the site and the architecture map print them: a stamp that leaves them red main after every release."""
    root = _make_repo(str(tmp_path), version="1.2.3")
    _version_page_builders(root)
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    bump_version.stamp(root, date="2026-02-02", out=io.StringIO())
    for _script, outputs in bump_version.VERSION_PAGE_BUILDERS:
        page = outputs[0] if "site" not in outputs[0] else outputs[0] + "/nav.json"
        assert "1.3.4" in _read(root, page), page


@needs_git
def test_a_committed_stamp_carries_the_rebuilt_version_pages(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    _version_page_builders(root)
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    _init_git(root)
    bump_version.stamp(root, date="2026-02-02", commit=True, out=io.StringIO())
    status = subprocess.run(["git", "status", "--porcelain"], cwd=root, check=True, capture_output=True, text=True).stdout
    assert status == ""          # the pages are in the release commit, not left behind in the work tree


def test_a_builder_that_fails_stops_the_stamp_with_its_name(tmp_path):
    root = _make_repo(str(tmp_path), version="1.2.3")
    os.makedirs(os.path.join(root, "scripts"))
    with open(os.path.join(root, bump_version.VERSION_PAGE_BUILDERS[0][0]), "w", encoding="utf-8") as handle:
        handle.write("raise SystemExit('no page today')\n")
    _note(root, "a-fix.patch.md", FIXED_NOTE)
    with pytest.raises(bump_version.BumpError, match="build_architecture_map.py failed.*no page today"):
        bump_version.stamp(root, date="2026-02-02", out=io.StringIO())


@needs_git
def test_every_committed_page_that_prints_the_version_is_rebuilt_by_the_stamp():
    """OPS.391: a page that prints the version a stamp writes (its `__version__`, or the release number the README badge shows) and is not an output of a
    `VERSION_PAGE_BUILDERS` builder would go stale in every release commit: list it there with its builder."""
    version = re.search(r'__version__\s*=\s*"([^"]+)"', _read(REPO_ROOT, bump_version.VERSION_FILE)).group(1)
    release = bump_version.release_of(version)
    listed = [path for _script, outputs in bump_version.VERSION_PAGE_BUILDERS for path in outputs]
    tracked = subprocess.run(["git", "ls-files", "docs/generated", "docs/site", "docs/reference"], cwd=REPO_ROOT, capture_output=True, text=True, check=True).stdout.split()
    printing = []
    for path in tracked:
        if path.endswith((".html", ".json", ".md")):
            with open(os.path.join(REPO_ROOT, path), encoding="utf-8", errors="ignore") as handle:
                if version in handle.read():
                    printing.append(path)
    unlisted = [path for path in printing if not any(path == out or path.startswith(out.rstrip("/") + "/") for out in listed)]
    assert not unlisted, f"pages that print version {version} and no stamp builder rebuilds: {unlisted}"
