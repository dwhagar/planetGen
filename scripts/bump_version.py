#!/usr/bin/env python3
"""
Stamps pending release notes into a real version number.

Why this exists
===============
Every PR used to pick "main's version + 1" on its own and write that number
into three places at once (`src/planetgen/_version.py`'s `__version__`,
`README.md`'s `**Version:**` badge, and a new top `CHANGELOG.md` entry).
Two PRs open at the same time always claimed the same number, and whichever
merged second needed a hand-renumbering merge (e.g. 5.41.0/5.41.1 ->
5.43.0/5.43.1, or 5.46.15 -> 5.46.16).

Now a PR never touches those three places. It adds one note file under
`changes/` instead (see `changes/README.md`), named uniquely per PR so two
PRs can't collide, and `.github/workflows/stamp-version.yml` runs this
script on `main` after every merge: each pending note becomes its own
release (oldest merge first), bumping all three places together.
A stamp also names the release in `epochs.json` and `api-versions.json`
when its note says so (rebuilding `api-compatibility.md` with the second),
and reruns the builders of the pages that print the version
(`VERSION_PAGE_BUILDERS`, OPS.391), so its commit holds them current.

Usage
=====
    python scripts/bump_version.py              # stamp every pending note
    python scripts/bump_version.py --dry-run    # show what stamping would do
    python scripts/bump_version.py --commit     # stamp, one git commit per release
    python scripts/bump_version.py --check      # validate pending note files only
    python scripts/bump_version.py --check-pr origin/main
                                                # CI's PR guard (see check_pr)
    python scripts/bump_version.py --check-pr origin/main --allow-no-fragment
                                                # the same, for a PR that adds no note
    python scripts/bump_version.py --date YYYY-MM-DD
                                                # stamp with that release date (default: today, UTC)

Version numbers
===============
A version is MAJOR.REVISION.BUILD (Boss, 2026-10-01: "major feature
set.revision.build", the build being "a composite of the change numbers
for each category added up"):

- MAJOR goes up for a `major` note, and REVISION resets to 0. Exception:
  while `REVISION_HOLD` is on a `major` note is treated like `minor` (Boss,
  2026-10-10: nobody authorized the accidental 9.0 and 10.0), and the PR
  check refuses to accept a new `major` note.
- REVISION goes up by one for every other release (`minor` or `patch`
  note), so each release still gets its own number. Exception: while
  `REVISION_HOLD` is on (Boss: no 8.1 until Phase 1 is complete) it stays
  put, and a release with the same version as the top changelog entry
  joins that entry. (No stamp makes such a release any more: BUILD goes
  up at every stamp, so no two releases share a version.)
- BUILD counts stamped releases (Boss, 2026-10-10: "I want build to always
  change"): every note takes the previous BUILD plus one, so it changes on
  every stamp and never resets, not on a revision or a major bump either.
  It no longer comes from the TODO counters; the "Next free IDs" table in
  `docs/plan/todo-number-map.md` only allocates TODO IDs, and `--check-pr`
  still insists that `docs/TODO.md` stays below it.

The generator epoch (OPS.56)
============================
`src/tests/golden/epochs.json` holds the generator epoch: an integer that goes up by one in a PR that changes what
the generator produces. In testing mode (OPS.258, until the 8.1 release gate) `--check-pr` no longer requires the golden files
(everything under `src/tests/golden/` except `epochs.json`), the epoch bump and the note line `generation-output: changed` to
go together: a PR says `generation-output: changed` in its note and touches neither. The golden files are renewed and the epoch
bumped once, at the release gate, by `python -m tests.golden_update --reason "..."`, which leaves the new entry pending; stamping
the release fills in its `first_release` (see `apply_release`).

Deliberately standard-library only, so it runs anywhere without installing
the package first.
"""

from __future__ import annotations

import argparse
import json
import datetime
import importlib.util
import os
import re
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
"""str: The checkout this script belongs to: the default `--root`, and where the builders it loads are read from."""

VERSION_FILE = os.path.join("src", "planetgen", "_version.py")
"""str: The file whose `__version__` states the version, the first of the three places (paths here are relative to the root)."""
README_FILE = "README.md"
"""str: The file whose `**Version:**` badge states the version."""
CHANGELOG_FILE = "CHANGELOG.md"
"""str: The changelog: its top entry states the version, and each release adds an entry."""
CHANGES_DIR = "changes"
"""str: The folder of the pending release notes, `<slug>.<level>.md`."""
TODO_FILE = os.path.join("docs", "TODO.md")
"""str: The TODO list, whose IDs must stay below the next free ones."""
TODO_MAP_FILE = os.path.join("docs", "plan", "todo-number-map.md")
"""str: The file whose "Next free IDs" table allocates the TODO IDs."""
GOLDEN_DIR = os.path.join("src", "tests", "golden")
"""str: The folder of the golden files and the epoch list."""
EPOCHS_FILE = os.path.join(GOLDEN_DIR, "epochs.json")
"""str: The generator epoch list."""
GENERATION_OUTPUT_RE = re.compile(r"^generation-output: changed[ \t]*$", re.M)
"""re.Pattern: The note line `generation-output: changed`: the stamp names its release in the pending epoch."""
GENERATION_AFFECTS_RE = re.compile(r"^generation-affects:[ \t]*(?P<list>[^\n]*?)[ \t]*$", re.M)
"""re.Pattern: The note line `generation-affects: <stages or none>` (`parse_generation_affects`)."""
GENERATION_STAGES = ("plan", "scatter", "fill", "population", "derived")
"""tuple: The stages of generation a change can alter, the `stages` list of `epochs.json` (a test keeps the two equal)."""
API_VERSION_FILE = os.path.join("src", "planetgen", "api", "version.py")
"""str: The file that holds `API_VERSION`."""
API_VERSIONS_FILE = os.path.join("docs", "reference", "api-versions.json")
"""str: The API version history: the stamp names its release in the pending row."""
API_COMPATIBILITY_FILE = os.path.join("docs", "reference", "api-compatibility.md")
"""str: The page `scripts/build_api_compatibility.py` builds from `api-versions.json`; the stamp rebuilds it when it fills a `first_release` (OPS.383)."""
VERSION_PAGE_BUILDERS = (
    ("scripts/build_architecture_map.py", ("docs/generated/architecture-map.html",)),
    ("scripts/build_docs_site.py", ("docs/site",)),
)
"""tuple: `(builder, outputs)` of every committed page that prints the version a release stamps (OPS.391): the architecture map shows `_version.py`, and the site shows
`README.md` (its badge, and the navigation file). The stamp runs each builder in `root` after it writes the release, so the release commit holds them current and no page goes
stale on main after a stamp. `test_every_committed_page_that_prints_the_version_is_rebuilt_by_the_stamp` reads the tree for a page that names the version and is not listed."""
API_VERSION_NOTE_RE = re.compile(r"^api-version: changed[ \t]*$", re.M)
"""re.Pattern: The note line `api-version: changed`: the stamp names its release in the pending row of the API history."""
API_NUMBER_RE = re.compile(r"^API_VERSION\s*=\s*(?P<number>\d+)", re.M)
"""re.Pattern: The `API_VERSION = <number>` line of `api/version.py`."""

BUMP_LEVELS = ("patch", "minor", "major")
"""tuple: The levels a note's name can carry. Nothing reads it (`FRAGMENT_RE` spells them out)."""

# Boss, 2026-10-09 18:12Z: "let's also not stamp to 8.1 until phase 1 is
# complete". While this is True a `patch` or `minor` note leaves REVISION
# alone (BUILD still goes up by one), and a release whose version is
# already the top CHANGELOG entry joins that entry instead of opening a
# second one (no stamp makes such a release: BUILD goes up every time).
# A `major` note is held back the same way, and the PR check
# refuses a new one. Set it to False when Boss calls Phase 1 complete; the next
# note then goes to MAJOR.(REVISION+1).BUILD as usual.
REVISION_HOLD = True

# The section headings CHANGELOG.md already uses (Keep a Changelog's set).
SECTIONS = ("Added", "Changed", "Deprecated", "Removed", "Fixed", "Security")
# A release's Headline (Boss, 2026-10-10; restored 2026-10-14; required of every note since the spherical
# switch): one line, the best feature the release brought, written as the first line of a note and kept
# above the sections in CHANGELOG.md.
HEADLINE_RE = re.compile(r"^\*\*Headline:\*\* \S")

FRAGMENT_RE = re.compile(r"^(?P<slug>[A-Za-z0-9][A-Za-z0-9_-]*)\.(?P<level>patch|minor|major)\.md$")
"""re.Pattern: The name of a note, `<slug>.<patch|minor|major>.md`; the slug names the release commit."""
VERSION_RE = re.compile(r"^__version__\s*=\s*(['\"])(?P<version>[^'\"]+)\1", re.M)
"""re.Pattern: The `__version__` line of `_version.py` (either quote) and the version in it."""
BADGE_RE = re.compile(r"(\*\*Version:\*\*\s*)(?P<version>\S+)")
"""re.Pattern: The README's `**Version:**` badge and the version after it."""
CHANGELOG_TOP_RE = re.compile(r"^## \[(?P<version>[^\]]+)\]", re.M)
"""re.Pattern: The heading of a changelog entry, `## [<version>]`; the first one is the top entry."""

# The TODO categories (docs/TODO.md's table) and the ID forms they use.
TODO_CATEGORIES = (
    "UX", "MAP", "NAV", "GEN", "PERF", "DB", "API",
    "ADM", "SEC", "USR", "OPS", "DOC", "VIEW", "POP", "TEST",
)
NEXT_FREE_RE = re.compile(
    r"^\|\s*(?P<cat>[A-Z]+)\s*\|\s*(?P=cat)\.(?P<next>\d+)\s*\|\s*$", re.M)
"""re.Pattern: A row of the "Next free IDs" table, `| CAT | CAT.N |`."""
TODO_HEADING_RE = re.compile(r"\*\*(?P<cat>%s)\.(?P<n>\d+) " % "|".join(TODO_CATEGORIES))
"""re.Pattern: The bold ID that opens a TODO item, `**CAT.N `."""


class BumpError(Exception):
    """A problem a person needs to fix before anything can be stamped."""


class Fragment:
    """One pending release note: `changes/<slug>.<level>.md`."""

    def __init__(self, filename, level, body):
        self.filename = filename
        """str: The note's file name under `changes/`."""
        self.level = level
        """str: `patch`, `minor` or `major`, from the name."""
        self.body = body
        """str: The note's text."""

    def __repr__(self):
        return f"Fragment({self.filename!r})"


# -- small file helpers ------------------------------------------------------

def _read(root, relative_path):
    """The text of the file `relative_path` under `root`."""
    with open(os.path.join(root, relative_path), encoding="utf-8") as f:
        return f.read()


def _write(root, relative_path, contents):
    """Writes `contents` to the file `relative_path` under `root`, with Unix line ends on every system."""
    with open(os.path.join(root, relative_path), "w", encoding="utf-8", newline="\n") as f:
        f.write(contents)


def _git(root, *args):
    """The output of git run in `root`; a command that fails raises `subprocess.CalledProcessError`."""
    return subprocess.run(
        ["git", *args], cwd=root, check=True, capture_output=True, text=True
    ).stdout


# -- version parsing ---------------------------------------------------------

LOCAL_RE = re.compile(r"\+db(?P<db>\d+)\.gen(?P<gen>\d+)\.api(?P<api>\d+)$")
"""re.Pattern: The PEP 440 local suffix a stamped version carries (OPS.64): `8.2.2100+db134.gen62.api5`."""
MIGRATIONS_DIR = os.path.join("src", "planetgen", "db", "migrations", "versions")
"""str: The folder of the migration revisions; the newest one's number is the schema version of the suffix."""
MIGRATION_RE = re.compile(r"^(?P<version>\d{4})_.*\.py$")
"""re.Pattern: A migration revision's file name, four digits and `_`."""


def release_of(version):
    """The MAJOR.REVISION.BUILD of `version`, without its local suffix."""
    return LOCAL_RE.sub("", version)


def version_suffix(root):
    """The local suffix `+db<schema>.gen<epoch>.api<api>` of the tree at `root` (OPS.64), each number read from its own source:
    the newest migration revision (its id is the schema version, as `alembic_runner` names them), the newest epoch in
    `epochs.json` and `API_VERSION` in `api/version.py`. Never typed by hand."""
    ids = [int(m.group("version")) for m in (MIGRATION_RE.match(n) for n in os.listdir(os.path.join(root, MIGRATIONS_DIR))) if m]
    if not ids:
        raise BumpError(f"no migration revisions found in {MIGRATIONS_DIR}")
    epochs = json.loads(_read(root, EPOCHS_FILE)).get("epochs", [])
    if not epochs:
        raise BumpError(f"no epochs found in {EPOCHS_FILE}")
    api = API_NUMBER_RE.search(_read(root, API_VERSION_FILE))
    if not api:
        raise BumpError(f"couldn't find API_VERSION in {API_VERSION_FILE}")
    return f"+db{max(ids)}.gen{max(entry['epoch'] for entry in epochs)}.api{api.group('number')}"


def parse_version(version):
    """`(MAJOR, REVISION, BUILD)` of `version`, its local suffix left out; `BumpError` when it is not three numbers."""
    parts = release_of(version).split(".")
    if len(parts) != 3 or not all(p.isdigit() for p in parts):
        raise BumpError(f"version {version!r} isn't in MAJOR.MINOR.PATCH form")
    return tuple(int(p) for p in parts)


def next_version(version, level):
    """
    The version after `version` for a note of `level`: MAJOR.REVISION.BUILD,
    where BUILD is the previous BUILD plus one. A `major` note bumps MAJOR
    and resets REVISION, anything else bumps REVISION (and under
    `REVISION_HOLD` nothing bumps MAJOR or REVISION, `major` included).
    The result has no local suffix; `apply_release` adds the tree's.
    """
    major, minor, build = parse_version(version)       # a local suffix is the stamp's own: the next release is plain
    if level == "major" and not REVISION_HOLD:
        return f"{major + 1}.0.{build + 1}"
    if REVISION_HOLD:
        return f"{major}.{minor}.{build + 1}"
    return f"{major}.{minor + 1}.{build + 1}"


# -- TODO counters -----------------------------------------------------------

def todo_counters(root):
    """
    Each TODO category's counter (the highest ID issued in it), from the
    "Next free IDs" table in `docs/plan/todo-number-map.md`.

    Returns:
        dict or None: `{category: counter}`, or None when the checkout has
                      no TODO map.

    Raises:
        BumpError: if the table is missing a category, or `docs/TODO.md`
                   uses an ID at or past its category's next free one (the
                   table wasn't moved up when the ID was issued).

    `--check` and `--check-pr` call it for its check only.
    """
    if not os.path.isfile(os.path.join(root, TODO_MAP_FILE)):
        return None
    table = {m.group("cat"): int(m.group("next"))
             for m in NEXT_FREE_RE.finditer(_read(root, TODO_MAP_FILE))
             if m.group("cat") in TODO_CATEGORIES}
    missing = [c for c in TODO_CATEGORIES if c not in table]
    if missing:
        raise BumpError(
            f"{TODO_MAP_FILE}'s 'Next free IDs' table has no row for {', '.join(missing)}")
    problems = []
    if os.path.isfile(os.path.join(root, TODO_FILE)):
        for m in TODO_HEADING_RE.finditer(_read(root, TODO_FILE)):
            cat, n = m.group("cat"), int(m.group("n"))
            if n >= table[cat]:
                problems.append(
                    f"{TODO_FILE} has {cat}.{n}, but {TODO_MAP_FILE} says the next free "
                    f"{cat} ID is {cat}.{table[cat]}; move that row up")
    if problems:
        raise BumpError("\n".join(sorted(set(problems))))
    return {cat: table[cat] - 1 for cat in TODO_CATEGORIES}


def version_in(text, pattern, what):
    """The version `pattern` finds in `text`; `BumpError` naming `what` when it finds none."""
    match = pattern.search(text)
    if not match:
        raise BumpError(f"couldn't find the version in {what}")
    return match.group("version")


def current_versions(root):
    """The version as each of the three places currently states it."""
    return {
        VERSION_FILE: version_in(_read(root, VERSION_FILE), VERSION_RE, VERSION_FILE),
        README_FILE: version_in(_read(root, README_FILE), BADGE_RE, f"{README_FILE}'s **Version:** badge"),
        CHANGELOG_FILE: version_in(_read(root, CHANGELOG_FILE), CHANGELOG_TOP_RE, f"{CHANGELOG_FILE}'s top entry"),
    }


# -- fragments ---------------------------------------------------------------

def parse_generation_affects(body):
    """
    The stages a note says its change alters, from its `generation-affects: fill, scatter` line.

    Returns:
        tuple or None: The stages in `GENERATION_STAGES` order; `()` for `generation-affects: none` (the change alters no generated
        output); `None` when the note has no such line (it says nothing, so a train must assume every stage).

    Raises:
        ValueError: The line names something that is not a stage, or mixes `none` with stages, or is empty.
    """
    found = GENERATION_AFFECTS_RE.search(body)
    if found is None:
        return None
    names = [part.strip().lower() for part in found.group("list").split(",") if part.strip()]
    if not names:
        raise ValueError("'generation-affects:' names no stage; write the stages (" + ", ".join(GENERATION_STAGES) + ") or 'none'")
    if "none" in names:
        if names != ["none"]:
            raise ValueError("'generation-affects: none' cannot be mixed with stages")
        return ()
    unknown = [name for name in names if name not in GENERATION_STAGES]
    if unknown:
        raise ValueError(f"'generation-affects:' names {', '.join(unknown)}; the stages are " + ", ".join(GENERATION_STAGES) + " or 'none'")
    return tuple(stage for stage in GENERATION_STAGES if stage in names)


def validate_fragment_body(filename, body):
    """
    Returns a list of problems with one note's contents (empty if fine). A note opens with its Headline line and then a `###`
    section; every `###` heading is one of `SECTIONS`, a `#` or `##` heading is refused, and a `generation-affects:` line must be valid.
    A note without its Headline gets that one problem only.
    """
    problems = []
    lines = [line for line in body.splitlines() if line.strip()]
    if not lines:
        return [f"{CHANGES_DIR}/{filename} is empty"]
    allowed = ", ".join(f"'### {s}'" for s in SECTIONS)
    if not HEADLINE_RE.match(lines[0]):
        return [
            f"{CHANGES_DIR}/{filename} must start with a Headline line "
            "('**Headline:** <the best feature of this release, one sentence>'), above the first section"
        ]
    lines = lines[1:]
    if not lines:
        return [f"{CHANGES_DIR}/{filename} has a Headline but no section"]
    first = lines[0].strip()
    if not first.startswith("### "):
        problems.append(f"{CHANGES_DIR}/{filename} must start with a section heading ({allowed})")
    try:
        parse_generation_affects(body)
    except ValueError as exc:
        problems.append(f"{CHANGES_DIR}/{filename}: {exc}")
    for line in lines:
        if line.startswith("### ") and line[4:].strip() not in SECTIONS:
            problems.append(f"{CHANGES_DIR}/{filename} has heading {line.strip()!r}; use one of {allowed}")
        elif re.match(r"^#{1,2} ", line):
            problems.append(
                f"{CHANGES_DIR}/{filename} has a '#'/'##' heading ({line.strip()!r}); "
                "the release heading is added for you, so only use '###' sections"
            )
    return problems


def find_fragments(root):
    """
    Reads every pending note under `changes/`, validating each one.

    Raises:
        BumpError: listing every problem found, if any note is misnamed or
                   malformed, so nothing is stamped half-way.

    `README.md`, `.gitkeep` and hidden files in the folder are not notes.
    """
    directory = os.path.join(root, CHANGES_DIR)
    if not os.path.isdir(directory):
        return []
    fragments, problems = [], []
    for filename in sorted(os.listdir(directory)):
        if filename in ("README.md", ".gitkeep") or filename.startswith("."):
            continue
        match = FRAGMENT_RE.match(filename)
        if not match:
            problems.append(
                f"{CHANGES_DIR}/{filename} isn't named '<short-name>.<patch|minor|major>.md'"
            )
            continue
        body = _read(root, os.path.join(CHANGES_DIR, filename))
        problems.extend(validate_fragment_body(filename, body))
        fragments.append(Fragment(filename, match.group("level"), body))
    if problems:
        raise BumpError("\n".join(problems))
    return fragments


def order_fragments(root, fragments):
    """
    Oldest merge first, so versions follow the order PRs landed on main.

    Uses when each note first appeared along main's first-parent history
    (i.e. the merge that brought it in). Falls back to filename order for
    anything git can't date, such as an uncommitted note.
    """
    def merged_at(fragment):
        path = f"{CHANGES_DIR}/{fragment.filename}"
        try:
            out = _git(root, "log", "--first-parent", "--diff-filter=A", "--format=%ct", "--", path)
        except (OSError, subprocess.CalledProcessError):
            return float("inf")
        stamps = [int(s) for s in out.split()]
        return min(stamps) if stamps else float("inf")

    return sorted(fragments, key=lambda f: (merged_at(f), f.filename))


# -- stamping ----------------------------------------------------------------

def merge_bodies(new, old):
    """
    Joins two release bodies section by section (`### Added` and so on),
    the new bullets above the old ones in each section. The new Headline
    is kept (the old one when the new body has none), and the
    `generation-affects:` lines are left out.
    """
    def headline(body):
        """The body's Headline line, or None."""
        return next((line for line in body.splitlines() if HEADLINE_RE.match(line)), None)

    def sections(body):
        """`(section names in order, name -> its lines)` of a body."""
        order, found, name = [], {}, None
        for line in body.strip().splitlines():
            if line.startswith("### "):
                name = line[4:].strip()
                if name not in found:
                    order.append(name)
                    found[name] = []
            elif name is not None and not GENERATION_AFFECTS_RE.match(line):     # a bookkeeping line for the train runner, not release text
                found[name].append(line)
        return order, found

    new_order, new_found = sections(new)
    old_order, old_found = sections(old)
    parts = []
    for name in new_order + [n for n in old_order if n not in new_order]:
        lines = [l for l in new_found.get(name, []) + old_found.get(name, []) if l.strip()]
        if lines:
            parts.append(f"### {name}\n" + "\n".join(lines))
    top = headline(new) or headline(old)
    return "\n\n".join(([top] if top else []) + parts)


def fill_pending_epoch(root, version):
    """Names `version` as the first release of an epoch that a change bumped and no release has named yet
    (`pending`); returns whether `epochs.json` changed."""
    path = os.path.join(root, EPOCHS_FILE)
    if not os.path.exists(path):
        return False
    data = json.loads(_read(root, EPOCHS_FILE))
    changed = False
    for entry in data.get("epochs", []):
        if entry.get("pending"):
            entry["first_release"] = version
            del entry["pending"]
            changed = True
    if changed:
        _write(root, EPOCHS_FILE, _epochs_text(data))
    return changed


def fill_pending_api_version(root, version):
    """Names `version` as the first release of an API version that a change raised and no release has named yet
    (`pending`); returns whether `api-versions.json` changed."""
    path = os.path.join(root, API_VERSIONS_FILE)
    if not os.path.exists(path):
        return False
    data = json.loads(_read(root, API_VERSIONS_FILE))
    changed = False
    for entry in data.get("versions", []):
        if entry.get("pending"):
            entry["first_release"] = version
            del entry["pending"]
            changed = True
    if changed:
        _write(root, API_VERSIONS_FILE, json.dumps(data, indent=2, ensure_ascii=False) + "\n")
        rebuild_api_compatibility(root)
    return changed


def rebuild_api_compatibility(root):
    """Rebuilds `docs/reference/api-compatibility.md` from `api-versions.json` under `root` with the builder the page's own test uses
    (`render` of `scripts/build_api_compatibility.py`, loaded from the checkout the script belongs to, so it needs no installed package).
    The page names each row's first release (`next release` while the row is `pending`), so a stamp that fills one leaves the page
    stale until it is rebuilt (OPS.383: pregate's generated-files check and `test_the_compatibility_page_is_built_from_the_history`
    went red on main after the release of API 15)."""
    path = os.path.join(REPO_ROOT, "scripts", "build_api_compatibility.py")
    spec = importlib.util.spec_from_file_location("_build_api_compatibility", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _write(root, API_COMPATIBILITY_FILE, module.render(module.load(os.path.join(root, API_VERSIONS_FILE))))


def rebuild_version_pages(root):
    """Runs each builder of `VERSION_PAGE_BUILDERS` that `root` holds, in `root`, so the pages that print the stamped version are current (OPS.391: the release commit changed
    the README badge and `_version.py`, and `build_docs_site.py --check`, `test_the_site_is_up_to_date` and the architecture map's own check went red on main after every release).
    Returns the outputs written, relative to `root`, for the release commit to add."""
    outputs = []
    for script, written in VERSION_PAGE_BUILDERS:
        if not os.path.exists(os.path.join(root, script)):
            continue
        result = subprocess.run([sys.executable, script], cwd=root, capture_output=True, text=True)
        if result.returncode != 0:
            raise BumpError(f"{script} failed after stamping the version ({result.returncode}): {(result.stdout + result.stderr).strip()[-400:]}")
        outputs += [path for path in written if os.path.exists(os.path.join(root, path))]
    return outputs


def _epochs_text(data):
    """The text of `epochs.json` for `data`, formatted as `planetgen.util.generator_epoch.format_epochs` does for
    every writer of the file (loaded from the checkout the script belongs to, so it needs no installed package)."""
    path = os.path.join(REPO_ROOT, "src", "planetgen", "util", "generator_epoch.py")
    spec = importlib.util.spec_from_file_location("_generator_epoch_formatter", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.format_epochs(data)


def apply_release(root, version, date, body):
    """Writes one release into all three places at once (and names the release in `epochs.json` when the note
    carries a `generation-output: changed` line). `version` is the plain release: the three places get it with the tree's local
    suffix (`version_suffix`), and the epoch list and the API history (on an `api-version: changed` line) get it plain."""
    if GENERATION_OUTPUT_RE.search(body):
        fill_pending_epoch(root, version)
    if API_VERSION_NOTE_RE.search(body):
        fill_pending_api_version(root, version)
    release = version
    version = release + version_suffix(root)         # OPS.64: the code the three places show carries the schema, epoch and API numbers
    text = _read(root, VERSION_FILE)
    _write(root, VERSION_FILE, VERSION_RE.sub(lambda m: f"__version__ = {m.group(1)}{version}{m.group(1)}", text, count=1))

    text = _read(root, README_FILE)
    _write(root, README_FILE, BADGE_RE.sub(lambda m: f"{m.group(1)}{version}", text, count=1))

    text = _read(root, CHANGELOG_FILE)
    top = CHANGELOG_TOP_RE.search(text)
    if top and top.group("version") == version:
        # Same version as the newest entry (REVISION_HOLD): join it. A stamp never gets here now that BUILD goes up at every
        # release; `merge_bodies` is still tested on its own.
        nxt = CHANGELOG_TOP_RE.search(text, top.end())
        end = nxt.start() if nxt else len(text)
        old_body = text[text.index("\n", top.start()):end]
        entry = f"## [{version}] - {date}\n\n{merge_bodies(body, old_body)}\n\n"
        text = text[:top.start()] + entry + text[end:]
    else:
        entry = f"## [{version}] - {date}\n\n{body.strip()}\n\n"
        if top:
            text = text[:top.start()] + entry + text[top.start():]
        else:
            text = text.rstrip("\n") + "\n\n" + entry
    _write(root, CHANGELOG_FILE, text)


def stamp(root, date=None, dry_run=False, commit=False, out=sys.stdout):
    """
    Turns each pending note into its own release, oldest first. The three places must agree first. With `dry_run` it only prints
    what it would do; otherwise each release writes the three places, removes its note and reruns the page builders, and with
    `commit` it is one commit, `Release <version> (<slug>)`.

    Returns:
        list[str]: the versions released, in order (empty if nothing was
                   pending).
    """
    date = date or datetime.datetime.now(datetime.timezone.utc).date().isoformat()
    fragments = order_fragments(root, find_fragments(root))
    if not fragments:
        print("No pending release notes in changes/; nothing to stamp.", file=out)
        return []

    versions = current_versions(root)
    if len(set(versions.values())) != 1:
        details = ", ".join(f"{path} says {v}" for path, v in versions.items())
        raise BumpError(f"the three version places disagree before stamping ({details}); fix that first")

    version = versions[VERSION_FILE]
    released = []
    for fragment in fragments:
        version = next_version(version, fragment.level)
        released.append(version)
        print(f"{CHANGES_DIR}/{fragment.filename} -> {version} ({fragment.level})", file=out)
        if dry_run:
            continue
        apply_release(root, version, date, fragment.body)
        os.remove(os.path.join(root, CHANGES_DIR, fragment.filename))
        pages = rebuild_version_pages(root)
        if commit:
            # the commit also takes the epoch list, the API history and its page, when the checkout has them
            epochs = [EPOCHS_FILE] if os.path.exists(os.path.join(root, EPOCHS_FILE)) else []
            epochs += [API_VERSIONS_FILE] if os.path.exists(os.path.join(root, API_VERSIONS_FILE)) else []
            epochs += [API_COMPATIBILITY_FILE] if os.path.exists(os.path.join(root, API_COMPATIBILITY_FILE)) else []
            _git(root, "add", "-A", "--", VERSION_FILE, README_FILE, CHANGELOG_FILE, *epochs, *pages,
                 f"{CHANGES_DIR}/{fragment.filename}")
            slug = FRAGMENT_RE.match(fragment.filename).group("slug")
            _git(root, "commit", "-q", "-m", f"Release {version} ({slug})")
    return released


# -- PR guard ----------------------------------------------------------------

def _epochs_at(root, ref):
    """The list of epoch entries `epochs.json` holds at `ref`, or None when the file is not there."""
    try:
        text = _git(root, "show", f"{ref}:{EPOCHS_FILE.replace(os.sep, '/')}")
    except (OSError, subprocess.CalledProcessError):
        return None
    return json.loads(text).get("epochs", [])


def _affects_problems(root):
    """Problems with the `affects` lists of the epochs at `HEAD` (GEN.764): every epoch after the first names the
    stages it changed, each one a stage `epochs.json` lists. Nothing is checked until the file has a `stages` list."""
    data = json.loads(_git(root, "show", f"HEAD:{EPOCHS_FILE.replace(os.sep, '/')}"))
    stages = data.get("stages")
    if stages is None:
        return []
    problems = []
    for entry in data.get("epochs", []):
        if entry.get("epoch") == 1:
            continue
        listed = entry.get("affects")
        if not isinstance(listed, list) or not listed or any(stage not in stages for stage in listed):
            problems.append(f"epoch {entry.get('epoch')} in {EPOCHS_FILE} must have an `affects` list of one or more "
                            f"of {', '.join(stages)} (the stages its change altered); give it to "
                            '`python -m tests.golden_update --reason "..." --affects fill`')
    return problems


def check_generator_epoch(root, base, merge_base, added_notes):
    """
    The epoch rule, in testing mode (OPS.258, Boss 2026-11-14): the epoch list must be in order, every epoch must name the stages it
    affects, and a PR bumps it by one at most. A PR that changes what the generator makes does NOT have to renew the golden files or bump
    the epoch (they are renewed once, at the 8.1 release gate); the note says `generation-output: changed` with its `generation-affects:`
    line.

    Returns:
        list[str]: problems found (empty means the PR is fine or there is no epoch file yet).

    `base` and `added_notes` are not read.
    """
    after = _epochs_at(root, "HEAD")
    before = _epochs_at(root, merge_base)
    if after is None:
        return []
    numbers = [entry.get("epoch") for entry in after]
    if numbers != list(range(1, len(numbers) + 1)):
        return [f"{EPOCHS_FILE} must list the epochs 1, 2, 3, ... in order, got {numbers}"]
    problems = _affects_problems(root)
    if problems:
        return problems
    if before is None:
        return []   # the PR that adds the counter
    bumped_by = len(after) - len(before)
    if bumped_by not in (0, 1):
        return [f"{EPOCHS_FILE} went from epoch {len(before)} to {len(after)}; a PR bumps the epoch by one at most"]
    return []


def _api_state_at(root, ref):
    """`(API_VERSION, rows of the history)` at `ref`, or None when the history file is not there."""
    try:
        history = json.loads(_git(root, "show", f"{ref}:{API_VERSIONS_FILE.replace(os.sep, '/')}"))["versions"]
        number = API_NUMBER_RE.search(_git(root, "show", f"{ref}:{API_VERSION_FILE.replace(os.sep, '/')}"))
    except (OSError, subprocess.CalledProcessError):
        return None
    return (int(number.group("number")) if number else None), history


def check_api_version(root, merge_base, added_notes):
    """
    The API version rule (API.4): a PR that raises `API_VERSION`, adds the row of `docs/reference/api-versions.json` for it and
    says `api-version: changed` in its note does all three together or none; the row is the next number, and pending.

    Returns:
        list[str]: problems found (empty means the PR is fine or the history is not there yet).
    """
    after, before = _api_state_at(root, "HEAD"), _api_state_at(root, merge_base)
    if after is None or before is None:
        return []   # the PR that adds the history
    raised = after[0] != before[0]
    added = len(after[1]) - len(before[1])
    said = any(API_VERSION_NOTE_RE.search(_git(root, "show", f"HEAD:{path}")) for path in added_notes)
    if after[0] is None or after[1][-1].get("version") != after[0]:
        return [f"{API_VERSIONS_FILE} must end at the API version {after[0]} of {API_VERSION_FILE}, it ends at "
                f"{after[1][-1].get('version') if after[1] else None}"]
    if added not in (0, 1) or (raised and added != 1):
        return [f"{API_VERSIONS_FILE} gained {added} rows; a PR that raises the API version adds exactly one"]
    changed = {"API_VERSION raised": raised, "history row added": added == 1, "note says 'api-version: changed'": said}
    if len(set(changed.values())) == 1:
        if raised and not after[1][-1].get("pending"):
            return [f"the new row of {API_VERSIONS_FILE} must be marked \"pending\": true with \"first_release\": null"]
        return []
    done = [what for what, yes in changed.items() if yes]
    missing = [what for what, yes in changed.items() if not yes]
    return ["The API version, its row in docs/reference/api-versions.json and the note's 'api-version: changed' line go together "
            f"or not at all: this PR has {', '.join(done) or 'none of them'} but not {', '.join(missing)}."]


def _versions_at(root, ref):
    """The version each of the three places states at the commit `ref`."""
    def show(path):
        return _git(root, "show", f"{ref}:{path}")
    return {
        VERSION_FILE: version_in(show(VERSION_FILE), VERSION_RE, f"{ref}:{VERSION_FILE}"),
        README_FILE: version_in(show(README_FILE), BADGE_RE, f"{ref}:{README_FILE}"),
        CHANGELOG_FILE: version_in(show(CHANGELOG_FILE), CHANGELOG_TOP_RE, f"{ref}:{CHANGELOG_FILE}"),
    }


def check_pr(root, base, allow_no_fragment=False):
    """
    CI's guard for a PR branch checked out at `root`, compared against
    `base` (e.g. `origin/main`): the three places keep the version, every
    pending note is valid, `docs/TODO.md` stays below the next free IDs,
    no `major` note is added under `REVISION_HOLD`, the epoch and API
    version rules hold, and the PR adds a note unless `allow_no_fragment`.
    The pre-gate runs it too.

    Returns:
        list[str]: problems found (empty means the PR is fine).
    """
    problems = []
    before, after = _versions_at(root, base), _versions_at(root, "HEAD")
    for path in (VERSION_FILE, README_FILE, CHANGELOG_FILE):
        if before[path] != after[path]:
            problems.append(
                f"{path} changes the version ({before[path]} -> {after[path]}). PRs no longer "
                f"bump the version or set its +db/gen/api suffix; add a note under {CHANGES_DIR}/ instead and it's stamped "
                "after merge (see changes/README.md)."
            )

    try:
        find_fragments(root)
    except BumpError as e:
        problems.extend(str(e).splitlines())
    try:
        todo_counters(root)
    except BumpError as e:
        problems.extend(str(e).splitlines())

    merge_base = _git(root, "merge-base", base, "HEAD").strip()
    added = _git(root, "diff", "--name-only", "--diff-filter=A", merge_base, "HEAD", "--", f"{CHANGES_DIR}/")
    added_notes = [p for p in added.split() if FRAGMENT_RE.match(os.path.basename(p))]
    if REVISION_HOLD:
        for note in added_notes:
            if FRAGMENT_RE.match(os.path.basename(note)).group("level") == "major":
                problems.append(
                    f"{note} is a 'major' note, but MAJOR and REVISION are on hold until Boss "
                    "calls Phase 1 complete (REVISION_HOLD in scripts/bump_version.py). Rename "
                    "it to '<short-name>.minor.md' or '.patch.md'; only Boss can approve a "
                    "major release."
                )
    problems.extend(check_generator_epoch(root, base, merge_base, added_notes))
    problems.extend(check_api_version(root, merge_base, added_notes))
    if not added_notes and not allow_no_fragment:
        problems.append(
            f"This PR adds no release note under {CHANGES_DIR}/. Add one "
            "(see changes/README.md), or label the PR 'no-release' if it "
            "really shouldn't produce a version."
        )
    return problems


# -- CLI ---------------------------------------------------------------------

def main(argv=None):
    """The command line: stamp (the default), `--dry-run`, `--commit`, `--check` or `--check-pr BASE`; returns 1 on a problem."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="only validate pending note files")
    mode.add_argument("--check-pr", metavar="BASE", help="validate a PR branch against BASE (e.g. origin/main)")
    mode.add_argument("--dry-run", action="store_true", help="print what stamping would do, change nothing")
    mode.add_argument("--commit", action="store_true", help="stamp and make one git commit per release")
    parser.add_argument("--allow-no-fragment", action="store_true",
                        help="with --check-pr: don't require the PR to add a note")
    parser.add_argument("--date", help="release date to write (default: today, UTC)")
    parser.add_argument("--root", default=REPO_ROOT, help=argparse.SUPPRESS)  # another checkout to work on (hidden from --help)
    args = parser.parse_args(argv)

    try:
        if args.check:
            fragments = find_fragments(args.root)
            todo_counters(args.root)
            print(f"{len(fragments)} pending release note(s), all valid.")
        elif args.check_pr:
            problems = check_pr(args.root, args.check_pr, args.allow_no_fragment)
            if problems:
                print("Release-note check failed:\n" + "\n".join(f"  - {p}" for p in problems), file=sys.stderr)
                return 1
            print("Release-note check passed.")
        else:
            stamp(args.root, date=args.date, dry_run=args.dry_run, commit=args.commit)
    except BumpError as e:
        print(f"bump_version: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
