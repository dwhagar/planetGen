"""
OPS.399: a script that fetches or rewrites files reads its command line with argparse, so `--help` prints the usage and a mistyped flag is an error, never a full run.

Nine scripts looked for the one flag they knew in `sys.argv` and ran in full on anything else: `build_body_tables.py --chek` rewrote `schema.sql`,
`fit_kepler_recovery.py --help` fetched the archive and rewrote its data file. Each script is copied into a stand-in tree with a sentinel file where it
writes, so a script that still runs on `--help` or on an unknown flag loses only the sentinel, and the test sees it (the same method as OPS.398).
"""

import os
import shutil

import pytest

from tests.test_script_help_changes_nothing import REPO, _run

DATA = os.path.join("src", "planetgen", "physics", "data")

SCRIPTS = (
    # (script, the file it writes under the tree, the other files it reads when it loads, relative to the repository)
    ("build_atmosphere_recipes.py", os.path.join(DATA, "atmosphere_recipes.json"), (os.path.join("scripts", "atmosphere_recipes_data.py"), os.path.join(DATA, "ngpps_formation_water.json"))),
    ("build_body_tables.py", os.path.join("src", "planetgen", "db", "schema.sql"), ()),
    ("build_unit_ladders.py", os.path.join("src", "html", "static", "unitladders.js"), ()),
    ("build_unit_registry.py", os.path.join("src", "html", "static", "unitregistry.js"), ()),
    ("constants_census.py", os.path.join("src", "tests", "baselines", "unregistered_constants.txt"), ()),
    ("fit_comet_admission.py", os.path.join(DATA, "comet_admission.json"), ()),
    ("fit_jwst_selection.py", os.path.join(DATA, "jwst_selection.json"), ()),
    ("fit_kepler_recovery.py", os.path.join(DATA, "kepler_recovery.json"), ()),
    ("fit_mass_radius_sample.py", os.path.join(DATA, "mass_radius_sample.json"), ()),
)
"""tuple: The scripts that used to run in full on any command line, what each writes, and the files each reads when it loads."""


def _tree(tmp_path, script, written, neighbors):
    """A stand-in checkout holding `script`, the files it reads when it loads and a sentinel where it writes; returns the script's path and the
    sentinel's."""
    os.makedirs(tmp_path / "scripts")
    shutil.copy(os.path.join(REPO, "scripts", script), tmp_path / "scripts" / script)
    for name in neighbors:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(os.path.join(REPO, name), tmp_path / name)
    target = tmp_path / written
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("sentinel\n", encoding="utf-8")
    return tmp_path / "scripts" / script, target


@pytest.mark.parametrize("script,written,neighbors", SCRIPTS, ids=[row[0] for row in SCRIPTS])
@pytest.mark.parametrize("flag", ["--help", "-h"])
def test_help_prints_the_usage_and_writes_nothing(tmp_path, script, written, neighbors, flag):
    path, sentinel = _tree(tmp_path, script, written, neighbors)
    done = _run(path, flag)
    assert done.returncode == 0, done.stderr
    assert "usage" in done.stdout.lower()
    assert sentinel.read_text(encoding="utf-8") == "sentinel\n", f"{script} {flag} wrote its file"


@pytest.mark.parametrize("script,written,neighbors", SCRIPTS, ids=[row[0] for row in SCRIPTS])
def test_a_mistyped_flag_is_an_error_and_writes_nothing(tmp_path, script, written, neighbors):
    path, sentinel = _tree(tmp_path, script, written, neighbors)
    done = _run(path, "--chek")
    assert done.returncode == 2 and "unrecognized" in done.stderr, done.stderr
    assert sentinel.read_text(encoding="utf-8") == "sentinel\n", f"{script} --chek wrote its file"
