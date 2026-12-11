"""
OPS.398: `--help` of a script that rewrites files prints its usage and changes nothing.

`vendor_shoelace.py --help` took `--help` for the package folder and emptied the vendored Shoelace folder before it failed, `generate_db_models.py --help` ran and rewrote
`db/models.py`, and `vendor_lock.py --help` rewrote `VENDORED.json`. Each script is copied into a stand-in tree with a sentinel file where it writes, so a script that still runs
on `--help` loses only the sentinel, and the test sees it.
"""

import os
import shutil
import subprocess
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SOURCE = os.path.join(REPO, "src")

SCRIPTS = (
    # (script, the file or folder it writes under the tree, relative to the tree)
    ("vendor_shoelace.py", os.path.join("src", "html", "static", "vendor", "shoelace")),
    ("generate_db_models.py", os.path.join("src", "planetgen", "db", "models.py")),
    ("vendor_lock.py", os.path.join("src", "html", "static", "vendor", "VENDORED.json")),
)
"""tuple: The scripts that rewrite tracked files, and what each one writes."""


def _tree(tmp_path, script, written):
    """A stand-in checkout holding `script` and a sentinel where the script writes; returns the script's path and the sentinel's."""
    os.makedirs(tmp_path / "scripts")
    shutil.copy(os.path.join(REPO, "scripts", script), tmp_path / "scripts" / script)
    target = tmp_path / written
    if written.endswith(".py") or written.endswith(".json"):
        target.parent.mkdir(parents=True)
        target.write_text("sentinel\n", encoding="utf-8")
        return tmp_path / "scripts" / script, target
    target.mkdir(parents=True)
    (target / "sentinel.txt").write_text("sentinel\n", encoding="utf-8")
    return tmp_path / "scripts" / script, target / "sentinel.txt"


def _run(script, *arguments):
    environment = dict(os.environ, PYTHONPATH=SOURCE)
    return subprocess.run([sys.executable, str(script), *arguments], capture_output=True, text=True, timeout=120, env=environment)


@pytest.mark.parametrize("script,written", SCRIPTS, ids=[name for name, _ in SCRIPTS])
@pytest.mark.parametrize("flag", ["--help", "-h"])
def test_help_prints_the_usage_and_changes_nothing(tmp_path, script, written, flag):
    path, sentinel = _tree(tmp_path, script, written)
    done = _run(path, flag)
    assert done.returncode == 0, done.stderr
    assert "usage" in done.stdout.lower()
    assert sentinel.read_text(encoding="utf-8") == "sentinel\n", f"{script} {flag} changed what it writes"


def test_an_unknown_option_of_the_lock_is_an_error_not_a_rewrite(tmp_path):
    path, sentinel = _tree(tmp_path, *SCRIPTS[2])
    done = _run(path, "--nonsense")
    assert done.returncode == 2 and "unrecognized" in done.stderr
    assert sentinel.read_text(encoding="utf-8") == "sentinel\n"


def test_the_shoelace_script_without_its_folder_is_an_error_that_empties_nothing(tmp_path):
    path, sentinel = _tree(tmp_path, *SCRIPTS[0])
    done = _run(path)
    assert done.returncode == 2 and "package" in done.stderr
    assert sentinel.read_text(encoding="utf-8") == "sentinel\n"
