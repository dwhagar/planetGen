# tests/test_check_steps.py

"""A job that resets the galaxy checks its generating steps first, so a setting that cannot run does not wipe the galaxy and then fail (12-01, a New galaxy)."""

import json
import os
import subprocess
import sys

from planetgen.web import generate_page, jobs

SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _check(steps):
    return subprocess.run([sys.executable, "-m", "planetgen.cli.generate", "check-steps", "--steps-json", json.dumps(steps)],
                          cwd=SRC, env=dict(os.environ, PYTHONPATH=SRC), capture_output=True, text=True, timeout=300)


def test_a_good_step_passes_and_a_bad_one_fails_without_running_anything():
    assert _check([["versions"]]).returncode == 0
    done = _check([["versions"], ["sector", "--no-such-option"]])
    assert done.returncode == 1, done
    assert "Step 2 of the job" in done.stderr + done.stdout          # OPS.347: a log message begins with a capital letter (`tests/test_no_own_log_formatting.py`)


def test_a_new_galaxy_checks_its_steps_before_the_reset():
    form = {"action": "new_galaxy", "confirm": "planetgen"}
    _kind, _title, steps = generate_page.build_job("new_galaxy", form, "planetgen")
    labels = [step["label"] for step in steps]
    assert labels[:3] == [generate_page.DATA_CHECK_LABEL, generate_page.CHECK_STEPS_LABEL, "Reset the galaxy"], labels
    argv = steps[1]["argv"]
    listed = json.loads(argv[argv.index("--steps-json") + 1])
    assert all(isinstance(entry, list) and entry for entry in listed) and len(listed) >= 2


def test_a_job_that_does_not_reset_has_no_check_step():
    _kind, _title, steps = generate_page.build_job("bright_band", {"down_to": "5"}, "planetgen")
    assert generate_page.CHECK_STEPS_LABEL not in [step["label"] for step in steps]
