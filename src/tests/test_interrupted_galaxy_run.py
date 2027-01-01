# tests/test_interrupted_galaxy_run.py

"""
TEST.21, canceling a run: SIGTERM, Ctrl+C and `SystemExit` during a
parallel run end it as canceled and leave no half-written sector.
"""

import os
import signal
import subprocess
import sys
import time

import pytest

from planetgen.db import store as _db

from tests.test_galaxy_gen import _mysql_argv, _plan_wide_galaxy
from tests.test_work_queue import _run_states, control_config  # noqa: F401 -- fixture

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


START_WAIT_SECONDS = 480
"""How long a test waits for a run to save its first sector before it calls the run hung (TEST.141). It guards a hang,
not a speed: a gate that saturates the machine took longer than 120 s, and a run that dies fails at once whatever this is."""

GALAXY_SHELL = 5
# One system per sector (TEST.955). The first sector is saved when ONE system of it is made, and a system costs about 4 minutes on a quiet 4-core box
# (PERF.300, PERF.301: the air history, `surface_air.solve`), 250 s each under a gate's load: with four systems the first sector took 985 s and then
# 2,187 s beside other runs, past START_WAIT_SECONDS, whatever the tables cost (they are built and kept in 88 s; TEST.955 measured both). The run has
# 296 sectors, so one system each still cannot end it before the signal (TEST.101: with 6 systems on a far smaller run it sometimes ended on its own, exit 0),
# and both workers are still inside a later sector when the signal lands. A sector and all its systems are written in ONE transaction (`store.save_sector`), so
# a sector with some of its systems cannot be seen: that all-or-nothing is proved by `test_db_sector_save_failure.py::test_a_save_failing_after_the_systems_leaves_nothing_behind`
# (a three-system sector, an error after the systems are written, nothing persists); this test keeps "no charted sector without its systems" (`short == []`).
NUM_SYSTEMS = 1


def _sector_counts(config):
    conn = _db.get_connection(config)
    try:
        sectors = conn.execute("SELECT COUNT(*) AS n FROM sectors").fetchone()["n"]
        short = conn.execute(
            "SELECT s.id, COUNT(ss.id) AS n FROM sectors s LEFT JOIN star_systems ss ON ss.sector_id = s.id"
            " JOIN chart_ledger c ON c.shell_index = s.shell_index AND c.band_index = s.band_index AND c.wedge_index = s.wedge_index"
            " GROUP BY s.id HAVING n < ?", (NUM_SYSTEMS,)).fetchall()      # a charted sector only: a rogue planet's landing cell has a row no fill charted (GEN.1111 part 7)   # a first fill adds bright stars' systems (GEN.633)
        orphans = conn.execute(
            "SELECT COUNT(*) AS n FROM star_systems ss LEFT JOIN sectors s ON s.id = ss.sector_id"
            " WHERE ss.sector_id IS NOT NULL AND s.id IS NULL").fetchone()["n"]
        conn.rollback()
        return sectors, short, orphans
    finally:
        conn.close()


_LAUNCH_GENERATE = ("from planetgen.generation import run_galaxy; run_galaxy.require_datasets = lambda: None; "
                    "from planetgen.cli import generate; generate.main()")
"""str: `python -m planetgen.cli.generate` with the data gate (GEN.590) passed: a test machine downloads no datasets."""


@pytest.fixture
def engine_on_the_control_database(control_config, monkeypatch, request):
    """The engine the run asks for (`ends_its_supervisor`), started on the control database of the case: the run is given `PLANETGEN_CONTROL_DATABASE` and its ledger rows are there, so an engine on the session's own would never see a unit."""
    monkeypatch.setenv("PLANETGEN_CONTROL_DATABASE", control_config.database)
    request.getfixturevalue("ends_its_supervisor")


@pytest.mark.slow
@pytest.mark.parametrize("sig, group", [
    (signal.SIGINT, True),    # Ctrl+C in a terminal reaches the run and its workers
    (signal.SIGTERM, True),   # Cancel on the Generate page stops the step's whole process group
    (signal.SIGTERM, False),  # `kill <pid>` of the run alone
])
def test_interrupting_a_parallel_galaxy_run_leaves_no_half_written_sector(control_config, redis_server, engine_on_the_control_database, sig, group):
    _plan_wide_galaxy(control_config)
    env = dict(os.environ, PLANETGEN_CONTROL_DATABASE=control_config.database, PLANETGEN_WORKERS="2")
    run = subprocess.Popen(
        [sys.executable, "-c", _LAUNCH_GENERATE, "sectors", "--shell", str(GALAXY_SHELL),
         "--num-systems", str(NUM_SYSTEMS), "--workers", "2"] + _mysql_argv(control_config),
        cwd=REPO, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, start_new_session=True,
        # A process inherits an ignored Ctrl+C, and the run then leaves it
        # alone ("someone else handles it") and finishes with status 0.
        # Another test in this pytest worker can leave SIGINT ignored
        # (TEST.101).
        preexec_fn=lambda: signal.signal(signal.SIGINT, signal.SIG_DFL))
    try:
        deadline = time.time() + START_WAIT_SECONDS
        while _sector_counts(control_config)[0] < 1:
            assert run.poll() is None, run.stderr.read().decode(errors="replace")[-2000:]
            assert time.time() < deadline, "no sector was saved"
            time.sleep(0.05)
        if group:
            os.killpg(run.pid, sig)
        else:
            os.kill(run.pid, sig)
        run.wait(timeout=300)
    finally:
        if run.poll() is None:
            os.killpg(run.pid, signal.SIGKILL)
            run.wait()
        # The engine the run asks for is the fixture's (nothing starts one for a command since OPS.434), and it ends with the case.
    assert run.returncode != 0

    sectors, short, orphans = _sector_counts(control_config)
    assert sectors >= 1 and short == [] and orphans == 0
    # The run's record on Redis (PERF.98): the run is another process, so it is under the real key prefix.
    assert _run_states(redis_server, control_config.database, prefix="planetgen") == ["canceled"]
