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
# Enough systems per sector that a loaded machine cannot finish the whole run between the first sector being saved and the test's signal
# landing (TEST.101: with 6 the run sometimes ended on its own, exit status 0), few enough that the first sector is saved well inside
# START_WAIT_SECONDS: a system's atmosphere solve costs seconds (PERF.300 measured 8 minutes for the first 16-system sector on a quiet
# 4-core box, the run's workers busy in `surface_air.solve`), and the run has 296 sectors, so four systems each cannot end it before the signal.
NUM_SYSTEMS = 4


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


def _stop_the_supervisor(redis_server):
    """
    The run starts a real supervisor (the test's own `_spawn` stand-in is only in this process) and it outlives the case. Left alone it keeps
    probing the case's control database, which the next case drops, reads as starved, and holds that case's jobs (PERF.300). Ends every
    supervisor on this test's Redis, whole with the templates it started (it ends at its next turn, which a long read or a warm-up can hold
    up, and it may not have published its record yet), and clears its record, so each case starts as a first run does.
    """
    import psutil
    import redis

    found = []
    for process in psutil.process_iter(["pid", "cmdline"]):
        line = process.info["cmdline"] or []
        if "planetgen.cli.supervisor" in line and redis_server in line:
            found.append(process.info["pid"])
    for pid in found:
        try:
            os.killpg(os.getpgid(pid), signal.SIGKILL)
        except OSError:
            pass
    client = redis.Redis.from_url(redis_server)
    for key in client.scan_iter(match="planetgen:supervisor:*"):
        client.delete(key)


@pytest.mark.slow
@pytest.mark.parametrize("sig, group", [
    (signal.SIGINT, True),    # Ctrl+C in a terminal reaches the run and its workers
    (signal.SIGTERM, True),   # Cancel on the Generate page stops the step's whole process group
    (signal.SIGTERM, False),  # `kill <pid>` of the run alone
])
def test_interrupting_a_parallel_galaxy_run_leaves_no_half_written_sector(control_config, redis_server, sig, group):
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
        _stop_the_supervisor(redis_server)
    assert run.returncode != 0

    sectors, short, orphans = _sector_counts(control_config)
    assert sectors >= 1 and short == [] and orphans == 0
    # The run's record on Redis (PERF.98): the run is another process, so it is under the real key prefix.
    assert _run_states(redis_server, control_config.database, prefix="planetgen") == ["canceled"]
