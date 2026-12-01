# tests/test_launcher_ready_rows.py

"""
OPS.335: the rows a launcher's turn reads when more than `launcher.READY_WINDOW` are ready. A stage with a long line of ready rows, held back by its cap, must not hide the rows another run wrote after them.

Run against the test MySQL (`mysql_config`), with the launcher's fork faked as in `tests/test_launcher.py`.
"""

import pytest

from planetgen.queue import launcher, ledger, memorygate
from tests.test_launcher import FakeForker, control  # noqa: F401 -- `control` is the fixture of the launcher's tests

HOST = memorygate.Host(64000.0, 60000.0, 32, 0.2)
"""Room for every unit of these tests at once: what holds a unit back here is its stage's cap and nothing else."""


def _run(control, kind, stage, command, units, cap=None, job_class="bulk"):
    """A ledger run with one cut stage (its `open` row done, holding `cap`) and `units` ready unit rows; returns the run's id."""
    run = ledger.add_run(control, kind, "g1")
    opened = {"index": 0, "plan": {}, "run_id": f"20261201-{run}"}
    if cap is not None:
        opened["cap"] = cap
    ledger.add_jobs(control, run, [{"stage": stage, "command": "open", "arguments": opened, "job_class": job_class}]
                    + [{"stage": stage, "command": command, "item_key": str(number), "arguments": {"args": {"unit": number}, "cost": 1.0}, "claim_mb": 200, "job_class": job_class} for number in range(units)])
    control.execute("UPDATE engine_jobs SET state = 'ready' WHERE run_id = ? AND item_key <> ''", (run,))
    control.execute("UPDATE engine_jobs SET state = 'done' WHERE run_id = ? AND command = 'open'", (run,))
    control.commit()
    return run


def _states(control, run):
    return {row["state"]: row["n"] for row in control.execute("SELECT state, COUNT(*) AS n FROM engine_jobs WHERE run_id = ? AND item_key <> '' GROUP BY state", (run,)).fetchall()}


def _launcher(control):
    return launcher.Launcher(control, FakeForker(), read_host=lambda: HOST, memory_kills=lambda: 0)


@pytest.mark.parametrize("backlog", [launcher.READY_WINDOW - 1, launcher.READY_WINDOW, launcher.READY_WINDOW + 100, 3 * launcher.READY_WINDOW])
def test_a_long_line_of_one_stage_does_not_hide_the_job_of_another_run(control, backlog):
    """The find: with `READY_WINDOW + 100` rows of a capped stage ahead of it, the other run's unit was never read, so it never started and no reason was written on its row."""
    first = _run(control, "maintenance", "warm", "warm-unit", backlog, cap=2)
    second = _run(control, "generate", "fill", "fill-unit", 1)
    one = _launcher(control)
    one.turn()
    assert _states(control, first) == {"running": 2, "ready": backlog - 2}, "the capped stage runs as many as its cap"
    assert _states(control, second) == {"running": 1}, "the other run's unit is read and started in the same turn"


def test_every_stage_with_ready_rows_has_a_place_in_the_read(control):
    """Three stages past the window between them: each has rows in the read, the oldest of each first, and the read is no longer than the window."""
    runs = [_run(control, "generate", f"stage-{number}", "fill-unit", launcher.READY_WINDOW, cap=1) for number in range(3)]
    rows = _launcher(control).ready_rows()
    assert len(rows) == launcher.READY_WINDOW and [row["id"] for row in rows] == sorted(row["id"] for row in rows), "the window's worth, oldest first"
    by_run = {run: [row for row in rows if row["run_id"] == run] for run in runs}
    assert sorted(len(found) for found in by_run.values()) == [166, 167, 167], "the stages share the read evenly"
    for run, found in by_run.items():
        oldest = [row["id"] for row in control.execute("SELECT id FROM engine_jobs WHERE run_id = ? AND item_key <> '' ORDER BY id LIMIT ?", (run, len(found))).fetchall()]
        assert [row["id"] for row in found] == oldest, "of a stage, its oldest rows"


def test_a_single_long_stage_reads_its_oldest_rows_as_before(control):
    run = _run(control, "generate", "fill", "fill-unit", launcher.READY_WINDOW + 250)
    rows = _launcher(control).ready_rows()
    oldest = [row["id"] for row in control.execute("SELECT id FROM engine_jobs WHERE run_id = ? AND item_key <> '' ORDER BY id LIMIT ?", (run, launcher.READY_WINDOW)).fetchall()]
    assert [row["id"] for row in rows] == oldest


def test_a_row_held_back_by_its_retry_wait_takes_no_place(control):
    """A row whose `not_before` has not come is not read, in the long read as in the short one."""
    run = _run(control, "generate", "fill", "fill-unit", launcher.READY_WINDOW + 10)
    other = _run(control, "generate", "later", "fill-unit", 2)
    control.execute("UPDATE engine_jobs SET not_before = NOW(6) + INTERVAL 1 HOUR WHERE run_id = ? AND item_key = '0'", (other,))
    control.commit()
    rows = _launcher(control).ready_rows()
    assert [row["item_key"] for row in rows if row["run_id"] == other] == ["1"] and len(rows) == launcher.READY_WINDOW
    assert sum(row["run_id"] == run for row in rows) == launcher.READY_WINDOW - 1
