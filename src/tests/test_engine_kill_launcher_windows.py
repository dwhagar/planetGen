"""OPS.246 (the launcher killed between two windows, from the OPS.240 note of Lane 16): a launcher that dies in the middle of `planrows.spawn_window` (before or after each commit of the ledger) leaves a stage that the next launcher carries on, with every unit row written once and every unit run once. Every kill point of a window is tried, one at a time, over the whole stage.

TEST.875: the last commit the test counts is not a window's. It is the durable copy of the run record (`runstore.persist`, OPS.284), which the end of the run writes through the same control connection, so the last kill
landed in the test's own end of the run and passed out of the test. It is a kill point like the others now (`_ended`): the run is over in Redis either way and the copy is whole, the one before or the new one."""

import pytest

from planetgen.queue import planrows, runrecord, runstore
from tests.test_window_spawn import RAN, TOTAL, WINDOW, _rows, _spawn, _started, _units_of  # noqa: F401 -- the autouse fixture that cuts the stage into windows

from tests.test_window_spawn import _windowed  # noqa: F401

pytestmark = [pytest.mark.fresh_database]


class Killed(BaseException):
    """A launcher process that the kernel killed: nothing may catch it by accident."""


class _Counted:
    """The control connection of a window, whose commits are the points a kill lands on."""

    def __init__(self, real, plan):
        self._real, self._plan = real, plan

    def commit(self):
        number, self._plan["seen"] = self._plan["seen"], self._plan["seen"] + 1
        mode = self._plan["kills"].get(number)
        if mode == "before":
            self._plan["fired"].append(number)
            raise Killed(f"commit {number} before")
        self._real.commit()
        if mode == "after":
            self._plan["fired"].append(number)
            raise Killed(f"commit {number} after")

    def __getattr__(self, name):
        return getattr(self._real, name)


def _all_windows(conn, run_id, plan, monkeypatch, config):
    """A launcher's spawning, turn after turn: a turn that is killed ends, and the next turn is the next launcher's. The units of every window written are finished as the stage's own workers would finish them."""
    real = planrows.control_connection
    monkeypatch.setattr(planrows, "control_connection", lambda conn_, run: _Counted(real(conn_, run), plan))
    written = 0
    for _turn in range(4 * TOTAL):
        try:
            written += planrows.spawn_window(conn, run_id, 0)
        except Killed:
            pass
        names = [key for key, _state in _units_of(_rows(conn, run_id, config))]
        if len(names) >= TOTAL and _spawn(_rows(conn, run_id, config))["next"] >= TOTAL and _spawn_state(conn, run_id, config) == "done":
            break
        if names:
            conn.sadd(runrecord.done_key(run_id, 0), *names)
    return written


def _spawn_state(conn, run_id, config):
    return next(job for job in _rows(conn, run_id, config) if job["command"] == planrows.SPAWN)["state"]


REAL_CONTROL = planrows.control_connection
"""The control connection of a run as the code makes it, for the test's own reads (`_all_windows` puts the counted one in its place)."""


def _copy_state(conn, run_id):
    """The state the durable copy of the run's record says (`runstore.stored`), read on a connection of the test's own."""
    control = REAL_CONTROL(conn, run_id)
    try:
        return runstore.stored(control, run_id)["run"]["state"]
    finally:
        control.close()


def _ended(conn, run_id):
    """
    The end of the test's run: `(the state Redis says, the state the durable copy says)` after it.

    The last step of `runrecord.finish_run` writes the copy of the run record (`runstore.persist`: one row, one statement, one transaction on a connection of its own), and that commit is the last one a plan
    counts. A launcher killed there (TEST.875) has ended the run in Redis already (the state, the machine freed, the keys' time to live: what the pages and the supervisor read), and leaves a whole copy: the
    one the run had (`running`, one change behind) when the kill came before the commit, the new one when it came after. The stage's rows are not touched by it. A copy left behind is not written again
    (`persist` is best effort); it only matters if Redis loses the run too, and then `runstore.settle_lost` ends the run it restores as the lost one it takes it for.
    """
    try:
        runrecord.finish_run(conn, run_id, state="failed", error="the test is over with it")
    except Killed:
        pass
    return runrecord.run_state(conn, run_id), _copy_state(conn, run_id)


def _spawn_without_kills(mysql_config, monkeypatch):
    """`(commits, of them the windows')`: how many commits a stage written with no kill makes up to the end of its run, and how many of them are the windows' own (the rest is the end of the run's)."""
    conn, run_id = _started(mysql_config)
    plan = {"seen": 0, "kills": {}, "fired": []}
    _all_windows(conn, run_id, plan, monkeypatch, mysql_config)
    windows = plan["seen"]
    assert _ended(conn, run_id) == ("failed", "failed")
    return plan["seen"], windows


def test_every_commit_of_a_window_has_a_kill_that_leaves_the_stage_written_whole(mysql_config, monkeypatch):
    with monkeypatch.context() as patch:
        commits, windows = _spawn_without_kills(mysql_config, patch)
    assert 0 < windows == commits - 1, "the windows' commits, then the one of the run record's copy at the end of the run"
    for number in range(commits):
        for mode in ("before", "after"):
            with monkeypatch.context() as patch:
                conn, run_id = _started(mysql_config)
                plan = {"seen": 0, "kills": {number: mode}, "fired": []}
                _all_windows(conn, run_id, plan, patch, mysql_config)
                rows = _rows(conn, run_id, mysql_config)
                state, copy = _ended(conn, run_id)
                assert plan["fired"] == [number], f"commit {number} {mode} was not reached"
                assert state in ("failed", "done"), f"commit {number} {mode}: the run is over in Redis (ended here, or by itself when the turns after the kill finished the stage)"
                assert copy == ("running" if (number, mode) == (windows, "before") else state), f"commit {number} {mode}: the copy of the run record is whole, and behind only when its own commit was the one killed"
                assert [key for key, _state in _units_of(rows)] == list(range(TOTAL)), f"commit {number} {mode}: every unit row once, no gap"
                assert _spawn(rows)["next"] == TOTAL, f"commit {number} {mode}: the cursor is at the end"
