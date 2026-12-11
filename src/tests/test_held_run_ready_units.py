# tests/test_held_run_ready_units.py

"""
OPS.348: the units of a held run that are still `ready` wait through the hold and run when the run is carried on.

A run held by `held.drain_run` (an update, a full disk) keeps its `ready` rows in the ledger for Retry held. A launcher that turned during the hold (the supervisor of the update's own warm-up, or the one
that goes on admitting once a full disk has room) handed them out all the same: each forked a process that found its run not live and did nothing, `Launcher.ended` ended the row `canceled`, and
`held.retry_held`, which queues again the rows that are not done or canceled, never ran the unit. The end of the update said "0 unfinished units queued again" and the run stood with a stage that could not end.

Three things hold it now, each tested here: the launcher's read leaves out the rows of a run the ledger says is held (`launcher.READY_RULE`); a unit that did nothing is settled by what its run's record says
at that turn (`Launcher._after_skip`: held, `waiting`; live again and not done, `ready`; held for good, `failed`; over or done, `canceled`); and Retry held takes a unit out of the held ones before the commit
that shows its row `ready`.

The ledger and Redis are real. The engine's tests hand the rows out with the launcher of `tests/inline_queue.py`, whose units run in this process; the rule's own cases use a launcher with no forker.
"""

import pytest
import redis

from planetgen.queue import held, jobview, launcher, ledger, planrows, runrecord
from tests import inline_queue
from tests.test_held_runs import _done, _fail, _job_state, _run_row, rows, run  # noqa: F401 -- `run` and `rows` are the fixtures of the held runs' tests
from tests.test_launcher import FakeForker, _ready, _state, control  # noqa: F401 -- `control` is the fixture of the launcher's tests
from tests.test_queue_page import KIND, _run, conn, control_config, web_app  # noqa: F401 -- the fixtures `run` is made of

pytestmark = [pytest.mark.fresh_database]


@pytest.fixture
def long_run(conn, web_app):  # noqa: F811
    """A live run whose first stage counts four units and has rows for three: the stage does not end when the three are done, so a test may run them (what follows a stage's end is not this file's business)."""
    run_id = _run(conn, units_count=4, done=0)
    planrows.record_cut(conn, run_id, 0, KIND, [({"n": n}, 1.0) for n in range(3)], 3.0, {"count": 3})
    conn.set(runrecord.opened_key(run_id, 0), 1)
    return run_id


@pytest.fixture
def long_rows(conn, long_run):  # noqa: F811
    control = planrows.control_connection(conn, long_run)
    try:
        return [row["id"] for row in control.execute("SELECT id FROM engine_jobs WHERE run_id = ? AND item_key <> '' ORDER BY id", (jobview.engine_run(conn, long_run),)).fetchall()]
    finally:
        control.close()


def _done_units(conn, run):
    return sorted(int(unit) for unit in conn.smembers(runrecord.done_key(run, 0)))


def _states(conn, run, rows):
    return [_job_state(conn, run, row) for row in rows]


def _waited(conn, run, row):
    control = planrows.control_connection(conn, run)
    try:
        return control.execute("SELECT waited FROM engine_jobs WHERE id = ?", (row,)).fetchone()["waited"]
    finally:
        control.close()


def _set_row(conn, run, row, state):
    control = planrows.control_connection(conn, run)
    try:
        ledger.set_job_state(control, row, state)
        control.commit()
    finally:
        control.close()


def _forker(before=None, after=None):
    """An inline forker that calls `before()` once, just before the first unit is forked (so after the launcher read its rows), and `after()` once, just after that unit's process ended."""
    class Forker(inline_queue.InlineForker):
        def fork(self, kind, runner, job=None, template=None):
            first = self.made == 0
            if first and before is not None:
                before()
            forked = super().fork(kind, runner, job, template)
            if first and after is not None:
                after()
            return forked
    return Forker


# --- the engine: a drain, a launcher that turns during the hold, the end of the update ----------------------------------------------------------------------------------------------------

def test_the_ready_units_of_a_drained_run_are_not_handed_out_while_it_is_held(conn, long_run, long_rows):
    """The find: all three were handed out, did nothing and ended `canceled`; the end of the update queued 0 units and the run could not finish."""
    run, rows = long_run, long_rows
    assert planrows.release_units(conn, run, 0) == 3
    assert _states(conn, run, rows) == ["ready"] * 3
    assert held.drain_run(conn, run)
    assert inline_queue.run_ready_rows() == 0, "the launcher of the update's own warm-up turns and hands out nothing of the held run"
    assert _states(conn, run, rows) == ["ready"] * 3, "every row is as the hold found it"
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and "goes on" in lines[0]
    assert runrecord.run_state(conn, run) == "running" and _run_row(conn, run)["state"] == "running"
    assert inline_queue.run_ready_rows() == 3, "and the units run once the run goes on"
    assert _states(conn, run, rows) == ["done"] * 3 and _done_units(conn, run) == [0, 1, 2]
    assert runrecord.run_state(conn, run) == "running", "its fourth unit is still to come"


def test_a_full_disks_hold_keeps_the_ready_units_for_retry_held_the_same_way(conn, run, rows):
    planrows.release_units(conn, run, 0)
    assert held.drain_run(conn, run, "the disk is full", held_for="disk")
    assert inline_queue.run_ready_rows() == 0
    assert _states(conn, run, rows) == ["ready"] * 3
    assert held.resume_after_update(conn) == [], "only a person carries a disk hold on"
    assert held.retry_held(conn, run, who="a person") == {"requeued": 0}
    assert _states(conn, run, rows) == ["ready"] * 3 and _run_row(conn, run)["state"] == "running"


def test_a_unit_handed_out_as_the_run_is_held_goes_back_to_waiting_and_is_queued_again(conn, long_run, long_rows, monkeypatch):
    """The launcher had read its rows when the drain came: each unit finds the run held and does nothing. `canceled`, they were lost; `waiting`, the end of the update queues them again."""
    run, rows = long_run, long_rows
    planrows.release_units(conn, run, 0)
    monkeypatch.setattr(inline_queue, "FORKER", _forker(before=lambda: held.drain_run(conn, run)))
    assert inline_queue.run_ready_rows() == 3, "handed out by the turn that had read them"
    assert _states(conn, run, rows) == ["waiting"] * 3
    assert all(_waited(conn, run, row) == launcher.HELD_SKIP_TEXT for row in rows)
    assert _done_units(conn, run) == [], "none of them ran"
    monkeypatch.setattr(inline_queue, "FORKER", inline_queue.InlineForker)
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and "goes on: 3 unfinished units queued again" in lines[0]
    assert _states(conn, run, rows) == ["ready"] * 3 and all(_waited(conn, run, row) is None for row in rows)
    assert inline_queue.run_ready_rows() == 3 and _states(conn, run, rows) == ["done"] * 3 and _done_units(conn, run) == [0, 1, 2]


def test_a_unit_that_found_its_run_held_runs_when_the_run_was_carried_on_before_the_launcher_looked(conn, long_run, long_rows, monkeypatch):
    """The other order: the hold ended between the unit's look and the launcher's. The row was `running`, so Retry held left it alone; it is `ready` again and runs at the next turn."""
    run, rows = long_run, long_rows
    planrows.release_units(conn, run, 0)
    monkeypatch.setattr(inline_queue, "FORKER", _forker(before=lambda: held.drain_run(conn, run), after=lambda: held.retry_held(conn, run, who="a person")))
    assert inline_queue.run_ready_rows() == 4, "unit 0 twice (its run was held at its first look), units 1 and 2 once"
    assert _states(conn, run, rows) == ["done"] * 3 and _done_units(conn, run) == [0, 1, 2]
    assert runrecord.run_state(conn, run) == "running"


def test_a_unit_held_for_good_that_is_handed_out_keeps_the_state_retry_held_queues_again(conn, run, rows):
    """A held unit whose row a recovery made `ready` (its supervisor ended as it failed): it does nothing, and its row is `failed` again, not `canceled`, so Retry held still queues it."""
    _fail(conn, run, rows, 1)
    assert held.is_held(conn, run, 0, 1) and _job_state(conn, run, rows[1]) == "failed"
    _set_row(conn, run, rows[1], "ready")
    assert inline_queue.run_ready_rows() == 1
    assert _job_state(conn, run, rows[1]) == "failed" and held.is_held(conn, run, 0, 1)
    _done(conn, run, rows, 0)
    _done(conn, run, rows, 2)
    assert held.settle(conn, run) and runrecord.run_state(conn, run) == "held"
    assert held.retry_held(conn, run, who="boss") == {"requeued": 1}
    assert _job_state(conn, run, rows[1]) == "ready" and not held.is_held(conn, run, 0, 1)


def test_a_unit_of_a_run_that_is_over_is_still_canceled(conn, run, rows):
    planrows.release_units(conn, run, 0)
    runrecord.finish_run(conn, run, "failed", error="ended by a test")
    assert inline_queue.run_ready_rows() == 3
    assert _states(conn, run, rows) == ["canceled"] * 3 and all(_waited(conn, run, row) == launcher.SKIPPED_TEXT for row in rows)


def test_a_unit_that_was_already_done_is_still_canceled(conn, run, rows):
    planrows.release_units(conn, run, 0, skip=(0, 2))
    runrecord.unit_done(conn, run, 0, 1, seconds=1.0)          # done in the run's record; its row was left `ready`
    assert inline_queue.run_ready_rows() == 1
    assert _job_state(conn, run, rows[1]) == "canceled" and _waited(conn, run, rows[1]) == launcher.SKIPPED_TEXT


# --- Retry held: a unit leaves the held ones before its row is shown ready -----------------------------------------------------------------------------------------------------------

def test_retry_held_takes_the_units_out_of_the_held_ones_before_the_commit_that_makes_them_ready(conn, run, rows, monkeypatch):
    """After the commit, a launcher's turn could hand the unit out while it still read as held: it did nothing and was not run again."""
    _done(conn, run, rows, 0)
    _done(conn, run, rows, 2)
    _fail(conn, run, rows, 1)
    assert runrecord.run_state(conn, run) == "held"
    real, seen = planrows.control_connection, []

    class Watched:
        def __init__(self, inner):
            self.inner = inner

        def commit(self):
            seen.append((held.is_held(conn, run, 0, 1), self.inner.execute("SELECT state FROM engine_jobs WHERE id = ?", (rows[1],)).fetchone()["state"]))
            return self.inner.commit()

        def __getattr__(self, name):
            return getattr(self.inner, name)

    monkeypatch.setattr(planrows, "control_connection", lambda *args, **kwargs: Watched(real(*args, **kwargs)))
    assert held.retry_held(conn, run, who="boss") == {"requeued": 1}
    ready = [was_held for was_held, state in seen if state == "ready"]
    assert ready and not any(ready), seen


# --- the launcher's read: the rows of a run the ledger says is held -------------------------------------------------------------------------------------------------------------------

HOST = launcher.memorygate.Host(64000.0, 60000.0, 32, 0.2)


def _plain_launcher(control, forker=None):
    return launcher.Launcher(control, forker or FakeForker(), read_host=lambda: HOST, memory_kills=lambda: 0)


@pytest.mark.parametrize("window", [None, 2], ids=["the short read", "the read past the window"])
def test_the_read_leaves_out_a_held_run_and_takes_it_again_when_it_goes_on(control, monkeypatch, window):
    if window:
        monkeypatch.setattr(launcher, "READY_WINDOW", window)        # both statements of `ready_rows` carry the rule
    held_run, other = _ready(control, count=3), _ready(control, count=1)
    ledger.set_run_state(control, held_run, "held", "stopped for update")
    control.commit()
    one = _plain_launcher(control)
    assert {row["run_id"] for row in one.ready_rows()} == {other}
    one.turn()
    assert _state(control, held_run) == [("0", "ready", 0), ("1", "ready", 0), ("2", "ready", 0)] and _state(control, other) == [("0", "running", 0)]
    ledger.set_run_state(control, held_run, "running")
    control.commit()
    assert {row["run_id"] for row in one.ready_rows()} == {held_run}
    one.turn()
    assert [state for _key, state, _attempt in _state(control, held_run)].count("running") == (window or 3), "a turn starts what it read"


@pytest.mark.parametrize("state", ["waiting", "running", "done", "canceled"])
def test_a_run_in_any_other_state_is_read_as_before(control, state):
    """Only `held` holds a row back here: what a run that is over does with its rows is the cancel's business (`controls.end_rows`), and a unit of one skips."""
    run = _ready(control, count=2)
    ledger.set_run_state(control, run, state)
    control.commit()
    assert len(_plain_launcher(control).ready_rows()) == 2


def test_a_held_runs_opening_waits_like_its_units(control):
    run = ledger.add_run(control, "generate", "g1")
    ledger.add_jobs(control, run, [{"stage": "fill", "command": planrows.OPENING, "arguments": {"index": 0, "run_id": "20261201-held"}, "claim_mb": 300}])
    control.execute("UPDATE engine_jobs SET state = 'ready' WHERE run_id = ?", (run,))
    ledger.set_run_state(control, run, "held", "stopped for update")
    control.commit()
    one = _plain_launcher(control)
    assert one.turn() == [] and one.ready_rows() == []
    ledger.set_run_state(control, run, "running")
    control.commit()
    assert len(one.turn()) == 1


# --- the rule alone: every answer of `_after_skip` ------------------------------------------------------------------------------------------------------------------------------------

def _skipped(said):
    started = launcher.Started({"command": KIND}, None, "plain", None)
    started.said = said
    return started


def _said(run_id, stage=0, unit=1, result=None):
    return {"event": "unit", "run_id": run_id, "stage": stage, "unit": unit, "result": {"skipped": True} if result is None else result}


def _rule(conn, said, opening=False):
    return launcher.Launcher(None, None, spawner=conn)._after_skip(_skipped(said), opening)


CANCELED = ("canceled", launcher.SKIPPED_TEXT)


def test_the_rule_for_a_live_run_a_held_run_and_a_run_that_is_over(conn, run, rows):
    assert _rule(conn, [_said(run)]) == ("ready", None), "live and not done: it was held when the unit looked, and goes again"
    assert held.drain_run(conn, run)
    assert _rule(conn, [_said(run)]) == ("waiting", launcher.HELD_SKIP_TEXT)
    assert _rule(conn, [_said(run, unit="1")]) == ("waiting", launcher.HELD_SKIP_TEXT), "a unit number said as text names the same unit"
    assert _rule(conn, [_said(run)], opening=True) == CANCELED, "an opening is queued again by `units.reopen_pending`"
    held.retry_held(conn, run)
    conn.hset(runrecord.run_key(run), "state", "canceling")
    assert _rule(conn, [_said(run)]) == CANCELED, "a run that is being canceled is not carried on"
    for over in runrecord.FINAL_STATES:
        conn.hset(runrecord.run_key(run), "state", over)
        assert _rule(conn, [_said(run)]) == CANCELED, over


def test_the_rule_for_a_unit_that_is_done_or_held_for_good(conn, run, rows):
    runrecord.unit_done(conn, run, 0, 0, seconds=1.0)
    assert _rule(conn, [_said(run, unit=0)]) == CANCELED
    assert _rule(conn, [_said(run, unit=0, result={"resumed": True})]) == CANCELED, "a unit that carried on its stage's end (OPS.336) was done"
    _fail(conn, run, rows, 1)
    assert _rule(conn, [_said(run, unit=1)]) == ("failed", None), "held for good in a live run: the state its hold gave it"
    assert _rule(conn, [_said(run, unit=2)]) == ("ready", None)
    assert held.drain_run(conn, run)
    assert _rule(conn, [_said(run, unit=0)]) == CANCELED, "done wins over held: there is nothing to run again"
    assert _rule(conn, [_said(run, unit=1)]) == ("waiting", launcher.HELD_SKIP_TEXT)


@pytest.mark.parametrize("said", [
    [],
    [{"event": "progress", "done": 1}],
    [{"event": "unit", "result": {"skipped": True}}],
    [{"event": "unit", "run_id": None, "stage": 0, "unit": 1, "result": {"skipped": True}}],
    [{"event": "unit", "run_id": "no-such-run", "stage": None, "unit": 1, "result": {"skipped": True}}],
    [{"event": "unit", "run_id": "no-such-run", "stage": 0, "unit": None, "result": {"skipped": True}}],
    [_said("no-such-run")],
    [_said("")],
    [_said("x" * 5000)],
    [_said(12345)],
    [_said("no-such-run", stage=10 ** 9, unit=10 ** 12)],
    [_said("no-such-run", stage=-1, unit=-1)],
], ids=["nothing said", "no unit message", "a message that names nothing", "no run", "no stage", "no unit", "an unknown run", "an empty run id", "a very long run id", "a number for a run id",
        "numbers past any stage", "negative numbers"])
def test_a_skip_that_names_no_run_the_record_knows_is_canceled(conn, said):
    assert _rule(conn, said) == CANCELED


def test_the_last_thing_the_job_said_of_its_unit_counts(conn, run, rows):
    assert held.drain_run(conn, run)
    assert _rule(conn, [_said("no-such-run"), {"event": "progress"}, _said(run)]) == ("waiting", launcher.HELD_SKIP_TEXT)
    assert _rule(conn, [_said(run), _said("no-such-run")]) == CANCELED


def test_a_launcher_with_no_redis_cancels_as_before(conn, run, rows):
    assert held.drain_run(conn, run)
    assert launcher.Launcher(None, None)._after_skip(_skipped([_said(run)]), False) == CANCELED


def test_a_record_that_cannot_be_read_leaves_the_unit_ready(run):
    class Down:
        def sismember(self, key, value):
            raise redis.exceptions.ConnectionError("the server is gone")

    assert launcher.Launcher(None, None, spawner=Down())._after_skip(_skipped([_said(run)]), False) == ("ready", None)
