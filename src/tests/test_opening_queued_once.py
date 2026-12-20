# tests/test_opening_queued_once.py

"""
OPS.336: an opening that is under way is not queued a second time.

The end of a stage queues the next stage's opening and then marks itself done (`units._end_stage`: `enqueue_open`, then `planrows.mark_ended(..., RELEASE)`). A process killed between the two leaves a
stage that reads as not ended, so the next attempt (the unit's retry, the supervisor's reconciler) ends it again and queues the opening again. While the lease of the stage's end stood for half an hour
that attempt came long after the cut. Since the lease of a killed process is taken over at once (OPS.336) it comes while the cut runs, and `planrows.queue_opening` made the opening's row `ready`
whatever its state: the launcher's next turn forked a second cut of the same stage beside the first and let go of the first.

Two guards, each tested here on a real ledger with the stand-in processes of `tests/test_launcher.py`:

* `planrows.queue_opening` leaves a `running` row as it is (every other state is made `ready`, as before);
* `units._end_stage` queues nothing when the opening is cut, waiting or in the launcher's hands (`units._opening_under_way`), and only writes its mark.
"""

import pytest

from planetgen.queue import ledger, planrows, runrecord, units, wrapper
from tests.test_dead_job_holds_its_run import Hands, unopened  # noqa: F401 -- `unopened` is a fixture
from tests.test_held_runs import _job_state
from tests.test_queue_page import _run, conn, control_config, web_app  # noqa: F401 -- the fixtures a run with a real ledger is made of
from tests.test_stage_end_lease import _gone_process_token

pytestmark = [pytest.mark.fresh_database]


def _set_state(conn, run_id, row, state):  # noqa: F811
    control = planrows.control_connection(conn, run_id)
    try:
        ledger.set_job_state(control, row, state)
        control.commit()
    finally:
        control.close()


def _opening_rows(conn, run_id):  # noqa: F811
    """`[(row id, state)]` of every opening row of the run, in order."""
    control = planrows.control_connection(conn, run_id)
    try:
        return [(row["id"], row["state"]) for row in control.execute("SELECT id, state FROM engine_jobs WHERE run_id = ? AND command = ? ORDER BY id",
                                                                     (planrows.engine_run(conn, run_id, control), planrows.OPENING)).fetchall()]
    finally:
        control.close()


# --- planrows.queue_opening -----------------------------------------------------------------------------------------------------------------------------------------------------------

def test_an_opening_that_is_cutting_its_stage_is_not_handed_out_a_second_time(conn, unopened):  # noqa: F811
    """The find, by its effect: queued again while it ran, the row was `ready`, and the next turn forked a second process for it."""
    run_id, row, hands = unopened
    assert hands.turn() == [row] and _job_state(conn, run_id, row) == "running"
    first = hands.one.running[row]
    assert planrows.queue_opening(conn, run_id, 0) == row, "the row it names is the one there is"
    assert _job_state(conn, run_id, row) == "running"
    assert hands.turn() == [], "nothing is handed out"
    assert len(hands.forker.forked) == 1 and hands.one.running[row] is first, "one process cuts the stage, and the launcher still holds it"


@pytest.mark.parametrize("state", ["done", "failed", "canceled", "waiting", "ready"])
def test_an_opening_that_is_not_running_is_made_ready_as_before(conn, unopened, state):  # noqa: F811
    """An opening that ended, failed or was set aside is handed out again by a new queuing (Retry held and `reopen_pending` count on it); one that waits stays as it is."""
    run_id, row, hands = unopened
    _set_state(conn, run_id, row, state)
    assert planrows.queue_opening(conn, run_id, 0) == row
    assert _opening_rows(conn, run_id) == [(row, "ready")], "one row, ready"
    assert hands.turn() == [row]


def test_an_opening_left_running_by_a_process_that_is_gone_is_still_the_launchers_to_settle(conn, unopened):  # noqa: F811
    """What the guard leaves alone is not lost: a `running` row with no process is found by `Launcher.recover` and handed out again."""
    run_id, row, hands = unopened
    assert hands.turn() == [row]
    other = Hands(conn, run_id)                 # a supervisor that starts after the first one ended: it holds no process of the row
    try:
        other.one._gone = lambda pid: True      # the first supervisor's process is gone
        assert planrows.queue_opening(conn, run_id, 0) == row and _job_state(conn, run_id, row) == "running"
        runrecord.begin_opening(conn, run_id, 0)        # the mark the killed process set and never took off
        assert other.one.recover() == [row] and _job_state(conn, run_id, row) == "ready"
        assert runrecord.opening(conn, run_id) is None, "a follower is not told an opening is under way when its process is gone"
    finally:
        other.close()


# --- units._end_stage -----------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def end_owed(conn, web_app, monkeypatch):  # noqa: F811
    """A live run of two stages whose first stage was completed by its only unit, and whose end is owed (the conclusion and the statistics stand in; the queuing of the opening is the real one)."""
    run_id = _run(conn, units_count=1, done=1)
    assert units.stage_unended(conn, run_id, 0)
    counted = {"concluded": 0}

    def conclude(c, r, i, label=None):
        counted["concluded"] += 1
        planrows.mark_ended(c, r, i, planrows.CONCLUDE)
        return 0.0

    monkeypatch.setattr(wrapper, "conclude_stage_job", conclude)
    monkeypatch.setattr(wrapper, "finish_stage_job", lambda c, r, i, took=0.0: planrows.mark_ended(c, r, i, planrows.FINISH))
    hands = Hands(conn, run_id)
    try:
        yield run_id, hands, counted
    finally:
        hands.close()


def _killed_after_it_queued(conn, run_id, monkeypatch):  # noqa: F811
    """The first attempt at the end of stage 0, killed after it queued the opening of stage 1 and before it marked the end done. Returns the opening's row."""
    marks = []
    real = planrows.mark_ended

    def mark(c, r, i, role):
        if role == planrows.RELEASE:
            raise KeyboardInterrupt("killed here")          # not an `Exception`: nothing in the end of a stage catches it, as nothing catches a kill
        marks.append(role)
        real(c, r, i, role)

    monkeypatch.setattr(planrows, "mark_ended", mark)
    with pytest.raises(KeyboardInterrupt):
        units._end_stage(conn, run_id, 0, wrapper)
    monkeypatch.setattr(planrows, "mark_ended", real)
    conn.set(runrecord.ending_key(run_id, 0), _gone_process_token(), ex=units.ENDING_LEASE_SECONDS)     # a killed process gives no lease back (the stand-in's `finally` did): the next attempt finds it held by a process that is gone
    assert marks == [planrows.CONCLUDE, planrows.FINISH] and units.stage_unended(conn, run_id, 0)
    ((row, state),) = _opening_rows(conn, run_id)
    assert state == "ready"
    return row


def test_the_end_of_a_stage_carried_on_while_the_next_stage_is_being_cut_leaves_the_cut_alone(conn, end_owed, monkeypatch):  # noqa: F811
    run_id, hands, counted = end_owed
    row = _killed_after_it_queued(conn, run_id, monkeypatch)
    assert hands.turn() == [row] and _job_state(conn, run_id, row) == "running"
    assert units.repair_unended_stages(conn, run_id, wrapper) == [0]
    assert _opening_rows(conn, run_id) == [(row, "running")]
    assert not units.stage_unended(conn, run_id, 0), "the end is marked done: nothing comes for it again"
    assert counted["concluded"] == 1, "and it concluded once"
    assert hands.turn() == [] and len(hands.forker.forked) == 1


def test_the_end_of_a_stage_carried_on_before_the_opening_was_handed_out_queues_no_second_one(conn, end_owed, monkeypatch):  # noqa: F811
    run_id, hands, counted = end_owed
    row = _killed_after_it_queued(conn, run_id, monkeypatch)
    assert units.repair_unended_stages(conn, run_id, wrapper) == [0]
    assert _opening_rows(conn, run_id) == [(row, "ready")] and not units.stage_unended(conn, run_id, 0)
    assert hands.turn() == [row] and len(hands.forker.forked) == 1


def test_the_end_of_a_stage_carried_on_after_the_next_stage_was_cut_does_not_hand_the_cut_out_again(conn, end_owed, monkeypatch):  # noqa: F811
    """A small stage is cut in under a second, so the retry can come after the cut: the opening's row stays `done` (queued again, it ran, found its stage cut, and ended `canceled` on a stage that runs)."""
    run_id, hands, counted = end_owed
    row = _killed_after_it_queued(conn, run_id, monkeypatch)
    conn.set(runrecord.opened_key(run_id, 1), 1)
    _set_state(conn, run_id, row, "done")
    assert units.repair_unended_stages(conn, run_id, wrapper) == [0]
    assert _opening_rows(conn, run_id) == [(row, "done")] and not units.stage_unended(conn, run_id, 0)
    assert hands.turn() == []


def test_the_end_of_a_stage_that_never_queued_its_opening_queues_it(conn, end_owed):  # noqa: F811
    """The ordinary end, and the retry of an end that was killed before the queuing: nothing is under way, so the opening is queued, once."""
    run_id, hands, counted = end_owed
    assert _opening_rows(conn, run_id) == [] and not units._opening_under_way(conn, run_id, 1)
    units._end_stage(conn, run_id, 0, wrapper)
    ((row, state),) = _opening_rows(conn, run_id)
    assert state == "ready" and not units.stage_unended(conn, run_id, 0) and units._opening_under_way(conn, run_id, 1)
    units._end_stage(conn, run_id, 0, wrapper)
    assert _opening_rows(conn, run_id) == [(row, "ready")]


def test_past_the_last_stage_nothing_is_under_way(conn, end_owed):  # noqa: F811
    """The last stage's end has no opening to find: `enqueue_open` finishes the run there, and a key or a row of that index must not stop it."""
    run_id, hands, counted = end_owed
    assert len(runrecord.declared_stages(conn, run_id)) == 2
    conn.set(runrecord.opened_key(run_id, 2), 1)
    assert not units._opening_under_way(conn, run_id, 2) and not units._opening_under_way(conn, run_id, 99)
