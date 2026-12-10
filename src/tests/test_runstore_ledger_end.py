# tests/test_runstore_ledger_end.py

"""
OPS.340: a run whose record Redis lost comes back as the ledger says it stood, when the copy it comes back from is one change behind.

The durable copy of a run's record is written after each change, best effort (`runstore.persist`, the last step of `runrecord.finish_run` and `hold_run`). A process killed in that write (TEST.875 kills it
there) leaves the copy `running` for a run that had ended or was held. When Redis then lost the run, `runstore.settle_lost` put it back live and ended it `failed` with "the machine restarted and took
the run's process away before the run ended": a generation that had ended done was shown failed, and `finish-run` took it for the run to carry on. The ledger's run row is written before the copy and
says how the run stood; the record now says the same. A run that comes back over or held is also given a lifetime in Redis again (it had none, and stood on the Queue page for good).

Real MySQL and Redis, the run of `tests/test_runstore.py`.
"""

import pytest

from planetgen.db import store
from planetgen.generation import finish_run
from planetgen.queue import controls, held, runcontrol, runrecord, runstore
from tests.test_plan_rows import _jobs
from tests.test_runstore import _ledger_state, _lose_redis, _no_copies_left_behind, _set_jobs, _started  # noqa: F401 -- `_no_copies_left_behind` is that file's own cleaning, wanted here too
from tests.test_window_spawn import _windowed  # noqa: F401 -- the fixture that registers the run's command

pytestmark = [pytest.mark.fresh_database]


def _control(mysql_config):
    return store.get_control_connection(store.control_mysql_config(mysql_config))


def _copy_state(mysql_config, run_id):
    control = _control(mysql_config)
    try:
        return runstore.stored(control, run_id)["run"]["state"]
    finally:
        control.close()


def _ledger_row(mysql_config, engine):
    control = _control(mysql_config)
    try:
        row = control.execute("SELECT state, held_reason, UNIX_TIMESTAMP(finished_at) AS finished FROM engine_runs WHERE id = ?", (engine,)).fetchone()
        return row["state"], row["held_reason"], None if row["finished"] is None else float(row["finished"])
    finally:
        control.close()


class _CopyNotKept:
    """What a process killed in the write of the copy leaves: the change is in Redis and in the ledger, the copy is one change behind."""

    def __init__(self, monkeypatch):
        self.monkeypatch = monkeypatch

    def __enter__(self):
        self.context = self.monkeypatch.context()
        patch = self.context.__enter__()
        patch.setattr(runrecord, "_keep", lambda conn, run_id: None)

    def __exit__(self, *exc):
        return self.context.__exit__(*exc)


def _messages(conn, run_id):
    return [fields.get("message") for _id, fields in runrecord.read_events(conn, run_id)]


def test_a_run_that_had_ended_done_comes_back_done_with_the_time_it_ended(mysql_config, monkeypatch):
    """The find: it came back `failed`, "the machine restarted ... before the run ended"."""
    conn, run_id, _step = _started(mysql_config)
    with _CopyNotKept(monkeypatch):
        assert runrecord.finish_run(conn, run_id, "done")
    engine, state = _ledger_state(conn, run_id, mysql_config)
    assert state == "done" and _copy_state(mysql_config, run_id) == "running", "the ledger knows the end, the copy is one change behind"
    ended_at = _ledger_row(mysql_config, engine)[2]
    control = _control(mysql_config)
    try:
        control.execute("UPDATE engine_runs SET finished_at = finished_at - INTERVAL 3 HOUR WHERE id = ?", (engine,))     # the machine was away for three hours
        control.commit()
    finally:
        control.close()
    _lose_redis(conn, run_id)
    marked = []
    monkeypatch.setattr(held, "mark_run", lambda *args: marked.append(args))
    assert runstore.settle_lost(conn) == [], "it had ended: this call ended nothing"
    after = runrecord.read_run(conn, run_id)
    assert after["state"] == "done" and after["error"] is None and not after["killed"]
    assert after["finished"] == pytest.approx(ended_at - 3 * 3600, abs=0.01), "the time it ended, not the time its record came back"
    assert _ledger_row(mysql_config, engine) == ("done", None, pytest.approx(ended_at - 3 * 3600, abs=1e-5)) and marked == [], "the ledger's row is left as it stands"
    assert _copy_state(mysql_config, run_id) == "done", "and the copy has caught up"
    assert 0 < conn.ttl(runrecord.run_key(run_id)) <= runrecord.KEEP_SECONDS and 0 < conn.ttl(runrecord.stage_key(run_id, 0)) <= runrecord.KEEP_SECONDS
    assert runstore.BACK_TEXT in _messages(conn, run_id)
    assert finish_run.last_incomplete(conn) != run_id, "finish-run does not take it for a run to carry on"
    assert runstore.settle_lost(conn) == [] and runrecord.read_run(conn, run_id)["state"] == "done", "settled once"


def test_a_run_a_person_had_canceled_comes_back_canceled(mysql_config, monkeypatch):
    conn, run_id, _step = _started(mysql_config)
    with _CopyNotKept(monkeypatch):
        assert runcontrol.cancel_run(conn, run_id, who="the test") is not None
    engine, state = _ledger_state(conn, run_id, mysql_config)
    assert state == "canceled" and _copy_state(mysql_config, run_id) == "running"
    before = _ledger_row(mysql_config, engine)
    _lose_redis(conn, run_id)
    assert runstore.settle_lost(conn) == []
    after = runrecord.read_run(conn, run_id)
    assert after["state"] == "canceled" and after["killed"] and after["error"] == runstore.ENDED_TEXT
    assert "restarted and took the run's process" not in after["error"], "not the words of a run the machine took away while it ran"
    assert _ledger_row(mysql_config, engine) == before and _copy_state(mysql_config, run_id) == "canceled"
    assert after["finished"] == pytest.approx(before[2], abs=0.01)


def test_a_run_that_had_failed_comes_back_failed_and_names_the_job(mysql_config, monkeypatch):
    conn, run_id, _step = _started(mysql_config)
    engine = _ledger_state(conn, run_id, mysql_config)[0]
    _set_jobs(mysql_config, engine, "waiting", failed_error="ValueError: the air solve did not converge\nTraceback ...")
    with _CopyNotKept(monkeypatch):
        assert runrecord.finish_run(conn, run_id, "failed", error="unit 0 failed: the air solve did not converge")
    assert runstore.settle_ended(conn) == [run_id], "the rows of a run that ended in Redis are ended"
    assert _ledger_state(conn, run_id, mysql_config) == (engine, "canceled") and _copy_state(mysql_config, run_id) == "running"
    _lose_redis(conn, run_id)
    assert runstore.settle_lost(conn) == []
    after = runrecord.read_run(conn, run_id)
    assert after["state"] == "failed" and not after["killed"]
    assert after["error"].startswith(runstore.ENDED_TEXT + " (job ") and "the air solve did not converge" in after["error"] and "Traceback" not in after["error"]
    assert {job["state"] for job in _jobs(mysql_config, engine)} <= {"done", "canceled", "failed"} and _copy_state(mysql_config, run_id) == "failed"


@pytest.mark.parametrize("reason,said", [("unit 4 of stage A failed: boom", "unit 4 of stage A failed: boom"), ("", runstore.HELD_TEXT)])
def test_a_run_that_was_held_comes_back_held_with_the_ledgers_reason(mysql_config, monkeypatch, reason, said):
    conn, run_id, _step = _started(mysql_config)
    with _CopyNotKept(monkeypatch):
        assert runrecord.hold_run(conn, run_id, reason)
        held.mark_run(conn, run_id, "held", reason)
    engine, state = _ledger_state(conn, run_id, mysql_config)
    assert state == "held" and _copy_state(mysql_config, run_id) == "running"
    _lose_redis(conn, run_id)
    assert runstore.settle_lost(conn) == [], "a held run is not ended"
    after = runrecord.read_run(conn, run_id)
    assert after["state"] == "held" and after["error"] == said and not after["killed"]
    assert _ledger_state(conn, run_id, mysql_config) == (engine, "held"), "its rows wait for the person, as they did"
    assert _copy_state(mysql_config, run_id) == "held" and 0 < conn.ttl(runrecord.run_key(run_id)) <= runrecord.KEEP_SECONDS
    assert {job["state"] for job in _jobs(mysql_config, engine)} & {"ready", "waiting", "running"}, "nothing of it was canceled"


def test_a_run_the_ledger_calls_live_is_ended_as_a_lost_one_as_before(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    engine, state = _ledger_state(conn, run_id, mysql_config)
    control = _control(mysql_config)
    try:
        assert state in ("running", "waiting") and runstore.ledger_verdict(control, engine) is None
        assert runstore.ledger_verdict(control, 2 ** 40) is None and runstore.ledger_verdict(control, -1) is None and runstore.ledger_verdict(control, None) is None, "a run the ledger does not have"
    finally:
        control.close()
    _lose_redis(conn, run_id)
    assert runstore.settle_lost(conn) == [run_id]
    after = runrecord.read_run(conn, run_id)
    assert after["state"] == "failed" and after["killed"] and after["error"] == runstore.LOST_TEXT and runstore.BACK_TEXT not in _messages(conn, run_id)


def test_the_verdict_of_each_state_of_the_ledgers_run_row(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    engine = _ledger_state(conn, run_id, mysql_config)[0]
    control = _control(mysql_config)
    try:
        for state in ("waiting", "running"):
            control.execute("UPDATE engine_runs SET state = ?, finished_at = NULL WHERE id = ?", (state, engine))
            assert runstore.ledger_verdict(control, engine) is None
        control.execute("UPDATE engine_runs SET state = 'held', held_reason = 'why' WHERE id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("held", None, "why")
        control.execute("UPDATE engine_runs SET state = 'held', held_reason = NULL WHERE id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("held", None, "")
        control.execute("UPDATE engine_runs SET state = 'done', held_reason = NULL, finished_at = FROM_UNIXTIME(1700000000.25) WHERE id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("done", 1700000000.25, "")
        control.execute("UPDATE engine_runs SET finished_at = NULL WHERE id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("done", None, ""), "a row with no time ended: the record's end is then the time it came back"
        control.execute("UPDATE engine_runs SET state = 'canceled', finished_at = FROM_UNIXTIME(1700000001) WHERE id = ?", (engine,))
        control.execute("UPDATE engine_jobs SET state = 'canceled' WHERE run_id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("canceled", 1700000001.0, "")
        control.execute("UPDATE engine_jobs SET state = 'failed' WHERE run_id = ? ORDER BY id DESC LIMIT 1", (engine,))
        state, when, words = runstore.ledger_verdict(control, engine)
        assert (state, when) == ("failed", 1700000001.0) and words.startswith("job ") and " is failed for " in words
        control.execute("UPDATE engine_jobs SET state = 'done' WHERE run_id = ?", (engine,))
        assert runstore.ledger_verdict(control, engine) == ("canceled", 1700000001.0, ""), "ended with every job done and not as done: canceled"
        control.rollback()
    finally:
        control.close()
    runrecord.finish_run(conn, run_id, "canceled", error="the test is over")
    runrecord.delete_run(conn, run_id)


def test_a_ledger_that_cannot_be_read_leaves_the_run_ended_as_a_lost_one(mysql_config, monkeypatch):
    conn, run_id, _step = _started(mysql_config)
    with _CopyNotKept(monkeypatch):
        runrecord.finish_run(conn, run_id, "done")
    _lose_redis(conn, run_id)

    def broken(control, ledger_run):
        raise RuntimeError("the control database went away")

    monkeypatch.setattr(runstore, "ledger_verdict", broken)
    assert runstore.settle_lost(conn) == [run_id], "nothing is known of it: ended as before, and the call does not fail"
    assert runrecord.read_run(conn, run_id)["state"] == "failed"


def test_a_run_that_comes_back_over_or_held_has_what_is_left_of_its_time_in_redis(mysql_config):
    """It came back with no lifetime: after one restart of Redis every finished run of the last 30 days stood there, and on the Queue page, for good."""
    conn, over, _step = _started(mysql_config)
    runrecord.finish_run(conn, over, "failed", error="boom", killed=True)
    conn, was_held, _step = _started(mysql_config)
    runrecord.hold_run(conn, was_held, "unit 4 failed")
    conn, live, _step = _started(mysql_config)
    day = 86400
    control = _control(mysql_config)
    try:
        control.execute("UPDATE engine_run_records SET updated_at = NOW(6) - INTERVAL 10 DAY WHERE run_id = ?", (over,))
        control.execute("UPDATE engine_run_records SET updated_at = NOW(6) - INTERVAL 2591990 SECOND WHERE run_id = ?", (was_held,))        # ten seconds short of the 30 days
        control.commit()
        _lose_redis(conn, over, was_held, live)
        assert sorted(runstore.restore_lost(conn, control)) == sorted([over, was_held, live])
    finally:
        control.close()
    for key in (runrecord.run_key(over), runrecord.stage_key(over, 0)):
        assert 20 * day - 60 <= conn.ttl(key) <= 20 * day, "30 days from its last change, of which 10 are gone"
    assert runstore.RESTORED_LEAST_SECONDS - 60 <= conn.ttl(runrecord.run_key(was_held)) <= runstore.RESTORED_LEAST_SECONDS, "never less than an hour"
    assert conn.ttl(runrecord.run_key(live)) == -1, "a run that comes back live has no end to wait for yet: `settle_lost` ends it"
    for run_id in (over, was_held, live):
        assert runrecord.read_run(conn, run_id)["state"] in ("failed", "held", "running")
    runrecord.finish_run(conn, live, "canceled", error="the test is over")
    runrecord.finish_run(conn, was_held, "canceled", error="the test is over", from_held=True)
    for run_id in (over, was_held, live):
        runrecord.delete_run(conn, run_id)


def test_an_end_the_ledger_told_leaves_the_ledger_and_the_learned_figures_alone(mysql_config, monkeypatch):
    from planetgen.queue import commandgaps, unitrates
    calls = []
    monkeypatch.setattr(held, "mark_run", lambda *args: calls.append("mark"))
    monkeypatch.setattr(commandgaps, "fold", lambda *args: calls.append("gaps"))
    monkeypatch.setattr(unitrates, "fold", lambda *args: calls.append("rates"))
    conn, told, _step = _started(mysql_config)
    assert runrecord.finish_run(conn, told, "done", now=1700000000.0, told=True) and calls == []
    assert runrecord.read_run(conn, told)["finished"] == 1700000000.0 and 0 < conn.ttl(runrecord.run_key(told)) <= runrecord.KEEP_SECONDS
    assert not runrecord.finish_run(conn, told, "done", told=True), "a run that is over is not ended twice"
    conn, usual, _step = _started(mysql_config)
    assert runrecord.finish_run(conn, usual, "done") and calls == ["mark", "gaps", "rates"]
    with pytest.raises(ValueError):
        runrecord.finish_run(conn, usual, "held", told=True)
    for run_id in (told, usual):
        runrecord.delete_run(conn, run_id)
    control = _control(mysql_config)
    try:
        controls.end_rows(control)
        control.commit()
    finally:
        control.close()
