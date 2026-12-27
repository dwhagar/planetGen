"""A generation run supersedes every cache warm-up (`planetgen/queue/warmsupersede.py`, the supervisor's `RunStarts`, `planetgen/cli/warm.py`): Boss's rule that Generate never waits on a warm-up."""

import json

import pytest

from planetgen.cli import warm as warm_cli
from planetgen.queue import redisqueue, runline, runrecord, supervisor, warmsupersede, warmstart


@pytest.fixture
def conn(redis_server):
    connection = redisqueue.connect(redis_server)
    connection.flushdb()        # the test server is the test's own
    yield connection
    connection.flushdb()


def _warm_up(conn, units=10, done=4):
    run_id = runrecord.start_run(conn, warmsupersede.WARM_TITLE, [runrecord.Stage("galaxy-nodes", "Nodes", units=units)], kind=runrecord.MAINTENANCE)
    conn.hset(runrecord.stage_key(run_id, 0), "done", done)
    return run_id


def _ask_generation(conn, title="Generate"):
    spec = {"title": title, "stages": [{"key": "mass", "label": "Mass"}], "kind": runrecord.GENERATION}
    return runline.join(conn, runline.RUN, title, kind=runrecord.GENERATION, fields={"start": json.dumps(spec)})


def test_a_generation_ask_cancels_the_live_warm_up_with_a_real_count_and_the_run_starts(conn):
    warm = _warm_up(conn)
    ticket = _ask_generation(conn)
    duty = supervisor.RunStarts(conn)
    assert duty.turn() == 1
    ended = runrecord.read_run(conn, warm)
    assert ended["state"] == "canceled" and ended["error"] == f"canceled by {warmsupersede.BY_GENERATION}"
    assert warmsupersede.superseded(ended["error"])
    assert runline.verdict(conn, ticket)["run_id"] and runrecord.active_run(conn, runrecord.MAINTENANCE) is None


def test_the_line_says_how_many_units_were_canceled(conn):
    warm = _warm_up(conn, units=10, done=4)
    run = runrecord.read_run(conn, warm)
    assert warmsupersede.units_left(run) == (4, 6)
    line = warmsupersede.say(run, 6, 4, {"jobs": 2})
    assert "6 warm-up units were canceled, 2 of them running and asked to stop, 4 done and kept" in line and warm in line


def test_nothing_is_canceled_while_no_generation_wants_the_machine(conn):
    warm = _warm_up(conn)
    assert warmsupersede.supersede(conn) == []
    assert runrecord.read_run(conn, warm)["state"] == "running"


def test_a_warm_up_that_begins_while_a_generation_runs_is_canceled_at_the_next_look_and_another_kind_of_run_is_not(conn):
    generation = runrecord.start_run(conn, "Generate", [runrecord.Stage("mass", "Mass")])
    check = runrecord.start_run(conn, "Database check", [runrecord.Stage("check", "Check")], kind=runrecord.CHECK)
    warm = _warm_up(conn)
    assert [run_id for run_id, _left in warmsupersede.supersede(conn)] == [warm]
    assert runrecord.read_run(conn, check)["state"] == "running" and runrecord.read_run(conn, generation)["state"] == "running"


def test_a_held_warm_up_is_canceled_too(conn):
    warm = _warm_up(conn)
    conn.hset(runrecord.run_key(warm), "state", runrecord.HELD)
    conn.delete(runrecord.active_key(runrecord.MAINTENANCE))
    _ask_generation(conn)
    assert [run_id for run_id, _left in warmsupersede.supersede(conn)] == [warm]


def test_a_warm_up_the_change_started_waits_for_a_generation_that_only_asked(conn):
    _ask_generation(conn)
    assert warm_cli._generation_holder(conn) is not None


def test_a_warm_up_by_hand_does_not_start_while_a_generation_runs_or_waits(conn, monkeypatch):
    from planetgen.cli import warm_log
    monkeypatch.setattr(redisqueue, "connect", lambda *a, **k: conn)
    _ask_generation(conn)
    with pytest.raises(warm_cli.Failed, match="priority over every warm-up"):
        warm_cli._settle_with_other_runs(warm_log.HAND)


def test_the_changes_of_a_canceled_warm_up_are_put_back_for_the_next_one(conn, monkeypatch):
    monkeypatch.setattr(warmstart, "_client", lambda: conn)
    warmstart.put_back("galaxy_test", ["sectors", "epoch"])
    assert sorted(kind.decode() for kind in conn.hkeys(warmstart.wanted_key("galaxy_test"))) == ["epoch", "sectors"]
