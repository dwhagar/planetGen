# tests/test_drained_run_survives.py

"""
OPS.346: a run an update drained still knows what it is held for when its Redis record is lost, and stops knowing it when it goes on.

An update holds the live run "stopped for update" (`held.drain_run`), and its end carries on every held run whose record says `held_for == "update"` (`held.resume_after_update`). Three things went
wrong around that field and its partner `held_epoch`:

- `drain_run` held the run first (`runrecord.hold_run`, which writes the run's durable copy) and wrote the two fields after it, so the copy had neither. A machine that restarted in the middle of the
  update took the Redis record away; the run came back held for nothing, and nobody carried it on.
- `resume_after_update` listed only the runs Redis had. Until the supervisor's next turn put a lost run back, the end of the update did not see it.
- A person's Retry held of a drained run (after an update that ended badly, or under another generator) left `held_for` on the record. When a unit of that run failed for good later, the end of the
  next update took that hold for its own and retried the run by itself, though a failed hold waits for a person (OPS.221).

Real MySQL and Redis, the run of `tests/test_runstore.py`.
"""

import re

import pytest

from planetgen.db import store
from planetgen.queue import held, runrecord, runstore
from tests.test_runstore import _lose_redis, _no_copies_left_behind, _started  # noqa: F401 -- `_no_copies_left_behind` is that file's own cleaning, wanted here too
from tests.test_window_spawn import _windowed  # noqa: F401 -- the fixture that registers the run's command

pytestmark = [pytest.mark.fresh_database]

FAILED_HOLD = "unit 1 of stage A failed: boom; everything that did not depend on it is done. The run is held: Retry held continues it after a fix, cancel ends it"
GOES_ON = re.compile(r"goes on: \d+ unfinished units? queued again\.$")


def _copy(mysql_config, run_id):
    """The `run` part of the run's durable copy."""
    control = store.get_control_connection(store.control_mysql_config(mysql_config))
    try:
        return runstore.stored(control, run_id)["run"]
    finally:
        control.close()


def _field(conn, run_id, name):
    return runrecord._s(conn.hget(runrecord.run_key(run_id), name))


def _hold_for_a_failed_unit(conn, run_id):
    """The hold `held.settle` makes when a unit failed for good: not a drain, and nobody's to carry on but a person's."""
    assert runrecord.hold_run(conn, run_id, FAILED_HOLD)
    held.mark_run(conn, run_id, "held", FAILED_HOLD)


# --- the copy carries what the run is held for --------------------------------------------------------------------------------------------------------------------------------------

def test_the_copy_of_a_drained_run_says_what_it_is_held_for(mysql_config):
    """The find: the copy was written by the hold, before the two fields were on the record."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    copy = _copy(mysql_config, run_id)
    assert copy["state"] == "held" and copy["error"] == held.DRAIN_REASON
    assert copy[held.HELD_FOR] == "update" and copy[held.HELD_EPOCH] == held._epoch() != ""
    assert _field(conn, run_id, held.HELD_FOR) == "update" and held.is_drained(conn, run_id)


def test_a_run_is_drained_from_the_moment_it_is_held(mysql_config, monkeypatch):
    """The fields are on the record when the hold happens: `is_drained` has no moment in which a held, drained run is not the update's."""
    conn, run_id, _step = _started(mysql_config)
    seen = []
    real = runrecord.hold_run

    def hold(conn, run_id, error, now=None):
        seen.append((_field(conn, run_id, held.HELD_FOR), _field(conn, run_id, held.HELD_EPOCH), runrecord.run_state(conn, run_id)))
        return real(conn, run_id, error, now)

    monkeypatch.setattr(runrecord, "hold_run", hold)
    assert held.drain_run(conn, run_id)
    assert seen == [("update", held._epoch(), "running")]


def test_a_disk_hold_is_kept_the_same_way_and_is_not_the_updates(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id, "the disk is full", held_for="disk")
    assert _copy(mysql_config, run_id)[held.HELD_FOR] == "disk" and not held.is_drained(conn, run_id)
    assert not held.drain_run(conn, run_id), "a held run is not drained again"
    assert _field(conn, run_id, held.HELD_FOR) == "disk", "and what it is held for is not written over"
    assert held.resume_after_update(conn) == [] and runrecord.run_state(conn, run_id) == "held", "only a person carries a disk hold on"


@pytest.mark.parametrize("state", ["done", "failed", "canceled"])
def test_a_run_that_is_over_is_not_drained_and_gets_no_fields(mysql_config, state):
    conn, run_id, _step = _started(mysql_config)
    assert runrecord.finish_run(conn, run_id, state)
    assert not held.drain_run(conn, run_id)
    assert _field(conn, run_id, held.HELD_FOR) is None and _field(conn, run_id, held.HELD_EPOCH) is None
    assert held.HELD_FOR not in _copy(mysql_config, run_id)


@pytest.mark.parametrize("run_id", ["20991231-235959-nobody", "", "not a run id", "x" * 300])
def test_a_run_that_does_not_exist_is_not_drained_and_no_record_is_made_for_it(mysql_config, run_id):
    conn, _real, _step = _started(mysql_config)
    assert not held.drain_run(conn, run_id)
    assert not conn.exists(runrecord.run_key(run_id)), "the fields were not written into a record of their own"
    assert not held.is_drained(conn, run_id)


def test_a_run_that_ends_while_it_is_drained_is_held_for_nothing(mysql_config, monkeypatch):
    """The run is live at the first look and over at the hold (`hold_run` says no): the fields written in between are taken off again."""
    conn, run_id, _step = _started(mysql_config)
    real = runrecord.hold_run

    def ended_first(conn, run_id, error, now=None):
        assert runrecord.finish_run(conn, run_id, "done")
        return real(conn, run_id, error, now)

    monkeypatch.setattr(runrecord, "hold_run", ended_first)
    assert not held.drain_run(conn, run_id)
    assert runrecord.run_state(conn, run_id) == "done"
    assert _field(conn, run_id, held.HELD_FOR) is None and _field(conn, run_id, held.HELD_EPOCH) is None


# --- the end of the update finds a run Redis lost -----------------------------------------------------------------------------------------------------------------------------------

def test_a_drained_run_redis_lost_is_carried_on_by_the_end_of_the_update(mysql_config):
    """The find: the end of the update printed nothing, and the run stood held "stopped for update"."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    _lose_redis(conn, run_id)
    assert runrecord.run_state(conn, run_id) is None
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and run_id in lines[0] and GOES_ON.search(lines[0]), lines
    assert runrecord.run_state(conn, run_id) == "running" and runrecord.active_run(conn, runrecord.GENERATION) == run_id
    assert _field(conn, run_id, held.HELD_FOR) is None and held.HELD_FOR not in _copy(mysql_config, run_id)
    assert held.resume_after_update(conn) == [], "once"


def test_a_drained_run_that_comes_back_is_still_the_updates(mysql_config):
    """Put back by the supervisor's own turn (`settle_lost`) before the update ends: held, for the update, under the epoch it was drained under."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    epoch = _field(conn, run_id, held.HELD_EPOCH)
    _lose_redis(conn, run_id)
    assert runstore.settle_lost(conn) == [], "a held run is put back, not ended"
    assert runrecord.run_state(conn, run_id) == "held" and held.is_drained(conn, run_id)
    assert _field(conn, run_id, held.HELD_EPOCH) == epoch and runrecord.read_run(conn, run_id)["error"] == held.DRAIN_REASON
    assert GOES_ON.search(held.resume_after_update(conn)[0])


def test_a_lost_run_drained_under_another_generator_stays_held_and_names_both_epochs(mysql_config, monkeypatch):
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    then = held._epoch()
    _lose_redis(conn, run_id)
    monkeypatch.setattr(held, "_epoch", lambda: "9999")
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and "stays held: the generator changed" in lines[0] and f"epoch {then} then, 9999 now" in lines[0]
    assert runrecord.run_state(conn, run_id) == "held" and held.is_drained(conn, run_id), "back, held, and still the update's for the next try"


def test_the_runs_redis_has_are_carried_on_when_the_copies_cannot_be_read(mysql_config, monkeypatch):
    """The look for lost runs is best effort: a control database that does not answer leaves the end of the update as it was."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)

    def no_database(conn, control=None):
        raise OSError("the control database does not answer")

    monkeypatch.setattr(runstore, "settle_lost", no_database)
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and GOES_ON.search(lines[0]) and runrecord.run_state(conn, run_id) == "running"


def test_a_run_that_was_live_when_redis_lost_it_is_not_carried_on(mysql_config):
    """Not drained: its process is gone with the machine, and it ends as any lost run does (`runstore.settle_lost`); the end of the update says nothing of it."""
    conn, run_id, _step = _started(mysql_config)
    _lose_redis(conn, run_id)
    assert held.resume_after_update(conn) == []
    assert runrecord.run_state(conn, run_id) == "failed" and runstore.LOST_TEXT in runrecord.read_run(conn, run_id)["error"]


# --- a run that goes on is held for nothing -----------------------------------------------------------------------------------------------------------------------------------------

def test_a_person_carrying_a_drained_run_on_ends_the_updates_claim_on_it(mysql_config):
    """The find: after Retry held the record still said `held_for=update`, and the next update retried the run's failed hold by itself."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    assert held.retry_held(conn, run_id, who="admin") is not None
    assert runrecord.run_state(conn, run_id) == "running"
    assert _field(conn, run_id, held.HELD_FOR) is None and _field(conn, run_id, held.HELD_EPOCH) is None
    copy = _copy(mysql_config, run_id)
    assert copy["state"] == "running" and held.HELD_FOR not in copy and held.HELD_EPOCH not in copy
    _hold_for_a_failed_unit(conn, run_id)
    assert not held.is_drained(conn, run_id)
    assert held.resume_after_update(conn) == [], "a failed hold waits for a person"
    assert runrecord.run_state(conn, run_id) == "held" and runrecord.read_run(conn, run_id)["error"] == FAILED_HOLD


def test_a_failed_hold_of_a_run_that_was_once_drained_survives_a_lost_redis_as_a_failed_hold(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    assert held.resume_after_update(conn) != []
    _hold_for_a_failed_unit(conn, run_id)
    _lose_redis(conn, run_id)
    assert held.resume_after_update(conn) == []
    assert runrecord.run_state(conn, run_id) == "held" and runrecord.read_run(conn, run_id)["error"] == FAILED_HOLD and not held.is_drained(conn, run_id)


def test_a_disk_hold_a_person_carries_on_is_forgotten_too(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id, "the disk is full", held_for="disk")
    assert held.retry_held(conn, run_id, who="admin") is not None
    assert _field(conn, run_id, held.HELD_FOR) is None and held.HELD_FOR not in _copy(mysql_config, run_id)


def test_a_retry_refused_because_the_machine_is_taken_keeps_what_the_run_is_held_for(mysql_config):
    """`Busy` leaves everything as it was: the run stays the update's, for the end of the next update."""
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    _conn, other, _step = _started(mysql_config)
    assert runrecord.active_run(conn, runrecord.GENERATION) == other
    with pytest.raises(runrecord.Busy):
        held.retry_held(conn, run_id)
    lines = held.resume_after_update(conn)
    assert len(lines) == 1 and run_id in lines[0] and "stays held" in lines[0]
    assert held.is_drained(conn, run_id) and _copy(mysql_config, run_id)[held.HELD_FOR] == "update"
    assert runrecord.run_state(conn, other) == "running", "the run that owns the machine is left alone"


def test_take_held_back_forgets_only_what_it_is_told_to(mysql_config):
    conn, run_id, _step = _started(mysql_config)
    assert held.drain_run(conn, run_id)
    assert runrecord.take_held_back(conn, run_id) is True, "as before: nothing is forgotten unless asked"
    assert _field(conn, run_id, held.HELD_FOR) == "update" and runrecord.run_state(conn, run_id) == "running"
    assert runrecord.take_held_back(conn, run_id, forget=(held.HELD_FOR,)) is False, "a run that is not held is left as it is"
    assert _field(conn, run_id, held.HELD_FOR) == "update"
    assert runrecord.hold_run(conn, run_id, "again")
    assert runrecord.take_held_back(conn, run_id, forget=(held.HELD_FOR, "no_such_field")) is True
    assert _field(conn, run_id, held.HELD_FOR) is None and _field(conn, run_id, held.HELD_EPOCH) == held._epoch(), "the field named, and no other"
    assert _field(conn, run_id, "title") == "Windows"
