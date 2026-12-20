# tests/test_launcher_new_look.py

"""
OPS.356: every turn of the launcher begins with a new look at the ledger.

The launcher's control connection lives as long as the supervisor and does not autocommit. A turn that found nothing ready ended without a commit, so its read stayed open and every later turn read the
same snapshot (MySQL's repeatable read) until a job of the launcher's own ended or `Launcher.recover` ran, `launcher.RECOVER_SECONDS` apart. A row another process made `ready` in that time (a new run's
opening, the first step of a Generate page job, Retry held, the end of an update) was handed out up to 30 seconds late. `Launcher.turn` now commits before it reads.

The other tests of the launcher write their rows on the launcher's own connection and cannot see this: here the launcher has one connection and the rest of the world another, as in a supervisor. Real
MySQL; the job processes are the stand-ins of `tests/test_launcher.py`.
"""

import pytest

from planetgen.db import store
from planetgen.queue import ledger
from tests.test_launcher import FakeForker, _launcher, _state, control  # noqa: F401 -- `control` is the launcher's connection


@pytest.fixture
def world(mysql_config, control):  # noqa: F811
    """A second connection to the control database: every other process there is (a run's starter, a unit, the web)."""
    other = store.get_control_connection(mysql_config)
    try:
        yield other
    finally:
        other.rollback()
        other.close()


def _add_ready(world, count=1, name="g1"):
    """Another process writes a run with `count` ready units and commits. Returns the ledger run."""
    run = ledger.add_run(world, "generate", name)
    ledger.add_jobs(world, run, [{"stage": "fill", "command": "open", "arguments": {"index": 4, "plan": {}, "run_id": f"20261201-{name}"}}]
                    + [{"stage": "fill", "command": "fill-unit", "item_key": str(n), "arguments": {"args": {"unit": n}, "cost": 1.5}, "claim_mb": 900} for n in range(count)])
    world.execute("UPDATE engine_jobs SET state = 'ready' WHERE run_id = ? AND item_key <> ''", (run,))
    world.commit()
    return run


def _ids(world, run):
    found = [row["id"] for row in world.execute("SELECT id FROM engine_jobs WHERE run_id = ? AND item_key <> '' ORDER BY id", (run,)).fetchall()]
    world.commit()
    return found


class Recording:
    """The launcher's connection with every call noted in order: what a turn does to it."""

    def __init__(self, conn):
        self.conn, self.calls = conn, []

    def execute(self, sql, params=()):
        self.calls.append("execute")
        return self.conn.execute(sql, params)

    def commit(self):
        self.calls.append("commit")
        return self.conn.commit()

    def rollback(self):
        self.calls.append("rollback")
        return self.conn.rollback()


# --- the premise ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_control_connection_keeps_the_snapshot_of_its_first_read_until_it_commits(control, world):  # noqa: F811
    """Why the look is needed. Should the store ever read another way (autocommit, read committed), this fails and the look of `Launcher.turn` is no longer what makes a turn see the ledger."""
    count = "SELECT COUNT(*) AS n FROM engine_jobs WHERE state = 'ready'"
    assert control.execute(count).fetchone()["n"] == 0
    _add_ready(world, count=2)
    assert control.execute(count).fetchone()["n"] == 0, "the same transaction, the same snapshot"
    control.commit()
    assert control.execute(count).fetchone()["n"] == 2


# --- the find -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_row_another_process_makes_ready_is_handed_out_at_the_next_turn_of_an_idle_launcher(control, world):  # noqa: F811
    """The find: the turn after found nothing, and so did every turn for the next 30 seconds."""
    one = _launcher(control, FakeForker())
    assert one.turn() == [], "nothing is ready: the turn reads and starts nothing"
    run = _add_ready(world)
    assert one.turn() == _ids(world, run), "the very next turn hands it out"


def test_every_turn_of_an_idle_launcher_sees_what_was_written_since_the_one_before(control, world):  # noqa: F811
    one = _launcher(control, FakeForker())
    started = []
    for number in range(4):
        assert one.turn() == [], "nothing new is ready"
        run = _add_ready(world, name=f"g{number}")
        (row,) = _ids(world, run)
        assert one.turn() == [row], f"run {number}"
        started.append(row)
    assert sorted(one.running) == started


def test_a_row_made_ready_between_two_turns_of_a_launcher_whose_jobs_all_run_is_handed_out(control, world):  # noqa: F811
    """A busy launcher whose jobs have not ended committed nothing either: its turns read no ready rows, like an idle one's."""
    one = _launcher(control, FakeForker())
    first = _add_ready(world, count=2, name="first")
    assert one.turn() == _ids(world, first)
    assert one.turn() == [], "both run, nothing more is ready"
    second = _add_ready(world, name="second")
    assert one.turn() == _ids(world, second)


def test_a_row_another_process_took_back_is_not_handed_out_from_an_old_read(control, world):  # noqa: F811
    """The other side of a stale read: a row that is no longer `ready`. The start's own update refused it before (`Launcher.start`), so this passed already; it stays so."""
    one = _launcher(control, FakeForker())
    assert one.turn() == []
    run = _add_ready(world)
    (row,) = _ids(world, run)
    world.execute("UPDATE engine_jobs SET state = 'canceled' WHERE id = ?", (row,))
    world.commit()
    assert one.turn() == [] and one.running == {}


def test_a_run_held_by_another_process_since_the_last_turn_has_none_of_its_ready_rows_handed_out(control, world):  # noqa: F811
    """`READY_RULE` reads the run's own row (OPS.348): a hold written since the last turn is seen at this one, not 30 seconds later."""
    one = _launcher(control, FakeForker())
    run = _add_ready(world, count=2)
    world.execute("UPDATE engine_runs SET state = 'held' WHERE id = ?", (run,))
    world.commit()
    assert one.turn() == [], "the run is held"
    world.execute("UPDATE engine_runs SET state = 'running' WHERE id = ?", (run,))
    world.commit()
    assert one.turn() == _ids(world, run), "and it goes on at the turn after Retry held"


# --- how the look is taken ------------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_look_is_taken_before_anything_is_read(control):  # noqa: F811
    seen = Recording(control)
    one = _launcher(seen, FakeForker())
    one.recovered_at = one.clock()              # `recover` has just run: this turn does not
    assert one.turn() == []
    assert seen.calls[0] == "commit" and "execute" in seen.calls[1:], seen.calls
    assert "rollback" not in seen.calls, "a commit: whatever a step of a turn wrote, it committed where it wrote it, and the look drops nothing"


def test_a_turn_that_started_jobs_takes_its_look_first_too(control, world):  # noqa: F811
    seen = Recording(control)
    one = _launcher(seen, FakeForker())
    run = _add_ready(world, count=2)
    assert one.turn() == _ids(world, run)
    assert seen.calls[0] == "commit"


def test_the_look_changes_no_row(control, world):  # noqa: F811
    """A turn with nothing to hand out leaves the ledger as it found it: rows that wait, run, are done or failed keep their state, attempt and reason."""
    run = _add_ready(world, count=4)
    rows = _ids(world, run)
    for row, state in zip(rows, ("waiting", "running", "done", "failed")):
        world.execute("UPDATE engine_jobs SET state = ?, waited = ? WHERE id = ?", (state, f"was {state}", row))
    world.commit()
    read = "SELECT id, state, attempt, waited, updated_at FROM engine_jobs WHERE run_id = ? ORDER BY id"
    before = world.execute(read, (run,)).fetchall()
    world.commit()
    one = _launcher(control, FakeForker())
    one.recovered_at = one.clock()              # `recover` has just run; the `running` row is its business at its own time
    assert one.turn() == [] and one.turn() == []
    after = world.execute(read, (run,)).fetchall()
    world.commit()
    assert after == before
