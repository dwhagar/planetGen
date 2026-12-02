# tests/test_dead_job_holds_its_run.py

"""
OPS.349: a job whose process died with no retry left holds its run, as a unit that failed for good does.

`queue/held.py` says a kill with no retry left is held. It was, while the kill reached `units.unit_failed` as a worker's exception. Since the launcher hands the units out (OPS.228), the launcher is the one that
sees a process die (`Launcher.ended`) or finds it gone with the supervisor that started it (`Launcher.recover`): it failed the row and told nobody. The run stayed `running` with a unit that would never
end, it was never held, so there was no Retry held, and the stuck-run rule failed the whole run later. Now the launcher holds what it fails (`Launcher._hold`): a unit joins its stage's held ones and the rest
of the stage goes on, an opening holds its run at once, and Retry held hands either out again.

`Launcher.recover` also counted a unit's tries by the attempt number alone, where `Launcher.ended` leaves out the attempts that stopped to give memory back (`ledger.STOPPED`): a unit that had been asked to
stop once and was then lost with its supervisor had no try left. Both count the same way now.

The ledger and Redis are real; the job processes are the stand-ins of `tests/test_launcher.py` (a fake forker whose exits the test writes).
"""

import signal

import pytest

from planetgen.queue import held, jobhost, jobview, launcher, ledger, memorygate, pagerun, planrows, runrecord
from planetgen.util import log
from tests.test_held_runs import _done, _job_state, _run_row, rows, run  # noqa: F401 -- `run` and `rows` are the fixtures of the held runs' tests
from tests.test_launcher import FakeForker
from tests.test_queue_page import KIND, _run, conn, control_config, web_app  # noqa: F401 -- the fixtures `run` is made of

pytestmark = [pytest.mark.fresh_database]

ROOMY = memorygate.Host(10 ** 6, 10 ** 6, 64, 0.0)
"""A host with room for every job of a test at once: what is handed out is the ledger's business here, not the gate's."""

GONE_TEXT = "the supervisor that handed the job out ended and its process is gone"


class Hands:
    """One launcher over the run's ledger with stand-in processes: `turn()` hands out, `dies(row, ...)` ends the process of a row the way a test says and takes the launcher's next turn."""

    def __init__(self, conn, run_id, memory_kills=None, spawner=True):
        self.conn, self.run = conn, run_id
        self.control = planrows.control_connection(conn, run_id)
        self.forker = FakeForker()
        self.one = launcher.Launcher(self.control, self.forker, read_host=lambda: ROOMY, spawner=conn if spawner else None, memory_kills=memory_kills or (lambda: 0))

    def turn(self):
        self.control.commit()           # a new look at what the test wrote on its other connections: a launcher that found nothing ready keeps the snapshot of that read, which is a find of its own and not this file's business
        return self.one.turn()

    def begins(self, row):
        """The unit's own first write: its attempt (`units.run_unit_on` in a real job process)."""
        ledger.begin_attempt(self.control, row)

    def dies(self, row, **how):
        """Ends the process of `row` with `how` (`signal=`, `code=`, or nothing at all: it is gone and nothing says how) and takes the next turn. Returns what that turn started."""
        started = self.one.running[row]
        self.forker.exits = [(started.key, jobhost.Exit(started.job.id, started.job.pid, **how))]
        return self.turn()

    def killed(self, row, times=1):
        """The unit takes its attempt and its process is killed, `times` times over. Returns what the last turn started."""
        for _ in range(times):
            self.begins(row)
            again = self.dies(row, signal=signal.SIGKILL)
        return again

    def job(self, row):
        """The job the launcher last forked for `row`."""
        return next(job for _kind, _runner, job, _held in reversed(self.forker.forked) if job["row"] == row)

    def attempts(self, row):
        return [(item["attempt"], item["outcome"], item["error_kind"]) for item in
                self.control.execute("SELECT attempt, outcome, error_kind FROM engine_attempts WHERE job_id = ? ORDER BY attempt", (row,)).fetchall()]

    def close(self):
        self.control.close()


@pytest.fixture
def hands(conn, run):  # noqa: F811
    """The launcher of the three-unit run of the held runs' tests, its units released."""
    planrows.release_units(conn, run, 0)
    made = Hands(conn, run)
    try:
        yield made
    finally:
        made.close()


def _held(conn, run_id, stage=0):
    """`{unit: error}` of the stage's held units."""
    return {int(runrecord._s(unit)): runrecord._s(value).split("|", 1)[1] for unit, value in conn.hgetall(runrecord.held_key(run_id, stage)).items()}


def _killed_flag(conn, run_id):
    return runrecord._s(conn.hget(runrecord.run_key(run_id), runrecord.KILLED_FIELD))


def _said(conn, run_id, kind):
    return [event["message"] for _id, event in runrecord.read_events(conn, run_id) if event["kind"] == kind]


# --- a unit whose process died: `Launcher.ended` -----------------------------------------------------------------------------------------------------------------------------------------

def test_a_unit_killed_with_its_retry_left_is_handed_out_again_and_nothing_is_held(conn, run, rows, hands):  # noqa: F811
    assert sorted(hands.turn()) == rows, "all three are handed out"
    assert hands.killed(rows[0]) == [rows[0]], "the first kill is the unit's retry"
    assert _job_state(conn, run, rows[0]) == "running" and hands.job(rows[0])["retries_left"] == 0
    assert _held(conn, run) == {} and runrecord.run_state(conn, run) == "running" and _killed_flag(conn, run) is None


def test_a_unit_killed_with_no_retry_left_is_held_and_the_rest_of_its_stage_goes_on(conn, run, rows, hands):  # noqa: F811
    """The find: the row was `failed`, the run stayed `running` with nothing held, and the stage could never end."""
    hands.turn()
    assert hands.killed(rows[0], times=2) == [], "no third hand-out"
    assert _job_state(conn, run, rows[0]) == "failed"
    assert list(_held(conn, run)) == [0] and "the job process ended on SIGKILL" in _held(conn, run)[0], "the unit is among its stage's held ones, with how its process ended"
    assert held.held_units(conn, run) == [(0, 0, rows[0])] and held.is_held(conn, run, 0, 0)
    assert any("unit 0 of stage" in line and "SIGKILL" in line for line in _said(conn, run, "unit.held")), "and the run's log says so"
    assert runrecord.run_state(conn, run) == "running" and _run_row(conn, run)["state"] == "running", "two units still run: the rest of the stage goes on"
    assert _killed_flag(conn, run) == "1", "the record says a process of the run was killed"
    assert [_job_state(conn, run, row) for row in rows[1:]] == ["running", "running"] and sorted(hands.one.running) == rows[1:]


def test_the_run_is_held_when_the_last_unit_that_could_run_has_ended(conn, run, rows, hands):  # noqa: F811
    hands.turn()
    hands.killed(rows[0], times=2)
    _done(conn, run, rows, 1)
    assert not held.settle(conn, run), "unit 2 still runs"
    _done(conn, run, rows, 2)
    assert held.settle(conn, run), "what every unit that ends while one is held asks (`units`): nothing more can run"
    assert runrecord.run_state(conn, run) == "held"
    row = _run_row(conn, run)
    assert row["state"] == "held" and "unit 0 of stage" in row["held_reason"] and "SIGKILL" in row["held_reason"]


def test_the_run_is_held_at_once_when_the_unit_that_died_was_the_last_that_could_run(conn, run, rows, hands):  # noqa: F811
    hands.turn()
    _done(conn, run, rows, 1)
    _done(conn, run, rows, 2)
    hands.killed(rows[0], times=2)
    assert runrecord.run_state(conn, run) == "held" and _run_row(conn, run)["state"] == "held", "the launcher's hold settles the run itself (`held.hold_unit`)"
    assert "Retry held continues it" in runrecord._s(conn.hget(runrecord.run_key(run), "error"))


def test_retry_held_hands_the_killed_unit_out_again_and_a_third_kill_holds_the_run_again(conn, run, rows, hands):  # noqa: F811
    hands.turn()
    _done(conn, run, rows, 1)
    _done(conn, run, rows, 2)
    for row in rows[1:]:
        hands.dies(row, code=0)                 # they wrote their own ends; their processes are gone
    hands.killed(rows[0], times=2)
    assert runrecord.run_state(conn, run) == "held"
    assert held.retry_held(conn, run, who="a person") == {"requeued": 1}
    assert _job_state(conn, run, rows[0]) == "ready" and _held(conn, run) == {} and runrecord.run_state(conn, run) == "running"
    assert hands.turn() == [rows[0]], "the launcher hands it out again"
    job = hands.job(rows[0])
    assert (job["run_id"], job["stage"], job["unit"], job["kind"], job["args"]) == (run, 0, 0, KIND, {"n": 0}), "as it was cut"
    assert job["retries_left"] == 0, "a person's retry is one try"
    hands.killed(rows[0])
    assert _job_state(conn, run, rows[0]) == "failed" and list(_held(conn, run)) == [0] and runrecord.run_state(conn, run) == "held", "killed again, it is held again and so is the run"
    assert [number for number, _outcome, _kind in hands.attempts(rows[0])] == [1, 2, 3]


def test_a_unit_carried_on_by_retry_held_that_ends_well_leaves_nothing_held(conn, run, rows, hands):  # noqa: F811
    hands.turn()
    hands.killed(rows[0], times=2)
    _done(conn, run, rows, 1)
    _done(conn, run, rows, 2)
    assert held.settle(conn, run)
    held.retry_held(conn, run, who="a person")
    assert hands.turn() == [rows[0]]
    hands.begins(rows[0])
    ledger.end_attempt(hands.control, rows[0], 3, "done")
    hands.control.commit()
    _done(conn, run, rows, 0)
    assert hands.dies(rows[0], code=0) == []
    assert _job_state(conn, run, rows[0]) == "done" and _held(conn, run) == {} and not held.settle(conn, run)
    assert runrecord.run_state(conn, run) == "running", "nothing is held: the stage's end is the run's own business from here"


@pytest.mark.parametrize("how, word, flag", [
    ({"signal": signal.SIGKILL}, "SIGKILL", "1"),
    ({"signal": signal.SIGSEGV}, "SIGSEGV", "1"),
    ({"code": 3}, "exited with code 3", None),
    ({}, "nothing said how", None),
], ids=["killed", "another signal", "exit code", "gone without a word"])
def test_every_way_a_process_dies_with_its_row_running_holds_the_unit_and_only_a_signal_marks_the_run_killed(conn, run, rows, hands, how, word, flag):  # noqa: F811
    hands.turn()
    for _ in range(2):
        hands.begins(rows[1])
        hands.dies(rows[1], **how)
    assert _job_state(conn, run, rows[1]) == "failed"
    assert list(_held(conn, run)) == [1] and word in _held(conn, run)[1]
    assert _killed_flag(conn, run) == flag
    assert runrecord.run_state(conn, run) == "running"


def test_a_kill_the_kernel_made_for_memory_is_held_with_that_said(conn, run, rows):  # noqa: F811
    planrows.release_units(conn, run, 0)
    count = iter(range(1000))
    hands = Hands(conn, run, memory_kills=lambda: next(count))            # the kernel's count rose at every reading: each SIGKILL met a memory kill
    try:
        hands.turn()
        hands.killed(rows[2], times=2)
        assert [outcome for _number, outcome, _kind in hands.attempts(rows[2])] == ["killed_memory", "killed_memory"]
        assert "killed a process for want of memory" in _held(conn, run)[2] and _killed_flag(conn, run) == "1"
    finally:
        hands.close()


def test_what_the_job_said_before_it_died_is_the_held_text(conn, run, rows, hands):  # noqa: F811
    hands.turn()
    for _ in range(2):
        hands.begins(rows[0])
        hands.one.running[rows[0]].job.said = [{"event": "error", "error": "ValueError: no such sector"}]
        hands.dies(rows[0], code=1)
    assert _held(conn, run)[0] == "ValueError: no such sector"


def test_an_attempt_that_stopped_to_give_memory_back_is_not_one_of_the_tries_a_kill_counts(conn, run, rows, hands):  # noqa: F811
    """`ended` has always left the stopped attempts out of the budget; the hold must wait for the same count."""
    hands.turn()
    hands.begins(rows[0])
    ledger.end_running(hands.control, rows[0], "lost", error_kind=ledger.STOPPED, error_text="stopped between two pieces to give memory back")
    ledger.set_job_state(hands.control, rows[0], "ready", waited=launcher.YIELDED_TEXT)
    hands.control.commit()
    del hands.one.running[rows[0]]
    assert hands.turn() == [rows[0]]
    assert hands.killed(rows[0]) == [rows[0]], "attempt 2, one of them stopped: this kill is its first"
    assert _held(conn, run) == {}
    assert hands.killed(rows[0]) == [], "attempt 3: its second"
    assert _job_state(conn, run, rows[0]) == "failed" and list(_held(conn, run)) == [0]


def test_a_unit_that_wrote_its_own_failure_is_not_held_a_second_time_by_the_launcher(conn, run, rows, hands, monkeypatch):  # noqa: F811
    """A unit that failed in its own code holds itself (`units.unit_failed`) and leaves its row `failed`: the launcher reads that row and has nothing to do."""
    hands.turn()
    hands.begins(rows[0])
    ledger.end_attempt(hands.control, rows[0], 1, "failed", error_kind="failed", error_text="ValueError: bad")
    hands.control.commit()
    held.hold_unit(conn, run, 0, 0, rows[0], "ValueError: bad")
    calls = []
    monkeypatch.setattr(held, "hold_unit", lambda *args, **kwargs: calls.append(args))
    assert hands.dies(rows[0], code=1) == []
    assert calls == [] and _job_state(conn, run, rows[0]) == "failed"


# --- the runs the launcher leaves alone ---------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("state", ["canceled", "failed", "done"])
def test_a_unit_of_a_run_that_is_over_is_failed_and_the_run_is_written_nothing(conn, run, rows, hands, state):  # noqa: F811
    hands.turn()
    hands.killed(rows[0])
    runrecord.finish_run(conn, run, state=state, error=None if state == "done" else "over")
    before = sorted(runrecord._s(key) for key in conn.keys(f"{runrecord.run_key(run)}*"))
    events = len(runrecord.read_events(conn, run))
    hands.killed(rows[0])
    assert _job_state(conn, run, rows[0]) == "failed"
    assert _held(conn, run) == {} and runrecord.run_state(conn, run) == state
    assert sorted(runrecord._s(key) for key in conn.keys(f"{runrecord.run_key(run)}*")) == before and len(runrecord.read_events(conn, run)) == events


def test_a_unit_of_a_run_redis_does_not_have_is_failed_and_no_key_is_made_for_it(conn, run, rows, hands):  # noqa: F811
    """A held hash and a `killed` field written for a run that is not there would never be removed: nothing gives them an end."""
    hands.turn()
    hands.killed(rows[0])
    conn.flushdb()
    hands.killed(rows[0])
    assert _job_state(conn, run, rows[0]) == "failed" and hands.attempts(rows[0])[-1][1] == "lost"
    assert conn.keys("*") == []


def test_a_unit_of_a_run_that_is_held_already_joins_the_held_ones_for_its_retry_held(conn, run, rows, hands):  # noqa: F811
    """A drain (an update, a full disk) holds a run whose units still run; one of them killed for good during the hold is the hold's to carry on."""
    hands.turn()
    hands.killed(rows[0])
    assert held.drain_run(conn, run, "the disk is full", held_for="disk")
    hands.killed(rows[0])
    assert list(_held(conn, run)) == [0] and runrecord.run_state(conn, run) == "held"
    for row in rows[1:]:
        hands.dies(row, code=0)                 # the drain stopped them between two pieces; their rows wait
        control = hands.control
        ledger.set_job_state(control, row, "waiting")
        control.commit()
    assert held.retry_held(conn, run, who="a person") == {"requeued": 3}
    assert _held(conn, run) == {} and sorted(hands.turn()) == rows


def test_a_launcher_with_no_redis_of_the_runs_fails_the_row_and_holds_nothing(conn, run, rows):  # noqa: F811
    planrows.release_units(conn, run, 0)
    hands = Hands(conn, run, spawner=False)
    try:
        hands.turn()
        hands.killed(rows[0], times=2)
        assert _job_state(conn, run, rows[0]) == "failed" and _held(conn, run) == {} and runrecord.run_state(conn, run) == "running"
    finally:
        hands.close()


def test_a_hold_that_cannot_be_written_is_said_and_the_row_is_failed_all_the_same(conn, run, rows, hands, monkeypatch):  # noqa: F811
    swallowed = []
    monkeypatch.setattr(held, "hold_unit", lambda *args, **kwargs: (_ for _ in ()).throw(ConnectionError("redis went away")))
    monkeypatch.setattr(log, "swallowed", lambda where, what, exc: swallowed.append((where, what, type(exc).__name__)))
    hands.turn()
    assert hands.killed(rows[0], times=2) == []
    assert _job_state(conn, run, rows[0]) == "failed" and rows[0] not in hands.one.running
    assert swallowed == [("queue/launcher", "_hold", "ConnectionError")]


# --- rows left running by a supervisor that ended: `Launcher.recover` ---------------------------------------------------------------------------------------------------------------------

def _left_running(hands, row, attempts=1, stopped=0):
    """The row as a supervisor that ended left it: `running`, on its attempt number `attempts`, the first `stopped` of them ended as stops for memory, its process gone (the attempt names none)."""
    control = hands.control
    for number in range(1, attempts + 1):
        ledger.begin_attempt(control, row)
        if number <= stopped:
            ledger.end_running(control, row, "lost", error_kind=ledger.STOPPED, error_text="stopped between two pieces to give memory back")
            control.commit()
    control.commit()


def test_a_row_lost_with_its_supervisor_on_its_first_attempt_is_handed_out_again_and_not_held(conn, run, rows, hands):  # noqa: F811
    _left_running(hands, rows[0])
    assert hands.one.recover() == [rows[0]]
    assert _job_state(conn, run, rows[0]) == "ready" and _held(conn, run) == {}
    assert hands.attempts(rows[0]) == [(1, "lost", "lost")]


def test_a_row_lost_with_its_supervisor_with_no_retry_left_is_failed_and_held(conn, run, rows, hands):  # noqa: F811
    """The same find as a kill the launcher saw itself: `failed`, and nothing told the run."""
    _left_running(hands, rows[0], attempts=2)
    assert hands.one.recover() == [rows[0]]
    assert _job_state(conn, run, rows[0]) == "failed"
    assert _held(conn, run) == {0: GONE_TEXT} and held.held_units(conn, run) == [(0, 0, rows[0])]
    assert _killed_flag(conn, run) is None, "nothing says its process was killed"
    assert runrecord.run_state(conn, run) == "running", "the two other units are still to run"
    assert sorted(hands.turn()) == rows[1:], "and the launcher hands them out"


def test_the_last_row_lost_with_its_supervisor_holds_the_run_and_retry_held_hands_it_out_again(conn, run, rows, hands):  # noqa: F811
    _done(conn, run, rows, 1)
    _done(conn, run, rows, 2)
    _left_running(hands, rows[0], attempts=2)
    hands.one.recover()
    assert runrecord.run_state(conn, run) == "held" and GONE_TEXT in _run_row(conn, run)["held_reason"]
    assert held.retry_held(conn, run, who="a person") == {"requeued": 1}
    assert hands.turn() == [rows[0]] and hands.job(rows[0])["unit"] == 0


def test_recover_counts_the_tries_as_ended_does_an_attempt_that_stopped_for_memory_is_not_one(conn, run, rows, hands):  # noqa: F811
    """Before: attempt 2 of which one was a stop had no try left when the supervisor ended (`attempt <= RETRIES`), though the same unit killed under a living supervisor had one."""
    _left_running(hands, rows[0], attempts=2, stopped=1)
    assert hands.one.recover() == [rows[0]]
    assert _job_state(conn, run, rows[0]) == "ready" and _held(conn, run) == {}
    assert rows[0] in hands.turn() and hands.job(rows[0])["retries_left"] == 0


def test_recover_with_the_stop_and_one_real_try_behind_it_has_no_try_left(conn, run, rows, hands):  # noqa: F811
    _left_running(hands, rows[0], attempts=3, stopped=1)
    assert hands.one.recover() == [rows[0]]
    assert _job_state(conn, run, rows[0]) == "failed" and list(_held(conn, run)) == [0]


def test_recover_leaves_a_row_whose_process_is_alive_and_one_this_launcher_started(conn, run, rows, hands):  # noqa: F811
    import os
    control = hands.control
    ledger.begin_attempt(control, rows[0], pid=os.getpid())
    ledger.begin_attempt(control, rows[0], pid=os.getpid())         # on its second attempt, and alive: its own to end
    control.commit()
    assert hands.one.recover() == []
    assert _job_state(conn, run, rows[0]) == "running" and _held(conn, run) == {}


def test_a_page_step_lost_with_its_supervisor_is_failed_with_its_rest_and_never_held(conn, web_app, monkeypatch):  # noqa: F811
    """A Generate page job has no held state: its step is failed, the steps after it are not run, and the page's Retry starts the rest (unchanged)."""
    run_id = _run(conn, units_count=3, done=0)
    hands = Hands(conn, run_id)
    try:
        control = hands.control
        page = ledger.add_run(control, pagerun.KIND, "job-1")
        ledger.add_jobs(control, page, [{"stage": "", "command": pagerun.STEP, "item_key": str(n), "arguments": {"argv": ["x"]}} for n in range(2)])
        first, second = [row["id"] for row in control.execute("SELECT id FROM engine_jobs WHERE run_id = ? ORDER BY id", (page,)).fetchall()]
        ledger.begin_attempt(control, first)
        control.commit()
        calls = []
        monkeypatch.setattr(held, "hold_unit", lambda *args, **kwargs: calls.append(args))
        monkeypatch.setattr(runrecord, "hold_run", lambda *args, **kwargs: calls.append(args))
        assert hands.one.recover() == [first]
        states = [row["state"] for row in control.execute("SELECT state FROM engine_jobs WHERE run_id = ? ORDER BY id", (page,)).fetchall()]
        assert states[0] == "failed" and states[1] in ("failed", "canceled") and calls == []
    finally:
        hands.close()


# --- an opening ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def unopened(conn, web_app):  # noqa: F811
    """A live run whose first stage has not been cut: its opening is a row the launcher hands out."""
    run_id = _run(conn, units_count=3, done=0)
    row = planrows.queue_opening(conn, run_id, 0)
    made = Hands(conn, run_id)
    try:
        yield run_id, row, made
    finally:
        made.close()


def test_an_opening_killed_with_no_retry_left_holds_its_run_at_once(conn, unopened):  # noqa: F811
    """A stage that was not cut has no unit to wait for: the run was `running` with a failed opening and nothing to do."""
    run_id, row, hands = unopened
    assert hands.turn() == [row] and hands.job(row)["opening"] and hands.job(row)["retries_left"] == 1
    assert hands.dies(row, signal=signal.SIGKILL) == [row], "the launcher wrote the opening's attempt; the first kill is its retry"
    assert runrecord.run_state(conn, run_id) == "running" and _killed_flag(conn, run_id) is None
    assert hands.dies(row, signal=signal.SIGKILL) == []
    assert _job_state(conn, run_id, row) == "failed"
    assert runrecord.run_state(conn, run_id) == "held"
    reason = runrecord._s(conn.hget(runrecord.run_key(run_id), "error"))
    assert reason.startswith("stage 1 could not be opened: the job process ended on SIGKILL")
    assert _run_row(conn, run_id)["state"] == "held" and _run_row(conn, run_id)["held_reason"].startswith("stage 1 could not be opened")
    assert _killed_flag(conn, run_id) == "1"


def test_retry_held_queues_the_opening_again(conn, unopened):  # noqa: F811
    run_id, row, hands = unopened
    hands.turn()
    hands.dies(row, signal=signal.SIGKILL)
    hands.dies(row, signal=signal.SIGKILL)
    assert held.retry_held(conn, run_id, who="a person") == {"requeued": 0}
    assert runrecord.run_state(conn, run_id) == "running" and _job_state(conn, run_id, row) == "ready"
    assert any("the opening of stage 1" in line for line in _said(conn, run_id, "run.retry_held"))
    assert hands.turn() == [row] and hands.job(row)["retries_left"] == 0


def test_an_opening_lost_with_its_supervisor_with_no_retry_left_holds_its_run_and_one_with_a_retry_does_not(conn, unopened):  # noqa: F811
    run_id, row, hands = unopened
    _left_running(hands, row)
    assert hands.one.recover() == [row] and _job_state(conn, run_id, row) == "ready" and runrecord.run_state(conn, run_id) == "running"
    hands.one.recovered_at = None
    _left_running(hands, row)
    assert hands.one.recover() == [row]
    assert _job_state(conn, run_id, row) == "failed" and runrecord.run_state(conn, run_id) == "held"
    assert runrecord._s(conn.hget(runrecord.run_key(run_id), "error")) == f"stage 1 could not be opened: {GONE_TEXT}"
    assert _killed_flag(conn, run_id) is None


def test_an_opening_of_a_run_that_is_over_is_failed_and_the_run_keeps_its_end(conn, unopened):  # noqa: F811
    run_id, row, hands = unopened
    hands.turn()
    hands.dies(row, signal=signal.SIGKILL)
    runrecord.finish_run(conn, run_id, state="canceled", error="canceled by a person")
    hands.dies(row, signal=signal.SIGKILL)
    assert _job_state(conn, run_id, row) == "failed" and runrecord.run_state(conn, run_id) == "canceled"
    assert runrecord._s(conn.hget(runrecord.run_key(run_id), "error")) == "canceled by a person"


# --- the words the code is read by --------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_states_a_unit_is_held_in_are_the_live_ones_and_held():
    assert launcher.HOLDABLE_STATES == ("running", "canceling", "held")
    assert not set(launcher.HOLDABLE_STATES) & set(runrecord.FINAL_STATES)


def test_the_engine_run_of_the_fixture_is_the_ledger_run_the_launcher_reads(conn, run, rows, hands):  # noqa: F811
    """The tests above go by the ledger rows of the run's own engine run: a second run's rows are not theirs."""
    found = hands.control.execute("SELECT DISTINCT run_id FROM engine_jobs WHERE id IN (?, ?, ?)", tuple(rows)).fetchall()
    assert [row["run_id"] for row in found] == [jobview.engine_run(conn, run)]
