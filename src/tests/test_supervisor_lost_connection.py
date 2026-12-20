# tests/test_supervisor_lost_connection.py

"""
OPS.357: a supervisor whose launcher lost its connection to the control database goes on, and a duty whose turns fail is said.

The launcher keeps one connection to the control database for the supervisor's life, and a connection of the store does not open again by itself. After a restart of MySQL, or a connection the server
dropped, every turn of the launcher raised; the supervisor went on past it with one debug line a turn and kept its sign of life up. No job was handed out or settled again, the run stayed live, so
the supervisor stayed busy and nothing took its place. Four things are tested here:

* **The connection is replaced** (`supervisor.Launches._reconnect`): a turn that fails with a lost connection gives the launcher a new one, and the launcher, with the jobs it started, is kept.
* **No end is lost with a turn** (`Launcher.ended`, `Launcher.unsettled`): `TemplateSet.poll` gives each end once, so an end whose settle failed, and the ends behind it, are kept and settled whole at
  the next turn. Before, the first was left to `recover` and the rest were dropped, their jobs in the launcher's hands for good.
* **A forked job is in the launcher's hands before another statement can fail** (`Launcher.start`).
* **A duty whose turns fail is said once, counted, and shown** (`Supervisor.turn`): an act and a warning with the cause, the sign of life (`failing`), the API and the Queue page's panel.

Real MySQL and Redis; the lost connection is a real one (`KILL` from another connection) where the replacement is tested, and a planted error where one statement of a turn must fail. The job
processes are the stand-ins of `tests/test_launcher.py`.
"""

import signal

import pymysql
import pytest

from planetgen.db import store
from planetgen.queue import jobhost, launcher, ledger, memorygate, pause, redisqueue, supervisor
from planetgen.util import log
from tests.test_launcher import FakeForker, _opening, _opening_state, _ready, _state, control  # noqa: F401 -- `control` is the fixture of the launcher's tests
from tests.test_queue_page import admin_client, conn, control_config, web_app  # noqa: F401 -- the fixtures of the page's tests
from tests.test_supervisor import FakeClock, FakeStore

HOST = memorygate.Host(16000.0, 12000.0, 8, 0.2)

LOST = (2013, "Lost connection to MySQL server during query")
REFUSED = (1205, "Lock wait timeout exceeded; try restarting transaction")
AWAY = (2003, "Can't connect to MySQL server on 'localhost'")

READ_OF_A_SETTLE = "SELECT state, attempt FROM engine_jobs WHERE id"
"""The first statement `Launcher._settle` runs after its own look: the read of the row whose process ended."""


def _error(pair):
    return pymysql.err.OperationalError(*pair)


class Faulty:
    """
    The launcher's connection with faults a test plants. Before a statement whose SQL contains `match` (or for which `match(sql)` is true; a commit is the statement `commit`), once `skip` such
    statements have passed, and `times` times: `do()` is called if given (the test ends the real connection there, say), then `error` is raised if given.
    """

    def __init__(self, conn):
        self.conn, self.faults = conn, []

    def plant(self, match, error=None, do=None, skip=0, times=1):
        self.faults.append({"match": match, "error": error, "do": do, "skip": skip, "times": times})

    def _before(self, what):
        for fault in self.faults:
            if fault["times"] <= 0 or not (fault["match"](what) if callable(fault["match"]) else fault["match"] in what):
                continue
            if fault["skip"] > 0:
                fault["skip"] -= 1
                continue
            fault["times"] -= 1
            if fault["do"] is not None:
                fault["do"]()
            if fault["error"] is not None:
                raise _error(fault["error"])

    def execute(self, sql, params=()):
        self._before(sql)
        return self.conn.execute(sql, params)

    def commit(self):
        self._before("commit")
        return self.conn.commit()

    def rollback(self):
        return self.conn.rollback()

    def close(self):
        return self.conn.close()


@pytest.fixture
def world(mysql_config, control):  # noqa: F811
    """A second connection to the control database: what the rest of the world sees, which is what is committed."""
    other = store.get_control_connection(mysql_config)
    try:
        yield other
    finally:
        other.rollback()
        other.close()


def _seen(world, run):
    """The run's unit rows as another connection reads them now: `(item, state, attempt)`."""
    world.commit()
    found = _state(world, run)
    world.commit()
    return found


def _attempts(world, job):
    world.commit()
    found = [(row["attempt"], row["outcome"], row["error_kind"], row["error_text"]) for row in
             world.execute("SELECT attempt, outcome, error_kind, error_text FROM engine_attempts WHERE job_id = ? ORDER BY attempt", (job,)).fetchall()]
    world.commit()
    return found


def _exit_of(one, job, **how):
    started = one.running[job]
    return (started.key, jobhost.Exit(started.job.id, started.job.pid, **how))


def _three_ends(control, one, forker):  # noqa: F811
    """Three units handed out and ended in one poll: the first two killed after they took their attempts, the third done by its own writing. Returns `(run, jobs)`."""
    run = _ready(control, count=3)
    jobs = one.turn()
    assert len(jobs) == 3
    for job in jobs[:2]:
        ledger.begin_attempt(control, job)
    ledger.begin_attempt(control, jobs[2])
    ledger.end_attempt(control, jobs[2], 1, "done")
    ledger.set_job_state(control, jobs[2], "done")
    control.commit()
    forker.exits = [_exit_of(one, jobs[0], signal=signal.SIGKILL), _exit_of(one, jobs[1], signal=signal.SIGKILL), _exit_of(one, jobs[2], code=0)]
    return run, jobs


# --- no end is lost with a turn: `Launcher.ended` -------------------------------------------------------------------------------------------------------------------------------------------

def test_an_end_whose_settle_failed_and_the_ends_behind_it_are_settled_whole_at_the_next_turn(control, world):  # noqa: F811
    """The find: the second job was left to `recover` (30 seconds later, as lost with a supervisor), and the third stayed in the launcher's hands for the supervisor's life."""
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run, jobs = _three_ends(control, one, forker)
    faulty.plant(READ_OF_A_SETTLE, LOST, skip=1)            # the settle of the second end loses the connection
    with pytest.raises(pymysql.err.OperationalError):
        one.turn()
    assert [key_exit[1].id for key_exit in one.unsettled] == [one.running[jobs[1]].job.id, one.running[jobs[2]].job.id], "the end that failed and the one behind it are kept, in order"
    assert sorted(one.running) == jobs[1:], "and their jobs are still in the launcher's hands; the first is settled and out"
    assert _seen(world, run) == [("0", "ready", 1), ("1", "running", 1), ("2", "done", 1)]
    assert one.turn() == jobs[:2], "the next turn settles both and hands the two killed units out once more"
    assert one.unsettled == [] and sorted(one.running) == jobs[:2]
    (number, outcome, kind, text), = _attempts(world, jobs[1])
    assert (number, outcome, kind) == (1, "lost", launcher.KILLED) and "SIGKILL" in text, "settled as what it was, a kill, with what its process said"
    assert forker.forked[2][3].closed, "the third job's pipe is closed: it is out of the launcher's hands"
    assert _seen(world, run) == [("0", "running", 1), ("1", "running", 1), ("2", "done", 1)]


def test_what_a_failed_settle_had_written_is_rolled_back_and_written_once_by_the_settle_that_works(control, world):  # noqa: F811
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run = _ready(control, count=1)
    (job,) = one.turn()
    ledger.begin_attempt(control, job)
    forker.exits = [_exit_of(one, job, signal=signal.SIGKILL)]
    faulty.plant("UPDATE engine_jobs SET state = ?", REFUSED)           # the attempt is closed, then the row's new state is refused
    with pytest.raises(pymysql.err.OperationalError):
        one.turn()
    assert _attempts(world, job) == [(1, "running", None, None)], "the close of the attempt was not committed"
    assert _seen(world, run) == [("0", "running", 1)] and list(one.running) == [job]
    assert one.turn() == [job]
    assert [(number, outcome) for number, outcome, _kind, _text in _attempts(world, job)] == [(1, "lost")]
    assert _seen(world, run) == [("0", "running", 1)], "handed out again: its retry"


def test_an_end_that_cannot_be_written_in_three_turns_is_given_up_and_the_ends_behind_it_go_on(control, world, monkeypatch):  # noqa: F811
    """One end that never settles must not stop the turns: its job leaves the launcher's hands as every failed settle's did before, and `recover` ends its row."""
    warned = []
    monkeypatch.setattr(log, "warning", lambda text, *args, **kwargs: warned.append(text))
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run, jobs = _three_ends(control, one, forker)
    faulty.plant(READ_OF_A_SETTLE, REFUSED, times=launcher.SETTLE_TRIES)
    for _ in range(launcher.SETTLE_TRIES - 1):
        with pytest.raises(pymysql.err.OperationalError):
            one.turn()
        assert len(one.unsettled) == 3 and sorted(one.running) == jobs
    started = one.turn()
    assert sorted(started) == jobs[:2], "the third try gives the first end up; the ends behind it are settled and the turn goes on"
    assert one.unsettled == [] and one._tries == {}
    assert len(warned) == 1 and f"The end of job {jobs[0]} could not be written in {launcher.SETTLE_TRIES} turns" in warned[0]
    text = _attempts(world, jobs[0])[0][3]
    assert text == "the supervisor that handed the job out ended and its process is gone", "the given-up job is ended by `recover`, in the same turn"


@pytest.mark.parametrize("gone", [LOST, (2006, "MySQL server has gone away")], ids=["lost during a query", "gone away"])
def test_an_end_is_never_given_up_for_a_connection_that_is_gone(control, world, monkeypatch, gone):  # noqa: F811
    """A database that is away for more turns than `SETTLE_TRIES`: the fault is the connection's and not the end's, so the end waits and is settled as what it was. Given up, a job that had done its
    work would be ended as lost with a supervisor and run again, or failed and its run held when it had no retry left."""
    warned = []
    monkeypatch.setattr(log, "warning", lambda text, *args, **kwargs: warned.append(text))
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run, jobs = _three_ends(control, one, forker)
    away = launcher.SETTLE_TRIES + 2
    faulty.plant(READ_OF_A_SETTLE, gone, times=away)
    for _ in range(away):
        with pytest.raises(pymysql.err.OperationalError):
            one.turn()
        assert len(one.unsettled) == 3 and sorted(one.running) == jobs and one._tries == {}, "kept, and not counted"
    assert sorted(one.turn()) == jobs[:2] and one.unsettled == []
    (number, outcome, kind, text), = _attempts(world, jobs[0])
    assert (number, outcome, kind) == (1, "lost", launcher.KILLED) and "SIGKILL" in text, "settled as the kill it was, not as a job lost with its supervisor"
    assert _seen(world, run) == [("0", "running", 1), ("1", "running", 1), ("2", "done", 1)] and warned == []


def test_a_settle_that_works_the_second_time_leaves_no_count_behind(control):  # noqa: F811
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    _run, jobs = _three_ends(control, one, forker)
    faulty.plant(READ_OF_A_SETTLE, REFUSED)
    with pytest.raises(pymysql.err.OperationalError):
        one.turn()
    assert one._tries == {jobs[0]: 1}
    one.turn()
    assert one._tries == {} and one.unsettled == []


def test_a_pipe_that_will_not_close_does_not_unsettle_an_end_that_is_written(control, world, monkeypatch):  # noqa: F811
    swallowed = []
    monkeypatch.setattr(log, "swallowed", lambda where, what, exc: swallowed.append((where, what, str(exc))))
    forker = FakeForker()
    one = launcher.Launcher(control, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run, jobs = _three_ends(control, one, forker)
    forker.forked[0][3].close = lambda: (_ for _ in ()).throw(OSError("bad file descriptor"))
    assert one.turn() == jobs[:2]
    assert ("queue/launcher", "ended", "bad file descriptor") in swallowed and one.unsettled == []


# --- a forked job is in the launcher's hands: `Launcher.start` ------------------------------------------------------------------------------------------------------------------------------

def test_an_opening_whose_attempt_could_not_be_written_is_in_the_launchers_hands_and_is_not_forked_twice(control):  # noqa: F811
    """Before: the process ran with the launcher not holding it, and `recover`, which finds no attempt for the row and so takes its process for gone, handed the opening out again beside it."""
    faulty, forker = Faulty(control), FakeForker()
    one = launcher.Launcher(faulty, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run = _opening(control)
    faulty.plant("UPDATE engine_jobs SET attempt = attempt + 1", LOST)
    with pytest.raises(pymysql.err.OperationalError):
        one.turn()
    assert forker.made == 1 and len(one.running) == 1, "forked, and held"
    one.recovered_at = None
    assert one.turn() == [] and forker.made == 1, "`recover` leaves a row whose job this launcher holds"
    (job,) = one.running
    held = forker.forked[0][3]
    held.said = [{"event": "unit", "result": {"opened": True}}]
    forker.exits = [_exit_of(one, job, code=0)]
    one.turn()
    assert _opening_state(control, run)[0] == "done" and one.running == {} and forker.made == 1


def test_a_claim_that_cannot_be_read_leaves_the_row_ready_and_forks_nothing(control):  # noqa: F811
    forker = FakeForker()
    one = launcher.Launcher(control, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run = _ready(control, count=1)
    real, calls = one.claim, []

    def claim(row):
        calls.append(row["id"])
        if len(calls) == 2:             # the first is the ticket's (`tickets`), the second is the start's
            raise _error(LOST)
        return real(row)

    one.claim = claim
    with pytest.raises(pymysql.err.OperationalError):
        one.turn()
    assert forker.made == 0 and one.running == {} and _state(control, run) == [("0", "ready", 0)]
    (job,) = one.turn()
    assert forker.made == 1 and list(one.running) == [job]


def test_the_claim_a_job_holds_is_the_one_read_before_it_was_forked(control):  # noqa: F811
    forker = FakeForker()
    one = launcher.Launcher(control, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    _ready(control, count=1, mb=1234)
    (job,) = one.turn()
    assert one.running[job].claim.mb == 1234.0 and [holder.claim.mb for holder in one.holders()] == [1234.0]


# --- the connection is replaced: `supervisor.Launches` ----------------------------------------------------------------------------------------------------------------------------------------

class Acts:
    """The supervisor a duty is attached to, as far as a duty needs it: its acts."""

    def __init__(self):
        self.acts = []

    def act(self, what, reason=""):
        self.acts.append((what, reason))


@pytest.fixture
def lost(mysql_config, control, world, redis_server):  # noqa: F811
    """
    A launcher's duty whose launcher has a connection of its own (`mine`), and `kill()`, which ends that connection from another one as the server does when it restarts or drops it. `connects` is every
    connection the duty opened to replace it.
    """
    class Lost:
        pass

    made = Lost()
    made.mine = store.get_control_connection(mysql_config)
    made.forker = FakeForker()
    made.connects = []
    made.away = []                      # errors the next calls of `connect` raise, in order: the database is still away

    def connect():
        if made.away:
            raise _error(made.away.pop(0))
        made.connects.append(store.get_control_connection(mysql_config))
        return made.connects[-1]

    def kill():
        number = made.mine.execute("SELECT CONNECTION_ID() AS id").fetchone()["id"]
        made.mine.commit()
        world.execute(f"KILL {int(number)}")
        world.commit()

    made.kill = kill
    made.redis = redisqueue.connect(redis_server)
    made.duty = supervisor.Launches(made.redis, make=lambda: launcher.Launcher(made.mine, made.forker, read_host=lambda: HOST, memory_kills=lambda: 0), connect=connect)
    made.acts = Acts()
    made.duty.attach(made.acts)
    try:
        yield made
    finally:
        for opened in [made.mine, *made.connects]:
            try:
                opened.close()
            except Exception:  # noqa: BLE001 -- the killed one has nothing to close
                pass


def test_a_launcher_whose_connection_was_lost_gets_a_new_one_and_goes_on_with_the_jobs_it_started(control, world, lost):  # noqa: F811
    """The find: every later turn raised (`Lost connection`, then `InterfaceError (0, '')` for ever), and the two running jobs were never settled."""
    run = _ready(control, count=2)
    assert lost.duty.turn() == 2
    one = lost.duty.launcher
    first, second = sorted(one.running)
    ledger.begin_attempt(control, first)
    ledger.end_attempt(control, first, 1, "done")
    ledger.set_job_state(control, first, "done")
    ledger.begin_attempt(control, second)
    control.commit()
    lost.forker.exits = [_exit_of(one, first, code=0), _exit_of(one, second, signal=signal.SIGKILL)]
    lost.kill()
    with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)) as raised:
        lost.duty.turn()
    assert store.is_lost_connection(raised.value)
    assert lost.duty.launcher is one and one.control is lost.connects[0] and one.control is not lost.mine, "the same launcher, on a new connection"
    assert sorted(one.running) == [first, second], "with the jobs it started"
    assert len(lost.acts.acts) == 1 and lost.acts.acts[0][0] == "gave the launcher a new connection to the control database" and "its own was lost" in lost.acts.acts[0][1]
    assert lost.duty.turn() == 1, "the next turn settles both ends and hands the killed unit out once more"
    assert _seen(world, run) == [("0", "done", 1), ("1", "running", 1)]
    assert _attempts(world, second)[0][2] == launcher.KILLED
    more = _ready(control, count=1)
    assert lost.duty.turn() == 1 and _seen(world, more) == [("0", "running", 0)], "and it hands out what comes after"
    assert len(lost.connects) == 1 and len(lost.acts.acts) == 1, "one connection lost, one made"


def test_ends_a_lost_connection_interrupted_are_settled_on_the_new_one_with_what_their_processes_said(control, world, lost):  # noqa: F811
    faulty = Faulty(lost.mine)
    lost.duty.make = lambda: launcher.Launcher(faulty, lost.forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    assert lost.duty.turn() == 0
    one = lost.duty.launcher
    run, jobs = _three_ends(control, one, lost.forker)
    faulty.plant(READ_OF_A_SETTLE, do=lost.kill, skip=1)             # the server drops the connection as the second end is being settled
    with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)):
        lost.duty.turn()
    assert one.control is lost.connects[0] and len(one.unsettled) == 2 and sorted(one.running) == jobs[1:]
    assert one.recovered_at is None, "the look for rows with no process is due at once"
    assert lost.duty.turn() == 2
    assert _seen(world, run) == [("0", "running", 1), ("1", "running", 1), ("2", "done", 1)]
    assert [_attempts(world, job)[0][2] for job in jobs[:2]] == [launcher.KILLED, launcher.KILLED]


def test_a_row_marked_running_and_not_forked_when_the_connection_went_is_handed_out_again(control, world, lost):  # noqa: F811
    """The one thing a lost connection leaves that only `recover` can find: the row committed `running`, the fork's own read failed. It looks at the first turn on the new connection."""
    faulty = Faulty(lost.mine)
    lost.duty.make = lambda: launcher.Launcher(faulty, lost.forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    run = _ready(control, count=1)
    faulty.plant(lambda sql: sql.endswith("command = 'open' AND item_key = ''"), do=lost.kill)            # `_job_of` reads the stage's open row, after the row is marked and before the fork
    with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)):
        lost.duty.turn()
    assert lost.forker.made == 0 and _seen(world, run) == [("0", "running", 0)]
    assert lost.duty.turn() == 1 and lost.forker.made == 1
    assert _seen(world, run) == [("0", "running", 0)] and len(lost.duty.launcher.running) == 1


def test_a_database_that_is_still_away_keeps_the_launcher_and_every_failed_turn_asks_again(control, world, lost):  # noqa: F811
    run = _ready(control, count=1)
    assert lost.duty.turn() == 1
    one = lost.duty.launcher
    lost.kill()
    lost.away = [AWAY, AWAY]
    for _ in range(2):
        with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)):
            lost.duty.turn()
        assert one.control is lost.mine and lost.connects == [] and lost.acts.acts == []
    with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)):
        lost.duty.turn()
    assert one.control is lost.connects[0] and len(lost.acts.acts) == 1, "the database is back: the third failed turn connects"
    assert lost.duty.launcher is one and len(one.running) == 1
    assert lost.duty.turn() == 0 and _seen(world, run) == [("0", "running", 0)]


def test_a_lost_connection_that_was_not_the_launchers_leaves_the_launchers_alone(control, lost):  # noqa: F811
    assert lost.duty.turn() == 0
    one = lost.duty.launcher
    one.turn = lambda: (_ for _ in ()).throw(_error(LOST))
    with pytest.raises(pymysql.err.OperationalError):
        lost.duty.turn()
    assert one.control is lost.mine and lost.connects == [] and lost.acts.acts == [], "its own connection answers"


@pytest.mark.parametrize("error", [ValueError("no such thing"), pymysql.err.OperationalError(*REFUSED), pymysql.err.IntegrityError(1062, "Duplicate entry")], ids=["a bug", "a refused statement", "a duplicate"])
def test_a_turn_that_failed_for_another_reason_opens_no_connection(control, lost, error):  # noqa: F811
    assert lost.duty.turn() == 0
    lost.duty.launcher.turn = lambda: (_ for _ in ()).throw(error)
    with pytest.raises(type(error)):
        lost.duty.turn()
    assert lost.duty.launcher.control is lost.mine and lost.connects == []


def test_a_paused_queues_turn_replaces_a_lost_connection_too(control, world, lost):  # noqa: F811
    run = _ready(control, count=1)
    assert lost.duty.turn() == 1
    one = lost.duty.launcher
    (job,) = one.running
    ledger.begin_attempt(control, job)
    control.commit()
    pause.pause("a test", lost.redis)
    try:
        lost.forker.exits = [_exit_of(one, job, signal=signal.SIGKILL)]
        lost.kill()
        with pytest.raises((pymysql.err.OperationalError, pymysql.err.InterfaceError)):
            lost.duty.turn()
        assert one.control is lost.connects[0] and len(one.unsettled) == 1
        assert lost.duty.turn() == 0, "paused: the end is settled and nothing is handed out"
        assert _seen(world, run) == [("0", "ready", 1)] and one.unsettled == []
    finally:
        pause.resume(lost.redis)


def test_the_launcher_made_by_the_duty_itself_is_made_on_the_duties_own_connect(mysql_config, redis_server):
    opened = []

    def connect():
        opened.append(store.get_control_connection(mysql_config))
        return opened[-1]

    duty = supervisor.Launches(redisqueue.connect(redis_server), forker=FakeForker(), connect=connect)
    try:
        assert duty._made().control is opened[0]
    finally:
        for made in opened:
            made.close()


# --- a duty whose turns fail is said: `Supervisor.turn` -----------------------------------------------------------------------------------------------------------------------------------------

class Duty:
    """A duty that fails the turns a test names (`fails`: turn number, from 1, to the error it raises)."""

    def __init__(self, fails=None):
        self.fails, self.turns = dict(fails or {}), 0

    def turn(self):
        self.turns += 1
        if self.turns in self.fails:
            raise self.fails[self.turns]

    def clear(self):
        pass


class Labeled(Duty):
    label = "the hand-out of jobs"


class Noting(FakeStore):
    """The fake store with the acts and the faults it was given."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.notes, self.faults = [], []

    def note(self, now, what, reason=""):
        self.notes.append((now, what, reason))

    def fault(self, failing):
        self.faults.append([dict(item) for item in failing])


def _loop(duties, monkeypatch):
    warned = []
    monkeypatch.setattr(log, "warning", lambda text, *args, **kwargs: warned.append(text))
    clock = FakeClock()
    store_ = Noting(busy=lambda now: True, clock=clock)
    lines = []
    loop = supervisor.Supervisor(clock, store_, supervisor.ProcessTable(), pid=77, lines=lines.append, duties=duties)
    return loop, store_, lines, warned


def _turns(loop, count):
    """Takes `count` turns of the supervisor, two seconds apart (the loop's own `run` would end the supervisor at its turn limit, which is an act of its own)."""
    for _ in range(count):
        loop.turn()
        loop.clock.sleep(2)


def _acts(store_):
    return [(what, reason) for _now, what, reason in store_.notes if what != "started"]


def test_a_duty_whose_turns_fail_is_said_once_with_its_cause_counted_and_said_again_when_it_works(monkeypatch):
    """The find's other half: one debug line a turn and the sign of life up. A launcher that handed out nothing for an hour looked like one with nothing to hand out."""
    failing = Labeled({turn: RuntimeError("the database went away") for turn in range(2, 7)})
    loop, store_, _lines, warned = _loop([failing], monkeypatch)
    _turns(loop, 4)
    assert _acts(store_) == [("the hand-out of jobs failed", "RuntimeError: the database went away")], "three failed turns, one act"
    assert warned == ["The supervisor 77: the hand-out of jobs failed, and is tried again at every turn: RuntimeError: the database went away"]
    assert loop.failing_now() == [{"duty": "the hand-out of jobs", "cause": "RuntimeError: the database went away", "since": 1002.0, "turns": 3}]
    _turns(loop, 4)
    assert _acts(store_)[1:] == [("the hand-out of jobs works again", "after 5 failed turn(s) in 10s")]
    assert len(warned) == 1 and loop.failing_now() == [] and loop.failing == {}
    assert failing.turns == 8, "its turn was taken at every turn of the supervisor"


def test_a_failure_of_another_kind_is_said_again_and_the_spell_goes_on(monkeypatch):
    failing = Duty({1: RuntimeError("one"), 2: RuntimeError("two"), 3: KeyError("three"), 4: KeyError("four")})
    loop, store_, _lines, warned = _loop([failing], monkeypatch)
    _turns(loop, 4)
    assert [what for what, _reason in _acts(store_)] == ["the duty Duty failed", "the duty Duty failed"]
    assert [reason for _what, reason in _acts(store_)] == ["RuntimeError: one", "KeyError: 'three'"], "a new text of the same kind is not said again; a new kind is"
    assert len(warned) == 2
    (now,) = loop.failing_now()
    assert now == {"duty": "the duty Duty", "cause": "KeyError: 'four'", "since": 1000.0, "turns": 4}, "the last cause, the first time, every turn counted"


def test_the_other_duties_take_their_turns_while_one_fails_and_each_failing_duty_is_its_own(monkeypatch):
    first, second, third = Duty({turn: RuntimeError("a") for turn in range(1, 100)}), Duty(), Duty({3: ValueError("b")})
    loop, store_, _lines, _warned = _loop([first, second, third], monkeypatch)
    _turns(loop, 3)
    assert (first.turns, second.turns, third.turns) == (3, 3, 3)
    assert [(item["cause"], item["turns"]) for item in loop.failing_now()] == [("RuntimeError: a", 3), ("ValueError: b", 1)], "in the order the duties run; two duties of one class are two"
    _turns(loop, 1)
    assert [(item["cause"], item["turns"]) for item in loop.failing_now()] == [("RuntimeError: a", 4)]
    assert ("the duty Duty works again", "after 1 failed turn(s) in 2s") in _acts(store_)


def test_the_log_line_of_a_supervisors_turns_names_the_duty_that_is_failing(monkeypatch):
    failing = Labeled({turn: RuntimeError("boom") for turn in range(1, 100)})
    loop, _store, lines, _warned = _loop([failing], monkeypatch)
    _turns(loop, supervisor.LOG_EVERY_TURNS)
    assert lines[-1] == f"The supervisor 77, turn {supervisor.LOG_EVERY_TURNS}: something to watch; the hand-out of jobs has failed for {supervisor.LOG_EVERY_TURNS} turn(s): RuntimeError: boom."
    well, _store, lines, _warned = _loop([Duty()], monkeypatch)
    _turns(well, 1)
    assert lines[1] == "The supervisor 77, turn 1: something to watch."


def test_a_long_error_is_cut_and_a_supervisor_with_no_duty_or_none_failing_says_nothing(monkeypatch):
    long = Duty({1: RuntimeError("x" * 5000)})
    loop, store_, _lines, _warned = _loop([long], monkeypatch)
    _turns(loop, 1)
    assert len(loop.failing_now()[0]["cause"]) == supervisor.FAILING_CAUSE_CHARS
    quiet, store_, _lines, warned = _loop([Duty(), Duty()], monkeypatch)
    _turns(quiet, 5)
    assert _acts(store_) == [] and warned == [] and store_.faults == [] and quiet.failing_now() == []
    none, store_, _lines, warned = _loop([], monkeypatch)
    _turns(none, 2)
    assert store_.faults == [] and warned == []


def test_the_store_is_told_when_what_is_failing_changes_and_a_store_that_keeps_no_faults_is_not_asked(monkeypatch):
    failing = Labeled({2: RuntimeError("boom"), 3: RuntimeError("boom")})
    loop, store_, _lines, _warned = _loop([failing], monkeypatch)
    _turns(loop, 5)
    assert [[(item["duty"], item["turns"]) for item in told] for told in store_.faults] == [[("the hand-out of jobs", 1)], [("the hand-out of jobs", 2)], []], "each failed turn, then once that it works"
    clock = FakeClock()
    plain = FakeStore(busy=lambda now: True, clock=clock)           # the simulator's kind of store: `publish`, `retract`, `busy`
    bare = supervisor.Supervisor(clock, plain, supervisor.ProcessTable(), pid=77, lines=[].append, duties=[Duty({1: RuntimeError("boom")})])
    assert bare.run(max_turns=2) == "turns" and bare.failing_now() == []


# --- the sign of life, the API and the page -----------------------------------------------------------------------------------------------------------------------------------------------

def test_the_sign_of_life_carries_the_failing_duties_and_drops_them_when_they_work(conn, monkeypatch):  # noqa: F811
    monkeypatch.setattr(log, "warning", lambda *args, **kwargs: None)
    clock = FakeClock()
    real = supervisor.RedisStore(conn)
    real.busy = lambda: True
    failing = Labeled({turn: RuntimeError("boom") for turn in (2, 3, 4)})
    loop = supervisor.Supervisor(clock, real, supervisor.ProcessTable(), pid=77, lines=[].append, duties=[failing])
    loop.turn()
    assert "failing" not in supervisor.overview(conn)
    clock.sleep(2)
    loop.turn()
    clock.sleep(2)
    loop.turn()
    body = supervisor.overview(conn)
    assert body["alive"] and body["turns"] == 3
    assert body["failing"] == [{"duty": "the hand-out of jobs", "cause": "RuntimeError: boom", "since": 1002.0, "turns": 2}]
    assert 0 < conn.ttl(supervisor.alive_key()) <= supervisor.ALIVE_SECONDS
    assert [act["what"] for act in body["recent"]] == ["the hand-out of jobs failed", "started"]
    conn.delete(supervisor.alive_key())             # a turn that took longer than the sign of life lasts (a connect that waited its whole timeout): it ran out
    clock.sleep(20)
    loop.turn()
    body = supervisor.overview(conn)
    assert body["alive"] and body["failing"][0]["turns"] == 3, "the new sign of life says it too: the field is written at every failing turn, not only when a duty begins to fail"
    clock.sleep(2)
    loop.turn()
    body = supervisor.overview(conn)
    assert "failing" not in body and body["recent"][0]["what"] == "the hand-out of jobs works again"
    assert not conn.hexists(supervisor.alive_key(), supervisor.FAILING_FIELD)


def test_a_failing_field_never_makes_a_sign_of_life_with_no_end_and_one_that_cannot_be_read_is_no_fault(conn):  # noqa: F811
    real = supervisor.RedisStore(conn)
    real.fault([{"duty": "the hand-out of jobs", "cause": "boom", "since": 1.0, "turns": 1}])            # the key had run out between the supervisor's publish and this
    assert 0 < conn.ttl(supervisor.alive_key()) <= supervisor.ALIVE_SECONDS, "it ends by itself; with no end it would keep every later supervisor from starting"
    real.publish(77, 1000.0, 1002.0, 2)
    for odd in ("{not json", "5", '{"duty": "x"}', '"text"', "null", '[1, "two", null]', ""):
        conn.hset(supervisor.alive_key(), supervisor.FAILING_FIELD, odd)
        assert "failing" not in supervisor.overview(conn) and supervisor.overview(conn)["alive"], odd
    conn.hset(supervisor.alive_key(), supervisor.FAILING_FIELD, '[1, {"duty": "the hand-out of jobs"}]')
    assert supervisor.overview(conn)["failing"] == [{"duty": "the hand-out of jobs"}], "what is a fault is kept, what is not is left out"
    real.fault([])
    assert not conn.hexists(supervisor.alive_key(), supervisor.FAILING_FIELD)
    real.retract()
    real.fault([])
    assert not conn.exists(supervisor.alive_key()), "nothing failing writes nothing"


def test_the_api_says_which_duty_is_failing_and_keeps_its_answer_when_none_is(admin_client, conn):  # noqa: F811
    real = supervisor.RedisStore(conn)
    real.publish(77, 1000.0, 1002.0, 2)
    assert set(admin_client.get("/api/admin/work/supervisor").get_json()) == {"alive", "recent", "pid", "since", "turn_at", "turns"}
    real.fault([{"duty": "the hand-out of jobs", "cause": "OperationalError: (2013, 'Lost connection')", "since": 1000.0, "turns": 37}])
    body = admin_client.get("/api/admin/work/supervisor").get_json()
    assert body["failing"] == [{"duty": "the hand-out of jobs", "cause": "OperationalError: (2013, 'Lost connection')", "since": 1000.0, "turns": 37}]


def test_the_queue_pages_panel_says_a_supervisor_is_not_well_and_why(admin_client, conn):  # noqa: F811
    from planetgen.web import queue_page
    real = supervisor.RedisStore(conn)
    real.publish(77, 1000.0, 1002.0, 2)
    page = admin_client.get("/admin/queue").get_data(as_text=True)
    assert 'id="queue-supervisor"' in page and "Not well" not in page
    real.fault([{"duty": "the hand-out of jobs", "cause": "OperationalError: (2013, 'Lost connection')", "since": 1000.0, "turns": 1234}])
    page = admin_client.get("/admin/queue").get_data(as_text=True)
    assert "<strong>Not well:</strong> the hand-out of jobs has failed at every turn for" in page and "(1,234 turns)" in page
    assert "OperationalError: (2013, &#39;Lost connection&#39;)" in page, "the cause, escaped"
    view = queue_page._supervisor_view({"alive": True, "pid": 5, "since": 1000.0, "turn_at": 1090.0, "turns": 45, "recent": [],
                                        "failing": [{"duty": "the hand-out of jobs", "cause": "boom", "since": 1010.0, "turns": 45}]}, now=1100.0)
    assert view["failing"] == [{"duty": "the hand-out of jobs", "turns": "45", "for": "1m 30s", "cause": "boom"}]
    assert queue_page._supervisor_view({"alive": True, "pid": 5, "since": 1000.0, "turn_at": 1090.0, "turns": 45, "recent": []}, now=1100.0)["failing"] == []
    assert queue_page._supervisor_view({"alive": False, "recent": []})["failing"] == []
    odd = queue_page._supervisor_view({"alive": True, "pid": 5, "since": 1000.0, "turn_at": 1090.0, "turns": 45, "recent": [], "failing": [{}]}, now=1100.0)
    assert odd["failing"] == [{"duty": "a duty", "turns": "0", "for": "0s", "cause": ""}], "an entry with nothing in it is still a line, never an error"


# --- the whole of it: a supervisor, its launcher's duty, and a connection the server ends ----------------------------------------------------------------------------------------------------

def test_a_supervisor_says_its_launcher_lost_the_database_gives_it_a_connection_and_says_it_works_again(control, world, lost, monkeypatch):  # noqa: F811
    warned = []
    monkeypatch.setattr(log, "warning", lambda text, *args, **kwargs: warned.append(text))
    clock = FakeClock()
    real = supervisor.RedisStore(lost.redis)
    real.busy = lambda: True
    loop = supervisor.Supervisor(clock, real, supervisor.ProcessTable(), pid=77, lines=[].append, duties=[lost.duty])
    run = _ready(control, count=1)
    loop.turn()
    assert _seen(world, run) == [("0", "running", 0)]
    lost.kill()
    clock.sleep(1)
    loop.turn()
    body = supervisor.overview(lost.redis)
    assert [item["duty"] for item in body["failing"]] == ["the hand-out of jobs"] and "Lost connection" in body["failing"][0]["cause"]
    assert [act["what"] for act in body["recent"]][:2] == ["the hand-out of jobs failed", "gave the launcher a new connection to the control database"]
    assert len(warned) == 1 and "the hand-out of jobs failed, and is tried again at every turn" in warned[0]
    more = _ready(control, count=1)
    clock.sleep(1)
    loop.turn()
    body = supervisor.overview(lost.redis)
    assert "failing" not in body and body["recent"][0] == {"at": 1002.0, "what": "the hand-out of jobs works again", "reason": "after 1 failed turn(s) in 1s"}
    assert _seen(world, more) == [("0", "running", 0)], "and the job that came in while it could not reach the database is handed out"
    assert len(warned) == 1
