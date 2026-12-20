"""OPS.207: the supervisor process (`planetgen/queue/supervisor.py`): one per host by a file lock, a sign of life in Redis, its loop driven by a fake clock, store
and process table, and started on demand by a submit, a status poll and the warm-up."""

import json
import os
import socket
import subprocess
import sys
import time

import pytest

from planetgen.queue import redisqueue, runrecord, supervisor, warmstart
from planetgen.util import process


@pytest.fixture
def conn(redis_server):
    return redisqueue.connect(redis_server)


class FakeClock:
    def __init__(self):
        self.t = 1000.0

    def now(self):
        return self.t

    def sleep(self, seconds):
        self.t += seconds


class FakeStore:
    def __init__(self, busy=lambda now: False, clock=None):
        self.published, self.retracted, self._busy, self.clock = [], 0, busy, clock

    def publish(self, pid, since, now, turns):
        self.published.append((pid, since, now, turns))

    def retract(self):
        self.retracted += 1

    def busy(self):
        return self._busy(self.clock.t)


def _supervisor(clock, store, **kwargs):
    lines = []
    return supervisor.Supervisor(clock, store, supervisor.ProcessTable(), pid=77, lines=lines.append, **kwargs), lines


def test_an_idle_supervisor_publishes_each_turn_and_ends_after_its_idle_spell():
    clock = FakeClock()
    store = FakeStore(clock=clock)
    loop, lines = _supervisor(clock, store, idle_seconds=10, turn_seconds=2)
    assert loop.run() == "idle"
    assert [turn[3] for turn in store.published] == [1, 2, 3, 4, 5, 6], "a turn every 2 s, the sixth at 10 s idle"
    assert {turn[1] for turn in store.published} == {1000.0}, "`since` stays the time of the first turn"
    assert store.retracted == 1 and "ended (nothing to watch for 10s, after 6 turn(s))" in lines[-1]


def test_something_to_watch_keeps_it_alive_and_the_idle_spell_counts_from_when_it_stopped():
    clock = FakeClock()
    store = FakeStore(busy=lambda now: now < 1040, clock=clock)
    loop, _ = _supervisor(clock, store, idle_seconds=10, turn_seconds=2)
    assert loop.run() == "idle"
    assert clock.t >= 1050 and clock.t < 1054, "it ended about 10 s after the work ended at 1040"


def test_a_stop_request_ends_it_at_once_and_max_turns_bounds_a_test():
    clock = FakeClock()
    loop, _ = _supervisor(clock, FakeStore(busy=lambda now: True, clock=clock), stop=lambda: clock.t >= 1006)
    assert loop.run() == "stopped"
    clock2 = FakeClock()
    loop, _ = _supervisor(clock2, FakeStore(busy=lambda now: True, clock=clock2))
    assert loop.run(max_turns=3) == "turns" and loop.turns == 3


def test_only_one_process_holds_the_host_lock_and_the_kernel_frees_it_with_the_process(tmp_path):
    path = str(tmp_path / "supervisor.lock")
    first = supervisor.take_lock(path)
    assert first is not None
    assert supervisor.take_lock(path) is None, "a second holder is refused while the first lives"
    first.close()
    second = supervisor.take_lock(path)
    assert second is not None
    second.close()
    code = ("import sys; from planetgen.queue import supervisor; h = supervisor.take_lock(sys.argv[1]); print('held' if h else 'refused'); sys.stdout.flush(); "
            "import os; os.kill(os.getpid(), 9)")
    out = subprocess.run([sys.executable, "-c", code, path], capture_output=True, text=True, check=False).stdout.strip()
    assert out == "held"
    assert supervisor.take_lock(path) is not None, "a supervisor killed with -9 does not block the next"


def test_the_redis_store_publishes_a_sign_of_life_that_expires_and_is_taken_down(conn):
    store = supervisor.RedisStore(conn)
    assert not supervisor.is_alive(conn)
    store.publish(77, 1000.0, 1002.0, 2)
    assert supervisor.is_alive(conn)
    fields = {runrecord._s(k): runrecord._s(v) for k, v in conn.hgetall(supervisor.alive_key()).items()}
    assert fields == {"pid": "77", "since": "1000.0", "turn_at": "1002.0", "turns": "2"}
    assert 0 < conn.ttl(supervisor.alive_key()) <= supervisor.ALIVE_SECONDS
    store.retract()
    assert not supervisor.is_alive(conn)


def test_the_redis_store_sees_a_generate_page_job_that_has_not_ended_as_something_to_watch(conn):
    """OPS.244: the supervisor stays alive while a step of a Generate page job runs, so the step's process has a launcher to settle it."""
    store = supervisor.RedisStore(conn)
    assert not store.busy()
    conn.hset(supervisor.pages_key(), "20261118-aaaa", 1000.0)
    assert store.busy()
    conn.hdel(supervisor.pages_key(), "20261118-aaaa")
    assert not store.busy()


def test_the_redis_store_sees_a_waiting_run_as_something_to_watch(conn):
    store = supervisor.RedisStore(conn)
    assert not store.busy()
    run_id = runrecord.start_run(conn, "T", [runrecord.Stage("a", "A", units=1)])
    assert store.busy()
    runrecord.finish_run(conn, run_id, "done")
    assert not store.busy()


def test_a_caller_starts_one_supervisor_and_the_callers_after_it_do_not(conn):
    started = []
    assert supervisor.ensure_started(conn, start=started.append) is True
    assert supervisor.ensure_started(conn, start=started.append) is False, "the first caller's claim holds off the second"
    assert len(started) == 1 and started[0][1:3] == ["-m", "planetgen.cli.supervisor"]
    assert conn.ttl(supervisor.starting_key()) == -1, "the claim has no time limit: the exit of the process it was made for ends it"
    conn.delete(supervisor.starting_key())
    supervisor.RedisStore(conn).publish(77, 1.0, 2.0, 1)
    assert supervisor.ensure_started(conn, start=started.append) is False, "one is alive: nothing to start"
    assert len(started) == 1


def test_a_supervisor_that_could_not_be_started_never_fails_the_caller(conn):
    def refuse(argv):
        raise OSError("no fork")
    assert supervisor.ensure_started(conn, start=refuse) is False
    assert not conn.exists(supervisor.starting_key()), "nothing started, so no claim is left for the next caller to wait out"


def test_the_claim_ends_with_the_process_it_was_made_for_and_a_claim_of_a_gone_caller_is_taken_at_once(conn, monkeypatch):
    claims = []
    monkeypatch.setattr(supervisor, "_spawn", lambda argv, on_exit=None: claims.append(on_exit))
    assert supervisor.ensure_started(conn) is True and supervisor.ensure_started(conn) is False
    claims[0](1)                                     # the exit notice of the process
    assert not conn.exists(supervisor.starting_key())
    assert supervisor.ensure_started(conn) is True, "the next caller starts one"
    host = supervisor.socket.gethostname()
    conn.set(supervisor.starting_key(), f"{host}:{2 ** 22 + 12345}::{int(time.time())}")
    assert supervisor.ensure_started(conn) is True, "a caller that is no longer running holds nobody off"
    conn.set(supervisor.starting_key(), f"{host}:{os.getpid()}:{process.start_identity(os.getpid())}:{int(time.time())}")
    assert supervisor.ensure_started(conn) is False, "a caller that still runs, as the same process, holds the next one off"


def test_a_claim_whose_process_id_another_process_now_has_is_taken_at_once(conn):
    """OPS.319: after a reboot or a busy day the id of a gone caller is another process's; the id alone says it runs, the start time says it is not the caller."""
    host = supervisor.socket.gethostname()
    mine = process.start_identity(os.getpid())
    assert mine, "this machine has /proc: the identity is the boot id and the start time"
    boot, started = mine.rsplit(".", 1)
    conn.set(supervisor.starting_key(), f"{host}:{os.getpid()}:{boot}.{int(started) + 1}:{int(time.time())}")      # the same id, started one tick later
    assert supervisor._claim_is_stale(conn) is True
    conn.set(supervisor.starting_key(), f"{host}:{os.getpid()}:{mine}:{int(time.time())}")
    assert supervisor._claim_is_stale(conn) is False
    conn.set(supervisor.starting_key(), f"{host}:{os.getpid()}::{int(time.time())}")      # no identity was taken: only the id can be judged
    assert supervisor._claim_is_stale(conn) is False


def test_a_claim_of_a_caller_on_another_host_is_believed_for_a_while_and_then_taken(conn):
    now = 1_000_000
    conn.set(supervisor.starting_key(), f"another-host:1:boot.5:{now}")
    assert supervisor._claim_is_stale(conn, now=now + supervisor.FOREIGN_CLAIM_SECONDS - 1) is False, "a caller on another host cannot be asked, so it is believed"
    assert supervisor._claim_is_stale(conn, now=now + supervisor.FOREIGN_CLAIM_SECONDS + 1) is True, "but not for ever"
    conn.set(supervisor.starting_key(), "another-host:1")
    assert supervisor._claim_is_stale(conn, now=now) is True, "a claim that is not of this form is nobody's"
    conn.delete(supervisor.starting_key())
    assert supervisor._claim_is_stale(conn) is True


def test_a_process_is_the_same_one_only_when_it_started_when_it_did(tmp_path):
    here = os.getpid()
    identity = process.start_identity(here)
    assert process.same_process(here, identity) and process.same_process(here, "")
    assert not process.same_process(here, "x." + identity)
    assert not process.same_process(2 ** 22 + 12345, identity), "no such process"
    assert process.start_identity(2 ** 22 + 12345) == ""


def test_an_exit_notice_of_an_old_claim_leaves_a_newer_one(conn):
    conn.set(supervisor.starting_key(), "h:1")
    supervisor._release_claim(conn, "h:2")
    assert conn.exists(supervisor.starting_key())
    supervisor._release_claim(conn, "h:1")
    assert not conn.exists(supervisor.starting_key())


@pytest.mark.real_queue
def test_the_warm_up_calls_for_a_supervisor(conn, monkeypatch):
    calls = []
    monkeypatch.setattr(supervisor, "ensure_started", lambda *args, **kwargs: calls.append(1) or False)
    monkeypatch.setattr(warmstart, "enabled", lambda: True)
    monkeypatch.setattr(warmstart, "_client", lambda: conn)
    monkeypatch.setattr(warmstart, "acquire", lambda database, client=None: False)
    assert warmstart.request("galaxy", "sector") == "running"
    assert calls, "the warm-up's start"


def test_the_supervisors_acts_are_kept_newest_first_with_their_reasons_and_shown_with_its_sign_of_life(conn):
    assert supervisor.overview(conn) == {"alive": False, "recent": []}
    store = supervisor.RedisStore(conn)
    clock = FakeClock()
    loop = supervisor.Supervisor(clock, store, supervisor.ProcessTable(), pid=77, lines=lambda text: None, idle_seconds=4, turn_seconds=2)
    loop.run()
    assert [(act["what"], act["at"]) for act in supervisor.overview(conn)["recent"]] == [("ended", 1004.0), ("started", 1000.0)]
    assert supervisor.overview(conn)["recent"][1]["reason"] == "something asked for one"
    assert supervisor.overview(conn)["alive"] is False, "it retracted its sign of life when it ended"
    store.publish(77, 1000.0, 1002.0, 2)
    assert supervisor.overview(conn)["alive"] and supervisor.overview(conn)["turns"] == 2 and supervisor.overview(conn)["since"] == 1000.0


def test_the_list_of_acts_keeps_only_the_newest_twenty(conn):
    store = supervisor.RedisStore(conn)
    for number in range(30):
        store.note(float(number), f"act {number}")
    recent = supervisor.overview(conn)["recent"]
    assert len(recent) == supervisor.RECENT_KEPT and recent[0]["what"] == "act 29"


def test_the_supervisor_runs_each_of_its_duties_every_turn_and_one_failing_does_not_stop_the_others():
    clock = FakeClock()
    seen = []

    class Duty:
        def __init__(self, name, fail=False):
            self.name, self.fail = name, fail

        def turn(self):
            seen.append(self.name)
            if self.fail:
                raise ConnectionError("down")

        def clear(self):
            seen.append("clear " + self.name)

    loop, _ = _supervisor(clock, FakeStore(busy=lambda now: True, clock=clock), duties=(Duty("a", fail=True), Duty("b")))
    loop.run(max_turns=2)
    assert seen == ["a", "b", "a", "b", "clear a", "clear b"]


def _finished_stage(conn, ended_at):
    """A run whose stage 0 was completed by its only unit at `ended_at` and whose end never queued the next opening (the unit's process was killed in it)."""
    run_id = runrecord.start_run(conn, "T", [runrecord.Stage("a", "A", units=1), runrecord.Stage("b", "B", units=1)])
    runrecord.begin_stage(conn, run_id, 0)
    runrecord.set_stage_size(conn, run_id, 0, 1, 1.0)
    assert runrecord.unit_done(conn, run_id, 0, 0, now=ended_at).advance
    return run_id


def test_the_reconciler_ends_a_stage_that_finished_and_never_advanced_after_its_grace_and_says_so(conn):
    run_id = _finished_stage(conn, ended_at=1000.0)
    repaired, acts = [], []
    now = [1010.0]

    def repair(connection, rid):
        repaired.append(rid)
        return [0]

    reconciler = supervisor.Reconciler(conn, clock=lambda: now[0], repair=repair)
    loop = supervisor.Supervisor(FakeClock(), supervisor.RedisStore(conn), supervisor.ProcessTable(), pid=77, lines=acts.append, duties=(reconciler,))
    assert reconciler.turn() == [] and repaired == [], "10 s after the last unit: the unit's own process is still at it"
    now[0] = 1031.0
    assert reconciler.turn() == [(run_id, 0)] and repaired == [run_id]
    assert any("ended stage 1" in line and "had not queued the next stage" in line for line in acts)
    assert loop.duties == (reconciler,)


def test_the_reconciler_leaves_a_stage_a_process_is_ending_now_and_marks_every_live_run_watched(conn):
    run_id = _finished_stage(conn, ended_at=1000.0)
    conn.set(runrecord.ending_key(run_id, 0), 1)
    repaired = []
    reconciler = supervisor.Reconciler(conn, clock=lambda: 9999.0, repair=lambda c, r: repaired.append(r) or [0])
    assert reconciler.turn() == [] and repaired == []
    assert conn.exists(runrecord.supervised_key(run_id)), "the run has a follower that is not its starter"


def test_a_run_the_supervisor_watches_is_not_taken_over_when_its_starting_process_is_gone(conn):
    run_id = runrecord.start_run(conn, "T", [runrecord.Stage("a", "A", units=1)])
    conn.hset(runrecord.run_key(run_id), "owner", f"{socket.gethostname()}:999999999")          # a process id that is not running
    conn.delete(runrecord.alive_key(run_id))
    assert runrecord.holder_is_dead(conn, run_id), "without the supervisor the run is taken for a dead one, as before"
    conn.set(runrecord.supervised_key(run_id), "1", ex=15)
    conn.hset(supervisor.alive_key(), mapping={"pid": 1, "since": 1, "turn_at": 1, "turns": 1})
    assert not runrecord.holder_is_dead(conn, run_id), "OPS.210: with it, the run carries on"
    conn.delete(supervisor.alive_key())
    assert runrecord.holder_is_dead(conn, run_id), "TEST.930: the mark says the run is watched only while a supervisor is alive, so a run no supervisor carries on is freed at once, not when the mark runs out"
    conn.set(supervisor.starting_key(), "token", ex=15)
    assert not runrecord.holder_is_dead(conn, run_id), "a supervisor being started will carry the run on"
    runrecord.finish_run(conn, run_id, "done")
    assert runrecord.holder_is_dead(conn, run_id), "a run that is over is never held"


def _a_run_whose_starter_is_gone(conn, starter_only):
    """A live run started by a process of this host that is not running."""
    run_id = runrecord.start_run(conn, "T", [runrecord.Stage("a", "A", units=1)], starter_only=starter_only,
                                 owner=f"{socket.gethostname()}:999999999")           # a process id that is not running
    return run_id


def test_the_reconciler_ends_a_run_only_its_starter_uses_when_the_starter_is_gone_and_says_so(conn):
    run_id = _a_run_whose_starter_is_gone(conn, starter_only=True)
    acts = []
    reconciler = supervisor.Reconciler(conn)
    supervisor.Supervisor(FakeClock(), supervisor.RedisStore(conn), supervisor.ProcessTable(), pid=77, lines=acts.append, duties=(reconciler,))
    assert conn.exists(runrecord.alive_key(run_id)), "the run's own sign of life has not run out: the process id is what shows the starter is gone"
    reconciler.turn()
    run = runrecord.read_run(conn, run_id)
    assert run["state"] == "canceled" and run["starter_only"] and runrecord.active_run(conn) is None, "the machine is free"
    assert any(f"ended run {run_id}" in line and "starter stopped" in line for line in acts)
    kinds = [fields.get("kind") for _id, fields in runrecord.read_events(conn, run_id)]
    assert "run.starter_stopped" in kinds


def test_the_reconciler_carries_on_a_run_other_processes_may_use_and_leaves_a_starter_that_is_there(conn):
    carried = _a_run_whose_starter_is_gone(conn, starter_only=False)
    supervisor.Reconciler(conn).turn()
    assert runrecord.read_run(conn, carried)["state"] == "running", "OPS.253: a run that saves into the galaxy goes on without its starter"
    runrecord.finish_run(conn, carried, "done")
    here = runrecord.start_run(conn, "T", [runrecord.Stage("a", "A", units=1)], starter_only=True)          # this process follows it
    supervisor.Reconciler(conn).turn()
    assert runrecord.read_run(conn, here)["state"] == "running", "a starter that is there keeps its run"
    runrecord.finish_run(conn, here, "done")


def _ask_for_a_run(title="A run", **extra):
    """What a run asks the supervisor to start (`wrapper.run`'s `start`)."""
    return {"title": title, "stages": [{"key": "mass", "label": "Mass"}], **extra}


def test_the_supervisor_starts_the_first_run_of_the_line_when_the_machine_is_free_and_names_the_process_that_follows_it(conn):
    from planetgen.queue import runline
    first = runline.join(conn, runline.RUN, "First", fields={"start": json.dumps(_ask_for_a_run("First", owner="host:111"))})
    second = runline.join(conn, runline.RUN, "Second", fields={"start": json.dumps(_ask_for_a_run("Second", owner="host:222"))})
    duty = supervisor.RunStarts(conn)
    assert duty.turn() == 1
    started = runline.verdict(conn, first)["run_id"]
    assert runrecord.active_run(conn) == started and runrecord._s(conn.hget(runrecord.run_key(started), "owner")) == "host:111"
    assert runline.verdict(conn, second) is None and [entry["ticket"] for entry in runline.of_type(conn, runline.RUN)] == [second]
    assert duty.turn() == 0                         # the machine is taken: the second keeps its place
    runrecord.finish_run(conn, started, "done")
    assert duty.turn() == 1 and runrecord._s(conn.hget(runrecord.run_key(runline.verdict(conn, second)["run_id"]), "owner")) == "host:222"


def test_a_run_that_does_not_wait_is_refused_with_the_holder_named_and_a_failed_start_is_answered_and_leaves_the_line_going(conn):
    from planetgen.queue import runline
    holder = runrecord.start_run(conn, "Holder", [runrecord.Stage("mass", "Mass")])
    ticket = "t1"
    conn.hset(runline._starts_key(), ticket, json.dumps(_ask_for_a_run("Check", kind=runrecord.GENERATION)))
    supervisor.RunStarts(conn).turn()
    assert holder in runline.verdict(conn, ticket)["busy"]
    broken = runline.join(conn, runline.RUN, "Broken", fields={"start": json.dumps({"title": "x", "stages": []})})
    supervisor.RunStarts(conn).turn()
    assert "could not be started" in runline.verdict(conn, broken)["failed"] and runline.of_type(conn, runline.RUN) == []


def test_a_run_waiting_for_a_supervisor_that_never_comes_fails_naming_the_supervisor(conn):
    from planetgen.queue import runline

    class Clock:
        now = 1000.0

        def time(self):
            return self.now

        def sleep(self, seconds):
            self.now += seconds

    clock = Clock()
    with pytest.raises(runline.NotStarted, match="supervisor"):
        runline.start_when_free(conn, _ask_for_a_run(), 3600, lambda: None, clock=clock.time, sleep=clock.sleep)
    assert runline.of_type(conn, runline.RUN) == []


def test_a_live_run_whose_starter_stopped_is_noted_once_in_the_run_log_and_the_acts(conn):
    run_id = runrecord.start_run(conn, "Orphan", [runrecord.Stage("mass", "Mass")])
    acts = []
    reconciler = supervisor.Reconciler(conn)
    supervisor.Supervisor(FakeClock(), supervisor.RedisStore(conn), supervisor.ProcessTable(), pid=77, lines=acts.append, duties=(reconciler,))
    reconciler.turn()
    assert not any("starter stopped" in line for line in acts), "the starter is alive: nothing to say"
    conn.delete(runrecord.alive_key(run_id))
    reconciler.turn()
    reconciler.turn()
    assert sum("starter stopped" in line and "carries the run on" in line for line in acts) == 1
    said = [fields for _id, fields in runrecord.read_events(conn, run_id) if fields.get("kind") == "run.starter_stopped"]
    assert len(said) == 1


def test_a_start_carried_out_again_after_a_kill_uses_the_same_run_and_never_starts_a_second(conn):
    from planetgen.queue import runline
    ticket = runline.join(conn, runline.RUN, "Once", fields={"start": json.dumps(_ask_for_a_run("Once"))})
    chosen = runrecord.new_run_id()
    runline.decide(conn, ticket, starting=chosen)           # the supervisor chose the id and was killed before it started the run
    supervisor.RunStarts(conn).turn()
    assert runline.verdict(conn, ticket)["run_id"] == chosen
    assert runrecord.active_run(conn) == chosen
    again = runline.join(conn, runline.RUN, "Again", fields={"start": json.dumps(_ask_for_a_run("Again"))})
    conn.hset(runline._verdict_key(again), mapping={"run_id": chosen})      # answered, and killed before it left the line
    supervisor.RunStarts(conn).turn()
    assert [entry["ticket"] for entry in runline.of_type(conn, runline.RUN)] == [] and runrecord.active_run(conn) == chosen
    assert conn.exists(runrecord.supervised_key(chosen))


def test_a_detached_process_gives_its_exit_notice_to_the_caller(tmp_path):
    import sys
    import threading
    ended = threading.Event()
    seen = []
    redisqueue.start_detached([sys.executable, "-c", "raise SystemExit(0)"], str(tmp_path), on_exit=lambda status: (seen.append(status), ended.set()))
    assert ended.wait(30) and seen == [0]
