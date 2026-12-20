# tests/test_stage_end_lease.py

"""
OPS.336: the lease of the end of a stage names the process that holds it. A process killed while it ended a stage left its lease for `units.ENDING_LEASE_SECONDS` (30 minutes): the unit's retry and the
supervisor's reconciler both found the lease held and left the stage, and the launcher handed the retry out again at every turn. The lease of a process of this host that is gone is now taken over at
once, a lease is given back only by its holder, and a unit that carried the end on is not read as a failed one.

Redis is the test server (`redis_server`); the launcher's part needs the test MySQL.
"""

import os
import socket
import subprocess
import sys
import uuid

import pytest

from planetgen.queue import jobhost, launcher, ledger, memorygate, runrecord, supervisor, units, wrapper
from planetgen.util import process
from tests.test_launcher import FakeForker, _ready, _state, control  # noqa: F401 -- `control` is the fixture of the launcher's tests
from tests.test_stage_end_resumes import conn, ended  # noqa: F401 -- the fixtures of the stage end's own tests
from tests.test_supervisor import _finished_stage

HOST = memorygate.Host(16000.0, 12000.0, 8, 0.2)


@pytest.fixture
def lease(conn):
    """The key of a lease of this test's own, deleted after it."""
    key = f"planetgen-test:lease:{uuid.uuid4().hex}"
    yield key
    conn.delete(key)


def _gone_process_token():
    """The lease token of a process of this host that ran and is gone: what a process killed in the end of a stage leaves."""
    child = subprocess.Popen([sys.executable, "-c", "import sys; sys.stdin.read()"], stdin=subprocess.PIPE)
    token = f"{socket.gethostname()}:{child.pid}:{process.start_identity(child.pid)}"
    child.kill()
    child.wait()
    assert not process.pid_alive(child.pid)
    return token


def test_a_lease_names_the_process_that_holds_it(conn, lease):
    token = runrecord.take_lease(conn, lease, 60)
    assert token == runrecord.lease_token() and runrecord._s(conn.get(lease)) == token
    host, pid, identity = token.rsplit(":", 2)
    assert (host, pid, identity) == (socket.gethostname(), str(os.getpid()), process.start_identity(os.getpid())) and 0 < conn.ttl(lease) <= 60
    assert not runrecord.lease_holder_gone(token), "this process runs"
    assert runrecord.take_lease(conn, lease, 60) is None, "a held lease is not taken twice, even by its holder"
    runrecord.release_lease(conn, lease, token)
    assert conn.get(lease) is None


def test_the_lease_of_a_process_that_is_gone_is_taken_over_at_once(conn, lease):
    gone = _gone_process_token()
    conn.set(lease, gone, ex=1800)
    assert runrecord.lease_holder_gone(gone)
    token = runrecord.take_lease(conn, lease, 60)
    assert token == runrecord.lease_token() and runrecord._s(conn.get(lease)) == token and 0 < conn.ttl(lease) <= 60, "taken for its own time, not the rest of the dead holder's"


def test_a_process_id_another_process_has_now_is_a_holder_that_is_gone(conn, lease):
    reused = f"{socket.gethostname()}:{os.getpid()}:another-boot.12345"
    assert runrecord.lease_holder_gone(reused), "the id runs, but it is not the process that took the lease"
    conn.set(lease, reused, ex=1800)
    assert runrecord.take_lease(conn, lease, 60) is not None


@pytest.mark.parametrize("held", ["1", "some-other-host:4242:boot.1", "not a token at all", "", "::", "host:-5:x", "a:b:c:d:e"])
def test_a_holder_nobody_can_ask_keeps_its_lease_until_it_runs_out(conn, lease, held):
    conn.set(lease, held, ex=1800)
    assert not runrecord.lease_holder_gone(held), "another host's process, or a value that names nobody, is not known to be gone"
    assert runrecord.take_lease(conn, lease, 60) is None
    assert runrecord._s(conn.get(lease)) == held and conn.ttl(lease) > 60, "left as it was, with its own time"


def test_a_value_of_this_host_that_names_no_process_id_is_not_known_to_be_gone():
    host = socket.gethostname()
    for held in (f"{host}:not-a-number:x", f"{host}::x", f"{host}:12", None, b"", 7):
        assert not runrecord.lease_holder_gone(held), held
    assert runrecord.lease_holder_gone(f"{host}:999999999:x") and runrecord.lease_holder_gone(f"{host}:999999999:".encode()), "a process id that does not run, as text or as Redis gives it"


def test_a_lease_is_given_back_only_by_its_holder(conn, lease):
    token = runrecord.take_lease(conn, lease, 60)
    conn.set(lease, "some-other-host:4242:boot.1", ex=60)        # it ran out and another process took it
    runrecord.release_lease(conn, lease, token)
    assert runrecord._s(conn.get(lease)) == "some-other-host:4242:boot.1"
    runrecord.release_lease(conn, lease + ":never-taken", token)      # giving back a lease that is not there is nothing


def test_of_two_that_find_the_holder_gone_only_one_takes_the_lease(conn, lease):
    gone = _gone_process_token()
    conn.set(lease, gone, ex=1800)
    take = conn.register_script(runrecord._TAKE_OVER)
    assert take(keys=[lease], args=[gone, "first", 60]) == 1
    assert take(keys=[lease], args=[gone, "second", 60]) == 0 and runrecord._s(conn.get(lease)) == "first"


def test_the_end_of_a_stage_a_killed_process_left_is_finished_by_the_next_attempt_at_once(conn, ended):
    """The find: the lease of the killed process stood for 30 minutes, and the stage with it."""
    conn.set(runrecord.ending_key(ended.run_id, 0), _gone_process_token(), ex=units.ENDING_LEASE_SECONDS)
    assert units.stage_unended(conn, ended.run_id, 0) and not runrecord.ending_held(conn, ended.run_id, 0)
    assert units.repair_unended_stages(conn, ended.run_id, wrapper) == [0]
    assert ended.concluded == [0] and ended.queued == [1] and not units.stage_unended(conn, ended.run_id, 0)
    assert conn.get(runrecord.ending_key(ended.run_id, 0)) is None, "the lease is given back when the end is done"


def test_the_end_of_a_stage_a_live_process_is_at_is_left_to_it(conn, ended):
    live = subprocess.Popen([sys.executable, "-c", "import sys; sys.stdin.read()"], stdin=subprocess.PIPE)
    try:
        held = f"{socket.gethostname()}:{live.pid}:{process.start_identity(live.pid)}"
        conn.set(runrecord.ending_key(ended.run_id, 0), held, ex=units.ENDING_LEASE_SECONDS)
        assert runrecord.ending_held(conn, ended.run_id, 0)
        units._end_stage(conn, ended.run_id, 0, wrapper)
        assert ended.concluded == [] and ended.queued == [] and runrecord._s(conn.get(runrecord.ending_key(ended.run_id, 0))) == held
    finally:
        live.kill()
        live.wait()


def test_the_end_of_a_stage_does_not_delete_a_lease_that_went_to_another_process(conn, ended, monkeypatch):
    """A lease that ran out during a long conclusion and was taken by another attempt is that attempt's: the first one's `finally` deleted it."""
    other = "some-other-host:4242:boot.1"

    def conclude(c, run_id, index, label=None):
        c.set(runrecord.ending_key(run_id, index), other, ex=60)
        return 0.0

    monkeypatch.setattr(wrapper, "conclude_stage_job", conclude)
    units._end_stage(conn, ended.run_id, 0, wrapper)
    assert runrecord._s(conn.get(runrecord.ending_key(ended.run_id, 0))) == other


def test_the_reconciler_ends_a_stage_whose_lease_a_gone_process_holds(conn):
    run_id = _finished_stage(conn, ended_at=1000.0)
    conn.set(runrecord.ending_key(run_id, 0), _gone_process_token(), ex=units.ENDING_LEASE_SECONDS)
    repaired = []
    reconciler = supervisor.Reconciler(conn, clock=lambda: 9999.0, repair=lambda c, r: repaired.append(r) or [0])
    assert reconciler.turn() == [(run_id, 0)] and repaired == [run_id]


def test_a_unit_that_carried_the_end_of_its_stage_on_is_not_handed_out_again(control):
    """The retry of the killed unit finds its work done and says `resumed`: read as a failure (exit code 0, no attempt), it was made ready again at every turn."""
    run = _ready(control, count=1)
    forker = FakeForker()
    one = launcher.Launcher(control, forker, read_host=lambda: HOST, memory_kills=lambda: 0)
    (job,) = one.turn()
    forker.forked[0][3].said = [{"event": "unit", "result": {"resumed": True}}]
    forker.exits = [("plain", jobhost.Exit(1, 1001, code=0))]
    assert one.turn() == [], "nothing is handed out again"
    assert [row[1] for row in _state(control, run)] == ["canceled"] and one.running == {}
    assert ledger.attempt_row(control, job, 1) is None, "the unit took no attempt and none is written for it"
