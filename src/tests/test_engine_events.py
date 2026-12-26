"""OPS.436: the engine's event stream: events written to a capped Redis stream, and the Server-Sent Events body that replays what a client missed, starts a fresh page from a snapshot, resyncs after a hole and says
`down` when Redis does not answer."""

import json

import pytest
import redis

from planetgen.queue import eventstream, events, redisqueue, runrecord, supervisor
from planetgen.util import sse


@pytest.fixture
def conn(redis_server):
    connection = redisqueue.connect(redis_server)
    connection.delete(events.stream_key())
    yield connection
    connection.delete(events.stream_key())


class Time:
    """A clock and a sleep that move together; `on_sleep` runs at each sleep (an event arriving while the stream waits)."""

    def __init__(self, on_sleep=None):
        self.now = 0.0
        self.on_sleep = on_sleep
        self.sleeps = 0

    def clock(self):
        return self.now

    def sleep(self, seconds):
        self.now += seconds
        self.sleeps += 1
        if self.on_sleep:
            self.on_sleep(self.sleeps)


def _frames(chunks):
    """The stream's text as `[(event, id, data)]`, comments as `("comment", None, text)` and `retry` as `("retry", None, ms)`."""
    out = []
    for chunk in chunks:
        if chunk.startswith(":"):
            out.append(("comment", None, chunk.strip()))
        elif chunk.startswith("retry:"):
            out.append(("retry", None, chunk.split(":")[1].strip()))
        else:
            fields = dict(line.split(": ", 1) for line in chunk.strip().splitlines())
            out.append((fields["event"], fields.get("id"), json.loads(fields["data"])))
    return out


def _run(conn, last_id=None, seconds=3, on_sleep=None):
    timer = Time(on_sleep)
    return _frames(eventstream.stream(conn, last_id, seconds=seconds, clock=timer.clock, sleep=timer.sleep, poll=0.5))


def test_an_event_has_its_kind_message_and_run_and_the_stream_is_capped(conn, monkeypatch):
    first = events.emit(conn, "run.hold", "unit 3 failed", run_id="r1", level="warning")
    row = events.read_after(conn, "0")[0]
    assert row[0] == first and row[1]["kind"] == "run.hold" and row[1]["message"] == "unit 3 failed" and row[1]["run"] == "r1" and row[1]["level"] == "warning"
    monkeypatch.setattr(events, "STREAM_MAXLEN", 10)
    for number in range(500):
        events.emit(conn, "unit.done", unit=number)
    assert conn.xlen(events.stream_key()) < 250          # trimmed roughly, by whole stream nodes: it never grows with the run


def test_writing_an_event_never_raises_or_waits_for_a_redis_that_is_down():
    class Down:
        def xadd(self, *args, **kwargs):
            raise redis.exceptions.ConnectionError("down")
    assert events.emit(Down(), "engine.started") is None


def test_a_first_connection_starts_from_a_snapshot_then_follows_what_happens(conn):
    events.emit(conn, "engine.started", "old")
    frames = _run(conn, on_sleep=lambda n: events.emit(conn, "run.stage", f"later {n}") if n == 2 else None)
    kinds = [f[0] for f in frames]
    assert kinds[0] == "retry" and kinds[1] == "snapshot"
    assert "alive" in frames[1][2]["engine"] and frames[1][2]["runs"] == []
    later = [f for f in frames if f[0] == "engine"]
    assert [f[2]["message"] for f in later] == ["later 2"]          # the event before the snapshot is not sent again


def test_a_reconnect_replays_what_it_missed_after_its_last_id_and_nothing_before(conn):
    ids = [events.emit(conn, "unit.done", unit=number) for number in range(5)]
    frames = _run(conn, last_id=ids[1])
    assert [f[0] for f in frames if f[0] != "retry"][:3] == ["engine", "engine", "engine"]
    assert [f[1] for f in frames if f[0] == "engine"] == ids[2:]
    assert not [f for f in frames if f[0] == "snapshot"]


def test_the_stream_ends_by_itself_and_sends_a_keep_alive_while_nothing_happens(conn):
    frames = _run(conn, seconds=40)
    assert ("comment", None, ": keep-alive") in frames
    assert sum(1 for f in frames if f[0] == "comment") >= 2


def test_a_client_older_than_the_stream_is_told_to_resync_and_gets_a_snapshot(conn):
    ids = [events.emit(conn, "unit.done", unit=number) for number in range(10)]
    conn.xtrim(events.stream_key(), maxlen=3, approximate=False)          # an exact trim: the first events are gone
    frames = _run(conn, last_id=ids[1])
    kinds = [f[0] for f in frames]
    assert kinds.index("resync") < kinds.index("snapshot")


def test_a_redis_that_does_not_answer_ends_the_stream_with_down_and_the_polling_interval():
    class Down:
        def __getattr__(self, name):
            raise redis.exceptions.ConnectionError("down")
    frames = _frames(eventstream.stream(Down(), None, seconds=3, clock=Time().clock, sleep=Time().sleep))
    assert frames[-1][0] == "down" and frames[-1][2]["poll_seconds"] == eventstream.POLL_FALLBACK_SECONDS


def test_a_run_log_line_the_supervisor_note_and_a_changed_set_of_failing_duties_reach_the_stream(conn):
    run_id = "20261226-000000-abcd"
    runrecord.log(conn, run_id, "stage 2 started", kind="stage")
    store = supervisor.RedisStore(conn)
    store.note(1000.0, "started", "something asked for one")
    store.fault([{"duty": "Reconciler", "cause": "boom", "since": 1.0, "turns": 1}])
    store.fault([{"duty": "Reconciler", "cause": "boom", "since": 1.0, "turns": 2}])          # the same duty still failing: not said again
    store.fault([])
    kinds = [fields["kind"] for _id, fields in events.read_after(conn, "0")]
    assert kinds == ["run.stage", "engine.started", "engine.failing", "engine.works"]
    assert events.read_after(conn, "0")[0][1]["run"] == run_id


def test_the_framing_is_the_one_the_generate_page_uses():
    assert sse.frame("log", "{}", 7) == "event: log\nid: 7\ndata: {}\n\n"
    assert sse.retry(2000) == "retry: 2000\n\n" and sse.KEEPALIVE == ": keep-alive\n\n"
