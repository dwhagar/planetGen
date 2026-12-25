"""OPS.434: the engine as a service: the wait helper for MySQL and Redis, the systemd notify messages, the start that waits for an update or another engine, and the units the repository ships."""

import os
import pathlib
import socket

import pymysql
import pytest
import redis

from planetgen.admin import updateguard
from planetgen.cli import engine
from planetgen.queue import supervisor, waitfor
from planetgen.util import sdnotify

REPO = pathlib.Path(__file__).resolve().parents[2]


class Time:
    """A clock and a sleep that move together, so a wait of an hour takes no time."""

    def __init__(self):
        self.now = 0.0
        self.slept = []

    def clock(self):
        return self.now

    def sleep(self, seconds):
        self.slept.append(seconds)
        self.now += seconds


def _fails(times, error):
    state = {"calls": 0}

    def call():
        state["calls"] += 1
        if state["calls"] <= times:
            raise error
        return "answer"
    return call, state


@pytest.mark.parametrize("error", [
    redis.exceptions.BusyLoadingError("Redis is loading the dataset in memory"),
    redis.exceptions.ConnectionError("Connection refused"),
    redis.exceptions.TimeoutError("timed out"),
    pymysql.err.OperationalError(2003, "Can't connect to MySQL server on '127.0.0.1'"),
    pymysql.err.OperationalError(2013, "Lost connection to MySQL server during query"),
    pymysql.err.OperationalError(1053, "Server shutdown in progress"),
    pymysql.err.OperationalError(1040, "Too many connections"),
    ConnectionRefusedError(111, "Connection refused"),
])
def test_a_server_that_is_down_loading_or_refusing_is_waited_out_and_the_call_answers(error):
    clock, lines = Time(), []
    call, state = _fails(5, error)
    assert waitfor.retrying(call, "reading the run's record", say=lines.append, clock=clock.clock, sleep=clock.sleep) == "answer"
    assert state["calls"] == 6
    assert lines[-1].startswith("The server is back: reading the run's record went on after")


def test_the_wait_doubles_to_a_minute_is_spread_and_never_gives_up_on_an_outage_of_hours():
    clock, lines = Time(), []
    call, state = _fails(400, redis.exceptions.ConnectionError("down"))
    waitfor.retrying(call, "x", say=lines.append, clock=clock.clock, sleep=clock.sleep)
    assert clock.now > 3600, "an outage of an hour and more is waited out"
    assert state["calls"] == 401
    ceilings = [waitfor.FIRST_SECONDS * 2 ** n for n in range(0, 7)]
    assert [waitfor.wait_seconds(n + 1, rng=type("R", (), {"uniform": staticmethod(lambda a, b: b)})()) for n in range(0, 7)] == [min(c, waitfor.MAX_SECONDS) for c in ceilings]
    assert max(clock.slept) <= waitfor.TICK_SECONDS and waitfor.MAX_SECONDS == 60.0
    assert len(lines) <= 10, "one line at the start and one at each doubling, not one for every try"
    assert "waiting for" in lines[0] and "asking again in about 1s" in lines[0]


def test_an_error_that_is_not_the_servers_is_raised_at_once():
    clock = Time()
    call, state = _fails(1, KeyError("a bug"))
    with pytest.raises(KeyError):
        waitfor.retrying(call, "x", say=lambda line: None, clock=clock.clock, sleep=clock.sleep)
    assert state["calls"] == 1 and clock.slept == []
    for error in (pymysql.err.ProgrammingError(1146, "no such table"), pymysql.err.IntegrityError(1062, "duplicate")):
        assert not waitfor.is_infrastructure(error)


def test_a_stop_request_ends_the_wait_and_the_tick_is_called_while_it_waits():
    clock, ticks = Time(), []
    call, _ = _fails(10 ** 6, redis.exceptions.ConnectionError("down"))
    stop = lambda: clock.now > 100  # noqa: E731
    with pytest.raises(waitfor.Stopped):
        waitfor.retrying(call, "x", say=lambda line: None, stop=stop, tick=lambda: ticks.append(clock.now), clock=clock.clock, sleep=clock.sleep)
    assert len(ticks) > 50, "the watchdog is pinged at least every second while waiting"


def test_sdnotify_sends_to_the_socket_systemd_names_and_does_nothing_without_one(tmp_path, monkeypatch):
    monkeypatch.delenv("NOTIFY_SOCKET", raising=False)
    assert sdnotify.notify("READY=1") is False
    path = str(tmp_path / "notify")
    server = socket.socket(socket.AF_UNIX, socket.SOCK_DGRAM)
    server.bind(path)
    server.settimeout(5)
    monkeypatch.setenv("NOTIFY_SOCKET", path)
    assert sdnotify.notify("READY=1", "STATUS=running") is True
    assert server.recv(1024) == b"READY=1\nSTATUS=running"
    server.close()
    monkeypatch.setenv("NOTIFY_SOCKET", str(tmp_path / "gone"))
    assert sdnotify.notify("WATCHDOG=1") is False, "a ping that is lost is only a ping"
    monkeypatch.setenv("NOTIFY_SOCKET", "@abstract")
    assert sdnotify.socket_address() == "\0abstract"
    monkeypatch.setenv("WATCHDOG_USEC", "60000000")
    monkeypatch.delenv("WATCHDOG_PID", raising=False)
    assert sdnotify.watchdog_seconds() == 60.0


def test_the_watchdog_says_ready_once_pings_every_time_and_reports_the_failing_duties():
    sent = []
    watchdog = engine.Watchdog(notify=lambda *states: sent.append(states))
    watchdog.ping("starting")
    watchdog.ping("starting")

    class Loop:
        turns = 4
        failing = [{"duty": "the launcher", "cause": "OperationalError: down"}]

        def failing_now(self):
            return self.failing
    watchdog.supervisor = Loop()
    watchdog.ping()
    assert sent[0] == ("READY=1", "WATCHDOG=1", "STATUS=starting")
    assert sent[1] == ("WATCHDOG=1",), "no second READY, and no status line that did not change"
    assert sent[2][0] == "WATCHDOG=1" and "failing: the launcher (OperationalError: down)" in sent[2][1]


def test_the_engine_waits_for_an_update_and_for_another_engine_instead_of_ending(monkeypatch, tmp_path):
    monkeypatch.setenv("PLANETGEN_STATE_DIR", str(tmp_path))
    state = {"updating": True, "sleeps": 0}
    monkeypatch.setattr(updateguard, "is_updating", lambda: state["updating"])
    monkeypatch.setattr(updateguard, "inside_update", lambda: False)
    holder = supervisor.take_lock()
    pings = []

    def sleep(seconds):
        state["sleeps"] += 1
        if state["sleeps"] == 2:
            state["updating"] = False           # the update ends; another engine still holds the lock
        if state["sleeps"] == 4:
            holder.close()                      # and that one ends too

    class Dog:
        def ping(self, status=None):
            pings.append(status)
    lock = engine.wait_to_start([], Dog(), sleep=sleep)
    try:
        assert lock is not None and state["sleeps"] == 4
        assert pings[0] == "waiting: an update is running" and pings[-1] == "waiting: another engine holds the host's lock"
    finally:
        lock.close()
    assert engine.wait_to_start([True], Dog(), sleep=sleep) is None, "a stop request ends the wait"


def test_the_start_of_the_engine_in_a_unit_never_gives_up_and_the_web_never_starts_one():
    unit = (REPO / "examples" / "systemd" / "planetgen-engine.service").read_text()
    for line in ("Restart=always", "RestartSec=5", "WatchdogSec=60", "StartLimitIntervalSec=0", "Type=notify", "OOMPolicy=continue", "ExecStart=/usr/local/planetgen/venv/bin/python -m planetgen.cli.engine run"):
        assert line in unit
    assert not any(line.startswith("Requires=") for line in unit.splitlines()), "a restart of MySQL or Redis must not stop the engine"
    assert "Wants=" in unit and "After=" in unit
    source = pathlib.Path(supervisor.__file__).read_text()
    assert "start_new_session" not in source and "_spawn" not in source and "IDLE_SECONDS" not in source
    assert os.path.exists(engine.__file__) and not (REPO / "src" / "planetgen" / "cli" / "supervisor.py").exists()
