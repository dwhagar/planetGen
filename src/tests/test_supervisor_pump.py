"""OPS.293, OPS.434: a follower that waits for units looks for the engine (nothing starts one), and stops saying the engine is not running when none is alive."""

import pytest

from planetgen.queue import units, wrapper


class Clock:
    def __init__(self):
        self.now = 1000.0

    def __call__(self):
        return self.now


def _pump(monkeypatch, alive):
    asked = []
    monkeypatch.setattr(wrapper, "SUPERVISOR_WAIT_SECONDS", 60.0)        # the conftest turns the wait off for the other tests
    monkeypatch.setattr(wrapper, "ask_supervisor", lambda conn, url: asked.append(url))
    monkeypatch.setattr(wrapper.supervisor, "is_alive", lambda conn: alive())
    clock = Clock()
    return wrapper.supervisor_pump(object(), "redis://x", clock), clock, asked


def test_a_follower_looks_for_the_engine_at_every_call_and_says_nothing_while_one_is_alive(monkeypatch):
    pump, clock, asked = _pump(monkeypatch, lambda: True)
    for _ in range(5):
        clock.now += 600
        pump()
    assert asked == ["redis://x"] * 5


def test_a_follower_with_no_engine_stops_after_the_wait_saying_it_is_not_running(monkeypatch):
    pump, clock, asked = _pump(monkeypatch, lambda: False)
    pump()
    clock.now += wrapper.SUPERVISOR_WAIT_SECONDS - 1
    pump()                                  # a supervisor takes seconds to come up: not yet
    clock.now += 2
    with pytest.raises(units.RunStopped) as stopped:
        pump()
    text = str(stopped.value)
    assert "the engine is not running (none has been alive for 1m 1s)" in text and "planetgen.cli.engine" in text and "stays queued" in text
    assert len(asked) == 3


def test_an_engine_that_comes_up_resets_the_wait(monkeypatch):
    state = {"alive": False}
    pump, clock, _asked = _pump(monkeypatch, lambda: state["alive"])
    pump()
    clock.now += 50
    state["alive"] = True
    pump()
    state["alive"] = False
    clock.now += 50
    pump()                                  # the wait starts again from here
    clock.now += 50
    pump()
