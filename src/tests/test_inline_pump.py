# tests/test_inline_pump.py

"""
TEST.899: the inline queue's pump (`inline_queue.run_ready_rows`) is the supervisor's duty run in the test's own process, and the supervisor does one turn at a time. A follower thread that pumped while the
starter's pump was between marking a row `running` and the unit taking its attempt made a launcher of its own, which found the row `running` with no attempt (`Launcher.recover`: "the supervisor ended
between marking the row and forking it"), handed the unit out a second time and ran it in the follower's thread beside the starter's (`test_follow_draws_the_warm_up...` failed under load with the family
run twice). The pump takes one turn at a time, and a thread that comes while another is pumping waits for it.
"""

import threading

import pytest

from planetgen.db import store
from planetgen.queue import ledger
from tests import inline_queue


@pytest.fixture
def control():
    config = store.control_mysql_config(store.MySQLConfig(**inline_queue._server()))
    conn = store.get_control_connection(config, ensure_schema=True)
    conn.execute("DELETE FROM engine_runs")
    conn.commit()
    try:
        yield conn
    finally:
        conn.execute("DELETE FROM engine_runs")
        conn.commit()
        conn.close()


def _one_ready_row(control):
    run = ledger.add_run(control, "generate", "g1")
    ledger.add_jobs(control, run, [{"stage": "fill", "command": "open", "arguments": {"index": 4, "plan": {}, "run_id": "20261115-x"}},
                                   {"stage": "fill", "command": "fill-unit", "item_key": "0", "arguments": {"args": {"unit": 0}, "cost": 1.5}, "claim_mb": 900}])
    control.execute("UPDATE engine_jobs SET state = 'ready' WHERE run_id = ? AND item_key <> ''", (run,))
    control.commit()
    return run


def test_a_second_pump_while_a_row_is_being_forked_does_not_hand_it_out_again(control, redis_server, monkeypatch):
    _one_ready_row(control)
    inside, release, forks = threading.Event(), threading.Event(), []

    class Blocking(inline_queue.InlineForker):
        def fork(self, kind, runner, job=None, template=None):
            forks.append(job)
            inside.set()                    # the row is `running` and has no attempt: the unit has not been begun
            release.wait(60)
            return "inline", inline_queue._InlineJob(len(forks), inline_queue._Link())

    monkeypatch.setattr(inline_queue, "FORKER", Blocking)
    starter = threading.Thread(target=inline_queue.run_ready_rows)
    starter.start()
    follower = None
    try:
        assert inside.wait(30), "the starter's pump forked nothing"
        follower = threading.Thread(target=inline_queue.run_ready_rows)
        follower.start()
        follower.join(3)                    # a pump that did not wait would have handed the row out again by now (it only takes milliseconds)
        assert len(forks) == 1
    finally:
        release.set()
        starter.join(60)
        if follower is not None:
            follower.join(60)
    assert not starter.is_alive() and not follower.is_alive()       # (the forker here begins no attempt, so the follower's turn after the starter's is not judged)
