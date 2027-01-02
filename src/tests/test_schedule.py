"""OPS.442: the engine's calendar (planetgen/queue/schedule.py): the orbits, tiles, warm-up and smoke timers as a duty of the supervisor."""

import time

import pytest

from planetgen.db import store
from planetgen.queue import lightjobs, schedule


def local(year, month, day, hour=0, minute=0):
    return time.mktime((year, month, day, hour, minute, 0, 0, 0, -1))


@pytest.fixture
def control(mysql_config):
    def connect():
        return store.get_control_connection(mysql_config, ensure_schema=True)
    conn = connect()
    conn.execute("DELETE FROM engine_schedule")
    conn.commit()
    conn.close()
    yield connect
    conn = connect()
    conn.execute("DELETE FROM engine_schedule")
    conn.commit()
    conn.close()


class World:
    """The duty with a clock of its own, a submit that records what it was asked and a table of how each job stands."""

    def __init__(self, control, monkeypatch, databases=("alpha",)):
        self.now = local(2027, 3, 10, 12, 0)
        self.queued, self.states = [], {}
        monkeypatch.setattr(lightjobs, "status", lambda connection, job_id, ask=True: self.states.get(job_id))
        self.duty = schedule.Schedule(None, control, lambda: list(databases), submit=self.submit, clock=lambda: self.now)
        self.duty.turn()                                    # seen for the first time: the rows are made and nothing is started
        assert self.queued == []
        self.now = local(2027, 4, 1, 6, 0)                  # past the 1st at 3:30, and the nights at 4:30 and 5:00: everything is due

    def submit(self, name, database):
        database = database or ""
        job_id = f"{name}-{database}-{len(self.queued)}"
        self.queued.append((name, database))
        self.states[job_id] = {"state": "running", "result": None}
        return job_id

    def look(self, later=60.0):
        self.now += later
        before = len(self.queued)
        self.duty.turn()
        return self.queued[before:]

    def end(self, name, database, ok=True, state="succeeded"):
        for job_id in list(self.states):
            if job_id.startswith(f"{name}-{database}-") and self.states[job_id]["state"] == "running":
                self.states[job_id] = {"state": state, "result": {"ok": ok}}


def test_a_rule_is_the_last_time_at_or_before_now():
    nightly, monthly = schedule.Rule(5, 0), schedule.Rule(3, 30, day=1)
    assert nightly.latest(local(2027, 3, 10, 6, 0)) == local(2027, 3, 10, 5, 0)
    assert nightly.latest(local(2027, 3, 10, 4, 59)) == local(2027, 3, 9, 5, 0)
    assert monthly.latest(local(2027, 3, 10, 6, 0)) == local(2027, 3, 1, 3, 30)
    assert monthly.latest(local(2027, 3, 1, 3, 0)) == local(2027, 2, 1, 3, 30)


def test_a_calendar_seen_for_the_first_time_starts_nothing_and_waits_for_its_next_time(control, monkeypatch):
    world = World(control, monkeypatch)
    world.now = local(2027, 3, 10, 12, 0)
    assert world.look(later=3600) == [], "an hour later nothing is due yet: the first look set the rows to now"
    world.now = local(2027, 3, 11, 6, 0)
    started = world.look()
    assert ("smoke", "") in started and ("orbits", "alpha") not in started


def test_everything_due_starts_once_and_orbits_goes_before_tiles(control, monkeypatch):
    world = World(control, monkeypatch)
    world.duty.looked = 0.0
    started = world.look()
    assert ("orbits", "alpha") in started and ("smoke", "") in started
    assert ("tiles", "alpha") not in started, "tiles wait while orbits of the same database goes"
    assert world.look() == [], "nothing is started twice"
    world.end("orbits", "alpha")
    assert world.look() == [("tiles", "alpha")]


def test_the_warm_up_starts_when_the_tiles_ended_well_and_not_before(control, monkeypatch):
    world = World(control, monkeypatch)
    world.look()
    world.end("orbits", "alpha")
    world.look()
    assert ("warm", "alpha") not in world.queued
    world.end("tiles", "alpha", ok=False)
    assert world.look() == [] and ("warm", "alpha") not in world.queued, "a tiles build that failed starts no warm-up"


def test_a_good_tiles_build_is_followed_by_one_warm_up(control, monkeypatch):
    world = World(control, monkeypatch)
    world.look()
    world.end("orbits", "alpha")
    world.look()
    world.end("tiles", "alpha")
    assert world.look() == [("warm", "alpha")]
    world.end("warm", "alpha")
    assert world.look() == []


def test_a_night_missed_is_made_up_and_a_night_done_is_not(control, monkeypatch):
    world = World(control, monkeypatch)
    world.look()
    for name in ("orbits", "tiles", "warm", "smoke"):
        world.end(name, "alpha" if name != "smoke" else "")
        world.look()
        world.end(name, "alpha" if name != "smoke" else "")
    world.look()
    assert world.look() == []
    world.now += 24 * 3600                      # the engine was down for a night and starts again
    started = world.look()
    assert ("tiles", "alpha") in started and ("smoke", "") in started
    assert ("orbits", "alpha") not in started, "orbits is monthly"


def test_a_job_redis_lost_is_started_again(control, monkeypatch):
    world = World(control, monkeypatch)
    world.look()
    world.states.clear()                        # Redis was flushed
    again = world.look()
    assert ("orbits", "alpha") in again and ("smoke", "") in again


def test_a_failed_job_waits_for_its_next_time(control, monkeypatch):
    world = World(control, monkeypatch)
    world.look()
    world.end("smoke", "", ok=False)
    assert ("smoke", "") not in world.look()
    world.end("orbits", "alpha", state="failed")
    assert ("tiles", "alpha") in world.look(), "tiles wait for orbits to end, not to end well"


def test_each_database_has_its_own_row(control, monkeypatch):
    world = World(control, monkeypatch, databases=("alpha", "beta"))
    started = world.look()
    assert ("orbits", "alpha") in started and ("orbits", "beta") in started
    assert started.count(("smoke", "")) == 1


def test_the_command_is_niced_and_names_its_module_and_the_database_is_in_the_environment(monkeypatch):
    seen = {}

    def fake(argv, env, cwd, timeout, merge_stderr=False):
        seen.update(argv=argv, env=env, timeout=timeout)
        return {"returncode": 75, "stdout": "an update ran", "stderr": "", "timed_out": False, "error": None}

    from planetgen.queue import api_jobs
    monkeypatch.setattr(api_jobs, "run_command", fake)
    result = schedule.run_entry("orbits", "alpha")
    assert result["ok"] and seen["env"]["PLANETGEN_MYSQL_DATABASE"] == "alpha"
    assert "planetgen.cli.orbits" in seen["argv"] and seen["timeout"] == 6 * 3600


def test_an_engine_killed_between_the_record_and_the_queueing_queues_nothing_twice_and_starts_it_again_later(control, monkeypatch):
    world = World(control, monkeypatch)
    real = world.submit

    def killed(name, database):
        raise KeyboardInterrupt            # the process is gone: the record was written, the job never queued

    world.duty._submit = killed
    with pytest.raises(KeyboardInterrupt):
        world.look()
    world.duty._submit = real
    assert world.look() == [("smoke", "")], "orbits is on record: a new engine does not queue it again at once"
    assert ("orbits", "alpha") in world.look(later=schedule.UNNAMED_SECONDS + 1)


def test_a_refused_queueing_is_tried_again_at_the_next_look(control, monkeypatch):
    from planetgen.queue import api_jobs
    world = World(control, monkeypatch)
    real = world.submit
    world.duty._submit = lambda name, database: (_ for _ in ()).throw(api_jobs.NoQueue("an update is running"))
    assert world.look() == []
    world.duty._submit = real
    assert ("orbits", "alpha") in world.look()
