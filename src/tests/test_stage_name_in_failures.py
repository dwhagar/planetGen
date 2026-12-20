"""PERF.221: the failed-unit and killed-unit messages name the stage the page shows ("Scatter the bright stars"), not the
internal stage number."""

import json
import types

import pytest

from tests import unit_helpers
from planetgen.queue import planrows, redisqueue, runrecord, units, wrapper


@pytest.fixture
def run(redis_server, key_prefix, monkeypatch):
    """A running run of three stages in Redis under this test's own prefix."""
    monkeypatch.setattr(runrecord, "PREFIX", key_prefix)
    conn = redisqueue.connect(redis_server)
    stages = [{"label": "Plan the galaxy"}, {"label": "Scatter the massive stars"}, {"label": "Scatter the bright stars"}]
    conn.hset(runrecord.run_key("r1"), mapping={"state": "running", "kind": runrecord.GENERATION,
                                                "stages": json.dumps(stages)})
    return conn


def _job(conn, stage, func_name=unit_helpers.UNIT_FUNCTION):
    args = ("r1", stage, 101)
    return types.SimpleNamespace(args=args, connection=conn, func_name=func_name, id="job-1", worker_name="w1", retries_left=0)


def test_a_stage_is_named_by_its_label_and_by_its_number_only_when_the_run_cannot_say(run):
    assert wrapper.stage_name(run, "r1", 2) == "Scatter the bright stars"
    assert wrapper.stage_name(run, "r1", 7) == "7"                    # past the last stage
    assert wrapper.stage_name(run, "gone", 2) == "2"                  # a run Redis no longer holds


def test_a_failed_unit_names_the_stage_the_page_shows(run):
    unit_helpers.unit_failed(_job(run, 2), run, ValueError, ValueError("no stars here"), None)
    error = run.hget(runrecord.run_key("r1"), "error").decode()
    assert error == "unit 101 of stage Scatter the bright stars failed: ValueError: no stars here"


def test_a_failed_sector_unit_names_its_own_sector_in_the_run_error(run):
    """OPS.285: the sector the unit was working on is in the text of its failure, so it is known after the stage ended and its item file went."""
    units.fail_unit(run, "r1", 2, 101, "generate-neighborhood", 0, ValueError, ValueError("nan"), None, args={"items": [12, 3, 0], "weights": [4]})
    error = run.hget(runrecord.run_key("r1"), "error").decode()
    assert error == "unit 101 of stage Scatter the bright stars (on sector 12/3/0) failed: ValueError: nan"


def test_a_unit_says_what_it_works_on_by_its_sectors_or_its_id_range():
    assert units.unit_label({"items": [12, 3, 0]}) == "sector 12/3/0"
    assert units.unit_label({"items": [12, 3, 0, 12, 3, 1]}) == "sectors 12/3/0, 12/3/1"
    assert units.unit_label({"items": list(range(18))}) == "sectors 0/1/2, 3/4/5, 6/7/8, 9/10/11 and 2 more"
    assert units.unit_label({"low": 1200, "high": 2400}) == "ids 1,200 to 2,400"
    assert units.unit_label({"items": [1, 2]}) == "" and units.unit_label(None) == "" and units.unit_label({"args": {}}) == ""


def test_the_opening_mark_is_cleared_when_the_opening_ends_or_fails(run, monkeypatch):
    assert runrecord.opening(run, "r1") is None
    seen = []

    def opened(conn, run_id, index):
        seen.append(runrecord.opening(conn, run_id))
        raise RuntimeError("cannot cut")
    monkeypatch.setattr(wrapper, "_open", opened)
    with pytest.raises(RuntimeError):
        wrapper._expand(run, "r1", 2)
    assert seen == [2] and runrecord.opening(run, "r1") is None


def test_an_opening_logs_each_step_with_the_memory_the_process_holds(monkeypatch):
    logged = []
    monkeypatch.setattr(wrapper.runrecord, "log", lambda conn, run_id, text, **fields: logged.append((text, fields)))
    readings = iter([1200.0, 1900.0, 1500.0])
    monkeypatch.setattr(wrapper.units, "resident_mb", lambda: next(readings))
    held = 0.0
    for text in ("is being cut into its units", "its preparation is done", "cut into 3 unit(s) after 4 s"):
        held = wrapper._say_opening(None, "r1", 9, text, held)
    assert held == 1900.0
    assert logged[0][0] == "Opening stage 10: is being cut into its units (this process holds 1.2 GB, at most 1.2 GB so far)"
    assert logged[2][0].endswith("(this process holds 1.5 GB, at most 1.9 GB so far)") and logged[2][1]["peak_mb"] == 1900
    assert all(fields["kind"] == "stage.opening" and fields["stage"] == 9 for _text, fields in logged)


def test_the_follower_still_asks_for_a_supervisor_while_a_stage_is_marked_as_opening(run, monkeypatch):
    """A stage's opening is a process the supervisor forked: a supervisor that died with it left the mark behind, and a follower that stopped asking for a supervisor while the mark stood waited for ever
    (a run stood 6 hours at "Waiting for the plan of stage 9: job opening of stage mass is running")."""
    seen = []
    monkeypatch.setattr(wrapper, "_open", lambda conn, run_id, index: seen.append(runrecord.opening(conn, run_id)) or 0)
    wrapper._expand(run, "r1", 2)
    assert seen == [2] and runrecord.opening(run, "r1") is None
    ensured = []
    clock = iter(range(0, 1000, 10))
    runrecord.begin_opening(run, "r1", 2)
    ticks = []

    def sleep(_seconds):
        ticks.append(1)
        if len(ticks) > 5:
            raise RuntimeError("never ensured")
    monkeypatch.setattr(planrows, "read_plan", lambda conn, run_id, index: {"units": 1} if ensured else None)
    result = wrapper._await_plan(run, "r1", 2, lambda: ensured.append(len(ticks)), clock=lambda: next(clock), sleep=sleep, touch=False)
    assert result == {"units": 1} and runrecord.opening(run, "r1") == 2 and ensured and ensured[0] == 0      # asked at the first look, the opening still marked


def test_a_run_that_failed_says_why_and_at_which_stage_and_a_cancel_is_only_a_notice():
    """OPS.163: the run-failure line carries the cause and the stage; a stop on purpose is no error."""
    severity, line, fields = wrapper.stop_line("r1", 2, 5, ValueError("no stars here"), "no stars here", False)
    assert severity == "error"
    assert line.startswith("Run r1 stopped at Stage 3 of 5: ValueError: no stars here. 'planetgen finish-run'")
    assert fields == {"run_id": "r1", "cause": "ValueError", "stage": 3}
    severity, line, fields = wrapper.stop_line("r1", None, 5, KeyboardInterrupt(), "KeyboardInterrupt", True)
    assert severity == "notice" and "stopped: KeyboardInterrupt." in line
    assert fields == {"run_id": "r1", "cause": "canceled"}


def test_a_failed_unit_reaches_error_log_with_its_run_stage_unit_kind_and_traceback(run, monkeypatch):
    """OPS.162: RQ's own copy of the traceback has no run, stage, unit or kind; the unit's failure line carries them as fields."""
    from planetgen.util import log
    seen = []
    monkeypatch.setattr(log, "record_error", lambda component, message, exc_info=None, **fields: seen.append((component, message, exc_info, fields)))
    job = _job(run, 2)
    job.args = ("r1", 2, 101, "sectors", {}, None)
    try:
        raise ValueError("no stars here")
    except ValueError as exc:
        unit_helpers.unit_failed(job, run, ValueError, exc, exc.__traceback__)
    (component, message, exc_info, fields), = seen
    assert component == "queue"
    assert message == "Unit 101 of stage Scatter the bright stars failed: ValueError: no stars here"
    assert exc_info[0] is ValueError and exc_info[2] is not None
    assert fields == {"run_id": "r1", "stage": 2, "stage_name": "Scatter the bright stars", "unit": 101, "kind": "sectors"}
