# tests/test_api_fill_backfill.py

"""
GEN.2022: the bright-star backfill after an API fill (`generate_sector_neighborhood`, `generate_block`) goes out from every sector the fill made, as `planetgen galaxy --center-sector`
does, not out from the one sector the request named. Both doors end in `_api_fill`, so its one path to the backfill stage is held here without a database: the stage is asked with no
`center_pc` (`expand_backfill_bright_stars` then takes the centers of every sector created since the run began).
"""

from types import SimpleNamespace

import pytest

from planetgen.generation import run_common, run_galaxy


def _fill(monkeypatch, made):
    """Runs `_api_fill` over a stand-in batch with the stages replaced by recorders; returns the calls `(stage, args, kwargs)` and the result."""
    calls = []
    estimate = SimpleNamespace(refusal=None, as_dict=lambda: {"seconds": 1.0})
    monkeypatch.setattr(run_galaxy, "_plan_pending", lambda pending: ([("address", (0.0, 0.0, 0.0), None, "")], None, 1))
    monkeypatch.setattr(run_common, "_estimate_sectors", lambda args, estimate_args, total: estimate)
    monkeypatch.setattr(run_galaxy, "_database_now", lambda config: "started")
    monkeypatch.setattr(run_galaxy, "_submit_batch", lambda *args, **kwargs: [{"sector_id": number} for number in made])
    monkeypatch.setattr(run_galaxy, "_backfill_on_queue", lambda *args, **kwargs: calls.append(("backfill", args, kwargs)))
    monkeypatch.setattr(run_galaxy, "_settle_on_queue", lambda *args, **kwargs: calls.append(("settle", args, kwargs)))
    pending = SimpleNamespace(existed=0, skipped=0)
    result = run_galaxy._api_fill("args", pending, 1, 0, "Sectors (test)", 4.0, "config", False)
    return calls, result


def test_the_api_fill_backfills_out_from_every_sector_it_made_not_from_one_center(monkeypatch):
    calls, result = _fill(monkeypatch, [11, 12, 13])
    backfills = [call for call in calls if call[0] == "backfill"]
    assert len(backfills) == 1 and result["generated"] == 3
    _stage, args, kwargs = backfills[0]
    assert args == ("args", "started") and kwargs == {}      # no `center_pc`: the sectors created since the fill began are the centers
    assert [call[0] for call in calls] == ["backfill", "settle"]


def test_an_api_fill_that_made_no_sector_runs_neither_stage(monkeypatch):
    calls, result = _fill(monkeypatch, [])
    assert calls == [] and result["generated"] == 0


def test_no_api_fill_door_names_a_center_any_more():
    import inspect
    for function in (run_galaxy._api_fill, run_galaxy._generate_batch_as_runs):
        assert "center_pc" not in inspect.signature(function).parameters
