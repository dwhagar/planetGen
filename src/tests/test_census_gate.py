"""scripts/census_gate.py: which seeded census a pull request has to run (micro for generator changes, mini when a note says the output changes)."""

import importlib.util
import pathlib

SPEC = importlib.util.spec_from_file_location("census_gate", pathlib.Path(__file__).resolve().parents[2] / "scripts" / "census_gate.py")
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)


def _plan(monkeypatch, paths, notes=None):
    monkeypatch.setattr(gate, "changed", lambda base: (paths, notes or {}))
    return gate.plan("base")


def test_a_web_only_change_runs_no_census(monkeypatch):
    assert _plan(monkeypatch, ["src/planetgen/web/pages.py", "docs/x.md"]) == (False, False)


def test_a_generator_change_runs_the_micro_census_only(monkeypatch):
    assert _plan(monkeypatch, ["src/planetgen/physics/tides.py"]) == (True, False)
    assert _plan(monkeypatch, ["src/tests/test_generation_mix.py"]) == (True, False)


def test_a_note_that_alters_generation_runs_the_mini_census(monkeypatch):
    note = "**Headline:** x\n\n### Changed\n- y\n\n**Generation affects:**\n- fill (the planets' masses).\n"
    assert _plan(monkeypatch, ["changes/a.patch.md"], {"changes/a.patch.md": note}) == (True, True)
    assert _plan(monkeypatch, ["changes/b.patch.md"], {"changes/b.patch.md": "generation-affects: scatter\n"}) == (True, True)


def test_a_note_that_alters_nothing_runs_no_mini_census(monkeypatch):
    for text in ("**Generation affects:**\n- nothing (tests only).\n", "generation-affects: none\n"):
        assert _plan(monkeypatch, ["changes/a.patch.md"], {"changes/a.patch.md": text}) == (False, False)


def test_a_change_of_the_epochs_runs_the_mini_census(monkeypatch):
    assert _plan(monkeypatch, [gate.EPOCHS]) == (True, True)
