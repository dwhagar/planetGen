# tests/test_measure_infrared_strength.py

"""
OPS.400: `scripts/measure_infrared_strength.py` closes its run with one line that says how many gases it weighed and the
range of their weights. A run that weighs no gas (each one warms Earth's air too little to tell, or the model reads it with
a stand-in band) still writes its file and says so; the range was taken with `min()` and `max()` of no weight, which raised
ValueError after the file was written.

No model runs here: the work file the script resumes from already holds every run it wants.
"""

import json
import os
import sys

import pytest

from planetgen.physics import gases

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts")
BASE_K = 250.0


def script():
    sys.path.insert(0, SCRIPTS)
    try:
        import measure_infrared_strength
    finally:
        sys.path.pop(0)
    return measure_infrared_strength


class _NoPool:
    """Stands in for `multiprocessing.Pool`: with every model run in the work file there is nothing to hand out."""

    def __init__(self, workers):
        self.workers = workers

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def imap(self, function, items, chunksize=1):
        return map(function, items)


def _run(tmp_path, monkeypatch, warming_of):
    """Runs the script with a work file that holds every run it wants: the reference air at `BASE_K`, every other run
    `BASE_K` plus `warming_of(gas, share)`. Returns the module, the file it wrote and its closing line."""
    measure = script()
    wanted = [(None, 0.0)] + [("SO2", share) for share in measure.CURVE_SHARES] + [
        (gas, share) for gas in measure.infrared_gases() for share in measure.GAS_SHARES]
    work = tmp_path / "work.jsonl"
    work.write_text("".join(json.dumps([gas, share, BASE_K + (0.0 if gas is None else warming_of(gas, share))]) + "\n"
                            for gas, share in wanted), encoding="utf-8")
    out = tmp_path / "infrared_strength.json"
    monkeypatch.setattr(measure.multiprocessing, "Pool", _NoPool)
    monkeypatch.setattr(sys, "argv", ["measure_infrared_strength.py", "--workers", "1", "--work", str(work), "--out", str(out)])
    measure.main()
    return measure, json.loads(out.read_text(encoding="utf-8")), out


def test_a_run_that_weighs_no_gas_writes_its_file_and_says_so(tmp_path, monkeypatch, capsys):
    measure, data, out = _run(tmp_path, monkeypatch, lambda gas, share: 1000.0 * share if gas == "SO2" else 0.0)
    assert data["weights"] == {}
    assert set(data["unmeasured"]) == set(measure.infrared_gases())
    closing = capsys.readouterr().out.splitlines()[-1]
    assert closing == f"written to {out}: 0 gases weighed, {len(data['unmeasured'])} left at 1"


def test_a_run_that_weighs_gases_still_gives_the_range_of_their_weights(tmp_path, monkeypatch, capsys):
    """The SO2 curve warms 1,000 K per unit share; one gas warms three times as much per mole, another half as much."""
    banded = [gas for gas in script().infrared_gases() if gases.gas(gas).infrared is not None and gases.gas(gas).infrared.bands]
    strong, weak = banded[:2]
    per_share = {"SO2": 1000.0, strong: 3000.0, weak: 500.0}
    measure, data, out = _run(tmp_path, monkeypatch, lambda gas, share: per_share.get(gas, 0.0) * share)
    assert set(data["weights"]) == {strong, weak}
    assert data["weights"][strong]["weight"] == pytest.approx(3.0)
    assert data["weights"][weak]["weight"] == pytest.approx(0.5)
    closing = capsys.readouterr().out.splitlines()[-1]
    assert closing == f"written to {out}: 2 gases weighed (0.5 to 3), {len(measure.infrared_gases()) - 2} left at 1"
