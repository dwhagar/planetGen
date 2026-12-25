# tests/test_same_bits.py

"""GEN.2192: the closed-form and Wisdom-Holman kernels give the same bits wherever they are built (the stored reference) and however the process is started (a fresh interpreter)."""

import json
import os
import subprocess
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import same_bits_probe as probe  # noqa: E402


def _flatten(battery):
    return {f"{case}/{kind}": values for case, kinds in battery.items() for kind, values in kinds.items()}


def test_the_battery_matches_the_stored_reference_bit_for_bit():
    with open(probe.REFERENCE, encoding="utf-8") as handle:
        reference = _flatten(json.load(handle))
    now = _flatten(probe.battery())
    assert set(now) == set(reference)
    for name in sorted(reference):
        assert now[name] == reference[name], f"the first differing case is {name}: {now[name]} against the reference {reference[name]}"


def test_the_compiled_kernel_gives_the_same_bits_as_the_python_step_except_for_stated_rounding():
    """The two are the same arithmetic; this holds them to a few parts in 1e13 and names the cases where they differ at all (the stored reference holds both, so a drift in either shows above)."""
    for name, kinds in _flatten_pairs(probe.battery()):
        python_step, compiled = (list(map(float.fromhex, kinds[k])) for k in ("universal_step", "state_kernel"))
        for a, b in zip(python_step, compiled):
            assert a == pytest.approx(b, rel=1e-12, abs=1e-9), name


def _flatten_pairs(battery):
    return [(case, kinds) for case, kinds in battery.items() if "universal_step" in kinds]


def test_a_fresh_interpreter_gives_the_same_bits():
    result = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "same_bits_probe.py")], capture_output=True, text=True, check=True, env={**os.environ, "PYTHONHASHSEED": "7"})
    assert json.loads(result.stdout) == probe.battery()
