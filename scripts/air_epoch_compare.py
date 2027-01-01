#!/usr/bin/env python3
"""
The old-versus-new air meter of the epoch-stepped air (GEN.2243 slice E7c, and E0 of the design: GEN.2244's measure first).

For generated systems, reports per rocky body with an air what the present end-only path stored (`gas_partials_pa` after the life stage: dominant gas, pressure, the shares of the four gases that decide the diluent question) and the
element balance of that air against the volatiles the body was delivered (`air_epoch.formation_state`): the share of the delivered carbon and nitrogen the final air holds, so the table shows where the present path loses or creates matter.
The `--new` hook takes `module:function` returning the epoch history's final partials for a body; until E7b exists it is not given and only the present path is reported. Nothing is stored and no stream moves: the systems
are made by the same seeded calls the tests use.

    python scripts/air_epoch_compare.py --seeds 7100 7130 --out reports/air-epoch-compare.md
"""

import argparse
import collections
import importlib
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from planetgen.generation.config import SystemConfig          # noqa: E402
from planetgen.generation.system import StarSystem           # noqa: E402
from planetgen.physics import air_epoch, constants, elements, surface_air      # noqa: E402
from tests.fuzz_support import deterministic_entropy         # noqa: E402


MIN_AIR_PA = 500.0     # an air of 500 Pa or more is the air the generator calls one (`air_record.MIN_AIR_PA`)


def _atoms_in_air(partials_pa, gravity, radius_m):
    """Moles of each element in the gas of `partials_pa` over a sphere of `radius_m` at `gravity`: n = p A / (g M)."""
    area = 4.0 * math.pi * radius_m ** 2
    total = {}
    for formula, pascal in partials_pa.items():
        moles = pascal * area / (gravity * elements.molar_mass(formula))
        for symbol, count in elements.parse_formula(formula).items():
            total[symbol] = total.get(symbol, 0.0) + moles * count
    return total


def _bodies(seed):
    with deterministic_entropy(seed):
        system = StarSystem(system_config=SystemConfig())
    for star in (system.primary, system.secondary):
        for body in (star.orbiters if star else []):
            if body.body_type != "a" and getattr(body.build, "air_input", None) is not None:
                yield body


def row_of(body, new=None):
    setting, start_k = body.build.air_input[:2]
    air = surface_air.solve(setting, start_k)
    if air is None or air.mixture is None or not getattr(air.mixture, "inventory", None):
        return None
    state, _, unmodeled = air_epoch.formation_state(setting.mantle_kg, air.mixture.inventory, air.late)
    delivered = {}
    for species, moles in state.in_place(air_epoch.air_state.DELIVERED).items():
        for symbol, count in elements.parse_formula(species).items():
            delivered[symbol] = delivered.get(symbol, 0.0) - moles * count
    stored = dict(body.gas_partials_pa or {})
    held = _atoms_in_air(stored, body.gravity * constants.EARTH_GRAVITY, setting.radius_m) if stored else {}
    pressure = sum(stored.values())
    row = {"dominant": max(stored, key=stored.get) if stored else "none", "pressure_pa": pressure, "stored": stored,
           "c_in_air": held.get("C", 0.0) / delivered["C"] if delivered.get("C") else None,
           "n_in_air": held.get("N", 0.0) / delivered["N"] if delivered.get("N") else None,
           "unmodeled": sorted(unmodeled)}
    if new is not None:
        row["new"] = new(body)
    return row


def epoch_partials(body):
    """The final partials, Pa, of the epoch history of `body` (`air_epoch_body.history`), or `None` when the history cannot be made (the reason is kept in `failed`)."""
    from planetgen.physics import air_epoch_body, air_state
    setting, start_k = body.build.air_input[:2]
    air = surface_air.solve(setting, start_k)
    try:
        state, _ = air_epoch_body.history(body, setting, air, body.build.air_input)
    except (ValueError, air_state.LedgerError, ArithmeticError) as error:
        failed[f"{type(error).__name__}: {str(error)[:90]}"] += 1
        return None
    return air_state.read(state, setting.gravity_m_s2, setting.radius_m).partial_pa


failed = collections.Counter()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--seeds", type=int, nargs=2, default=(7100, 7130), metavar=("FIRST", "LAST"))
    parser.add_argument("--new", default=None, help="module:function giving the epoch history's final partials for a body")
    parser.add_argument("--epoch", action="store_true", help="also run the epoch history of each body (air_epoch_body) and tabulate its dominant gas beside the present path's")
    parser.add_argument("--out", default=None)
    args = parser.parse_args(argv)
    new = epoch_partials if args.epoch else None
    if args.new:
        module, name = args.new.split(":")
        new = getattr(importlib.import_module(module), name)
    rows, count = [], 0
    for seed in range(args.seeds[0], args.seeds[1]):
        count += 1
        for body in _bodies(seed):
            row = row_of(body, new)
            if row is not None and row["pressure_pa"] >= MIN_AIR_PA:
                rows.append(row)
        print(f"seed {seed}: {len(rows)} airs so far", flush=True)
    dominant = collections.Counter(r["dominant"] for r in rows)
    lines = [f"# Air meter, seeds {args.seeds[0]} to {args.seeds[1] - 1}: {len(rows)} bodies with an air of {count} systems", "",
             "## Dominant gas of the stored air (present end-only path)", "", "| gas | bodies |", "|---|---|"]
    lines += [f"| {gas} | {n} |" for gas, n in dominant.most_common()]
    lines += ["", "## Share of the delivered carbon and nitrogen the final air holds (median over bodies with both)", ""]
    for key, label in (("c_in_air", "carbon"), ("n_in_air", "nitrogen")):
        values = sorted(r[key] for r in rows if r[key] is not None)
        if values:
            lines.append(f"* {label}: median {values[len(values) // 2]:.3g}, 10th percentile {values[len(values) // 10]:.3g}, 90th {values[len(values) * 9 // 10]:.3g}, over {len(values)} bodies")
    if new is not None:
        new_dominant = collections.Counter(max(r["new"], key=r["new"].get) if r.get("new") else "failed" for r in rows)
        lines += ["", "## Dominant gas of the epoch history's final air, and the pairs (present path, epoch history)", "", "| gas | bodies |", "|---|---|"]
        lines += [f"| {gas} | {n} |" for gas, n in new_dominant.most_common()]
        pairs = collections.Counter((r["dominant"], max(r["new"], key=r["new"].get) if r.get("new") else "failed") for r in rows)
        lines += ["", "| present path | epoch history | bodies |", "|---|---|---|"] + [f"| {a} | {b} | {n} |" for (a, b), n in pairs.most_common()]
        lines += ["", f"Histories that could not be made: {dict(failed)}"]
    unmodeled = collections.Counter(s for r in rows for s in r["unmodeled"])
    lines += ["", f"Elements the ledger does not carry yet (delivered, not modeled): {dict(unmodeled)}", ""]
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
