"""GEN.2139: the retrograde S-type stable edge and the lower edge of the chaotic band, by a sandbox N-body sample (REBOUND, a calibration tool only; production keeps its own integrator).

A massless planet orbits star 1 (mass `1 - mu`) of a binary of axis 1 and eccentricity `e` with star 2 (mass `mu`). For each `(mu, e)` the planet's start axis `a` is stepped in
units of the Holman and Wiegert S-type limit `a_hw` (`orbits.holman_wiegert_critical_semimajor_axis`), prograde and retrograde, from several start phases. A run is *stable* when
the planet stays bound inside `ESCAPE_AXES` binary axes and has no encounter inside `ENCOUNTER_HILL` Hill radii of star 2 for `ORBITS` binary orbits, and *regular* when its MEGNO
chaos indicator ends under `MEGNO_REGULAR`. The retrograde edge is the largest `a / a_hw` at which every phase is stable; the lower edge of the chaotic band `X_LOW` is the smallest
`a / a_hw` at which some phase is stable but not regular, over the prograde grid.

`python scripts/calibrate_binary_edges.py` prints the table and the two summary numbers and writes `docs/design/research/binary-edges-calibration.md`.
"""
import argparse
import math
import multiprocessing
import os
import sys
import warnings

import rebound

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
from planetgen.physics import orbits  # noqa: E402

ORBITS = 1000
"""int: Binary orbits integrated per run."""
ESCAPE_AXES = 3.0
"""float: A planet this many binary axes from star 1 has escaped."""
ENCOUNTER_HILL = 1.0
"""float: A planet inside this many Hill radii of star 2 has had an encounter."""
MEGNO_REGULAR = 2.5
"""float: A run whose MEGNO ends under this is regular (2 is a regular orbit, a chaotic one grows)."""
PHASES = (0.0, 1.5, 3.0, 4.5)
"""tuple: The planet's start true anomalies, radians."""
GRID_MU = (0.1, 0.3, 0.5)
GRID_E = (0.0, 0.3)
RATIOS = tuple(round(0.30 + 0.05 * k, 2) for k in range(0, 17))
"""tuple: `a / a_hw` from 0.30 to 1.10 for a prograde orbit."""
RETROGRADE_RATIOS = tuple(round(0.80 + 0.10 * k, 2) for k in range(0, 21))
"""tuple: `a / a_hw` from 0.8 to 2.8 for a retrograde orbit: the first run stopped at 1.10 and found every start stable, so that run measured only a lower bound."""


def run(mu, e, a, retrograde, phase):
    """`(stable, regular)` of one start."""
    sim = rebound.Simulation()
    sim.integrator = "ias15"
    sim.G = 4.0 * math.pi ** 2
    sim.add(m=1.0 - mu)
    sim.add(m=mu, a=1.0, e=e)
    sim.move_to_com()
    sim.add(primary=sim.particles[0], m=0.0, a=a, e=0.0, inc=math.pi if retrograde else 0.0, f=phase)
    sim.init_megno()
    hill2 = (mu / (3.0 * (1.0 - mu))) ** (1.0 / 3.0) * 1.0
    try:
        for step in range(1, 11):
            sim.integrate(ORBITS * step / 10.0, exact_finish_time=1)
            p, s1, s2 = sim.particles[2], sim.particles[0], sim.particles[1]
            if math.dist((p.x, p.y, p.z), (s1.x, s1.y, s1.z)) > ESCAPE_AXES:
                return False, False
            if math.dist((p.x, p.y, p.z), (s2.x, s2.y, s2.z)) < ENCOUNTER_HILL * hill2 * 0.1:
                return False, False
    except rebound.Escape:
        return False, False
    return True, sim.megno() < MEGNO_REGULAR


def _start(job):
    warnings.simplefilter("ignore")
    return run(*job)


def sample():
    jobs, keys = [], []
    for mu in GRID_MU:
        for e in GRID_E:
            a_hw = orbits.holman_wiegert_critical_semimajor_axis(1.0, mu, e)
            for retro in (False, True):
                for ratio in (RETROGRADE_RATIOS if retro else RATIOS):
                    keys.append((mu, e, retro, ratio, a_hw))
                    jobs.extend((mu, e, ratio * a_hw, retro, f) for f in PHASES)
    with multiprocessing.Pool() as pool:
        flat = pool.map(_start, jobs, chunksize=4)
    rows = []
    for index, (mu, e, retro, ratio, a_hw) in enumerate(keys):
        results = flat[index * len(PHASES):(index + 1) * len(PHASES)]
        rows.append({"mu": mu, "e": e, "retro": retro, "ratio": ratio, "a_hw": a_hw, "stable": all(r[0] for r in results),
                     "some_stable": any(r[0] for r in results), "regular": all(r[1] for r in results)})
    return rows


def summaries(rows):
    """`(retrograde edge factors, X_LOW)`: per `(mu, e)` the largest all-stable retrograde ratio over the prograde limit, and the smallest prograde ratio with a stable but irregular start."""
    edges = {}
    for mu in GRID_MU:
        for e in GRID_E:
            retro = sorted((r["ratio"], r["stable"]) for r in rows if r["mu"] == mu and r["e"] == e and r["retro"])
            edge = 0.0
            for ratio, stable in retro:
                if not stable:
                    break
                edge = ratio
            edges[(mu, e)] = edge
    chaotic = [r["ratio"] for r in rows if not r["retro"] and r["some_stable"] and not r["regular"]]
    return edges, (min(chaotic) if chaotic else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write docs/design/research/binary-edges-calibration.md")
    args = parser.parse_args()
    warnings.simplefilter("ignore")
    rows = sample()
    edges, x_low = summaries(rows)
    lines = ["| mu | e | prograde limit (HW fit, axis 1) | retrograde stable edge over it |", "|---|---|---|---|"]
    for (mu, e), edge in sorted(edges.items()):
        a_hw = orbits.holman_wiegert_critical_semimajor_axis(1.0, mu, e)
        lines.append(f"| {mu} | {e} | {a_hw:.3f} | {edge:.2f} |")
    lines.append("")
    lines.append(f"X_LOW (smallest prograde a / limit with a surviving but chaotic start): {x_low}")
    text = "\n".join(lines)
    print(text)
    if args.write:
        with open(os.path.join(ROOT, "docs", "design", "research", "binary-edges-calibration.md"), "w", encoding="utf-8") as stream:
            stream.write("# The retrograde S-type edge and the chaotic band's lower edge, calibrated by N-body sample (GEN.2139)\n\n"
                         "Generated by `scripts/calibrate_binary_edges.py --write`: a massless planet around star 1 of a binary, IAS15, "
                         f"{ORBITS} binary orbits, {len(PHASES)} start phases, MEGNO under {MEGNO_REGULAR} as regular.\n\n" + text + "\n")


if __name__ == "__main__":
    main()
