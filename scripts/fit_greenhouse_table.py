#!/usr/bin/env python3
# scripts/fit_greenhouse_table.py

"""
Fits src/planetgen/physics/data/greenhouse_table.json (GEN.850)
===============================================================

The table `physics/greenhouse_table.py` reads is a small network fitted to the answers of `physics/radiative_convective.py`, which takes
seconds to minutes an air. Four steps, each resumable, each writing into the work folder (never into the repository):

    python3 scripts/fit_greenhouse_table.py sample WORK --seeds 1000 1800            airs of the generator and perturbed copies (train.pkl)
    python3 scripts/fit_greenhouse_table.py sample WORK --seeds 5000 5100 --name validation --no-perturb      fresh seeds to validate on
    python3 scripts/fit_greenhouse_table.py designed WORK --count 6000               add airs drawn from families of worlds (train.pkl grows)
    python3 scripts/fit_greenhouse_table.py envelope WORK --name envelope --count 800   the airs of hydrogen envelopes and giants, as the generator makes them (GEN.1717)
    python3 scripts/fit_greenhouse_table.py hot WORK --name hot --count 800             the airs of hot rocky planets, to hold at the starting file's answer (GEN.1717)
    python3 scripts/fit_greenhouse_table.py hazy WORK --name hazy --seeds 0 2400         the airs of hazy bodies and each one at a ladder of haze shares and levels (GEN.1780)
    python3 scripts/fit_greenhouse_table.py cold WORK --name cold --count 800         the cold dense airs of the far edge of a system (GEN.1780)
    python3 scripts/fit_greenhouse_table.py cold WORK --name coldcia --cia --count 1500   cold dense nitrogen airs of light worlds with a few percent of infrared gases (GEN.1796)
    python3 scripts/fit_greenhouse_table.py cold WORK --name coldgen --gen --count 2000   cold dense nitrogen airs with the minor gases the generator's own airs carry (GEN.1796)
    python3 scripts/fit_greenhouse_table.py slope WORK --name slope --count 400          carbon dioxide airs with minor infrared gases, each with twins that double the gases, so the fit holds the slope (GEN.1854)
    python3 scripts/fit_greenhouse_table.py traces WORK --name traces --count 3000     temperate, cold and carbon dioxide airs with one to three minor gases from 1e-9 to 3e-3 of the air (GEN.1621)
    python3 scripts/fit_greenhouse_table.py earthtraces WORK --name earthtraces --count 800   Earth-like airs with methane, nitrous oxide, ozone and the like at their small shares (GEN.1621)
    python3 scripts/fit_greenhouse_table.py census WORK --name census --census A.jsonl.gz --count 2500   the census airs with their minor gases, and each base with one of them (GEN.1621)
    python3 scripts/fit_greenhouse_table.py nullgas WORK --name nullgas --census A.jsonl.gz ...   the census airs that hold a gas with no ir flag, to hold at the starting file's answer (GEN.1629)
    python3 scripts/fit_greenhouse_table.py solve WORK --name bulk --cold-dense         only the clear airs of 0.5 MPa and more under 170 K, which a held set had at a wrong answer (GEN.1796)
    python3 scripts/fit_greenhouse_table.py fit WORK --start --distill --boost coldgen=4   count the errors of a set more where the network underfits (GEN.1796)
    python3 scripts/fit_greenhouse_table.py solve WORK --name train --workers 4      the model's surface temperature of each air (train.jsonl)
    python3 scripts/fit_greenhouse_table.py solve WORK --name validation --workers 4
    python3 scripts/fit_greenhouse_table.py wet WORK --count 6000                     add temperate wet airs (GEN.1304; train.pkl grows)
    python3 scripts/fit_greenhouse_table.py solve WORK --name train --cool-below 340  only the airs the repository's table puts under 340 K (the cheap ones)
    python3 scripts/fit_greenhouse_table.py fit WORK --hidden 128 128 64             fit the network, measure it on the validation airs, write the file
    python3 scripts/fit_greenhouse_table.py fit WORK --start --distill               fit again from the file in the repository (GEN.1304, below)
    python3 scripts/fit_greenhouse_table.py validate WORK --name validation2         measure the file in the repository on another set of solved airs

`sample` runs the generator for each seed and records the air of every greenhouse call of the surface-air fixed point (the states the table will be
asked about). Each distinct air also gets one perturbed copy: the pressure scaled by up to a factor of e, every gas multiplied at random by a
factor of up to about 1.5, the gravity by up to 1.35, the absorbed flux by up to 2.2, and in one in five a share of the sunlight taken
aloft at a pressure between 3e-6 and a tenth of the surface's (a haze, GEN.851), its share log-uniform from 0.003 to 0.9. Airs above `PRESSURE_MAX_PA` are left out (the model
does not converge there) and so are the airs the model did not converge on.

`designed` adds airs the generator seldom makes but the table must be right for, drawn from four families whose ranges are those of the worlds the
checks use: a temperate nitrogen-oxygen air, a carbon dioxide air from Mars's to Venus's pressure, a cold nitrogen-methane air with a haze, and a hydrogen-helium
air. Their gases, pressures, gravities and fluxes are drawn log-uniformly over the range of each family (not tuned to any one world).

The shipped file took two rounds (DAgger-style): a first table from the airs above, then `sample` again with that table in the repository, so the airs are
those its own fixed point visits, added to the training set, and a fresh validation set (`validation2`) taken under the fitted table. The loss weights are
`NOISE_FLOOR` and `RELATIVE_ERROR` (0.003 and 0.025); model answers colder than `UNPHYSICAL_BELOW` of the effective temperature are left out.

**Fitting again from the file (GEN.1304).** The work folder of a round is not kept (tens of thousands of airs, hours of model), so a refit that corrects one region does not
start over. `wet` draws temperate nitrogen-oxygen airs with a free amount of vapor (the airs of the fixed point of an Earth-like world over the fluxes where it holds
its ocean), `solve --cool-below` runs the model on the airs the file in the repository puts under that temperature (the cheap ones, about half a second each), and
`fit --start --distill` begins from the file's weights and its standardisation, takes the model's answer for every air solved, and for every hot air not solved takes the
file's own answer, so the fit moves where the model was asked and holds still where it was not.

`solve` needs the k-tables and the collision-induced files (`python3 -m planetgen.cli.datasets fetch ir_ktables ir_cia`); it is the long step
(about 3 seconds an air on average, tens of thousands of airs). `fit` needs nothing else: numpy and scipy.
"""

import argparse
import contextlib
import gzip
import json
import math
import multiprocessing
import os
import pickle
import random
import sys
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))

OUT = os.path.join(ROOT, "src", "planetgen", "physics", "data", "greenhouse_table.json")
PERTURB_SEED = 20261029
DISTINCT_LN_STEP = 0.1
"""float: Two airs closer than this in ln pressure, flux and gravity and in the log of each gas's share (half a unit) are one air."""
MIN_FRACTION = 1.0e-6
"""float: A gas under this mole fraction does not tell two airs apart."""
SIGNIFICANT_DIGITS = 8
NOISE_FLOOR = 0.003
"""float: The error in `ln(T_s / T_e)` the fit does not mind (about a kelvin at 250 K; the model's own tropopause steps are of this size)."""
UNPHYSICAL_BELOW = 0.98
"""float: Model answers colder than this share of the effective temperature are faults of the model on a dense hot air and are left out of the fit."""
RELATIVE_ERROR = 0.025
"""float: The share of its warming an air's `ln(T_s / T_e)` may be off by before the fit minds."""


def collect(args):
    """The greenhouse calls of the generator for the seeds `args = (first, last)`: (partials, gravity, flux, aloft share, aloft pressure)."""
    first, last = args
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.system import StarSystem
    from planetgen.physics import atmosphere_state
    from tests.fuzz_support import deterministic_entropy

    calls = []
    original = atmosphere_state.greenhouse_warming

    def record(partials, gravity, flux, aloft_share=0.0, aloft_pressure_pa=None):
        calls.append((dict(partials), gravity, flux, aloft_share, aloft_pressure_pa))
        return original(partials, gravity, flux, aloft_share, aloft_pressure_pa)

    atmosphere_state.greenhouse_warming = record
    try:
        for seed in range(first, last):
            with deterministic_entropy(seed):
                StarSystem(system_config=SystemConfig())
    finally:
        atmosphere_state.greenhouse_warming = original
    return calls


def distinct(calls):
    seen = {}
    for partials, gravity, flux, share, aloft in calls:
        total = sum(partials.values())
        key = (round(math.log(total) / DISTINCT_LN_STEP), round(math.log(flux) / DISTINCT_LN_STEP), round(math.log(gravity) / DISTINCT_LN_STEP),
               tuple(sorted((formula, round(math.log(p / total + 1e-9) / 0.5)) for formula, p in partials.items() if p / total > MIN_FRACTION)),
               round(share * 10.0), round(math.log(aloft / total) / DISTINCT_LN_STEP) if share > 0.0 else 0)
        seen.setdefault(key, (partials, gravity, flux, share, aloft))
    return list(seen.values())


def perturbed(air, rng):
    partials, gravity, flux, share0, aloft0 = air
    total = sum(partials.values())
    scaled = {formula: p * math.exp(rng.gauss(0.0, 0.4)) if rng.random() < 0.5 else p for formula, p in partials.items()}
    norm = sum(scaled.values())
    scale = math.exp(rng.uniform(-1.0, 1.0))
    scaled = {formula: p / norm * total * scale for formula, p in scaled.items()}
    if share0 > 0.0:
        share = min(0.95, share0 * math.exp(rng.gauss(0.0, 0.3)))
        aloft = aloft0 / total * sum(scaled.values()) * math.exp(rng.gauss(0.0, 0.5))
    else:
        share = math.exp(rng.uniform(math.log(0.003), math.log(0.9))) if rng.random() < 0.2 else 0.0
        aloft = sum(scaled.values()) * 10.0 ** rng.uniform(-5.5, -1.0)
    return (scaled, gravity * math.exp(rng.uniform(-0.3, 0.3)), flux * math.exp(rng.uniform(-0.8, 0.8)), share, aloft if share > 0.0 else None)


def sample(args):
    from planetgen.physics import greenhouse_table

    first, last = args.seeds
    step = 10
    ranges = [(a, min(a + step, last)) for a in range(first, last, step)]
    calls = []
    with multiprocessing.Pool(args.workers) as pool:
        for chunk in pool.imap(collect, ranges):
            calls.extend(chunk)
            print(f"{len(calls)} greenhouse calls", flush=True)
    airs = [air for air in distinct(calls) if sum(air[0].values()) <= greenhouse_table.PRESSURE_MAX_PA]
    rng = random.Random(PERTURB_SEED)
    out = list(airs)
    if not args.no_perturb:
        out.extend(perturbed(air, rng) for air in airs)
    path = os.path.join(args.work, args.name + ".pkl")
    with open(path, "wb") as handle:
        pickle.dump(out, handle)
    print(f"{len(calls)} calls, {len(airs)} distinct airs, {len(out)} samples written to {path}")


FAMILIES = (
    # name, base gases (share ranges), pressure Pa, flux W/m2, haze chance
    ("terrestrial", {"N2": (0.5, 0.95), "O2": (0.0, 0.3), "Ar": (0.0, 0.02), "CO2": (1.0e-5, 0.1), "H2O": (1.0e-5, 0.05), "CH4": (0.0, 2.0e-3)},
     (5.0e3, 1.0e7), (20.0, 1500.0), 0.0),
    ("carbon-dioxide", {"CO2": (0.6, 1.0), "N2": (0.0, 0.1), "Ar": (0.0, 0.02), "H2O": (1.0e-5, 0.03), "SO2": (0.0, 1.0e-3), "CO": (0.0, 1.0e-3)},
     (300.0, 1.0e8), (20.0, 3000.0), 0.0),
    ("cold-methane", {"N2": (0.8, 1.0), "CH4": (0.0, 0.15), "H2": (0.0, 0.03), "Ar": (0.0, 0.01), "C2H6": (0.0, 1.0e-3)},
     (3.0e4, 1.0e7), (0.3, 60.0), 0.5),
    ("hydrogen", {"H2": (0.6, 1.0), "He": (0.0, 0.3), "CH4": (0.0, 0.01), "H2O": (0.0, 0.01), "NH3": (0.0, 0.01), "H2S": (0.0, 1.0e-3), "CO": (0.0, 1.0e-3)},
     (1.0e4, 1.0e8), (1.0, 3000.0), 0.0),
    ("cold-ammonia", {"N2": (0.4, 0.95), "H2": (0.0, 0.3), "NH3": (0.0, 0.05), "CH4": (0.0, 0.05), "H2O": (0.0, 0.01), "HCN": (0.0, 1.0e-3)},
     (3.0e4, 1.0e7), (0.3, 80.0), 0.3),
    ("volcanic", {"CO2": (0.3, 0.95), "N2": (0.0, 0.5), "SO2": (0.0, 0.1), "H2S": (0.0, 0.05), "H2O": (1.0e-5, 0.05), "CO": (0.0, 0.01), "Ar": (0.0, 0.02)},
     (5.0e3, 1.0e7), (20.0, 3000.0), 0.1),
    ("reducing", {"N2": (0.3, 0.9), "CO": (0.0, 0.2), "CO2": (0.0, 0.3), "CH4": (0.0, 0.1), "H2": (0.0, 0.2), "HCN": (0.0, 0.01), "NH3": (0.0, 0.02), "H2O": (0.0, 0.03)},
     (1.0e4, 1.0e7), (5.0, 1500.0), 0.2),
)
"""tuple: The families of `designed_airs`: each gas's range of mole share (drawn uniformly, or log-uniformly from 1e-5 up when the range starts at 0 or spans
decades), the surface pressure range, the absorbed flux range and the chance of a haze taking sunlight aloft."""


def designed_airs(count, rng, families=None):
    families = FAMILIES if families is None else families
    airs = []
    for number in range(count):
        name, shares, pressures, fluxes, haze, *rest = families[number % len(families)]
        gravities = rest[0] if rest else (2.0, 25.0)
        drawn = {}
        for formula, (low, high) in shares.items():
            if high / max(low, 1.0e-12) > 100.0:
                drawn[formula] = math.exp(rng.uniform(math.log(max(low, 1.0e-6)), math.log(high))) if rng.random() < 0.85 else 0.0
            else:
                drawn[formula] = rng.uniform(low, high)
        total = sum(drawn.values())
        pressure = math.exp(rng.uniform(math.log(pressures[0]), math.log(pressures[1])))
        partials = {formula: share / total * pressure for formula, share in drawn.items() if share > 0.0}
        gravity = math.exp(rng.uniform(math.log(gravities[0]), math.log(gravities[1])))
        flux = math.exp(rng.uniform(math.log(fluxes[0]), math.log(fluxes[1])))
        share = math.exp(rng.uniform(math.log(0.003), math.log(0.9))) if rng.random() < haze else 0.0
        aloft = pressure * 10.0 ** rng.uniform(-5.5, -1.0)
        airs.append((partials, gravity, flux, share, aloft if share > 0.0 else None))
    return airs


COLD_FAMILIES = (
    ("cold-dense-nitrogen", {"N2": (0.1, 0.99), "CO2": (1.0e-3, 0.9), "Ar": (0.0, 0.02), "CH4": (0.0, 0.02), "H2O": (1.0e-6, 1.0e-3)}, (3.0e5, 3.0e7), (0.05, 30.0), 0.1),
    ("cold-dense-carbon-dioxide", {"CO2": (0.5, 1.0), "N2": (0.0, 0.3), "Ar": (0.0, 0.02), "H2O": (1.0e-6, 1.0e-3), "CH4": (0.0, 0.01)}, (1.0e5, 3.0e7), (0.05, 30.0), 0.1),
)
COLD_CIA_FAMILIES = (
    ("cold-dense-nitrogen-with-ir-gases", {"N2": (0.9, 0.999), "CO2": (0.0, 0.05), "H2S": (0.0, 0.02), "HCl": (0.0, 0.01), "SO2": (0.0, 0.01), "CH4": (0.0, 0.02), "Ar": (0.0, 0.02), "H2O": (0.0, 1.0e-4)}, (1.0e5, 1.0e7), (0.3, 30.0), 0.0, (0.4, 25.0)),
    ("cold-dense-nitrogen-light-world", {"N2": (0.6, 0.99), "CO2": (1.0e-3, 0.35), "Ar": (0.0, 0.02), "CH4": (0.0, 0.02)}, (1.0e5, 1.0e7), (0.3, 30.0), 0.0, (0.4, 8.0)),
)
"""tuple: GEN.1796: the families of `cold --cia`, the cold dense nitrogen airs of a small or light world (0.4 to 25 m/s2, where every other family starts at 2) with a few percent of infrared-active gases (CO2, H2S, HCl, SO2, CH4) on the nitrogen collision-induced absorption, at an effective temperature of 50 to 150 K. A family's sixth item is its gravity range in m/s2; the others take 2 to 25."""
COLD_GEN_FAMILIES = (
    ("cold-dense-nitrogen-generator-like", {"N2": (0.85, 0.995), "CO2": (0.0, 0.15), "H2": (0.0, 0.01), "NH3": (0.0, 0.005), "CH4": (0.0, 0.01), "HF": (0.0, 0.002),
                                            "HCl": (0.0, 0.005), "SO2": (0.0, 0.003), "OCS": (0.0, 0.001), "Ar": (0.0, 0.01), "H2O": (0.0, 2.0e-3)}, (1.0e6, 8.0e6), (0.3, 30.0), 0.0, (3.0, 16.0)),
    ("cold-nitrogen-carbon-dioxide-generator-like", {"N2": (0.5, 0.99), "CO2": (0.01, 0.5), "H2": (0.0, 0.01), "SO2": (0.0, 0.003), "H2S": (0.0, 0.003), "H2O": (0.0, 2.0e-3),
                                                     "Ar": (0.0, 0.01), "CH4": (0.0, 0.01)}, (3.0e5, 3.0e6), (0.3, 30.0), 0.0, (3.0, 16.0)),
)
"""tuple: GEN.1796: the families of `cold --gen`, cold dense nitrogen airs with the minor gases the generator's own airs of that kind carry (the held-out airs of the generator's seeds, 2.7 and 5.1 MPa of nitrogen at an effective temperature of 69 and 131 K, which the hand-made families left 60 to 70 K off): more gases at a few parts in a thousand, water vapor from nothing to 2e-3."""
THICK_MILD_FAMILIES = (
    ("thick-nitrogen-carbon-dioxide-mild", {"N2": (0.7, 0.99), "CO2": (0.005, 0.2), "Ar": (0.0, 0.01), "H2O": (1.0e-4, 2.0e-2)}, (5.0e5, 3.0e7), (100.0, 320.0), 0.1, (5.0, 20.0)),
    ("thick-carbon-dioxide-mild", {"CO2": (0.5, 0.99), "N2": (0.005, 0.4), "Ar": (0.0, 0.01), "H2O": (1.0e-4, 2.0e-2)}, (5.0e5, 3.0e7), (100.0, 320.0), 0.1, (5.0, 20.0)),
)
"""tuple: GEN.2033: the families of `cold --thick`, nitrogen and carbon dioxide airs of 0.5 to 30 MPa under the light of a wet temperate world (100 to 320 W/m2 absorbed): the 10 bar and denser airs the table read up to 131 K warmer than the model
(`reports/gen2033-audit-2026-12-25`: 2.9 MPa of nitrogen with 3 percent carbon dioxide gave 551 K against the model's 420 K)."""
ARGON_FAMILIES = (
    ("argon-nitrogen-temperate", {"N2": (0.1, 0.9), "Ar": (0.05, 0.8), "CO2": (1.0e-4, 1.0e-2), "H2O": (1.0e-4, 1.0e-2)}, (5.0e4, 5.0e5), (100.0, 320.0), 0.1, (5.0, 15.0)),
)
"""tuple: GEN.2033: the families of `cold --argon`, argon-rich nitrogen airs of 0.05 to 0.5 MPa under temperate light: the table has no argon input of its own and read argon seas 11 to 13 K colder than the model at 30 to 60 percent argon."""
COLD_MORE_FAMILIES = (
    ("cold-hydrogen-sulfide-rich", {"H2S": (0.05, 0.9), "N2": (0.05, 0.9), "SO2": (0.0, 0.1), "CO2": (0.0, 0.05), "H2": (0.0, 0.01), "H2O": (0.0, 2.0e-3), "Ar": (0.0, 0.01)},
     (1.0e5, 1.5e6), (1.0, 90.0), 0.0, (3.0, 16.0)),
    ("cold-dense-nitrogen-carbon-monoxide", {"N2": (0.8, 0.99), "CO": (0.0, 0.03), "CO2": (0.0, 0.01), "H2": (0.0, 0.01), "CH4": (0.0, 0.005), "Ar": (0.0, 0.01), "H2O": (0.0, 1.0e-3)},
     (1.0e6, 8.0e6), (0.3, 30.0), 0.0, (3.0, 16.0)),
)
"""tuple: GEN.1796: the families of `cold --more`, the two kinds of cold airs the generator's own validation airs showed the table 50 to 60 K cold on after `COLD_GEN_FAMILIES`: an air that is mostly hydrogen sulfide
with sulfur dioxide and nitrogen (0.1 to 1.5 MPa), and dense nitrogen with up to 3 percent carbon monoxide."""
EARTH_TRACE_GASES = ("HCN", "O3", "NH3", "SO2", "H2S", "N2O", "CO", "C2H6", "HCl", "OCS", "He", "H2", "CH4", "NO2")
EARTH_FAMILIES = tuple(
    (f"earth-like-with-{gas}", {"N2": (0.7, 0.8), "O2": (0.0, 0.3), "Ar": (0.0, 0.015), "CO2": (1.0e-6, 0.1), "H2O": (1.0e-4, 0.04), gas: (1.0e-7, 2.0e-2)}, (2.0e4, 5.0e5), (80.0, 450.0), 0.0, (3.0, 20.0))
    for gas in EARTH_TRACE_GASES) + (
    ("earth-like-carbon-dioxide-ladder", {"N2": (0.7, 0.8), "O2": (0.0, 0.3), "Ar": (0.0, 0.015), "CO2": (1.0e-7, 0.2), "H2O": (1.0e-4, 0.04)}, (2.0e4, 5.0e5), (80.0, 450.0), 0.0, (3.0, 20.0)),)
"""tuple: GEN.1796: the families of `cold --earth`, temperate nitrogen and oxygen airs (80 to 450 W/m2 absorbed, 0.02 to 0.5 MPa) with carbon dioxide from nothing (a seventh of the draws) to a fifth and one infrared gas at 1e-7 to 2e-2 of the air: the small steps between absent and present that a refit on cold and hot airs left flat or the wrong way (Earth's 41 Pa of carbon dioxide gave 0.4 K, 10 Pa of hydrogen cyanide cooled it 13 K)."""


DENSE_HOT_FAMILIES = (
    ("dense-hot-carbon-dioxide", {"CO2": (0.85, 0.999), "N2": (0.0, 0.1), "CO": (0.0, 0.01), "SO2": (0.0, 0.003), "H2O": (0.0, 0.01), "Ar": (0.0, 0.01), "O2": (0.0, 0.001)},
     (3.0e5, 6.0e7), (150.0, 3000.0), 0.0, (3.0, 25.0)),
    ("dense-hot-carbon-dioxide-ladder", {"CO2": (0.97, 1.0), "N2": (0.0, 0.02), "CO": (1.0e-6, 3.0e-2), "H2O": (1.0e-6, 3.0e-2), "CH4": (1.0e-6, 1.0e-2), "SO2": (1.0e-6, 1.0e-2)},
     (3.0e5, 6.0e7), (150.0, 3000.0), 0.0, (3.0, 25.0)),
)
"""tuple: GEN.1796 round 13: the families of `cold --dense`, the very dense hot carbon dioxide airs (3 to 600 bar, 150 to 3000 W/m2 absorbed, a class N world) with a few percent of carbon monoxide, vapor,
methane or sulfur dioxide, where the table stood 200 K above the solver on a 270 bar air and fell under twice the infrared-active gases (`test_doubling_the_infrared_active_gases_never_cools_the_ground`)."""
HALOGEN_FAMILIES = (
    ("cold-halogen-nitrogen", {"N2": (0.3, 0.95), "HCl": (0.01, 0.45), "HF": (0.0, 0.02), "CO2": (0.0, 0.05), "Ar": (0.0, 0.01), "NH3": (0.0, 1.0e-3), "H2O": (0.0, 1.0e-3)},
     (3.0e4, 6.0e5), (0.5, 60.0), 0.0, (3.0, 16.0)),
    ("cold-halogen-carbon-dioxide", {"CO2": (0.3, 0.95), "HCl": (0.005, 0.3), "N2": (0.0, 0.3), "SO2": (0.0, 0.003), "Ar": (0.0, 0.01)},
     (3.0e4, 6.0e5), (0.5, 60.0), 0.0, (3.0, 16.0)),
)
"""tuple: GEN.1796 round 13: the families of `cold --halogen`, cold airs (0.03 to 0.6 MPa, 0.5 to 60 W/m2 absorbed) in which hydrogen chloride is a tenth to a half of the air, where the table put a 22 kPa
hydrogen chloride and nitrogen air 9 K above the solver and cooled it under twice the infrared-active gases."""
HOT_CO_FAMILIES = (
    ("hot-carbon-monoxide-carbon-dioxide", {"CO2": (0.1, 0.9), "CO": (0.05, 0.8), "N2": (0.0, 0.2), "H2O": (0.0, 0.05), "SO2": (0.0, 0.01), "OCS": (0.0, 0.01), "Ar": (0.0, 0.005)},
     (3.0e5, 5.0e7), (300.0, 6000.0), 0.0, (3.0, 15.0)),
    ("hot-carbon-monoxide-steam", {"CO2": (0.05, 0.6), "CO": (0.05, 0.5), "H2O": (0.05, 0.5), "N2": (0.0, 0.1), "H2": (0.0, 0.002), "SO2": (0.0, 0.01), "Ar": (0.0, 0.005)},
     (3.0e5, 5.0e7), (300.0, 6000.0), 0.0, (3.0, 15.0)),
)
"""tuple: TEST.867: the families of `cold --hotco`, the hot dense airs of carbon dioxide and carbon monoxide (3 to 500 bar, 300 to 6000 W/m2 absorbed, 5 to 80 percent carbon monoxide, and with 5 to 50 percent steam in the second family) that the validation set `coxv` holds
(a 7.6 MPa air at 2,550 W/m2 the table read 48 percent hot after the first fit of TEST.867 and 16 before), where the dense hot families of `cold --dense` have under 2 percent of carbon monoxide."""


BAND_FAMILIES = (
    ("band-dense-carbon-dioxide-weak-sun", {"CO2": (0.85, 0.995), "N2": (0.002, 0.1), "H2": (1.0e-4, 0.06), "CO": (0.0, 5.0e-3), "H2O": (1.0e-4, 0.02), "Ar": (0.0, 1.0e-3)},
     (1.0e6, 2.0e7), (10.0, 150.0), 0.0, (6.0, 16.0)),
    ("band-steam-nitrogen", {"H2O": (0.5, 0.99), "N2": (0.005, 0.4), "CO2": (0.0, 0.1), "H2": (0.0, 1.0e-3)},
     (1.0e6, 2.0e7), (40.0, 500.0), 0.0, (6.0, 16.0)),
    ("band-sulfur-dioxide-nitrogen", {"SO2": (0.2, 0.7), "N2": (0.1, 0.5), "H2O": (0.02, 0.3), "H2S": (0.0, 0.2), "CO2": (0.0, 0.1)},
     (3.0e5, 5.0e6), (20.0, 200.0), 0.0, (5.0, 14.0)),
    ("band-steam-carbon-dioxide-nitrogen", {"H2O": (0.2, 0.6), "CO2": (0.1, 0.5), "N2": (0.05, 0.4), "CO": (0.0, 1.0e-2), "H2": (0.0, 3.0e-3), "HF": (0.0, 3.0e-4), "HCl": (0.0, 3.0e-4)},
     (1.0e5, 2.0e6), (200.0, 800.0), 0.0, (6.0, 16.0)),
)
"""tuple: TEST.867: the families of `cold --band`, airs the model puts at 300 to 500 K that the generator makes and the first refit read 14 to 26 percent hot (dense carbon dioxide with a few percent of nitrogen and hydrogen under a weak sun, steam and nitrogen, sulfur dioxide and nitrogen, steam with carbon dioxide and nitrogen):
the validation airs of that band (396 without hydrogen envelopes) are read 3.8 percent off by the median where the table of main read 2.8."""


SILICATE_VAPOR_FAMILIES = (
    ("silicate-vapor-silicon-monoxide", {"SiO": (0.7, 0.97), "SiO2": (0.002, 0.08), "MgO": (0.001, 0.05), "Mg": (0.001, 0.05), "O": (0.0005, 0.03), "Fe": (0.0005, 0.02), "O2": (0.0002, 0.01),
                                        "FeO": (0.0001, 0.005), "Si": (0.0001, 0.01), "AlO": (0.0, 0.002), "Ca": (0.0, 0.002), "Al": (0.0, 0.002), "CaO": (0.0, 0.002), "Na": (0.0, 5.0e-4), "K": (0.0, 2.0e-4),
                                        "TiO2": (0.0, 1.0e-3)},
     (1.0e4, 9.0e7), (2.0e3, 3.4e5), 0.0, (0.4, 25.0)),
    ("silicate-vapor-oxidized", {"SiO": (0.3, 0.7), "SiO2": (0.05, 0.4), "O2": (0.01, 0.2), "O": (0.01, 0.1), "MgO": (0.005, 0.1), "Mg": (0.001, 0.05), "Fe": (0.001, 0.03), "FeO": (0.0005, 0.02),
                                 "Na": (0.0, 1.0e-3), "K": (0.0, 5.0e-4), "AlO": (0.0, 0.003), "CaO": (0.0, 0.003)},
     (1.0e4, 9.0e7), (2.0e3, 3.4e5), 0.0, (0.4, 25.0)),
)
"""tuple: GEN.2048: the families of `cold --silicate`, the rock-vapor airs of a lava world (silicon monoxide with a few percent of the silicate's other vapors, 0.1 to 900 bar under 2,000 to 340,000 W/m2 absorbed, the top of the table's effective temperatures), which no
training set held: a 0.098 Earth-mass body at 0.052 au with 44 bar of silicon monoxide the table read at 25,825 K, 7.3 times its effective temperature, where the table of main reads 1.95 times and the ionization ceiling of the air is 17,953 K."""


STEAM_HOT_FAMILIES = (
    ("hot-steam", {"H2O": (0.9, 1.0), "N2": (0.0, 0.02), "CO2": (0.0, 0.05), "H2": (0.0, 5.0e-3), "CO": (0.0, 5.0e-3), "H": (0.0, 1.0e-3), "SO2": (0.0, 0.02), "H2S": (0.0, 0.01)},
     (3.0e5, 1.0e8), (200.0, 3000.0), 0.0, (2.0, 12.0)),
)
"""tuple: TEST.867: the families of `cold --steam`, steam airs of 3 to 1,000 bar under 200 to 3,000 W/m2 absorbed: the generator's own airs of small hot worlds (0.054 Earth masses, 5.4 au, 1,057 W/m2, 1,000 bar of steam) that the refitted table read at 10,000 to 18,000 K where
the model gives 900 to 1,200 K and the table of main 2,245 K, the ionization ceiling of the oddity test."""


HOT_CO_RADICAL_FAMILIES = (
    ("hot-carbon-monoxide-steam-radicals", {"CO2": (0.05, 0.6), "CO": (0.05, 0.5), "H2O": (0.05, 0.5), "N2": (0.0, 0.1), "H2": (0.0, 0.002), "Ar": (0.0, 0.005), "H": (0.0, 1.0e-4), "OH": (0.0, 1.0e-4), "O": (0.0, 1.0e-5),
                                         "O2": (0.0, 1.0e-4), "NO": (0.0, 1.0e-4), "HF": (0.0, 1.0e-4), "HCl": (0.0, 1.0e-4), "Cl": (0.0, 1.0e-5)},
     (3.0e5, 5.0e7), (300.0, 6000.0), 0.0, (3.0, 15.0)),
)
"""tuple: TEST.867: the families of `cold --hotcor`, the hot steam, carbon dioxide and carbon monoxide airs with the dissociation products the generator's hot airs carry (hydrogen and hydroxyl radicals, oxygen, nitric oxide, hydrogen fluoride and
chloride, 0 to 100 parts in a million each): the first fit of TEST.867 read a 7.6 MPa air of this kind (2,550 W/m2, 36 percent carbon monoxide) 63 percent hot, 1,100 K more than the same air without its traces, because the traces had no model answer
to hold their weight."""


COLD_CO_FAMILIES = (
    ("cold-carbon-monoxide-nitrogen", {"CO": (0.05, 0.9), "N2": (0.1, 0.9), "Ar": (0.0, 0.01), "HCl": (0.0, 0.003), "CH4": (0.0, 0.005), "H2": (0.0, 0.002), "CO2": (0.0, 0.005), "N2O": (0.0, 1.0e-5),
                                      "NH3": (0.0, 1.0e-5), "HF": (0.0, 1.0e-7)}, (3.0e4, 1.0e6), (3.0, 40.0), 0.0, (0.5, 4.0)),
    ("cold-nitrogen-with-infrared-gases-doubling", {"N2": (0.5, 0.99), "CO": (0.0, 0.2), "CO2": (0.0, 0.2), "CH4": (0.0, 0.02), "HCl": (0.0, 0.003), "H2": (0.0, 0.005), "NH3": (0.0, 0.005), "Ar": (0.0, 0.01)},
     (3.0e4, 1.0e6), (3.0, 60.0), 0.0, (0.5, 6.0)),
    ("cold-carbon-monoxide-methane-hydrogen", {"CO": (0.1, 0.9), "CH4": (0.02, 0.4), "H2": (0.01, 0.3), "N2": (0.05, 0.5), "HCl": (0.0, 0.003), "C2H6": (0.0, 0.003)}, (3.0e5, 1.0e6), (0.3, 5.0), 0.0, (0.5, 8.0)),
)
"""tuple: GEN.1796: the families of `cold --co`, the cold light airs of the far edge (0.5 to 6 m/s2, 3 to 60 W/m2 absorbed, 0.03 to 1 MPa) of carbon monoxide and nitrogen with a few of the infrared gases, where the table cooled the ground 3.5 K for twice the infrared gases (a class E air at 138 K) that the model warms 1.2 K (`test_radiation_sweep`'s doubling rule)."""
COLD_DEEP_FAMILIES = (
    ("cold-deep-nitrogen", {"N2": (0.6, 0.95), "CO2": (0.03, 0.35), "Ar": (0.0, 0.02), "CH4": (0.0, 0.01)}, (1.5e6, 2.0e7), (0.3, 6.0), 0.0),
    ("cold-deep-carbon-dioxide", {"CO2": (0.85, 1.0), "H2": (0.0, 0.05), "N2": (0.0, 0.1)}, (1.0e6, 2.0e7), (0.3, 6.0), 0.0),
)
"""tuple: GEN.1780: the narrower families of `cold --deep`: the deep cold nitrogen and carbon dioxide airs (15 to 200 bar, 0.3 to 6 W/m2 absorbed) of the fixed point of a world far out, where the first cold set left the table 70 K off."""

"""tuple: GEN.1780: the families of `cold` (same form as `FAMILIES`): the cold dense nitrogen and carbon dioxide airs of a world at the far edge of the system (an effective temperature of 30 to 140 K, 1 to 300 bar), where a validation on the generator's airs found the first table 75 to 90 K off."""


def wet_airs(count, rng):
    """GEN.1304: temperate nitrogen-oxygen airs with their vapor free, from a thin cold one to a warm saturated one, over the fluxes between a snowball and the water runaway.
    The ranges are those of the fixed point of an Earth-like world (the vapor stands at 0.77 of saturation at the temperature it makes, 270 to 340 K: 600 Pa to 2e4 Pa),
    drawn log-uniformly and not tuned to any one world. A third of the airs are drawn near one bar and the Earth's gravity with 100 to 3000 ppm of carbon dioxide (the airs
    the checks use), and a third of all hold no oxygen or no argon (the checks' airs are nitrogen, carbon dioxide and vapor)."""
    airs = []
    for _ in range(count):
        near_one_bar = rng.random() < 1.0 / 3.0
        if near_one_bar:
            pressure = math.exp(rng.uniform(math.log(0.8e5), math.log(1.25e5)))
            gravity = rng.uniform(9.0, 10.5)
            flux = rng.uniform(200.0, 320.0)
            carbon_dioxide = math.exp(rng.uniform(math.log(1.0e-4), math.log(3.0e-3)))
        else:
            pressure = math.exp(rng.uniform(math.log(2.0e4), math.log(4.0e5)))
            gravity = math.exp(rng.uniform(math.log(4.0), math.log(16.0)))
            flux = math.exp(rng.uniform(math.log(150.0), math.log(400.0)))
            carbon_dioxide = math.exp(rng.uniform(math.log(1.0e-5), math.log(2.0e-2)))
        vapor = min(math.exp(rng.uniform(math.log(100.0), math.log(3.0e4))), 0.2 * pressure)
        oxygen = rng.uniform(0.0, 0.3) if rng.random() < 0.6 else 0.0
        argon = rng.uniform(0.0, 0.02) if rng.random() < 0.6 else 0.0
        methane = math.exp(rng.uniform(math.log(1.0e-7), math.log(1.0e-3))) if rng.random() < 0.2 else 0.0
        dry = pressure - vapor
        partials = {"O2": oxygen * dry, "Ar": argon * dry, "CO2": carbon_dioxide * dry, "H2O": vapor}
        if methane:
            partials["CH4"] = methane * dry
        partials["N2"] = dry - sum(v for k, v in partials.items() if k != "H2O")
        partials = {formula: value for formula, value in partials.items() if value > 0.0}
        airs.append((partials, gravity, flux, 0.0, None))
    return airs


def twin_airs(count, rng):
    """GEN.1796 round 14: the airs of the Earth twin's fixed point (`tests/test_climate_sweep.py`), drawn densely where the climate tests read the table's slope: one bar (0.9 to 1.1) at the Earth's
    gravity, a nitrogen-oxygen air with 100 to 2,000 ppm of carbon dioxide (a third of them the Earth's own dry air, 420 ppm), vapor from a snowball's 0.3 Pa to 1e4 Pa, and an absorbed flux of 150 to 330 W/m2.
    The table stood a degree off the model there after round 13, which the response to the light (the published lower bound of 0.54 K per W/m2) and the ice catastrophe (a flux 10 percent down) read as 0.8 percent
    of the slope and a fall to the snowball."""
    airs = []
    for _ in range(count):
        pressure = rng.uniform(0.9e5, 1.1e5)
        gravity = rng.uniform(9.3, 10.3)
        flux = rng.uniform(150.0, 330.0)
        vapor = math.exp(rng.uniform(math.log(0.3), math.log(1.0e4)))
        if rng.random() < 1.0 / 3.0:
            shares = {"O2": 0.2095, "Ar": 0.0093, "CO2": 4.2e-4}
        else:
            shares = {"O2": rng.uniform(0.15, 0.30), "Ar": rng.uniform(0.0, 0.015), "CO2": math.exp(rng.uniform(math.log(1.0e-4), math.log(2.0e-3)))}
        dry = pressure - vapor
        partials = {formula: share * dry for formula, share in shares.items()}
        partials["N2"] = dry - sum(partials.values())
        partials["H2O"] = vapor
        airs.append((partials, gravity, flux, 0.0, None))
    return airs


ANCHORS = (
    # name, partial pressures Pa, gravity, flux W/m2, haze share, pressure range factor (log-uniform), flux range factor: the airs of `tests/test_greenhouse_table.py`
    ("Mars", {"CO2": 571.8, "N2": 16.2, "Ar": 9.6}, 3.71, 110.0, 0.0, 1.0e3, 3.0),
    ("Venus", {"CO2": 0.965, "N2": 0.035}, 8.87, 160.0, 0.0, 18.0, 2.0),
    ("5 bar carbon dioxide", {"CO2": 0.96, "N2": 0.04}, 9.0, 300.0, 0.0, 5.0, 2.0),
    ("Titan", {"N2": 0.985, "CH4": 0.015}, 1.35, 2.61, 0.0, 2.0, 2.0),
    ("Titan under haze", {"N2": 0.985, "CH4": 0.015}, 1.35, 2.61, 0.6, 2.0, 2.0),
    ("cold nitrogen-methane", {"N2": 0.95, "CH4": 0.05}, 3.0, 8.0, 0.0, 4.0, 3.0),
    ("hydrogen-helium", {"H2": 0.8, "He": 0.2}, 12.0, 60.0, 0.0, 30.0, 4.0),
    ("Jupiter", {"H2": 0.86, "He": 0.14, "CH4": 0.003}, 24.8, 12.4, 0.0, 100.0, 2.0),
    ("Uranus", {"H2": 0.83, "He": 0.15, "CH4": 0.02}, 8.7, 0.6, 0.0, 100.0, 2.0),
    ("Neptune", {"H2": 0.8, "He": 0.19, "CH4": 0.015}, 11.1, 0.5, 0.0, 100.0, 2.0),
)
"""tuple: The airs the tests hold the table to (not Earth's, which the wet airs cover), each with the range over which `anchor_airs` spreads its pressure
(as a factor either way of its center pressure, set by `ANCHOR_PRESSURE_PA`) and its flux."""
ANCHOR_PRESSURE_PA = {"Mars": 600.0, "Venus": 2.2e7, "5 bar carbon dioxide": 5.0e5, "Titan": 1.47e5, "Titan under haze": 1.47e5, "cold nitrogen-methane": 2.0e5,
                      "hydrogen-helium": 1.0e6, "Jupiter": 1.0e5, "Uranus": 1.0e5, "Neptune": 1.0e5}


def anchor_airs(count, rng):
    """GEN.1304: copies of the airs the tests hold the table to, spread around each (pressure and flux log-uniform over the ranges above, every share by up to about
    a fifth, gravity by a tenth). They are not solved: `fit --hold anchors` keeps the starting file's answer on them, so a refit that corrects the temperate wet airs does
    not move the airs the tests had it right on."""
    airs = []
    for number in range(count):
        name, shares, gravity, flux, haze, pressure_factor, flux_factor = ANCHORS[number % len(ANCHORS)]
        pressure = ANCHOR_PRESSURE_PA[name] * math.exp(rng.uniform(-math.log(pressure_factor), math.log(pressure_factor)) / 2.0)
        drawn = {formula: share * math.exp(rng.gauss(0.0, 0.2)) for formula, share in shares.items()}
        total = sum(drawn.values())
        partials = {formula: share / total * pressure for formula, share in drawn.items()}
        aloft = pressure * 0.02 if haze else None
        airs.append((partials, gravity * math.exp(rng.uniform(-0.1, 0.1)), flux * math.exp(rng.uniform(-math.log(flux_factor), math.log(flux_factor)) / 2.0),
                     min(0.9, haze * math.exp(rng.gauss(0.0, 0.2))), aloft))
    return airs


HAZE_LADDER = (0.0, 0.05, 0.15, 0.3, 0.5, 0.7, 0.9)
"""tuple: The shares of the sunlight taken aloft that `hazy` puts every hazy air at, from none to the cap of `aerosols.HAZE_SHARE_CAP`: the ladder teaches the table that the ground does not warm as the share rises (GEN.1780)."""
HAZE_LEVEL_FACTORS = (0.1, 10.0)
"""tuple: The factors of the level (pressure) the haze takes the light at, tried at two shares of the ladder, so the table learns the level too."""
HAZE_LEVEL_SHARES = (0.3, 0.7)


def collect_hazy(args):
    """The greenhouse calls of the single-planet generator of `tests/test_haze_in_the_air.py` (`_generate`, reused) for the seeds `args = (first, last)`, the hazy bodies' only."""
    first, last = args
    from planetgen.physics import atmosphere_state
    from tests.test_haze_in_the_air import _generate

    calls = []
    original = atmosphere_state.greenhouse_warming

    def record(partials, gravity, flux, aloft_share=0.0, aloft_pressure_pa=None):
        calls.append((dict(partials), gravity, flux, aloft_share, aloft_pressure_pa))
        return original(partials, gravity, flux, aloft_share, aloft_pressure_pa)

    atmosphere_state.greenhouse_warming = record
    try:
        for seed in range(first, last):
            try:
                _generate(seed)
            except Exception:      # a body the generator itself would not make is no loss to the set
                continue
    finally:
        atmosphere_state.greenhouse_warming = original
    return [call for call in calls if call[3] > 0.0]


def haze_ladder(air):
    """One air at every share of `HAZE_LADDER` (no haze, then each share at the air's own level) and at the two levels of `HAZE_LEVEL_FACTORS` for two shares."""
    partials, gravity, flux, share, aloft = air
    total = sum(partials.values())
    out = [(partials, gravity, flux, 0.0, None)]
    out.extend((partials, gravity, flux, rung, aloft) for rung in HAZE_LADDER if rung > 0.0)
    out.extend((partials, gravity, flux, rung, min(aloft * factor, 0.5 * total)) for rung in HAZE_LEVEL_SHARES for factor in HAZE_LEVEL_FACTORS)
    return out


def hazy(args):
    """GEN.1780: the airs of hazy bodies (the fixed point's own calls, `collect_hazy`), each in a ladder of haze shares and levels and a perturbed copy of it, added to the samples of `--name`."""
    from planetgen.physics import greenhouse_table

    first, last = args.seeds
    step = 20
    ranges = [(a, min(a + step, last)) for a in range(first, last, step)]
    calls = []
    with multiprocessing.Pool(args.workers) as pool:
        for chunk in pool.imap(collect_hazy, ranges):
            calls.extend(chunk)
            print(f"{len(calls)} hazy greenhouse calls", flush=True)
    rng = random.Random(PERTURB_SEED + 6)
    airs = [air for air in distinct(calls) if sum(air[0].values()) <= greenhouse_table.PRESSURE_MAX_PA]
    out = []
    for air in airs:
        out.extend(haze_ladder(air))
        twin = perturbed(air, rng)
        if twin[3] > 0.0 and sum(twin[0].values()) <= greenhouse_table.PRESSURE_MAX_PA:
            out.extend(haze_ladder(twin))
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(out)
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{len(calls)} calls, {len(airs)} distinct hazy airs, {len(out)} samples added, {len(samples)} in {path}")


def anchors(args):
    path = os.path.join(args.work, args.name + ".pkl")
    with open(path, "wb") as handle:
        pickle.dump(anchor_airs(args.count, random.Random(PERTURB_SEED + 4)), handle)
    print(f"{args.count} anchor airs written to {path}")


def wet(args):
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(wet_airs(args.count, random.Random(PERTURB_SEED + 3 + len(samples))))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} temperate wet airs added, {len(samples)} samples in {path}")

def twin(args):
    """GEN.1796 round 14: add `--count` airs of the Earth twin's fixed point (`twin_airs`) to the samples of `--name` (`--rng-offset` draws another stream)."""
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(twin_airs(args.count, random.Random(PERTURB_SEED + 11 + len(samples) + 1000 * args.rng_offset)))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} Earth twin airs added, {len(samples)} samples in {path}")


ENVELOPE_PERTURB_SEED = PERTURB_SEED + 5


def envelope_bodies(count, rng):
    """GEN.1717: the bodies whose airs the table must be right for and the other steps seldom reach: planets under a hydrogen envelope (2 to 15 Earth masses, 1 to 25 percent envelope,
    0.03 to 3 AU: the fixed point's air is hydrogen and helium with several percent of water, carbon monoxide, methane and ammonia, at the 1 bar reference level) and giants (30 to
    3000 Earth masses, 0.05 to 40 AU), each as (mass in Earth masses, envelope share, radius in Earth radii, distance in AU, seed). Log-uniform, not tuned to any one world."""
    bodies = []
    for number in range(count):
        if number % 4 != 3:
            mass = math.exp(rng.uniform(math.log(2.0), math.log(15.0)))
            envelope = math.exp(rng.uniform(math.log(0.01), math.log(0.25)))
            radius = 1.5 * mass ** 0.27 * math.exp(rng.uniform(-0.05, 0.3)) * (1.0 + 2.0 * envelope)
            distance = math.exp(rng.uniform(math.log(0.03), math.log(3.0)))
        else:
            mass = math.exp(rng.uniform(math.log(30.0), math.log(3000.0)))
            envelope = rng.uniform(0.7, 0.99)
            radius = 11.0 * (mass / 300.0) ** 0.03 * math.exp(rng.uniform(-0.15, 0.15))
            distance = math.exp(rng.uniform(math.log(0.05), math.log(40.0)))
        bodies.append((mass, envelope, radius, distance, rng.randrange(1, 10 ** 6), 0.0))
    return bodies


def hot_bodies(count, rng):
    """GEN.1717: rocky planets from the runaway greenhouse's edge inwards (0.3 to 5 Earth masses, 0.3 to 1.2 AU round a Sun, no water or up to a third of the mass), the hot dense steam and
    carbon dioxide airs a refit on envelopes must not move (`tests/test_surface_air_runaway_start.py` holds Venus's twins to be steam). Held at the starting file's answers, not solved."""
    bodies = []
    for _ in range(count):
        mass = math.exp(rng.uniform(math.log(0.3), math.log(5.0)))
        water = math.exp(rng.uniform(math.log(1.0e-4), math.log(0.35))) if rng.random() < 0.7 else 0.0
        bodies.append((mass, 0.0, mass ** 0.27, math.exp(rng.uniform(math.log(0.3), math.log(1.2))), rng.randrange(1, 10 ** 6), water))
    return bodies


def collect_envelope(bodies):
    """The greenhouse calls of the fixed point of each body of `envelope_bodies` (the generator's own air, as `collect` records it)."""
    import copy

    import earth_analog
    from planetgen.physics import atmosphere_state, planets
    from planetgen.util import draw

    planet0, _ = earth_analog._setup(4.6)
    calls = []
    original = atmosphere_state.greenhouse_warming

    def record(partials, gravity, flux, aloft_share=0.0, aloft_pressure_pa=None):
        calls.append((dict(partials), gravity, flux, aloft_share, aloft_pressure_pa))
        return original(partials, gravity, flux, aloft_share, aloft_pressure_pa)

    atmosphere_state.greenhouse_warming = record
    try:
        for mass, envelope, radius, distance, seed, water in bodies:
            planet = copy.deepcopy(planet0)
            planet.mass, planet.radius = mass * 5.972e24, radius * 6371.0
            planet.envelope_mass_fraction, planet.ice_mass_fraction, planet.water_mass_fraction = envelope, 0.0, water
            planet.metal_mass_fraction = 0.3 * (1.0 - envelope - water)
            planet.rock_mass_fraction = 1.0 - envelope - water - planet.metal_mass_fraction
            planet.distance = planet._star_distance_au = planet.formation_distance_au = distance
            planet.gravity = mass / radius ** 2
            planet.__dict__.pop("_formation_fractions", None)
            try:
                with draw.bound(seed):
                    planets.calculate_atmospheric_conditions(planet)
            except Exception:       # a body the generator itself would not make is no loss to the set
                continue
    finally:
        atmosphere_state.greenhouse_warming = original
    return calls


def envelope(args):
    """GEN.1717: add the airs of hydrogen envelopes and giants (the generator's own, `collect_envelope`, and a perturbed copy of each, `perturbed`) to the samples of `--name`."""
    from planetgen.physics import greenhouse_table

    rng = random.Random(ENVELOPE_PERTURB_SEED + (1 if args.step == "hot" else 0) + 1000 * args.rng_offset)
    bodies = (hot_bodies if args.step == "hot" else envelope_bodies)(args.count, rng)
    chunks = [bodies[index::args.workers * 4] for index in range(args.workers * 4)]
    calls = []
    with multiprocessing.Pool(args.workers) as pool:
        for chunk in pool.imap(collect_envelope, chunks):
            calls.extend(chunk)
            print(f"{len(calls)} greenhouse calls", flush=True)
    airs = [air for air in distinct(calls) if sum(air[0].values()) <= greenhouse_table.PRESSURE_MAX_PA]
    out = list(airs) + ([] if args.no_perturb else [perturbed(air, rng) for air in airs])
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(out)
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{len(calls)} calls, {len(airs)} distinct airs, {len(out)} samples added, {len(samples)} in {path}")


def designed(args):
    path = os.path.join(args.work, args.name + ".pkl")
    with open(path, "rb") as handle:
        samples = pickle.load(handle)
    samples.extend(designed_airs(args.count, random.Random(PERTURB_SEED + 2 + len(samples))))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} designed airs added, {len(samples)} samples in {path}")


def cold(args):
    """GEN.1780: add cold dense clear airs (`COLD_FAMILIES`) to the samples of `--name`."""
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(designed_airs(args.count, random.Random(PERTURB_SEED + 7 + len(samples) + 1000 * args.rng_offset), SILICATE_VAPOR_FAMILIES if args.silicate else THICK_MILD_FAMILIES if args.thick else ARGON_FAMILIES if args.argon else STEAM_HOT_FAMILIES if args.steam else BAND_FAMILIES if args.band else DENSE_HOT_FAMILIES if args.dense else HOT_CO_FAMILIES if args.hotco else HOT_CO_RADICAL_FAMILIES if args.hotcor else HALOGEN_FAMILIES if args.halogen else COLD_CO_FAMILIES if args.co else EARTH_FAMILIES if args.earth else COLD_MORE_FAMILIES if args.more else COLD_GEN_FAMILIES if args.gen else COLD_CIA_FAMILIES if args.cia else COLD_DEEP_FAMILIES if args.deep else COLD_FAMILIES))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} cold dense airs added, {len(samples)} samples in {path}")


SLOPE_FAMILIES = (
    ("slope-dense-carbon-dioxide", {"CO2": (0.85, 0.999), "N2": (0.0, 0.1), "Ar": (0.0, 0.01), "H2O": (1.0e-6, 1.0e-2)}, (2.0e5, 2.0e7), (8.0, 400.0)),
    ("slope-nitrogen-carbon-dioxide", {"N2": (0.5, 0.95), "CO2": (0.01, 0.5), "Ar": (0.0, 0.01), "H2O": (1.0e-6, 1.0e-2)}, (1.0e5, 1.0e7), (5.0, 300.0)),
    ("slope-thin-carbon-dioxide", {"CO2": (0.6, 1.0), "N2": (0.0, 0.3), "Ar": (0.0, 0.02), "H2O": (1.0e-6, 1.0e-2)}, (2.0e3, 3.0e5), (10.0, 600.0)),
)
"""tuple: GEN.1854: the families of `slope` (name, base gases, surface pressure range in Pa, absorbed flux range in W/m2): carbon dioxide airs from a thin one to 200 bar, under the light of a cold
world (8 W/m2) to a hot one, where the table's slope in a minor infrared gas had the wrong sign (Oobala Tadras III, 4.3 MPa, 30 W/m2 absorbed: the table cooled the ground 18 K for twice the carbonyl sulfide where
the model warms it 6 K). `SLOPE_GASES` is added to each at log-uniform shares."""
SLOPE_GASES = ("SO2", "H2S", "OCS", "CO", "SO", "CS2", "SO3", "CH4", "HCl", "NH3", "HCN", "N2O", "C2H6")
SLOPE_SHARE = (1.0e-9, 1.0e-2)


def slope_airs(count, rng):
    """GEN.1854: `count` airs drawn from `SLOPE_FAMILIES` with two to six minor gases (`SLOPE_GASES`) at log-uniform shares of `SLOPE_SHARE`, each followed by two twins, one with every infrared-active gas
    doubled (what `tests/test_radiation_sweep.py` doubles) and one with a single minor gas doubled. Returns `(airs, pairs)`: the airs in the order base, all doubled, one doubled, and the pairs `(base, twin)` as
    indices into `airs`, which `fit` holds to a twin the model puts no lower (the model does not cool the ground for more of a greenhouse gas; a table that does is wrong, not the physics)."""
    from planetgen.physics import gases

    families = [(family[0], family[1], family[2], family[3], 0.0, (2.0, 25.0)) for family in SLOPE_FAMILIES]
    bases = designed_airs(count, rng, families)
    airs, pairs = [], []
    for partials, gravity, flux, share, aloft in bases:
        total = sum(partials.values())
        added = dict(partials)
        chosen = rng.sample(SLOPE_GASES, rng.randint(2, 6))
        for formula in chosen:
            added[formula] = math.exp(rng.uniform(math.log(SLOPE_SHARE[0]), math.log(SLOPE_SHARE[1]))) * total
        active = [formula for formula in added if gases.gas(formula).is_infrared_active]
        one = rng.choice([formula for formula in chosen if formula in active] or active)
        base = len(airs)
        airs.append((added, gravity, flux, share, aloft))
        for doubled in (active, [one]):
            airs.append(({formula: (2.0 * amount if formula in doubled else amount) for formula, amount in added.items()}, gravity, flux, share, aloft))
            pairs.append((base, len(airs) - 1))
    return airs, pairs


NEAR_AIR = ({"H2O": 4971.489333229643, "SO2": 61.464628203349136, "H2S": 0.042213771276067014, "CO2": 3994466.8988359803, "N2": 282237.3393873816, "OCS": 3867.935853628947,
             "CO": 51.136772597710014, "Ar": 23.511097033566948, "SO": 8.197397496010979, "CS2": 4.751633621916947, "SO3": 0.003420698392165744, "CH4": 158.24547258773455},
            1.1485906127299683 * 9.80665, 29.87652659125291)
"""tuple: GEN.1854: the air `slope --near` draws around (partial pressures in Pa, gravity in m/s2, absorbed flux in W/m2): the air of a body of the radiation sweep (class G, 4.3 MPa, 30 W/m2 absorbed) at which
the table cooled the ground for twice the infrared-active gases and stood 50 K under the model. The generator's own airs of this kind carry these gases at these shares, which the broad families (`SLOPE_FAMILIES`) draw less often."""


def near_airs(count, rng, centers=None, spread=1.2):
    """GEN.1854: `count` bases around `NEAR_AIR` (GEN.1894: around each of `centers`, `(partials, gravity, flux)` tuples, when `slope --near-file` gives them; each gas times a log-normal factor of a spread of 1.2 in the logarithm, the gravity by up to 1.4, the flux from a third to three times) and the twins of `slope_airs`."""
    from planetgen.physics import gases

    airs, pairs = [], []
    for partials, gravity, flux in [center for center in (centers or [NEAR_AIR]) for _ in range(count)]:
        added = {formula: amount * math.exp(rng.gauss(0.0, spread)) for formula, amount in partials.items()}
        for formula, wide in (("CO2", 1.2), ("N2", 1.5)):
            if formula in partials:
                added[formula] = partials[formula] * math.exp(rng.uniform(-wide, wide) * spread / 1.2)
        active = [formula for formula in added if gases.gas(formula).is_infrared_active]
        one = rng.choice([formula for formula in active if formula != "CO2"] or active)
        base = len(airs)
        airs.append((added, gravity * math.exp(rng.uniform(-0.33, 0.33) * spread / 1.2), flux * math.exp(rng.uniform(-1.1, 1.1) * spread / 1.2), 0.0, None))
        for doubled in ((active, *[[formula] for formula in active]) if spread < 0.5 else (active, [one])):
            airs.append(({formula: (2.0 * amount if formula in doubled else amount) for formula, amount in added.items()}, *airs[base][1:]))
            pairs.append((base, len(airs) - 1))
    return airs, pairs


def slope(args):
    """GEN.1854: add `--count` carbon dioxide airs with minor infrared gases and their doubled twins (`slope_airs`, with `--near` `near_airs`) to the samples of `--name` and the pairs to `<name>.pairs.json`."""
    path = os.path.join(args.work, args.name + ".pkl")
    pair_path = os.path.join(args.work, args.name + ".pairs.json")
    samples, pairs = [], []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    if os.path.exists(pair_path):
        with open(pair_path, encoding="utf-8") as handle:
            pairs = json.load(handle)
    rng = random.Random(PERTURB_SEED + 13 + len(samples) + 1000 * args.rng_offset)
    if args.near_file:
        with open(args.near_file, "rb") as handle:
            airs, new_pairs = near_airs(args.count, rng, pickle.load(handle), 0.05 if args.tight else 1.2)
    else:
        airs, new_pairs = (near_airs if args.near else slope_airs)(args.count, rng)
    pairs.extend([len(samples) + a, len(samples) + b] for a, b in new_pairs)
    samples.extend(airs)
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    with open(pair_path, "w", encoding="utf-8") as handle:
        json.dump(pairs, handle)
    print(f"{args.count} slope airs added with {len(new_pairs)} pairs, {len(samples)} samples in {path}")


TRACE_POOL = ("N2O", "O3", "HCN", "NH3", "SO2", "H2S", "CO", "H2", "He", "HCl", "HF", "NO", "PH3", "OCS", "C2H6", "C2H2", "C2H4", "SO3", "CS2", "NO2", "HNO3", "H2O2", "Ne")
"""tuple: GEN.1621: the minor gases `traces` adds (the gases the table has no input of its own for or reads at every share, with the infrared, collision-induced and no-flag classes all present)."""
TRACE_SHARE = (1.0e-9, 3.0e-3)
"""tuple: GEN.1621: the mole share of each minor gas `traces` adds, log-uniform: from the floor the features take (`greenhouse_table.FRACTION_FLOOR`) to a little over a part in a thousand of the air."""
TRACE_BASE_PRESSURE_MAX_PA = 2.0e6
TRACE_BASE_FLUX_MAX_W_M2 = 800.0


def trace_airs(count, rng):
    """GEN.1621: airs with one to three minor gases (`TRACE_POOL`) at shares from `TRACE_SHARE[0]` to `TRACE_SHARE[1]`, added to a base air: half temperate nitrogen-oxygen airs with vapor
    free (`wet_airs`, Earth's own among them) and half drawn from the terrestrial, carbon dioxide and cold methane families (`designed_airs`), kept under `TRACE_BASE_PRESSURE_MAX_PA`
    and `TRACE_BASE_FLUX_MAX_W_M2` so the model's solve of each stays in seconds. A third of the airs carry one gas at a time, so the effect of a gas on its own is what the model gives."""
    families = [family for family in FAMILIES if family[0] in ("terrestrial", "carbon-dioxide", "cold-methane")]
    bases = wet_airs(count // 2, rng)
    while len(bases) < count:
        for air in designed_airs(len(families), rng, families):
            if sum(air[0].values()) <= TRACE_BASE_PRESSURE_MAX_PA and air[2] <= TRACE_BASE_FLUX_MAX_W_M2 and len(bases) < count:
                bases.append(air)
    airs = []
    for partials, gravity, flux, share, aloft in bases:
        total = sum(partials.values())
        added = dict(partials)
        for formula in rng.sample(TRACE_POOL, rng.choice((1, 1, 1, 2, 3))):
            added[formula] = added.get(formula, 0.0) + math.exp(rng.uniform(math.log(TRACE_SHARE[0]), math.log(TRACE_SHARE[1]))) * total
        airs.append((added, gravity, flux, share, aloft))
    return airs


def traces(args):
    """GEN.1621: add `--count` airs with minor gases (`trace_airs`) to the samples of `--name`, for `solve` and then `fit` (the network reads these at run time as they are)."""
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(trace_airs(args.count, random.Random(PERTURB_SEED + 11 + len(samples) + 1000 * args.rng_offset)))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} airs with minor gases added, {len(samples)} samples in {path}")


EARTH_TRACES = {"CH4": (1.0e-7, 3.0e-6), "N2O": (1.0e-8, 1.0e-6), "O3": (1.0e-8, 1.0e-6), "CO": (1.0e-8, 3.0e-7), "NH3": (1.0e-10, 1.0e-8), "SO2": (1.0e-10, 1.0e-8), "HCN": (1.0e-11, 1.0e-9)}
"""dict: GEN.1621: the minor gases of an Earth-like air for `earth_trace_airs` and the mole share each is drawn from (log-uniform; the Earth's own CH4 1.8e-6, N2O 3.3e-7, O3 3e-7, CO 1e-7 are inside)."""


def earth_trace_airs(count, rng):
    """GEN.1621: temperate nitrogen-oxygen airs near one bar and Earth's gravity (the `near_one_bar` kind of `wet_airs`) with the minor gases of `EARTH_TRACES`, each present in two airs of three, so the
    acceptance air of the table (Earth's, with its methane, nitrous oxide and ozone) is among the airs the fit has the model's answer for."""
    airs = []
    for partials, gravity, flux, share, aloft in wet_airs(count * 3, rng):
        total = sum(partials.values())
        if not (0.8e5 <= total <= 1.25e5 and 9.0 <= gravity <= 10.5 and 200.0 <= flux <= 320.0):
            continue
        added = dict(partials)
        for formula, (low, high) in EARTH_TRACES.items():
            if rng.random() < 2.0 / 3.0:
                added[formula] = math.exp(rng.uniform(math.log(low), math.log(high))) * total
        airs.append((added, gravity, flux, share, aloft))
        if len(airs) == count:
            break
    return airs


def earthtraces(args):
    """GEN.1621: add `--count` Earth-like airs with minor gases (`earth_trace_airs`) to the samples of `--name`."""
    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    samples.extend(earth_trace_airs(args.count, random.Random(PERTURB_SEED + 17 + len(samples) + 1000 * args.rng_offset)))
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{args.count} Earth-like airs with minor gases added, {len(samples)} samples in {path}")


def census_airs(args):
    """GEN.1621: the airs of a census (`--census`, the `.jsonl.gz` files of the class census) with the minor gases they carry, as the table reads them, added to the samples of `--name`, at most `--count` bodies taken evenly. `solve --cool-below` gives the cool ones
    the model's answer; `fit --distill --runtime-hold` holds the hot ones at the repository table's answer as it reads them now."""
    from planetgen.physics import greenhouse_table

    path = os.path.join(args.work, args.name + ".pkl")
    samples = []
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    bodies = []
    for census in args.census:
        with gzip.open(census, "rt", encoding="utf-8") as handle:
            for line in handle:
                for body in json.loads(line)["bodies"]:
                    air = {formula: pascal for formula, pascal in (body.get("gas_pa") or {}).items() if pascal > 0.0}
                    total = sum(air.values())
                    if total <= 0.0 or total > greenhouse_table.PRESSURE_MAX_PA or not (body.get("energy_flux_w_m2") and body.get("gravity") and body.get("bond_albedo") is not None):
                        continue
                    flux = body["energy_flux_w_m2"] * (1.0 - body["bond_albedo"]) / 4.0
                    if flux > 0.0:
                        bodies.append((air, body["gravity"], flux))
    random.Random(PERTURB_SEED + 13 + 1000 * args.rng_offset).shuffle(bodies)
    seen, added = set(), 0
    for air, gravity, flux in bodies[:args.count]:
        key = (round(math.log(gravity), 3), round(math.log(flux), 3), tuple(sorted((f, round(math.log(p), 1)) for f, p in air.items())))
        if key not in seen:
            seen.add(key)
            samples.append((air, gravity, flux, 0.0, None))
            added += 1
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{added} census airs added from {min(args.count, len(bodies))} bodies, {len(samples)} samples in {path}")


def nullgas(args):
    """GEN.1629: the airs of a census (`--census`, the `.jsonl.gz` files of the class census) that hold a gas with no `ir` flag (`gases.Gas.ir` null) at any share, as the table
    reads them, added to the samples of `--name`
    with no model answer. `fit --hold` holds them at the starting file's answer on the air as that file read it (`flags_as_stored`), so the gases that now count as infrared
    (OH, FeO, SiO2, HCOOH and the rest) move no stored air the table was fitted to, in the hot dense airs where the network has no data on a trace of another gas."""
    from planetgen.physics import constants, gases, greenhouse_table

    unflagged = {gas.formula for gas in gases.GASES if gas.ir is None}
    samples = []
    path = os.path.join(args.work, args.name + ".pkl")
    if os.path.exists(path):
        with open(path, "rb") as handle:
            samples = pickle.load(handle)
    seen = set()
    added = 0
    for census in args.census:
        with gzip.open(census, "rt", encoding="utf-8") as handle:
            for line in handle:
                for body in json.loads(line)["bodies"]:
                    air = {formula: pascal for formula, pascal in (body.get("gas_pa") or {}).items() if pascal > 0.0}
                    total = sum(air.values())
                    if total <= 0.0 or total > greenhouse_table.PRESSURE_MAX_PA or not unflagged.intersection(air):
                        continue
                    if not (body.get("energy_flux_w_m2") and body.get("gravity") and body.get("bond_albedo") is not None):
                        continue
                    flux = body["energy_flux_w_m2"] * (1.0 - body["bond_albedo"]) / 4.0
                    if flux <= 0.0:
                        continue
                    key = (round(math.log(body["gravity"]), 3), round(math.log(flux), 3), tuple(sorted((f, round(math.log(p), 1)) for f, p in air.items())))
                    if key in seen:
                        continue
                    seen.add(key)
                    samples.append((air, body["gravity"], flux, 0.0, None))
                    added += 1
    with open(path, "wb") as handle:
        pickle.dump(samples, handle)
    print(f"{added} airs with a gas of no flag added, {len(samples)} samples in {path}")


def solve_one(item):
    index, (partials, gravity, flux, share, aloft) = item
    from planetgen.physics import radiative_convective

    started = time.time()
    try:
        result = radiative_convective.warming(partials, gravity, flux, share, aloft)
        return [index, result.surface_temperature_k, bool(result.converged), time.time() - started, None]
    except (ValueError, KeyError, FloatingPointError) as error:
        return [index, None, False, time.time() - started, repr(error)]


def column_changed(air):
    """GEN.2044, GEN.2023: whether the radiative-convective column of Train 76 can answer this air differently from the column of Train 74: its condensable is water or methane (the effective humidity replaced the
    Manabe and Wetherald profile) or it holds carbon dioxide at 5 kPa or more (the carbon dioxide curve of the adiabat). A dry air with neither is solved to the same temperature (checked on 40 rock-vapor airs: 0.0 K)."""
    partials = air[0]
    return partials.get("H2O", 0.0) > 0.0 or partials.get("CH4", 0.0) > 0.0 or partials.get("CO2", 0.0) >= 5.0e3


HOT_CARBON_DIOXIDE_K = 560.0
"""float: GEN.2023: the surface temperature (K) from which the carbon dioxide curve of the adiabat changes a dense dry air by a few percent at most (the model's 617.5 K of Ilpekkos A III stays 617.5, its 837 K of Otanis Racyon IIIb reads 805 K); a cooler dense air (the 430 K of the dip air was 461, the 241 K of the dense sulfur air was 361) is the model's to answer, not held."""


def humidity_changed(air):
    """GEN.2044: whether the effective humidity (0.45, which replaced the Manabe and Wetherald profile) can change the model's answer for this air: it holds water or methane. The carbon dioxide curve of the adiabat (GEN.2023) moved the dense airs
    by a few percent at most where it matters (the model's 617.5 K of Ilpekkos A III stays 617.5), so a hot dense carbon dioxide air (`HOT_CARBON_DIOXIDE_K`) the model was not asked about is held at the starting file's answer, as is any air the new column cannot change at all (`column_changed`)."""
    return air[0].get("H2O", 0.0) > 0.0 or air[0].get("CH4", 0.0) > 0.0


def solve(args):
    """The model's answer for every sample, in a random order so that any prefix of the file is a fair sample; resumable."""
    from planetgen.physics import constants, greenhouse_table

    with open(os.path.join(args.work, args.name + ".pkl"), "rb") as handle:
        samples = pickle.load(handle)
    path = os.path.join(args.work, args.name + ".jsonl")
    done = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as handle:
            done = {json.loads(line)[0] for line in handle}
    order = list(range(len(samples)))
    random.Random(PERTURB_SEED + 1).shuffle(order)
    todo = [(i, samples[i]) for i in order if i not in done and sum(samples[i][0].values()) <= greenhouse_table.PRESSURE_MAX_PA]
    if args.cool_below:
        todo = [(i, air) for i, air in todo if greenhouse_table.warming(*air).surface_temperature_k < args.cool_below]
    if args.cold_dense:
        # GEN.1796: the airs a set holds at the starting file's answer where that answer was the thing wrong (a clear air of 0.5 MPa or more under an effective temperature of 170 K)
        todo = [(i, air) for i, air in todo if air[3] == 0.0 and sum(air[0].values()) >= 5.0e5 and (air[2] / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25 < 170.0]
    if args.affected:
        todo = [(i, air) for i, air in todo if column_changed(air)]
    if args.limit:
        todo = todo[: max(args.limit - len(done), 0)]
    print(f"{len(done)} solved, {len(todo)} to go", flush=True)
    with multiprocessing.Pool(args.workers) as pool, open(path, "a", encoding="utf-8") as out:
        for count, row in enumerate(pool.imap(solve_one, todo, chunksize=4), 1):
            out.write(json.dumps(row) + "\n")
            out.flush()
            if count % 500 == 0:
                print(f"{len(done) + count} solved", flush=True)


def temperate_wet(sample):
    """An air the refit of GEN.1304 corrects and so must not hold at the old file's answer: a nitrogen-oxygen air with a hundred pascals or more of vapor that the
    file in the repository (the one that is being refitted) puts between 230 and 360 K. Such an air is in the fit only where the model solved it."""
    from planetgen.physics import greenhouse_table

    partials = sample[0]
    total = sum(partials.values())
    dry = sum(partials.get(formula, 0.0) for formula in ("N2", "O2", "Ar"))
    return (partials.get("H2O", 0.0) >= 100.0 and dry / total >= 0.5 and sample[3] == 0.0
            and 230.0 < greenhouse_table.warming(*sample).surface_temperature_k < 360.0)


@contextlib.contextmanager
def flags_as_stored():
    """GEN.1629: the gas table's `ir` flag as stored, a null flag counting for no infrared share (as the first fits read it), for the answers of the starting file that the
    fit holds: a gas the structure rule now makes infrared (`gases.Gas.infrared_class`: OH, FeO, SiO2, HCOOH and the rest of the 52) must not move an air the table was fitted to
    answer, so the hold is the starting file's answer on the air as that file read it. Nothing happens where `infrared_class` does not exist."""
    from planetgen.physics import gases

    if not hasattr(gases.Gas, "infrared_class"):
        yield
        return
    saved = gases.Gas.infrared_class
    gases.Gas.infrared_class = property(lambda self: self.ir if self.ir is not None else "none")
    try:
        yield
    finally:
        gases.Gas.infrared_class = saved


def runtime_ratio(sample):
    """GEN.1621: `ln(T_s / T_e)` the table in the repository gives an air before the deep-air and thin-air rules (what `warming` reads it at): what a held air is held at when the refit changes the table's inputs
    and so the starting file cannot be asked about the new ones."""
    from planetgen.physics import greenhouse_table, mixture

    partials, gravity, flux, share, aloft = sample
    pressure_aloft = mixture.total_pressure_pa(partials) * greenhouse_table.DEFAULT_ALOFT_SHARE_OF_PRESSURE if aloft is None else aloft
    return greenhouse_table.log_ratio(greenhouse_table.features(partials, gravity, flux, share, pressure_aloft))


def load(work, name, distill=None, distill_from_k=340.0, hold=False, runtime=False, pairs=None, unchanged_only=False):
    """The feature matrix and the target `ln(T_s / T_e)` of the converged samples of `name`. With `distill` (a network), every sample the model was not asked about
    (not in the jsonl) that the starting file puts at `distill_from_k` or hotter (a set held whole, `hold`, also takes the airs above the model's top pressure, which the network reads at its edge, GEN.1854) (the airs `solve --cool-below` leaves out, which cost minutes each) takes that network's own
    answer as its target (GEN.1304); the cool ones it was not asked about are a random part of the set (`solve` takes them in a random order) and are left out."""
    from planetgen.physics import constants, greenhouse_table

    with open(os.path.join(work, name + ".pkl"), "rb") as handle:
        samples = pickle.load(handle)
    rows, targets = [], []
    asked = set()
    row_of = {}
    solved = os.path.join(work, name + ".jsonl")
    with open(solved, encoding="utf-8") if os.path.exists(solved) else open(os.devnull, encoding="utf-8") as handle:
        for line in handle:
            index, surface, converged, _seconds, error = json.loads(line)
            asked.add(index)
            if error or surface is None or not converged:
                continue
            partials, gravity, flux, share, aloft = samples[index]
            effective = (flux / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25
            if surface < UNPHYSICAL_BELOW * effective:
                continue                                    # the model "converged" on a surface colder than the sunlight alone gives: a fault of its own
            row_of[index] = len(rows)
            rows.append(greenhouse_table.features(partials, gravity, flux, share, aloft))
            targets.append(math.log(max(surface, effective) / effective))
    pair_file = os.path.join(work, name + ".pairs.json")
    if pairs is not None and os.path.exists(pair_file):
        with open(pair_file, encoding="utf-8") as handle:
            pairs.extend((row_of[a], row_of[b]) for a, b in json.load(handle) if a in row_of and b in row_of)      # GEN.1854: the twin that doubles the infrared gases
    if distill is not None:
        cache = os.path.join(work, name + ".held.json")
        if runtime and os.path.exists(cache):
            # GEN.1621: the answers the table of the repository gave at the time the cache was written (`hold-cache`), for a refit that changes the table's inputs and so cannot ask the old table
            with open(cache, encoding="utf-8") as handle:
                cached = json.load(handle)
            held_airs = [samples[index] for index in cached["index"]]
            answers = cached["answers"]
        else:
            held_index = [index for index, sample in enumerate(samples)
                          if index not in asked and (hold or sum(sample[0].values()) <= greenhouse_table.PRESSURE_MAX_PA) and (hold or not temperate_wet(sample))
                          and (hold or (not column_changed(sample) if unchanged_only else greenhouse_table.warming(*sample).surface_temperature_k >= distill_from_k)
                               or (unchanged_only and not humidity_changed(sample) and greenhouse_table.warming(*sample).surface_temperature_k >= HOT_CARBON_DIOXIDE_K))]
            held_airs = [samples[index] for index in held_index]
            answers = None
            if held_airs:
                with flags_as_stored():
                    answers = ([runtime_ratio(sample) for sample in held_airs] if runtime
                               else list(predict(distill, np.array([greenhouse_table.features(*sample) for sample in held_airs]))))
                if runtime:
                    with open(cache, "w", encoding="utf-8") as handle:
                        json.dump({"index": held_index, "answers": [float(value) for value in answers]}, handle)
        if held_airs:
            held = np.array([greenhouse_table.features(*sample) for sample in held_airs])
            rows.extend(held)
            targets.extend(answers)
    if not rows:
        return np.zeros((0, len(greenhouse_table.FEATURE_NAMES))), np.zeros(0)
    return np.array(rows), np.array(targets)


def initial(sizes, seed):
    rng = np.random.default_rng(seed)
    layers = []
    for rows, columns in zip(sizes[:-1], sizes[1:]):
        layers.append(rng.normal(0.0, 1.0 / math.sqrt(rows), (rows, columns)))
        layers.append(np.zeros(columns))
    return layers


def pack(layers):
    return np.concatenate([layer.ravel() for layer in layers])


def unpack(vector, sizes):
    layers, at = [], 0
    for rows, columns in zip(sizes[:-1], sizes[1:]):
        layers.append(vector[at:at + rows * columns].reshape(rows, columns))
        at += rows * columns
        layers.append(vector[at:at + columns])
        at += columns
    return layers


def forward(layers, inputs, keep=False):
    activations = [inputs]
    hidden = inputs
    for n in range(0, len(layers) - 2, 2):
        hidden = np.tanh(hidden @ layers[n] + layers[n + 1])
        activations.append(hidden)
    out = (hidden @ layers[-2] + layers[-1])[:, 0]
    return (out, activations) if keep else out


def error_weights(targets):
    """How much an error counts: a thin air (`ln(T_s / T_e)` near 0) must come out near 0 to a tenth of a kelvin, a thick one to a few percent of its
    warming, so the weight is the inverse square of `NOISE_FLOOR + RELATIVE_ERROR * ratio`, scaled to a mean of 1."""
    weights = 1.0 / (NOISE_FLOOR + RELATIVE_ERROR * targets) ** 2
    return weights / weights.mean()


PAIR_SLACK = 5.0e-4
"""float: GEN.1854: how far under its base air a doubled twin may read before the fit counts it (`ln(T_s / T_e)`, a fifth of a kelvin at 360 K)."""


def loss_and_gradient(vector, sizes, inputs, targets, weights, penalty, pairs=None):
    """The weighted squared error, and with `pairs` (`(base, twin, weight)`, GEN.1854) also the squared amount by which the twin of a pair reads under its base air less `PAIR_SLACK`, which no air of the model does."""
    layers = unpack(vector, sizes)
    out, activations = forward(layers, inputs, True)
    residual = out - targets
    loss = 0.5 * np.mean(weights * residual ** 2) + 0.5 * penalty * np.sum(vector ** 2)
    push = (weights * residual / len(targets))
    if pairs is not None:
        base, twin, pair_weight = pairs
        violation = np.maximum(0.0, out[base] - out[twin] - PAIR_SLACK)
        loss += 0.5 * np.sum(pair_weight * violation ** 2) / len(targets)
        np.add.at(push, base, pair_weight * violation / len(targets))
        np.add.at(push, twin, -pair_weight * violation / len(targets))
    delta = push[:, None]
    gradients = [None] * len(layers)
    gradients[-2] = activations[-1].T @ delta
    gradients[-1] = delta.sum(0)
    delta = delta @ layers[-2].T
    for n in range(len(layers) - 4, -1, -2):
        delta = delta * (1.0 - activations[n // 2 + 1] ** 2)
        gradients[n] = activations[n // 2].T @ delta
        gradients[n + 1] = delta.sum(0)
        delta = delta @ layers[n].T
    return loss, pack(gradients) + penalty * vector


def fit_network(features, targets, hidden, seed, iterations, penalty, start=None, extra_weight=None, pairs=None, pair_boost=10.0):
    """The fitted network. With `start` (a network as `read_file` gives it) the fit begins from its weights and keeps its standardisation and its feature range; `extra_weight` (an array like `targets`) multiplies each sample's weight. `pairs` (GEN.1854, `(base, twin)` row indices) holds each twin to read no lower than its base air, `pair_boost` times the base air's weight."""
    from scipy.optimize import minimize

    if start is None:
        mean = features.mean(0)
        scale = features.std(0) + 1.0e-9
        sizes = [features.shape[1], *hidden, 1]
        x0 = pack(initial(sizes, seed))
        low, high = features.min(0), features.max(0)
    else:
        mean, scale = start["mean"], start["scale"]
        sizes = [features.shape[1], *[layer.shape[1] for layer in start["weights"][:-1]], 1]
        x0 = pack([part for pair in zip(start["weights"], start["biases"]) for part in pair])
        low, high = start["low"], start["high"]            # not widened: a feature that never varied (the weak gases) has a scale of 1e-9, and a rounding step is then a unit
    weights = error_weights(targets)
    if extra_weight is not None:
        weights = weights * extra_weight
        weights = weights / weights.mean()
    held = None
    if pairs:
        base, twin = np.array([a for a, _ in pairs]), np.array([b for _, b in pairs])
        held = (base, twin, pair_boost * weights[base])
    checkpoint = os.environ.get("FIT_CHECKPOINT")          # local only (a box that reboots every three hours): the weights are saved every 25 steps and read again at the start
    done = [0]
    if checkpoint and os.path.exists(checkpoint):
        saved = np.load(checkpoint)
        x0, done[0] = saved["x"], int(saved["steps"])

    def save_step(xk):
        done[0] += 1
        if checkpoint and done[0] % 25 == 0:
            np.savez(checkpoint + ".tmp.npz", x=xk, steps=done[0])
            os.replace(checkpoint + ".tmp.npz", checkpoint)
    result = minimize(loss_and_gradient, x0, args=(sizes, (np.clip(features, low, high) - mean) / scale, targets, weights, penalty, held), jac=True, callback=save_step,
                      method="L-BFGS-B", options={"maxiter": max(iterations - done[0], 1), "maxfun": 2 * iterations, "ftol": 1.0e-12, "gtol": 1.0e-9})
    layers = unpack(result.x, sizes)
    return {"mean": mean, "scale": scale, "low": low, "high": high,
            "weights": layers[0::2], "biases": layers[1::2]}, result


def read_file(path):
    """The network of a table file, in the form `predict` and `fit_network` use."""
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    return {"mean": np.array(data["mean"]), "scale": np.array(data["scale"]), "low": np.array(data["low"]), "high": np.array(data["high"]),
            "weights": [np.array(layer) for layer in data["weights"]], "biases": [np.array(layer) for layer in data["biases"]]}


def predict(network, features):
    hidden = (np.clip(features, network["low"], network["high"]) - network["mean"]) / network["scale"]
    for weights, biases in zip(network["weights"][:-1], network["biases"][:-1]):
        hidden = np.tanh(hidden @ weights + biases)
    return np.maximum((hidden @ network["weights"][-1] + network["biases"][-1])[:, 0], 0.0)


def temperature_error(network, features, targets):
    """Percentiles of the relative error of the surface temperature, `T_table / T_model - 1`, and its absolute size in kelvin."""
    effective = np.exp(features[:, 0])
    return temperature_error_between(effective * np.exp(targets), effective * np.exp(predict(network, features)), len(targets))


def temperature_error_between(model, table, samples):
    """The same figures for the model's surface temperatures and the table's (arrays of kelvin)."""
    relative = table / model - 1.0
    absolute = table - model
    return {"samples": int(samples),
            "relative_percentiles": {str(q): float(np.percentile(np.abs(relative), q)) for q in (50, 90, 99, 100)},
            "kelvin_percentiles": {str(q): float(np.percentile(np.abs(absolute), q)) for q in (50, 90, 99, 100)},
            "kelvin_bias": float(np.mean(absolute))}


BANDS_K = ((0.0, 300.0), (300.0, 500.0), (500.0, 1000.0), (1000.0, 1.0e9))
"""tuple: The surface temperatures (the model's) the validation is broken down by: the cool airs the habitability reads, then the hot dense ones."""


COOL_K = 300.0
"""float: The surface temperature (the model's) under which an air is a cool one, the airs the habitability and the life read."""
CLASS_IR_SHARE = 0.01
"""float: The mole share of the infrared-active gases without a table of their own (hydrogen chloride and fluoride, ethane, ozone) from which an air is of the class `other_infrared_gases`."""


def greenhouse_table_features():
    from planetgen.physics import greenhouse_table

    return greenhouse_table.FEATURE_NAMES


HYDROGEN_RICH_SHARE = 0.1
"""float: The hydrogen mole fraction from which an air is counted with the giants' and envelopes' (`validate` states it apart; the same line `tests/test_infrared_doubling.py` draws, TEST.790)."""


def validate_set(features, model, table):
    """The figures `validate` states for one set of airs (`features`, the model's surface temperature `model` and the table's `table`, in kelvin): all of them, by the
    model's surface temperature, and the cool ones by class."""
    result = temperature_error_between(model, table, len(model))
    result["by_surface_temperature_k"] = {}
    for low, high in BANDS_K:
        chosen = (model >= low) & (model < high)
        if chosen.any():
            result["by_surface_temperature_k"][f"{low:g} to {high:g}"] = temperature_error_between(model[chosen], table[chosen], int(chosen.sum()))
    names = list(greenhouse_table_features())
    haze = features[:, names.index("aloft_share")] > 0.0
    infrared = features[:, names.index("ln_fraction_ir")] > math.log(CLASS_IR_SHARE)
    cool = model < COOL_K
    result["cool_by_class"] = {}
    for label, chosen in (("clear", ~haze & ~infrared), ("other_infrared_gases", ~haze & infrared), ("haze", haze)):
        chosen = chosen & cool
        if chosen.any():
            result["cool_by_class"][label] = temperature_error_between(model[chosen], table[chosen], int(chosen.sum()))
    return result


def solved_airs(work, name):
    """The airs of the set `name` the model solved (converged, not under the sunlight alone, as `load` takes them) with the model's surface temperature: `(airs, kelvin)`."""
    from planetgen.physics import constants

    with open(os.path.join(work, name + ".pkl"), "rb") as handle:
        samples = pickle.load(handle)
    airs, kelvin = [], []
    with open(os.path.join(work, name + ".jsonl"), encoding="utf-8") as handle:
        for line in handle:
            index, surface, converged, _seconds, error = json.loads(line)
            if error or surface is None or not converged:
                continue
            partials, gravity, flux, share, aloft = samples[index]
            if surface < UNPHYSICAL_BELOW * (flux / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25:
                continue
            airs.append(samples[index])
            kelvin.append(surface)
    return airs, np.array(kelvin)


def sweep_rows(path):
    """GEN.1894: the airs of the radiation sweep (`(partials, gravity, flux)` and the class of the body, from `--sweep-airs`, a pickle) the doubling rule is checked on, kept as they were drawn so that
    `tests/test_greenhouse_validation.py` checks the table on the same airs every run (the sweep's own sample moves with every change of the generator and finds a fault by luck)."""
    with open(path, "rb") as handle:
        airs = pickle.load(handle)
    return [{"partials": {gas: float(f"{value:.6g}") for gas, value in partials.items()}, "gravity": float(f"{gravity:.6g}"), "flux": float(f"{flux:.6g}"), "class": body_class, "seed": seed}
            for partials, gravity, flux, body_class, seed in airs]


def fixture(args):
    """GEN.1854: writes the validation airs the table file states its accuracy on (`--name`, and `--envelope-name`) with the model's surface temperature and the class each cool air counts in
    (`clear`, `other_infrared_gases`, `haze`, as `validate_set` takes them) to `--out` (a gzip JSON file kept in the repository, `tests/fixtures/greenhouse_validation.json.gz`), so that
    `tests/test_greenhouse_validation.py` measures the table on them live and the table cannot drift off today's airs unseen."""
    import gzip

    from planetgen.physics import greenhouse_table

    def rows(name):
        airs, model = solved_airs(args.work, name)
        features = np.array([greenhouse_table.features(*air) for air in airs])
        names = list(greenhouse_table_features())
        haze = features[:, names.index("aloft_share")] > 0.0
        infrared = features[:, names.index("ln_fraction_ir")] > math.log(CLASS_IR_SHARE)
        out = []
        for air, kelvin, hazy, ir in zip(airs, model, haze, infrared):
            label = "haze" if hazy else ("other_infrared_gases" if ir else "clear")
            partials, gravity, flux, share, aloft = air
            out.append({"partials": {gas: float(f"{value:.6g}") for gas, value in partials.items()}, "gravity": float(f"{gravity:.6g}"), "flux": float(f"{flux:.6g}"), "aloft_share": float(f"{share:.6g}"),
                        "aloft_pressure_pa": None if aloft is None else float(f"{aloft:.6g}"), "model_k": float(f"{kelvin:.6g}"), "class": label})
        return out

    data = {"what": "airs of the generator of 11-26 (seeds 5000 to 5060) the radiative-convective model solved, and the hydrogen envelope and giant airs of the envelope set; the table file states its accuracy on them (GEN.1854)",
            "validation": rows(args.name), "envelope": rows(args.envelope_name) if args.envelope_name else [],
            "thick": {name: rows(name) for name in args.thick_names}, "sweep": sweep_rows(args.sweep_airs) if args.sweep_airs else []}
    with gzip.open(args.out, "wt", encoding="utf-8", compresslevel=9) as handle:
        json.dump(data, handle, separators=(",", ":"))
    print(f"{len(data['validation'])} validation airs and {len(data['envelope'])} envelope airs written to {args.out}")


def read_through_warming(path, airs):
    """What the generator reads from the table file `path` for each air: `greenhouse_table.warming` itself (minor gases counted by their share, the haze guard, the thin-air
    and the deep-air rules), so the accuracy the file states is the accuracy the product has (GEN.1717 measured it so; GEN.1796 restores it)."""
    from planetgen.physics import greenhouse_table

    saved = greenhouse_table.DATA_FILE
    greenhouse_table.DATA_FILE = path
    greenhouse_table.table.cache_clear()
    try:
        return np.array([greenhouse_table.warming(*air).surface_temperature_k for air in airs])
    finally:
        greenhouse_table.DATA_FILE = saved
        greenhouse_table.table.cache_clear()


def validate(args):
    """Measures the file `--out` on the sample set `--name` (made by `sample --no-perturb` on seeds the fit never saw, and `solve`) and writes the
    result into the file as `summary.validation`, with the same percentiles broken down by the model's surface temperature and class. The table is read as the
    generator reads it, through `greenhouse_table.warming` (`read_through_warming`), not by the bare network. GEN.1780: the airs with
    `HYDROGEN_RICH_SHARE` of hydrogen or more (the hydrogen envelopes and giants, where the table is weakest, GEN.1781) are stated apart under `hydrogen_rich`, so the
    figures of the air the habitability and the life read are not mixed with theirs."""
    with open(args.out, encoding="utf-8") as handle:
        data = json.load(handle)
    from planetgen.physics import greenhouse_table

    airs, model = solved_airs(args.work, args.name)
    table = read_through_warming(os.path.abspath(args.out), airs)
    features = np.array([greenhouse_table.features(*air) for air in airs])
    names = list(greenhouse_table_features())
    rich = np.exp(features[:, names.index("ln_fraction_H2")]) >= HYDROGEN_RICH_SHARE
    result = validate_set(features[~rich], model[~rich], table[~rich])
    result["set"] = args.name
    result["hydrogen_rich"] = validate_set(features[rich], model[rich], table[rich]) if rich.any() else None
    data["summary"]["validation"] = result
    if args.envelope_name and os.path.exists(os.path.join(args.work, args.envelope_name + ".jsonl")):
        envelope_airs, envelope_model = solved_airs(args.work, args.envelope_name)
        envelope_table = read_through_warming(os.path.abspath(args.out), envelope_airs)
        envelope_result = temperature_error_between(envelope_model, envelope_table, len(envelope_model))
        envelope_result["what"] = "hydrogen envelopes and giants of the generator (GEN.1717), airs the fit never saw, read through greenhouse_table.warming"
        data["summary"]["envelope_validation"] = envelope_result
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(data, handle, separators=(",", ":"))
        handle.write("\n")
    print(json.dumps(result, indent=1))


def rounded(array):
    return [float(f"{value:.{SIGNIFICANT_DIGITS}g}") for value in np.asarray(array).ravel()]


def fit(args):
    from planetgen.physics import greenhouse_table

    start = read_file(args.out) if args.start else None
    pairs, loaded, offset = [], [], 0
    for name in args.train:
        local = []
        loaded.append(load(args.work, name, start if args.distill else None, hold=name in args.hold, runtime=args.runtime_hold, pairs=local, unchanged_only=args.unchanged_only))
        pairs.extend((a + offset, b + offset) for a, b in local)
        offset += len(loaded[-1][1])
    features, targets = np.concatenate([f for f, _ in loaded]), np.concatenate([t for _, t in loaded])
    boost = dict((item.split("=")[0], float(item.split("=")[1])) for item in args.boost)
    extra = np.concatenate([np.full(len(t), boost.get(name, 1.0)) for name, (_, t) in zip(args.train, loaded)]) if boost else None
    if args.band_boost != 1.0:
        surface = np.exp(features[:, 0] + targets)
        in_band = (surface >= BANDS_K[1][0]) & (surface < BANDS_K[1][1])
        extra = (np.ones(len(targets)) if extra is None else extra) * np.where(in_band, args.band_boost, 1.0)
    network, result = fit_network(features, targets, tuple(args.hidden), args.seed, args.iterations, args.penalty, start, extra, pairs, args.pair_boost)
    hidden = [layer.shape[1] for layer in network["weights"][:-1]]
    summary = {"hidden": hidden, "seed": args.seed, "iterations": int(result.nit), "penalty": args.penalty,
               "training": temperature_error(network, features, targets), "pressure_max_pa": greenhouse_table.PRESSURE_MAX_PA}
    if start is not None:
        summary["started_from"] = "the file in the repository before the refit (GEN.1304)"
    if os.path.exists(os.path.join(args.work, "validation.jsonl")):
        summary["validation"] = temperature_error(network, *load(args.work, "validation"))
    print(json.dumps(summary, indent=1))
    layers = network["weights"]
    data = {"features": list(greenhouse_table.FEATURE_NAMES), "data_digest": greenhouse_table.data_digest(), "infrared_digest": greenhouse_table.infrared_digest(), "mean": rounded(network["mean"]), "scale": rounded(network["scale"]),
            "low": rounded(network["low"]), "high": rounded(network["high"]),
            "weights": [[[float(f"{v:.{SIGNIFICANT_DIGITS}g}") for v in row] for row in layer] for layer in layers],
            "biases": [rounded(layer) for layer in network["biases"]], "summary": summary}
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(data, handle, separators=(",", ":"))
        handle.write("\n")
    print(f"written to {args.out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=("sample", "designed", "wet", "twin", "slope", "anchors", "envelope", "hot", "hazy", "cold", "traces", "earthtraces", "census", "nullgas", "solve", "fit", "validate", "fixture"))
    parser.add_argument("work", help="the work folder (outside the repository)")
    parser.add_argument("--name", default="train")
    parser.add_argument("--train", nargs="+", default=["train"], help="fit: the sample sets to fit to (each made by sample, designed and solve)")
    parser.add_argument("--seeds", type=int, nargs=2, default=(1000, 1800))
    parser.add_argument("--no-perturb", action="store_true")
    parser.add_argument("--count", type=int, default=6000)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--affected", action="store_true", help="solve: only the airs the column of GEN.2044 and GEN.2023 can answer differently (`column_changed`); the others keep their old answers")
    parser.add_argument("--limit", type=int, default=0, help="solve: stop at this many solved samples (the order is random, so a prefix is a fair sample; GEN.2044 refit)")
    parser.add_argument("--hidden", type=int, nargs="+", default=(96, 96))
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--iterations", type=int, default=6000)
    parser.add_argument("--penalty", type=float, default=1.0e-7)
    parser.add_argument("--out", default=OUT)
    parser.add_argument("--deep", action="store_true", help="cold: the deep families (`COLD_DEEP_FAMILIES`)")
    parser.add_argument("--census", nargs="+", default=[], help="nullgas: the `.jsonl.gz` files of the class census whose airs are taken (GEN.1629)")
    parser.add_argument("--hotcor", action="store_true", help="cold: the hot steam, carbon dioxide and carbon monoxide airs with dissociation products (TEST.867)")
    parser.add_argument("--hotco", action="store_true", help="cold: the hot dense carbon dioxide and carbon monoxide airs (TEST.867)")
    parser.add_argument("--co", action="store_true", help="cold: the cold carbon monoxide and nitrogen families (`COLD_CO_FAMILIES`, GEN.1796)")
    parser.add_argument("--dense", action="store_true", help="cold: the very dense hot carbon dioxide families (`DENSE_HOT_FAMILIES`, GEN.1796 round 13)")
    parser.add_argument("--halogen", action="store_true", help="cold: the cold hydrogen chloride families (`HALOGEN_FAMILIES`, GEN.1796 round 13)")
    parser.add_argument("--earth", action="store_true", help="cold: the temperate air families with carbon dioxide and one infrared gas from nothing upward (`EARTH_FAMILIES`, GEN.1796)")
    parser.add_argument("--more", action="store_true", help="cold: the hydrogen sulfide and carbon monoxide families (`COLD_MORE_FAMILIES`, GEN.1796)")
    parser.add_argument("--gen", action="store_true", help="cold: the generator-like cold dense nitrogen families (`COLD_GEN_FAMILIES`, GEN.1796)")
    parser.add_argument("--cia", action="store_true", help="cold: the light-world nitrogen families with infrared gases (`COLD_CIA_FAMILIES`, GEN.1796)")
    parser.add_argument("--rng-offset", type=int, default=0, help="envelope, hot: another stream of bodies than the fit's (GEN.1780: 1 draws bodies the fit never saw, for the validation)")
    parser.add_argument("--envelope-name", default=None, help="validate: also state the accuracy on this set of envelope airs (made by `envelope` and `solve`) as `envelope_validation`")
    parser.add_argument("--cool-below", type=float, default=0.0, help="solve: only the airs the file in the repository puts under this surface temperature (K)")
    parser.add_argument("--cold-dense", action="store_true", help="solve: only the clear airs of 0.5 MPa or more under an effective temperature of 170 K (GEN.1796: the ones a held set had at a wrong answer)")
    parser.add_argument("--boost", nargs="*", default=[], help="fit: `set=factor`, how much more the errors on a sample set count (GEN.1796: the cold dense sets, where the network underfit)")
    parser.add_argument("--band-boost", type=float, default=1.0, help="fit: how much more the errors of the airs the model puts at 300 to 500 K count (TEST.867: the band the habitability reads warm)")
    parser.add_argument("--steam", action="store_true", help="cold: the hot dense steam airs of small worlds (TEST.867)")
    parser.add_argument("--silicate", action="store_true", help="cold: the rock-vapor airs of lava worlds (`SILICATE_VAPOR_FAMILIES`, GEN.2048)")
    parser.add_argument("--thick", action="store_true", help="cold: the thick temperate nitrogen and carbon dioxide families (`THICK_MILD_FAMILIES`, GEN.2033)")
    parser.add_argument("--argon", action="store_true", help="cold: the argon-rich nitrogen families (`ARGON_FAMILIES`, GEN.2033)")
    parser.add_argument("--tight", action="store_true", help="slope --near-file: scatter the bases by 5 percent, not by a factor of 3, and double each infrared gas alone (TEST.867: the air of the SO2 doubling test)")
    parser.add_argument("--band", action="store_true", help="cold: the airs of the 300 to 500 K band the generator makes (TEST.867)")
    parser.add_argument("--start", action="store_true", help="fit: begin from the weights and standardisation of the file --out")
    parser.add_argument("--hold", nargs="*", default=[], help="fit with --start --distill: sample sets whose every air (solved or not) is held at the starting file's answer")
    parser.add_argument("--runtime-hold", action="store_true", help="fit with --distill: a held air is held at the repository table's answer (and the cache `<name>.held.json` of it if one was written), not at the starting file's network read on the new inputs (GEN.1621)")
    parser.add_argument("--near", action="store_true", help="slope: the airs around the air of the radiation sweep that cooled for twice the infrared gases (`NEAR_AIR`, GEN.1854)")
    parser.add_argument("--thick-names", nargs="*", default=[], help="fixture: sets of solved thick airs (made by `solve`; GEN.1894: ocsxv coxv hotdv) kept under `thick` with the model's answer")
    parser.add_argument("--sweep-airs", default=None, help="fixture: a pickle of the radiation sweep's airs `(partials, gravity, flux, class, seed)` kept under `sweep` for the doubling check")
    parser.add_argument("--near-file", default=None, help="slope: a pickle of `(partials, gravity, flux)` centers; `--count` bases are drawn around each (GEN.1894: the airs of the radiation sweep at which the table cooled the ground for twice the infrared gases)")
    parser.add_argument("--pair-boost", type=float, default=10.0, help="fit: how much more a doubled twin reading under its base air counts than the base air's own error (GEN.1854)")
    parser.add_argument("--unchanged-only", action="store_true", help="fit with --distill: hold only the airs the effective humidity cannot change (no water, no methane; `humidity_changed`): a vapor or methane air the model was not asked about is left out, never held at the old answer")
    parser.add_argument("--distill", action="store_true", help="fit with --start: an air the model was not asked about takes the starting file's answer")
    args = parser.parse_args()
    os.makedirs(args.work, exist_ok=True)
    {"sample": sample, "designed": designed, "wet": wet, "twin": twin, "slope": slope, "anchors": anchors, "envelope": envelope, "hot": envelope, "hazy": hazy, "cold": cold, "traces": traces, "earthtraces": earthtraces, "census": census_airs, "nullgas": nullgas, "solve": solve, "fit": fit, "validate": validate, "fixture": fixture}[args.step](args)


if __name__ == "__main__":
    main()
