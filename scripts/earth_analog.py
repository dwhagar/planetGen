#!/usr/bin/env python3
"""
The Earth analog as a standing script (TEST.726, moved from reports/class-m-audit-2026-11-12/earth_analog.py): an exact Earth put through the real generator many times, and
what comes out held against a stored baseline, so a change to the air, water, life or class code shows its effect on one world we know the answer for.

    python scripts/earth_analog.py run BLOCK N [--age GY] [--water W]                one JSON line per trial (the analysis form of the audit)
    python scripts/earth_analog.py baseline [--n 800] [--write]                      measure the baseline on main (the stored file is written only with --write)
    python scripts/earth_analog.py compare [--n 400] [--workers K]                   the numbers now against the baseline, for the train PR's body

The analog: a generated G2V system (seed 4001) supplies a rocky planet object; the star is set to the Sun (1 Msun, 3.828e26 W,
5772 K, age `--age`, default 4.6 Gy, snow line 2.7 AU) and the planet to Earth (late accretion 0.7 percent,
`impact_history.LATE_ACCRETED_PERCENT_EARTH`, set on the build record the air reads; the mantle's viscosity law and the
radiogenic content pinned (`_pin_interior`) so the generated planet leaves nothing of its own in them; 5.972e24 kg, 6371 km, 1 g,
5514 kg/m3, 1 AU, e 0.0167, metal 0.32, tilt 23.4, day 24 h). The planet's ring, oddities and moons are cleared
(`_clear_inherited`) and its tilt is carried through the generator's own steps (`_settle_tilt`). Each trial draws the bulk
water, then calls the system's own steps in the generator's order (`_generate`: the air, the prepared class, then the tail of
`planets.generate_spin`: day and night, field, dose, color, score; then `StarSystem._finish_planet`: the thermal history, the
final-age refresh, the class prepared (GEN.1745: it is read once, after the life), the star's induced field, the life, which
classes the body again itself) on a fresh copy of the planet, on its own draw seed `BLOCK * 100000 + i` (TEST.739;
`test_earth_analog.py` holds the order to the generator's source).
The Earth-water row (TEST.820) is the same planet with the Earth's own sea (`EARTH_WATER`), `EARTH_WATER_TRIALS` trials, stored
in the baseline file as `earth_rows` and printed under `compare` with the Earth's 288 K and 101 kPa beside it: the sampled rows
draw each trial's water, so their median is not the Earth's.
`--water` is `sample` (default: `delivered_water.sample_fraction` at 1 AU and a 2.7 AU snow line), a Bern class (`low`, `high`,
`dry`, `rich`), or a fixed bulk water mass fraction.

The comparison is paired: trial i draws the same seed in the baseline and now, so with no change to the generator every trial
comes out the same and the table shows no movement. It is not a gate and never blocks a train; its numbers are what the items
that move the Earth analog (GEN.1581, 1584, 1585, 1586) quote before and after. The baseline file is
`scripts/data/earth_analog_baseline.json`; a train that changes the numbers on purpose renews it with `baseline --write`.

`baseline` and `compare` spread the trials over `--workers` processes (default: one per core) in chunks of `CHUNK`. The script
puts the checkout's `src` first on the import path.
"""

import argparse
import collections
import json
import multiprocessing
import os
import statistics
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
"""str: The repository root; its `src` folder goes first on the import path."""
sys.path.insert(0, os.path.join(ROOT, "src"))

BASELINE_PATH = os.path.join(ROOT, "scripts", "data", "earth_analog_baseline.json")
"""str: The stored baseline: the sampled rows and the Earth-water rows of main, with the commit that made them."""
BLOCK = 1
"""int: The block of trial seeds `baseline` and `compare` use: trial i draws on `BLOCK * 100000 + i`."""
AGE_GY = 4.6
"""float: The star's age, Gyr (`run` takes another with `--age`)."""
DISTANCE_STEP_AU = 1e-9
"""float: How far each trial moves the planet's orbit (AU), so its oddity streams differ from trial to trial (GEN.1646); about
1e-9 of the orbit, far under anything the air or the climate reads."""
CHUNK = 25
"""int: Trials per work unit when the run is spread over workers."""
EARTH_WATER = 2.3e-4
"""float: The bulk water mass fraction of the Earth's own sea (TEST.820): 1.4e21 kg of ocean over 5.972e24 kg. The default
analog draws each trial's water (`sample`), and the median draw holds less sea than the Earth's, so its median is not the
Earth's; the Earth-water row holds it fixed."""
EARTH_WATER_TRIALS = 140
"""int: The trials of the Earth-water row (stored in the baseline file beside the sampled rows, and measured again by
`compare`). The Earth copy's nitrogen varies 30-fold between trials (GEN.1831), so the median of 48 reaches 96 kPa about 19
percent of the time: about 140 trials make its median steady, and the comparison is paired (the same trial seeds then and
now)."""
EARTH_TARGET = {"temperature_k": 288.0, "pressure_kpa": 101.3}
"""dict: What the Earth-water row is held against: the Earth's mean surface temperature and sea-level pressure. The row is not
yet at them (GEN.1829: the nitrogen is about 17 kPa high; GEN.1830 moved the temperature to 286.5 K); the stored rows hold what
main gives, so a change moves them and nothing else does."""

GROUPS = {"gravity": ["gravity_g"], "pressure": ["pressure_pa"], "O2": ["o2_partial_pa"], "CO2": ["co2_partial_pa"], "gases": ["reducing_share", "share_h2", "share_so2"],
          "T_mean": ["temperature_k"], "T_extremes": ["hottest_region_k", "coldest_region_k", "night_temperature_k", "wet_bulb_c"], "cover": ["ocean_fraction"],
          "water_phase": ["phase_water"]}
"""dict: The conditions of Class M, by the name of the group a failing one is counted under."""


def _setup(age_gy):
    """The Earth analog planet and Class M, built once per process."""
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.build_record import record_of
    from planetgen.generation.system import StarSystem
    from planetgen.physics import class_fit, impact_history
    from planetgen.util import draw

    config = SystemConfig()
    config.PLANETS = True
    config.STAR_TYPE = "G2V"
    with draw.bound(4001):
        system = StarSystem(system_config=config)
    star = system.stars[0]
    planet = [body for body in system.all_planets if body.body_type == "t" and not body.is_moon][0]
    star.age, star.mass, star.luminosity, star.temperature = age_gy, 1.989e30, 3.828e26, 5772
    for name, value in (("radius", 6.957e5), ("snow_line_au", 2.7)):
        if hasattr(star, name):
            setattr(star, name, value)
    planet.mass, planet.radius, planet.gravity, planet.density, planet.distance, planet.eccentricity = 5.972e24, 6371.0, 1.0, 5514, 1.0, 0.0167
    planet.ice_mass_fraction = planet.envelope_mass_fraction = 0.0
    planet.primary_mass_kg, planet._star_distance_au, planet.formation_distance_au = star.mass, 1.0, 1.0
    planet.rotation_period_hours, planet.axial_tilt_deg = 24.0, 23.4
    # What the air reads (TEST.820; the line that stood here set an attribute nothing read, so the planet kept its system's own
    # 3.0, six times the Earth's veneer; [R4598] gives 0.5 to 0.8).
    record_of(planet).late_accreted_percent = impact_history.LATE_ACCRETED_PERCENT_EARTH
    _pin_interior(planet)
    _clear_inherited(planet)
    _settle_tilt(planet, star)
    return planet, [c for c in class_fit.CLASSES if c.letter == "M"][0]


def _water(water):
    """The bulk water mass fraction of one trial: `sample` draws it (`delivered_water.sample_fraction` at 1 AU and a 2.7 AU snow
    line), a Bern class draws it log-uniform inside the class's range, and anything else is read as the fraction itself."""
    from planetgen.physics import delivered_water
    from planetgen.util import draw
    from planetgen.util.random import log_uniform

    if water == "sample":
        return delivered_water.sample_fraction(1.0, 1.0 / 2.7)
    if water in delivered_water.CLASSES:
        low, high = delivered_water.bracket(water)
        return log_uniform(low, high, rng=draw)
    return float(water)


def _pin_interior(planet):
    """TEST.820: the fields the generated planet carries into the Earth analog that move the air and mean nothing for the Earth
    (a swap of the mantle's viscosity law alone moved the median pressure from 102 to 137 kPa), set to fixed values.
    The mantle's `eta0` and `Ea` are the middle of the ranges the generator draws them from
    (`tuning.INTERIOR_VISCOSITY_PREFACTOR_RANGE_PA_S`, `INTERIOR_ACTIVATION_RANGE_KJ_MOL`, [R1716]: the draw is uniform, so the
    middle is its median, and no Earth value is in the generator); the potassium, thorium and uranium at formation are the bulk
    silicate Earth's (`radiogenic.BULK_SILICATE_EARTH`) at the formation mix, and the aluminum-26 ratio is the Solar System's
    (`radiogenic.SOLAR_AL26_RATIO`)."""
    from planetgen import tuning
    from planetgen.physics import radiogenic

    planet.mantle_eta0_pa_s = sum(tuning.INTERIOR_VISCOSITY_PREFACTOR_RANGE_PA_S) / 2.0
    planet.mantle_activation_kj_mol = sum(tuning.INTERIOR_ACTIVATION_RANGE_KJ_MOL) / 2.0
    k_now, th_now, u_now = radiogenic.BULK_SILICATE_EARTH
    planet.c_k0_ppm = k_now * radiogenic.formation_mix("K")[1]
    planet.c_th0_ppm = th_now * radiogenic.formation_mix("Th")[1]
    planet.c_u0_ppm = u_now * radiogenic.formation_mix("U")[1]
    planet.al26_ratio = radiogenic.SOLAR_AL26_RATIO


def _settle_tilt(planet, star):
    """GEN.1921: the tilt the setup overwrote, carried through the generator's own steps in place of the values the seed's
    planet left: the year of its new orbit (`period`, the pull of the star on the bulge reads it), the spin axis turned to the
    tilt about the orbit's normal and the polar circle and day shares that follow it (`planets._retilt`, which draws nothing),
    and the range the tilt wanders over (`planets.settle_obliquity`: the torque of the star and of the planet's moons on its
    bulge against the other planets' pull on its orbit; the analog has no sibling and no moon, so the law gives it no wander and
    a body that is free to keep 23.4 degrees; it does not redraw a tilt that is not in a chaotic zone)."""
    from planetgen.physics import planets, spin

    planet.period = (planet.distance ** 3 / (star.mass / 1.989e30)) ** 0.5
    planets._retilt(planet, spin.spin_axis_of(planet), planet.axial_tilt_deg)
    planets.settle_obliquity([planet], star.mass)


def _clear_inherited(planet):
    """TEST.869: the fields the generated planet carries into the Earth analog that the Earth lacks, cleared. The system of seed
    4001 gives the body its ring (a narrow ring of a disrupted moon, optical depth 0.4, which shades the surface and kept the
    cold extreme of the Earth-water row over class M's bound until GEN.1911 reshuffled that system and the ring went: 53 to 38
    class M of 140, GEN.1923) and its oddities (a tilt row, W1, or a pole-to-pole obliquity range in other draws); the Earth has
    neither. Its moons are cleared too (GEN.1992: a moon the system drew moved the trials by 90 K through its tide, so the
    analog keeps none, and the baseline holds the Earth with no moon at all). What is left of the planet's own, none of which
    the checks read: the orbit's node and inclination, the spin axis, the life ages."""
    for name in [name for name in vars(planet) if name.startswith("ring_")]:
        setattr(planet, name, None)
    planet.oddities = []
    # GEN.1992: seed 4001's planet drew a giant-impact moon of 0.6 lunar masses at 0.47 of the Moon's distance after GEN.1992
    # slice b reshuffled that system, and its tide alone took the Earth-water trials from 278 to 372 K and 190 to 437 kPa; the
    # analog is the Earth with no body of the system's drawing.
    planet.moons, planet.fallen_moons = [], None


def _generate(planet):
    """The steps the generator runs on a rocky planet, in its order, on one body (TEST.739): `Planet.__init__` (the air, the
    prepared class), the tail of `planets.generate_spin` (the spin itself is held at the Earth's), then
    `StarSystem._finish_planet`. The light the life step reads (`energy_flux_w_m2`) is written by the dose and score steps, so
    the order is the result. `test_earth_analog.py` compares these calls with the generator's source."""
    from planetgen.generation import life
    from planetgen.physics import body_colour, daylight, habitability_world, interior_heat, magnetism, planets, radiation

    planets.calculate_atmospheric_conditions(planet)
    planets.prepare_class(planet)
    daylight.generate(planet)
    magnetism.generate_field(planet, interior_heat.core_of(planet))
    radiation.generate_dose(planet)
    body_colour.generate(planet)
    habitability_world.generate(planet, planets.internal_heat_flux_w_m2(planet))
    interior_heat.update_heat(planet)
    planets.refresh_at_final_age(planet)
    planets.prepare_class(planet)
    magnetism.generate_stellar_induction(planet)
    life.apply_life_data(planet)


def trials(block, start, count, age_gy=AGE_GY, water="sample", full=False):
    """Trials `start` to `start + count - 1` of `block` as rows. A row holds the water, the class, the hydrosphere, the
    temperature (K), the pressure (Pa), the ocean cover, the life class and the groups of Class M's conditions that fail; `full`
    adds the classifier's quantities (the form of `run`). A trial that raises holds `error`, cut to 120 characters."""
    import copy

    from planetgen.physics import atmosphere, class_fit
    from planetgen.util import draw

    planet0, class_m = _setup(age_gy)
    to_group = {quantity: group for group, quantities in GROUPS.items() for quantity in quantities}
    rows = []
    for i in range(start, start + count):
        planet = copy.deepcopy(planet0)      # a fresh body per trial: nothing of the trial before is left on it
        with draw.bound(block * 100000 + i):
            # GEN.1547: the air keys on the formation distance, so it moves with the distance; GEN.1646: the oddities' streams
            # are keyed on the body (`oddities.body_key`: star, distance, mass), so one reused planet drew every trial's second
            # climate branch from one stream.
            planet.formation_distance_au = planet.distance = 1.0 + i * DISTANCE_STEP_AU
            planet.water_mass_fraction = _water(water)
            planet.__dict__.pop("_formation_fractions", None)
            # The Earth's make-up: 32 percent metal, no ice and no envelope, and rock for the rest.
            planet.metal_mass_fraction, planet.ice_mass_fraction, planet.envelope_mass_fraction = 0.32, 0.0, 0.0
            planet.rock_mass_fraction = 1 - 0.32 - planet.water_mass_fraction
            row = {"i": i, "w": planet.water_mass_fraction}
            try:
                _generate(planet)
            except Exception as error:      # a trial that raises is a finding, kept in the row
                row["error"] = f"{type(error).__name__}: {error}"[:120]
                rows.append(row)
                continue
        found = class_fit._found(planet)
        chosen = class_fit.classify(planet)
        failing = sorted({to_group[c["quantity"]] for c in class_m.when if class_fit.membership(c, found) < 1.0})
        row.update(cls=chosen.letter, hyd=planet.hydrosphere, T=round(planet.surface_temperature, 1), P=round(planet.atmospheric_pressure, 1), oc=round(planet.ocean_fraction, 3),
                   life_class=planet.life_class, fails=failing)
        if full:
            row.update(match=chosen.match, runner=chosen.runner_up, stage=planet.life_stage, o2=found["o2_partial_pa"], co2=found["co2_partial_pa"], g=planet.gravity,
                       hot=found["hottest_region_k"], cold=found["coldest_region_k"], night=found["night_temperature_k"], wetbulb=found["wet_bulb_c"], albedo=planet.bond_albedo,
                       G=planet.greenhouse_factor, gas={k: round(v, 1) for k, v in atmosphere.gas_partials_pa(planet).items() if v >= 1.0})
        rows.append(row)
    return rows


def _job(job):
    """`trials` of one `(block, start, count, age_gy, water)` job, for the process pool."""
    return trials(*job)


def measure(n, workers=None, block=BLOCK, age_gy=AGE_GY, water="sample"):
    """The first `n` trials of `block`, in chunks of `CHUNK` over `workers` processes (default: the cores; run here when there
    is one chunk or `workers` is 1), in trial order."""
    jobs = [(block, start, min(CHUNK, n - start), age_gy, water) for start in range(0, n, CHUNK)]
    if len(jobs) == 1 or workers == 1:
        parts = [_job(job) for job in jobs]
    else:
        with multiprocessing.get_context("fork").Pool(min(workers or os.cpu_count() or 1, len(jobs))) as pool:
            parts = pool.map(_job, jobs, chunksize=1)
    return [row for part in parts for row in part]


def summarize(rows):
    """The numbers of a set of rows: the trials, the classes, the hydrospheres, the temperature bins (under 258 K, 258 to 343 K,
    over 343 K), the medians and how often each group of Class M's conditions fails."""
    good = [r for r in rows if "error" not in r]
    temperature_bin = lambda t: "<258 K" if t < 258 else "258-343 K" if t <= 343 else ">343 K"   # noqa: E731
    return {"trials": len(rows), "errors": len(rows) - len(good),
            "classes": dict(collections.Counter(r["cls"] for r in good)), "hydrosphere": dict(collections.Counter(r["hyd"] for r in good)),
            "temperature": dict(collections.Counter(temperature_bin(r["T"]) for r in good)),
            "median_pressure_kpa": round(statistics.median(r["P"] for r in good) / 1000.0) if good else None,
            "median_temperature_k": round(statistics.median(r["T"] for r in good)) if good else None,
            "m_fails": {group: sum(1 for r in good if group in r["fails"]) for group in GROUPS}}


def summarize_earth(rows):
    """The Earth-water row's numbers: the trials, the median temperature (K), pressure (kPa) and ocean cover, how many are
    Class M, and the median's distance from the Earth's (`EARTH_TARGET`)."""
    good = [r for r in rows if "error" not in r]
    if not good:
        return {"trials": len(rows), "errors": len(rows)}
    temperature, pressure = statistics.median(r["T"] for r in good), statistics.median(r["P"] for r in good) / 1000.0
    return {"trials": len(rows), "errors": len(rows) - len(good), "median_temperature_k": round(temperature, 1), "median_pressure_kpa": round(pressure, 1),
            "median_ocean_cover": round(statistics.median(r["oc"] for r in good), 3), "class_m": sum(1 for r in good if r["cls"] == "M"),
            "temperature_gap_k": round(temperature - EARTH_TARGET["temperature_k"], 1), "pressure_gap_kpa": round(pressure - EARTH_TARGET["pressure_kpa"], 1)}


def earth_water_text(baseline, rows):
    """The Markdown of the Earth-water row: the stored rows (when the baseline has them) against `rows` measured now, the
    Earth's own numbers, and the paired change over the trials both have."""
    now = summarize_earth(rows)
    then = summarize_earth(baseline.get("earth_rows") or [])
    lines = [f"Earth's own water (bulk water fraction {EARTH_WATER}, {now['trials']} trials), held against the Earth's {EARTH_TARGET['temperature_k']:.0f} K and {EARTH_TARGET['pressure_kpa']:.0f} kPa:", "",
             "| measure | baseline | now | Earth |", "|---|---|---|---|"]
    for key, title, earth in (("median_temperature_k", "median temperature K", f"{EARTH_TARGET['temperature_k']:.0f}"), ("median_pressure_kpa", "median pressure kPa", f"{EARTH_TARGET['pressure_kpa']:.0f}"),
                              ("median_ocean_cover", "median ocean cover", "0.71"), ("class_m", "trials in Class M", "")):
        lines.append(f"| {title} | {then.get(key, 'none')} | {now.get(key, 'none')} | {earth} |")
    before = {r["i"]: r for r in baseline.get("earth_rows") or [] if "error" not in r}
    paired = [(r["T"] - before[r["i"]]["T"], (r["P"] - before[r["i"]]["P"]) / 1000.0) for r in rows if "error" not in r and r["i"] in before]
    if paired:
        lines += ["", f"Paired change over the {len(paired)} trials both have: temperature {statistics.mean(t for t, _p in paired):+.1f} K, pressure {statistics.mean(p for _t, p in paired):+.1f} kPa (mean of now minus then)."]
    return "\n".join(lines)


def git_head():
    """The short hash of the checkout's HEAD, or "unknown" when git gives none."""
    done = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=False)
    return done.stdout.strip() or "unknown"


def load_baseline(path=None):
    """The stored baseline (`BASELINE_PATH`, or `path`)."""
    with open(path or BASELINE_PATH, encoding="utf-8") as handle:
        return json.load(handle)


def compare_text(baseline, rows):
    """The Markdown for the train PR's body: the baseline's first `len(rows)` trials against `rows`, then the trials whose
    class changed."""
    n = len(rows)
    then_rows = [r for r in baseline["rows"] if r["i"] < n]
    then, now = summarize(then_rows), summarize(rows)

    def counts(key, labels):
        return [(label, then[key].get(label, 0), now[key].get(label, 0)) for label in labels]

    lines = [f"Earth analog: {n} trials (seeds {baseline['block']}xxxxx, star age {baseline['age_gy']} Gy), baseline made on {baseline['made_on']}; paired draws, so no change to the generator moves nothing.", "",
             "| measure | baseline | now |", "|---|---|---|"]
    for key, title in (("classes", "class"), ("hydrosphere", "hydrosphere"), ("temperature", "surface temperature")):
        labels = sorted(set(then[key]) | set(now[key]), key=lambda label: -(then[key].get(label, 0) + now[key].get(label, 0)))
        for label, before, after in counts(key, labels):
            lines.append(f"| {title} {label} | {before} | {after}{'' if before == after else f' ({after - before:+d})'} |")
    lines.append(f"| median pressure kPa | {then['median_pressure_kpa']} | {now['median_pressure_kpa']} |")
    lines.append(f"| median temperature K | {then['median_temperature_k']} | {now['median_temperature_k']} |")
    for group in GROUPS:
        before, after = then["m_fails"][group], now["m_fails"][group]
        if before or after:
            lines.append(f"| trials failing Class M's {group} | {before} | {after}{'' if before == after else f' ({after - before:+d})'} |")
    if now["errors"] != then["errors"]:
        lines.append(f"| trials that raised | {then['errors']} | {now['errors']} |")
    before_by_i = {r["i"]: r for r in then_rows}
    moves = collections.Counter((before_by_i[r["i"]]["cls"], r["cls"]) for r in rows
                                if "error" not in r and r["i"] in before_by_i and "error" not in before_by_i[r["i"]] and before_by_i[r["i"]]["cls"] != r["cls"])
    lines.append("")
    lines.append("Trials that changed class: " + (", ".join(f"{a} to {b} {count}" for (a, b), count in moves.most_common()) if moves else "none") + ".")
    return "\n".join(lines)


def report(n=400, workers=None):
    """`compare_text` for the stored baseline, measured now, then the Earth-water row; a missing baseline or any failure is a
    sentence, never an exception (this never blocks a train)."""
    try:
        baseline = load_baseline()
        text = compare_text(baseline, measure(min(n, len(baseline["rows"])), workers, baseline["block"], baseline["age_gy"], baseline["water"]))
        return text + "\n\n" + earth_water_text(baseline, measure(EARTH_WATER_TRIALS, workers, baseline["block"], baseline["age_gy"], EARTH_WATER))
    except Exception as error:
        return f"Earth analog: not run ({type(error).__name__}: {error})"


def command_run(args):
    """`run`: prints one JSON line per trial of the block, in the full form."""
    for row in trials(args.block, 0, args.n, args.age, args.water, full=True):
        print(json.dumps(row), flush=True)


def command_baseline(args):
    """`baseline`: measures the sampled rows and the Earth-water row on this checkout and prints their summaries; with
    `--write`, stores them as the baseline."""
    rows = measure(args.n, args.workers)
    earth_rows = measure(EARTH_WATER_TRIALS, args.workers, BLOCK, AGE_GY, EARTH_WATER)
    document = {"made_on": git_head(), "block": BLOCK, "age_gy": AGE_GY, "water": "sample", "rows": rows, "earth_water": EARTH_WATER, "earth_rows": earth_rows}
    print(json.dumps(summarize(rows), indent=1))
    print(json.dumps(summarize_earth(earth_rows), indent=1))
    if args.write:
        os.makedirs(os.path.dirname(BASELINE_PATH), exist_ok=True)
        with open(BASELINE_PATH, "w", encoding="utf-8") as handle:
            json.dump(document, handle, separators=(",", ":"))
            handle.write("\n")
        print(f"wrote {BASELINE_PATH}")


def command_compare(args):
    """`compare`: prints the report."""
    print(report(args.n, args.workers))


def main(argv=None):
    """The three commands; the help text's description is the module text's first line."""
    parser = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run")
    run.add_argument("block", type=int)
    run.add_argument("n", type=int)
    run.add_argument("--age", type=float, default=AGE_GY)
    run.add_argument("--water", default="sample")
    run.set_defaults(func=command_run)
    base = sub.add_parser("baseline")
    base.add_argument("--n", type=int, default=800)
    base.add_argument("--workers", type=int, default=None)
    base.add_argument("--write", action="store_true")
    base.set_defaults(func=command_baseline)
    compare = sub.add_parser("compare")
    compare.add_argument("--n", type=int, default=400)
    compare.add_argument("--workers", type=int, default=None)
    compare.set_defaults(func=command_compare)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
