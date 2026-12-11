# planetgen/generation/plausibility.py

"""
Physical-plausibility anomaly finder.

The original ask was a "Future ideas" entry of the TODO list ("Physical-plausibility
test suite (anomaly finder)"). This module is the reusable engine; the
`src/tests/physical_plausibility_cli.py` script is the CLI wrapper for running a
large batch and reading a human report, and `tests/test_physical_plausibility.py`
is the pytest wrapper around the hard-invariant half of it, a normal test of the
suite (its batch is small). Splitting it this way answered the TODO's open question directly:

    "whether this lives in tests/ as a slow/opt-in suite or as a separate
    standalone script"

...with "both, for different halves of the job": a large statistical batch
run producing a report meant for a human to read doesn't fit naturally into
a pass/fail assertion, but a set of always-true hard invariants absolutely
should be a regression-gating test. See the two-tier design below.

Two-tier "sane range" design
-----------------------------
1. Hard physical invariants: always true, and either analytically derived
   from the generator's own declared limits (the lightest planet
   `tuning.PLANET_MIN_MASS_KG`, the heaviest terrestrial body, the density
   bounds `bulk_draw.DENSITY_BOUNDS_G_CM3`, etc), or simple non-negotiable
   physical facts (a temperature or pressure can't be negative or
   non-finite). Surface gravity is `G M / R^2`, least for the lightest,
   loosest body and greatest for the heaviest, densest one, so
   `theoretical_gravity_bounds_g` below evaluates those corners per kind of
   body rather than hand-picking a number. Any generated value outside
   these bounds is unambiguously a bug (in the generator, or in this
   derivation; either way worth reporting). These gate the pytest test.

2. Statistical outliers: for surface_temperature and atmospheric_pressure,
   no such closed-form bound is tractable (both depend on the host star's
   luminosity, orbital distance, a randomized albedo, and a greenhouse
   factor derived from randomized atmospheric composition). Sane ranges for
   these are instead derived from a large generated sample's own
   distribution, per planet class, using Tukey's fences (values beyond
   `k * IQR` outside the inter-quartile range, k=3.0, the conservative
   "far outlier" convention rather than the more trigger-happy k=1.5,
   since host stars are deliberately sampled across the whole main-sequence
   spectral range and some real, non-buggy spread is expected). These are
   reported for human review, not asserted to be zero: doing that would
   reintroduce exactly the kind of band-aid the old Class M/P clamps of
   `physics/planets.py` used to be.

Host star sampling ("per star class where relevant")
------------------------------------------------------
Rather than a single fixed G2V host star (as tests/test_planets.py uses,
reasonably, for deterministic regression checks), each sample draws its host
star's spectral type from a broad main-sequence (Yerkes V) grid spanning
O..M. This is what makes the tool able to catch a bug that only manifests
for certain host star classes, e.g. a greenhouse-effect blowup that only
shows up for a hot, luminous primary. Evolved (non-V) Yerkes classes are
deliberately excluded here: their far larger luminosity swings would
dominate a class's temperature distribution with real (not buggy) variance,
and tests/test_star_matrix.py already exhaustively sanity-checks star
physical properties across every spectral/Yerkes combination.
"""

import math
import statistics
from collections import defaultdict

from planetgen.physics import bulk_draw
from planetgen.physics import hosting_gate
from planetgen.physics import constants as pc
from planetgen.physics import mass_boundaries
from planetgen.physics import relations
from planetgen import tuning as prog_c
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.util import draw
from planetgen.physics import unit_registry as units

# The unit converters the bounds need, looked up once when the module loads.
_kg_to_mearth = units.converter("kg", "Mearth")
_mearth_to_kg = units.converter("Mearth", "kg")

_km_to_m = units.converter("km", "m")

ZONE_CHARS = "hec"
"""str: The zones a full sample covers (`distance_for_zone`): `h` hot (inside the habitable zone), `e` the habitable zone,
`c` cold (outside it)."""

# The host stars a sample draws from: main-sequence only, spanning the full spectral range, several subclasses
# per letter so temperature/luminosity aren't fixed to one boundary value (`HOST_STAR_TYPES`, every letter with
# every subclass, `O0V` to `M9V`).
SPECTRAL_CLASSES = ("O", "B", "A", "F", "G", "K", "M")
SUBCLASSES = (0, 3, 5, 7, 9)
HOST_STAR_TYPES = tuple(f"{spec}{sub}V" for spec in SPECTRAL_CLASSES for sub in SUBCLASSES)

MAX_SAMPLE_ATTEMPTS = 200
"""int: How many bodies `generate_sample` draws for one that has the class it was asked for."""

# The physical quantities this tool checks. surface_temperature and
# atmospheric_pressure are the two the atmospheric-pressure unit bug
# ([5.3.0], see CHANGELOG.md) actually broke; gravity is included because
# it's the other quantity the old Class M/P clamps used to paper
# over; scale_height is included as a cheap extra since it feeds directly
# into the pressure calculation; density is included because gas giants'
# core/atmosphere density blend (`generate_planet_properties` in
# `physics/planets.py`) is a separate source of implausible values from the
# gravity/pressure issues above, and gravity outliers alone don't distinguish "gravity is
# high because the planet is big" from "gravity is off because density is
# off."
STATISTICAL_METRICS = ("surface_temperature", "atmospheric_pressure", "gravity", "scale_height", "density")


def distance_for_zone(star, zone):
    """
    Picks an orbital distance (AU) that lands in `zone` for `star`, mirroring
    tests/test_planets.py's `distance_for_zone` so generation here matches
    already-proven-valid usage of `Planet`.
    """
    inner, outer = star.habitable_zone
    if zone == 'h':
        return inner * 0.5
    if zone == 'c':
        return outer * 2.0
    return (inner + outer) / 2.0


GIANT_RADIUS_KM_BOUNDS = (10000.0, 200000.0)
"""tuple: The smallest and largest radius a giant can have (a Neptune-like body of ten Earth masses; a hot, inflated gas giant), km."""
GIANT_MASS_EARTH_BOUNDS = (10.0, _kg_to_mearth(mass_boundaries.kg("deuterium_burning_limit")))
"""tuple: The lightest and heaviest giant, Earth masses (the core-critical mass; the 13 Jupiter-mass limit)."""
TERRESTRIAL_MAX_RADIUS_KM = 40000.0
"""float: The largest radius a terrestrial body has (a 20 Earth-mass water world is about 25,000 km), km."""


def theoretical_gravity_bounds_g(body_type):
    """
    Analytically-derived (min, max) surface gravity in Earth g's for a body of `body_type` (`'t'` or `'g'`).

    Derivation: `g = G * mass / radius^2`. A terrestrial body's least is the lightest planet or moon (the least of
    `tuning.PLANET_MIN_MASS_KG`, `tuning.MOON_MIN_MASS_KG` and a small body's lightest satellite, the hosting gate's
    floor-sized one, GEN.1996) at the lowest density (`bulk_draw.DENSITY_BOUNDS_G_CM3`); its greatest `g = (4/3) * pi * G * density * radius`, linear in radius and
    density, is the largest radius at the highest density. A giant's radius comes from its mass, heavy elements, starlight and
    age, so the bounds are the ones no radius law passes: least for the lightest mass at the largest radius, greatest for the
    heaviest mass at the smallest.

    Returns:
        tuple: (min_gravity_g, max_gravity_g).
    """
    if body_type == "g":
        low_earth, high_earth = GIANT_MASS_EARTH_BOUNDS
        low_r, high_r = (_km_to_m(r) for r in GIANT_RADIUS_KM_BOUNDS)
        return (relations.surface_gravity(_mearth_to_kg(low_earth), high_r) / pc.EARTH_GRAVITY,
                relations.surface_gravity(_mearth_to_kg(high_earth), low_r) / pc.EARTH_GRAVITY)
    min_d, max_d = bulk_draw.DENSITY_BOUNDS_G_CM3
    mass = min(prog_c.PLANET_MIN_MASS_KG, prog_c.MOON_MIN_MASS_KG, hosting_gate.smallest_satellite_mass_kg())      # GEN.1996: the lightest moon is a small body's share of its mass, which cannot go under the hosting gate's floor-sized satellite
    radius = (3 * mass / (4 * math.pi * min_d * 1000)) ** (1 / 3)
    least = relations.surface_gravity(mass, radius) / pc.EARTH_GRAVITY
    greatest = (4 / 3) * math.pi * pc.G * max_d * 1000 * _km_to_m(TERRESTRIAL_MAX_RADIUS_KM) / pc.EARTH_GRAVITY
    return least, greatest


def generate_sample(zone, n, include_moons=True, wanted_class=None):
    """
    Generates `n` independent planets in zone `zone`, each orbiting a
    freshly-generated host star whose spectral type is drawn uniformly
    from `HOST_STAR_TYPES`. With `wanted_class`, each is drawn again (up
    to `MAX_SAMPLE_ATTEMPTS` times, host star included) until its derived
    class is that one, and the last draw is kept when none is.

    Draws from the `draw` stream in force (one bound with `draw.bound`, else
    the process's run stream, which `draw.set_run_seed` seeds), so binding or
    seeding one first makes a sample repeatable (GEN.39: generation no longer
    reseeds itself from `secrets`).

    Args:
        zone (str): Zone character ('h', 'e', 'c').
        n (int): Number of independent planets to generate.
        include_moons (bool): If True (default), also generates each
            planet's moons (via the normal random chance) and includes
            their metrics in the returned records, tagged `is_moon=True`.
        wanted_class (str, optional): The class every planet should have.

    Returns:
        list[dict]: One record per generated body (planet, plus any moons).
    """
    records = []
    for _ in range(n):
        for _attempt in range(MAX_SAMPLE_ATTEMPTS if wanted_class else 1):
            star_type = draw.choice(HOST_STAR_TYPES)
            cfg = SystemConfig()
            cfg.STAR_TYPE = star_type
            star = Star(cfg)
            distance = distance_for_zone(star, zone)
            planet = Planet(cfg, star, star.habitable_zone, distance, moon_count=None if include_moons else 0)
            if wanted_class is None or planet.planet_class == wanted_class:
                break
        records.append(_extract_record(planet, star_type, is_moon=False))
        for moon in planet.moons:
            records.append(_extract_record(moon, star_type, is_moon=True))
    return records


def _extract_record(body, star_type, is_moon):
    """One body's row of a sample: its class, zone, host star type, kind and whether it has an atmosphere, and the
    quantities the hard invariants and `STATISTICAL_METRICS` read."""
    return {
        "planet_class": body.planet_class,
        "zone": body.zone,
        "star_type": star_type,
        "star_spectral_class": star_type[0],
        "is_moon": is_moon,
        "body_type": body.body_type,
        "has_atmosphere": body.atmosphere != "None",
        "gravity": body.gravity,
        "surface_temperature": body.surface_temperature,
        "atmospheric_pressure": body.atmospheric_pressure,
        "scale_height": body.scale_height,
        "density": body.density,
        "mass": body.mass,
        "radius": body.radius,
        "distance": body.distance,
    }


def check_hard_invariants(record):
    """
    Checks the always-true physical invariants for one record.

    Returns:
        list[str]: Human-readable descriptions of any violated invariant
            (empty if none).
    """
    issues = []

    gravity = record["gravity"]
    if not math.isfinite(gravity) or gravity <= 0:
        issues.append(f"gravity={gravity!r} is not a finite, positive value")
    else:
        lo, hi = theoretical_gravity_bounds_g(record["body_type"])
        # 1% margin for floating-point slack in the corner-evaluation above,
        # not a physical fudge factor.
        margin = 0.01
        if not (lo * (1 - margin) <= gravity <= hi * (1 + margin)):
            issues.append(
                f"gravity={gravity:.4f}g outside theoretical range "
                f"[{lo:.4f}, {hi:.4f}]g analytically derived for a body of type "
                f"{record['body_type']!r}"
            )

    temperature = record["surface_temperature"]
    if not math.isfinite(temperature) or temperature <= 0:
        issues.append(f"surface_temperature={temperature!r} is not a finite, positive value (Kelvin)")

    pressure = record["atmospheric_pressure"]
    if not math.isfinite(pressure) or pressure < 0:
        issues.append(f"atmospheric_pressure={pressure!r} is not a finite, non-negative value (Pa)")

    if record["has_atmosphere"]:
        scale_height = record["scale_height"]
        if not math.isfinite(scale_height) or scale_height <= 0:
            issues.append(f"scale_height={scale_height!r} is not finite/positive despite having an atmosphere")
    else:
        if pressure != 0.0:
            issues.append(f"atmospheric_pressure={pressure!r} but the body has no atmosphere")

    return issues


def iqr_bounds(values, k=3.0):
    """
    Tukey's-fences bounds (Q1 - k*IQR, Q3 + k*IQR) for `values`.

    k=3.0 (the conventional "far outlier" threshold, vs. the more
    trigger-happy k=1.5 "mild outlier" one) is used by default since host
    stars are deliberately sampled across the whole main-sequence spectral
    range, and some real spread from that is expected, not buggy.

    Returns:
        tuple: (lower_bound, upper_bound). `(-inf, inf)` if there aren't
            enough values (< 4) to compute quartiles meaningfully.
    """
    if len(values) < 4:
        return (-math.inf, math.inf)
    q1, _, q3 = statistics.quantiles(values, n=4, method="inclusive")
    iqr = q3 - q1
    return (q1 - k * iqr, q3 + k * iqr)


def analyze(records, metrics=STATISTICAL_METRICS, k=3.0):
    """
    Groups `records` by planet class and computes, per metric: summary
    statistics and a list of statistical (IQR-based) outliers, plus the
    hard-invariant violations for every record regardless of grouping.

    Returns:
        dict: `{planet_class: {"n", "hard_violations", "metrics": {metric:
            {"n", "min", "max", "mean", "median", "stdev", "iqr_bounds",
            "outlier_count", "outlier_fraction", "outlier_examples"}}}}`.
    """
    by_class = defaultdict(list)
    for record in records:
        by_class[record["planet_class"]].append(record)

    report = {}
    for cls, recs in sorted(by_class.items(), key=lambda item: (item[0] is None, item[0] or "")):    # a body with no letter is an Asteroid, last
        hard_violations = []
        for record in recs:
            issues = check_hard_invariants(record)
            if issues:
                hard_violations.append((record, issues))

        report[cls] = {
            "n": len(recs),
            "hard_violations": hard_violations,
            # scale_height is None for classes with no atmosphere (never set by calculate_atmospheric_conditions):
            # `metric_statistics` leaves those records out of the metric rather than treating None as an anomaly.
            "metrics": metric_statistics(recs, metrics, k),
        }
    return report


def metric_statistics(records, metrics, k=3.0):
    """
    The per-metric block of a plausibility report, shared with `phenomena_plausibility.analyze`: for each metric of
    `metrics` that any record has a finite value for, `{"n", "min", "max", "mean", "median", "stdev", "iqr_bounds",
    "outlier_count", "outlier_fraction", "outlier_examples"}`, the outliers being the records outside the IQR fence
    `iqr_bounds(values, k)`. A record with no value for a metric (missing, `None` or not finite) is left out of it.
    """
    report = {}
    for metric in metrics:
        values = [r[metric] for r in records if r.get(metric) is not None and math.isfinite(r[metric])]
        if not values:
            continue
        lo, hi = iqr_bounds(values, k=k)
        outliers = [r for r in records
                    if r.get(metric) is not None and math.isfinite(r[metric]) and not (lo <= r[metric] <= hi)]
        report[metric] = {
            "n": len(values),
            "min": min(values),
            "max": max(values),
            "mean": statistics.mean(values),
            "median": statistics.median(values),
            "stdev": statistics.stdev(values) if len(values) > 1 else 0.0,
            "iqr_bounds": (lo, hi),
            "outlier_count": len(outliers),
            "outlier_fraction": len(outliers) / len(records),
            "outlier_examples": outliers[:5],
        }
    return report


def format_metric_lines(lines, data, show_outlier_examples, example):
    """
    Appends one line per metric of `data["metrics"]` (an `analyze` entry) to `lines`, with the outlier example lines
    under it when `show_outlier_examples`: `example(metric, record)` writes the text after `e.g. metric=value`.
    Shared with `phenomena_plausibility.format_report`.
    """
    for metric, stats in data["metrics"].items():
        flag = " <-- outliers present" if stats["outlier_count"] else ""
        lines.append(
            f"  {metric}: min={stats['min']:.4g} max={stats['max']:.4g} "
            f"mean={stats['mean']:.4g} median={stats['median']:.4g} "
            f"stdev={stats['stdev']:.4g} "
            f"outliers={stats['outlier_count']}/{data['n']} "
            f"({stats['outlier_fraction']:.1%}){flag}"
        )
        if show_outlier_examples and stats["outlier_examples"]:
            for record in stats["outlier_examples"]:
                lines.append(f"      e.g. {metric}={record[metric]:.4g}{example(metric, record)}")


def run_full_sample(n_per_zone=100, include_moons=True):
    """
    Generates `n_per_zone` planets for every zone, across the full `HOST_STAR_TYPES` grid.

    Returns:
        list[dict]: All generated records (planets and, if `include_moons`,
            their moons).
    """
    records = []
    for zone in ZONE_CHARS:
        records.extend(generate_sample(zone, n_per_zone, include_moons=include_moons))
    return records


def format_report(report, show_outlier_examples=True):
    """
    Renders `analyze`'s output as a human-readable multi-line report string.
    """
    lines = []
    total_hard_violations = sum(len(v["hard_violations"]) for v in report.values())
    total_n = sum(v["n"] for v in report.values())
    lines.append(f"Physical-plausibility report: {total_n} bodies across {len(report)} planet classes.")
    lines.append(f"Hard-invariant violations: {total_hard_violations}")
    lines.append("")

    for cls, data in report.items():
        lines.append(f"=== Class {cls} (n={data['n']}) ===")
        if data["hard_violations"]:
            lines.append(f"  HARD INVARIANT VIOLATIONS: {len(data['hard_violations'])}")
            for record, issues in data["hard_violations"][:5]:
                lines.append(
                    f"    - star={record['star_type']} zone={record['zone']} is_moon={record['is_moon']}: "
                    + "; ".join(issues)
                )
        format_metric_lines(lines, data, show_outlier_examples,
                            lambda metric, r: f" (star={r['star_type']}, zone={r['zone']}, is_moon={r['is_moon']})")
        lines.append("")

    return "\n".join(lines)
