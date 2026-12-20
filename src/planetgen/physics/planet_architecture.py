# planetgen/physics/planet_architecture.py

"""
Planet architecture (GEN.728, GEN.729, GEN.730, GEN.828, GEN.829, GEN.920, docs/design/composition/planet-architecture.md)
==========================================================================================================================

How many planets a star has, where they sit and how heavy they are, from the star's disk alone. A pure law over the star and its disk;
it reads no class, writes none and draws only from the stream it is given.

1. **The disk.** A disk's solids scatter about the median of its star's mass (`DISK_SOLIDS_SCATTER_DEX`, [R0114]). A light
   disk builds nothing the size of a planet; a heavy one builds a chain. No coin flip decides whether a star has planets.
2. **The chain.** From an inner edge (a period near 5 days, [R3193, R3196]) outwards oligarchs form one feeding zone after another, each
   at the isolation mass (`formation.isolation_mass_kg`) and `separation` mutual Hill radii from the last (`OLIGARCH_SEPARATION_MEDIAN`,
   drawn per system). The outer disk has built less (`planet_mass.growth_limit_au`).
3. **The thinning.** Pu and Wu 2015 [R3621] integrated tight chains and fitted the chance that one survives: a pair of spacing
   `K` mutual Hill radii lasts `tau` orbits of its inner planet with probability `1 - exp(-x^2)`, `x = 0.5 K - 0.6 - 0.35 log10 tau`. Each
   pair of the chain gets an instability time drawn from that law; the earliest to go collides (the two merge, keeping their angular
   momentum), the new neighbours get new times, and the chain is thinned until no pair fails inside `SCULPT_AGE_YR`. What is left is
   the observed pattern: spacings clustered near 12 to 20 mutual Hill radii, fewer and heavier planets than the oligarchs.
4. **The gas.** A core of `GIANT_CORE_CRITICAL_MASS_EARTH` or more beyond the snow line may find gas (`planet_mass.gas_outcome`; the share that does falls in proportion to the star's mass below the Sun's, GEN.1336).
   A giant may then migrate in to a hot Jupiter orbit (`GIANT_MIGRATION_SHARE`, rising with [Fe/H] faster than giants do); the chain inside
   its new orbit is gone, which is why hot Jupiters rarely have companions [R4897].

The number of planets is the length of the list this returns. It replaces the uniform count between 0 and a ceiling, the uniform ratio
between 1.3 and 1.8 and the constant 0.4 survival share. Every constant is a row of the stand-in registry (section 6.36 of the gap
filling plan).

Use:

    architecture = build(star_mass_kg, snow_line_au, metal_ratio, fe_h, stream)
    for seed in architecture.planets: seed.distance_au, seed.mass_kg, seed.runaway, seed.merged
"""

import collections
import math

from planetgen import tuning
from planetgen.physics import bulk_structure, clearance_ledger, constants, orbit_elements, planet_kind, planet_mass, scatter as scatter_rule, unit_registry as units
from planetgen.util import draw

_kg_to_msun = units.converter("kg", "Msun")

_EARTH_KG = constants.EARTH_MASS_TO_KG
_G = constants.G
_DAY_S = 86400.0
_SOLAR_BLACKBODY_1AU_K = 278.3      # a blackbody at 1 AU from the Sun ([R2726: Table 10])
_YEAR_S = constants.SECONDS_PER_YEAR

SURVIVAL_K_OFFSET = 0.6
SURVIVAL_K_SLOPE = 0.5
SURVIVAL_LOG_TIME_SLOPE = 0.35
"""float: The three coefficients of Pu and Wu's survival law, `x = SLOPE K - OFFSET - LOG_TIME_SLOPE log10(tau)` ([R3621] eq. 11, READ).
They fitted 7-planet systems of 3 to 9 Earth masses round a Sun-like star, so the law is used well outside its range here (registry row)."""

SURVIVAL_K_MINIMUM = 1.2
SURVIVAL_K_MINIMUM_SLOPE = 0.7
"""float: Below `SURVIVAL_K_MINIMUM + SURVIVAL_K_MINIMUM_SLOPE log10(tau)` no system survives ([R3621] eq. 11)."""

MAX_LOG_TAU = 40.0
"""float: An instability time beyond this many decades of orbits is never (the draw is capped so the power cannot overflow)."""

Seed = collections.namedtuple("Seed", ("distance_au", "mass_kg", "core_kg", "runaway", "merged", "migrated", "formation_au", "eccentricity"), defaults=(0.0,))
"""One planet of the architecture: where it ends (`distance_au`), its mass, the solid core it grew from, whether it is a runaway giant,
how many oligarchs merged into it, whether it migrated in to a hot Jupiter orbit and where it formed (`formation_au`: the origin the
composition reads, the snow line it was born past) and its eccentricity (GEN.1797: drawn here, by the law of the planet it is, and held to what the planets inside it allow, so the spacing
pass finds it as the plan made it; 0 for a seed built by hand)."""

Lost = collections.namedtuple("Lost", ("chain_mass_kg", "merge_debris_kg", "merges", "capped_kg", "capped", "small", "swept", "thrown", "snow_line_au",
                                       "star_mass_kg", "stripped", "disk_time_yr"), defaults=(scatter_rule.DISK_LIFETIME_YR,))
"""What the build lost, raw, for `losses` to class: the chain's whole mass in kilograms (what the planets and the losses must add up to), the mass
the merges did not keep and their number, the mass the core cap of a planet without gas cut off and the number of planets cut, the chain bodies
below the planet minimum as `[distance_au, mass_kg]`, the planets a giant swept as `(seed, giant)`, the planets a crowded giant threw out as
`(seed, heavier)`, the star's snow line (AU) and mass (kg), the planets its birth cluster pulled off (`strip`) as `(seed, time_yr)`, and the age at which the star's disk is gone (`disk_time_yr`,
GEN.1551: the time the architecture's losses are recorded at; `scatter.DISK_LIFETIME_YR` for a star whose own time is not given)."""

Architecture = collections.namedtuple("Architecture", ("planets", "disk_scatter", "separation", "oligarchs", "lost"))
"""The planets in order of distance, the factor the disk's solids were scattered by, the spacing the oligarchs formed at (mutual Hill
radii), the number of oligarchs before the thinning and what the build lost (`Lost`, class it with `losses`)."""

Loss = collections.namedtuple("Loss", ("kind", "count", "mass_kg", "core_kg", "distance_au", "formation_au", "time_yr", "perturber_au", "perturber_mass_kg",
                                       "theta", "hill_radius_au", "ice_rich", "ejected", "collided", "bound"))
"""One loss of the architecture (`losses`): `kind` ('merge', 'sub_minimum', 'swept', 'thrown' or 'stripped'), the number of bodies it stands for and their total mass and
core mass in kilograms, where it sat and formed (AU; None for the merges), when it was lost (years; None for the merges), the perturber's orbit and
mass, the Safronov number of the encounter, the body's own Hill radius there (AU; the moons that stay bound sit inside a fraction of it), whether it
formed beyond the snow line, and the shares `ejected`, `collided` and `bound` (summing to 1; `scatter.loss_fates`)."""


def mutual_hill_radius_au(a1_au, m1_kg, a2_au, m2_kg, star_mass_kg):
    """The mutual Hill radius of two planets [R0721], in AU."""
    return 0.5 * (a1_au + a2_au) * ((m1_kg + m2_kg) / (3.0 * star_mass_kg)) ** (1.0 / 3.0)


def spacing_k(a1_au, m1_kg, a2_au, m2_kg, star_mass_kg):
    """The spacing of two planets in mutual Hill radii."""
    return (a2_au - a1_au) / mutual_hill_radius_au(a1_au, m1_kg, a2_au, m2_kg, star_mass_kg)


def orbital_period_s(a_au, star_mass_kg):
    """The period of a circular orbit of `a_au` round `star_mass_kg`, in seconds."""
    a_m = a_au * constants.AU_TO_M
    return 2.0 * math.pi * math.sqrt(a_m ** 3 / (_G * star_mass_kg))


def survival_probability(k, log_tau):
    """Pu and Wu's chance that a pair of spacing `k` mutual Hill radii is still stable after `10 ** log_tau` orbits of its inner planet."""
    x = SURVIVAL_K_SLOPE * k - SURVIVAL_K_OFFSET - SURVIVAL_LOG_TIME_SLOPE * log_tau
    if k < SURVIVAL_K_MINIMUM + SURVIVAL_K_MINIMUM_SLOPE * log_tau:
        return 0.0
    return 1.0 - math.exp(-x * x)


def instability_log_tau(k, u):
    """
    The decades of orbits a pair of spacing `k` lasts, from `u` a uniform draw in (0, 1): the inverse of `survival_probability` in
    time. A pair that is unstable at once (the law gives it no orbit) returns 0; none lasts beyond `MAX_LOG_TAU`.
    """
    x = math.sqrt(-math.log(u))
    log_tau = (SURVIVAL_K_SLOPE * k - SURVIVAL_K_OFFSET - x) / SURVIVAL_LOG_TIME_SLOPE
    return min(max(log_tau, 0.0), MAX_LOG_TAU)


def period_to_au(period_d, star_mass_kg):
    """The semi-major axis of the orbit of `period_d` days round `star_mass_kg`, in AU."""
    a_m = (_G * star_mass_kg * (period_d * _DAY_S) ** 2 / (4.0 * math.pi ** 2)) ** (1.0 / 3.0)
    return a_m / constants.AU_TO_M


def inner_system_fraction(star_mass_kg):
    """
    The share of stars of this mass with a Kepler-like inner system (a planet of an Earth radius or more with a period under 400 days):
    log-linear in the star's mass between `INNER_SYSTEM_FRACTION_MASSES` and `INNER_SYSTEM_FRACTION_SHARES`, held at the ends. [R4898]
    find 30 percent of Sun-like stars and [R4812] about 75 percent of stars under 5000 K and 35 percent over 6500 K.
    """
    mass = _kg_to_msun(star_mass_kg)
    anchors = list(zip(tuning.INNER_SYSTEM_FRACTION_MASSES, tuning.INNER_SYSTEM_FRACTION_SHARES))
    if mass <= anchors[0][0]:
        return anchors[0][1]
    for (m0, f0), (m1, f1) in zip(anchors, anchors[1:]):
        if mass <= m1:
            w = (math.log(mass) - math.log(m0)) / (math.log(m1) - math.log(m0))
            return f0 + w * (f1 - f0)
    return anchors[-1][1]


def _poisson(mean, source):
    """A Poisson draw by inversion (one uniform)."""
    u = source.random()
    k, term = 0, math.exp(-mean)
    total = term
    while u > total and k < 100:
        k += 1
        term *= mean / k
        total += term
    return k


def inner_chain(star_mass_kg, scatter, fe_h, stream=None, force=False, extra_sigmas=0.0, floor_au=0.0, limit_au=None, material=1.0):
    """
    The oligarchs of a Kepler-like inner system as `[distance_au, mass_kg]` lists, or `[]` for a star without one (module docstring).
    Draws, in this order: whether the star has one (`inner_system_fraction`), the number of planets before the thinning
    (`1 + Poisson(INNER_INITIAL_COUNT_EXTRA * exp(INNER_COUNT_SIGMA_LN * N(0, 1)))`), the system's mass scale, its spacing, the period of the first planet, then per planet its
    mass about the scale and its spacing from the last. The first planet is no closer than `floor_au`. `force` gives the star an inner system whatever the share (it then draws no
    uniform for it), and `extra_sigmas` raises the mean of the starting count by that many widths of its spread (the most a star can
    hold, `build`'s `maximum`). The chain ends at `limit_au` (`build` gives the snow line or the 400 days of an inner system, whichever is nearer: past either, the planets are the outer chain's, and a core past
    the snow line may take gas). Neighbours are alike in mass (`INNER_NEIGHBOUR_SIGMA_DEX`, peas in a pod,
    [R4660]) and the outer one is on average a little heavier (`INNER_OUTWARD_MASS_DEX_PER_PLANET`). `material` is the factor of the Planet Material setting (`planet_mass.material_scale`, GEN.2076): the mass scale
    goes with it to the power `INNER_PLANET_MASS_MATERIAL_EXPONENT`, the isolation mass law the outer chain follows; 1, the default, leaves the scale as it was.
    """
    source = stream or draw
    if not force and source.random() >= inner_system_fraction(star_mass_kg):
        return []
    count = 1 + _poisson(tuning.INNER_INITIAL_COUNT_EXTRA
                         * math.exp(tuning.INNER_COUNT_SIGMA_LN * (source.gauss(0.0, 1.0) + extra_sigmas)), source)
    solar_masses = _kg_to_msun(star_mass_kg)
    scale_kg = (tuning.INNER_PLANET_MASS_EARTH * solar_masses ** tuning.INNER_PLANET_MASS_STELLAR_EXPONENT
                * scatter ** tuning.INNER_PLANET_MASS_DISK_EXPONENT * 10.0 ** (tuning.INNER_PLANET_MASS_METALLICITY_EXPONENT * fe_h)) * _EARTH_KG
    scale_kg *= 10.0 ** (tuning.INNER_SYSTEM_SCALE_SIGMA_DEX * source.gauss(0.0, 1.0))      # GEN.1335: the system's own scale about the median
    scale_kg *= material ** tuning.INNER_PLANET_MASS_MATERIAL_EXPONENT                      # GEN.2076: the Planet Material setting
    separation = planet_mass.draw_separation(tuning.INNER_SEPARATION_MEDIAN, source)
    distance = first_distance_au(star_mass_kg, source, floor_au, tuning.INNER_FIRST_PERIOD_MEDIAN_DAYS, tuning.INNER_FIRST_PERIOD_SIGMA_DEX)
    chain = []
    for i in range(count):
        if limit_au is not None and distance > limit_au:
            break
        offset = (i - (count - 1) / 2.0) * tuning.INNER_OUTWARD_MASS_DEX_PER_PLANET
        mass = scale_kg * 10.0 ** (offset + tuning.INNER_NEIGHBOUR_SIGMA_DEX * source.gauss(0.0, 1.0))
        chain.append([distance, mass])
        next_mass = scale_kg * 10.0 ** (offset + tuning.INNER_OUTWARD_MASS_DEX_PER_PLANET)
        spacing = separation * math.exp(tuning.INNER_SPACING_SIGMA_LN * source.gauss(0.0, 1.0))
        kappa = min(spacing * ((mass + next_mass) / (3.0 * star_mass_kg)) ** (1.0 / 3.0), 1.8)
        distance *= (1.0 + kappa / 2.0) / (1.0 - kappa / 2.0)
    return chain


def oligarch_chain(star_mass_kg, snow_line_au, metal_ratio, scatter, separation, inner_au, outer_au):
    """
    The oligarchs an outer disk builds between `inner_au` and `outer_au`, as `[distance_au, mass_kg]` lists in order of distance: each at
    the isolation mass of its feeding zone `separation` mutual Hill radii wide, the next one a spacing further out. The outer disk has
    built less (the taper from `planet_mass.growth_limit_au`, which scales `PLANET_OUTER_GROWTH_AU` with the star's mass, and `PLANET_OUTER_GROWTH_EXPONENT`). Bodies lighter than `PLANET_MIN_MASS_EARTH` are kept in the chain (they
    take part in the thinning) and leave it afterwards (`build`).
    """
    chain = []
    distance = inner_au
    while distance < outer_au and len(chain) < tuning.ABSOLUTE_MAX_SYSTEM_OBJECTS:
        mass = planet_mass.oligarch_core_kg(distance, star_mass_kg, snow_line_au, metal_ratio, scatter, separation)
        chain.append([distance, mass])
        kappa = min(separation * ((2.0 * mass) / (3.0 * star_mass_kg)) ** (1.0 / 3.0), 1.8)
        distance *= (1.0 + kappa / 2.0) / (1.0 - kappa / 2.0)
    return chain


def _merge(first, second):
    """Two colliding bodies `[distance_au, mass_kg, merged]` as one: mass kept to `COLLISION_MASS_RETENTION`, angular momentum conserved."""
    m1, m2 = first[1], second[1]
    mass = (m1 + m2) * tuning.COLLISION_MASS_RETENTION
    sqrt_a = (m1 * math.sqrt(first[0]) + m2 * math.sqrt(second[0])) / (m1 + m2)
    return [sqrt_a * sqrt_a, mass, first[2] + second[2]]


def sculpt(chain, star_mass_kg, age_yr, stream=None):
    """
    Thins `chain` (`[distance_au, mass_kg]` lists) by dynamical instability to `age_yr` (module docstring, step 3): the pair with the
    earliest instability time collides and merges, its two new neighbouring pairs draw new times, until every pair outlasts the age.

    Returns:
        list: `[distance_au, mass_kg, merged]` lists in order of distance, `merged` the number of oligarchs in each.
    """
    source = stream or draw
    bodies = [[a, m, 1] for a, m in chain]
    if len(bodies) < 2:
        return bodies

    def pair_time_s(i, u):
        a1, m1 = bodies[i][0], bodies[i][1]
        a2, m2 = bodies[i + 1][0], bodies[i + 1][1]
        log_tau = instability_log_tau(spacing_k(a1, m1, a2, m2, star_mass_kg), u)
        return orbital_period_s(a1, star_mass_kg) * 10.0 ** log_tau

    uniforms = [1.0 - source.random() for _ in range(len(bodies) - 1)]
    times = [pair_time_s(i, uniforms[i]) for i in range(len(bodies) - 1)]
    age_s = age_yr * _YEAR_S
    while times:
        i = min(range(len(times)), key=times.__getitem__)
        if times[i] > age_s:
            break
        bodies[i:i + 2] = [_merge(bodies[i], bodies[i + 1])]
        del times[i], uniforms[i]
        if i > 0:
            uniforms[i - 1] = 1.0 - source.random()
            times[i - 1] = pair_time_s(i - 1, uniforms[i - 1])
        if i < len(times):
            uniforms[i] = 1.0 - source.random()
            times[i] = pair_time_s(i, uniforms[i])
    return bodies


def giant_impacts(bodies, star_mass_kg, snow_line_au, start_au, spacing):
    """
    The giant-impact stage of the terrestrial zone (GEN.1560): the bodies of `bodies` (`sculpt`'s `[distance_au, mass_kg, merged]` lists) that lie from `start_au` to the snow line (or `GIANT_IMPACT_END_AU`, whichever is nearer, as the caller passes it)
    collide and merge, the closest pair in mutual Hill radii first, until every pair of them is `spacing` mutual Hill radii apart or more. N-body runs of protoplanets spaced 10 Hill
    radii apart in a gas-free disk end in a few planets, two of them Earth-sized, after 100 Myr ([R2431], each protoplanet 0.16 Earth masses at 1 AU before): the stability to a Gyr that
    `sculpt` asks of the chain is the stability of the planets the stage leaves, not of the protoplanets that built them. Mass and angular momentum are kept as `_merge` keeps them.
    The inner system (inside `start_au`) and the bodies past the snow line are left to `sculpt`. No draw (the closest pair merges first).
    """
    zone = [i for i, body in enumerate(bodies) if start_au <= body[0] < snow_line_au]
    if len(zone) < 2 or spacing <= 0.0:
        return bodies
    head, tail = bodies[:zone[0]], bodies[zone[-1] + 1:]
    inside = [list(bodies[i]) for i in zone]
    while len(inside) > 1:
        gaps = [spacing_k(inside[i][0], inside[i][1], inside[i + 1][0], inside[i + 1][1], star_mass_kg) for i in range(len(inside) - 1)]
        i = min(range(len(gaps)), key=gaps.__getitem__)
        if gaps[i] >= spacing:
            break
        inside[i:i + 2] = [_merge(inside[i], inside[i + 1])]
    return head + inside + tail


def migration_probability(fe_h):
    """The chance a giant migrates in to a hot Jupiter orbit: `GIANT_MIGRATION_SHARE` at solar metallicity, rising with [Fe/H] by the extra
    exponent hot Jupiters have over giants ([R3499] against [R2172]), never above 1."""
    return min(1.0, tuning.GIANT_MIGRATION_SHARE * 10.0 ** (tuning.GIANT_MIGRATION_METALLICITY_EXTRA_EXPONENT * fe_h))


def _clear_split(seeds, star_mass_kg):
    """
    `(kept, swept, thrown)` for `seeds`: the planets a giant scattered, kept as losses. `swept` is `[(seed, giant)]`, the planets inside a hot Jupiter's orbit
    (a migrating giant sweeps the inner chain: hot Jupiters rarely have companions, [R4897]) or within `GIANT_CLEARING_SPACING` mutual Hill
    radii of a giant that moved in (a giant that did not move clears nothing), and `thrown` is `_stability_split`'s.
    """
    moved = [s for s in seeds if s.runaway and s.migrated]
    hot = [s for s in moved if s.distance_au < tuning.GIANT_HOT_ORBIT_AU]
    kept, swept = [], []
    for s in seeds:
        if s in moved:
            kept.append(s)
            continue
        inside = next((h for h in hot if s.distance_au < h.distance_au), None)
        if inside is not None:
            swept.append((s, inside))
            continue
        crowding = next((g for g in moved if abs(spacing_k(min(s.distance_au, g.distance_au), s.mass_kg, max(s.distance_au, g.distance_au), g.mass_kg,
                                                        star_mass_kg)) < tuning.GIANT_CLEARING_SPACING), None)
        if crowding is not None:
            swept.append((s, crowding))
            continue
        kept.append(s)
    kept, thrown = _stability_split(kept, star_mass_kg)
    return kept, swept, thrown


def _giant(seed, snow_line_au):
    """Whether the planet the seed becomes is a giant (`planet_kind.kind_of_given`, the rule the planet's own kind follows), the law its eccentricity is drawn from."""
    return planet_kind.kind_of_given(seed.mass_kg, None, seed.formation_au >= snow_line_au) == "giant"


def _inner_rows(inner):
    return [(seed.distance_au, seed.eccentricity, seed.mass_kg) for seed in inner]


def _held_eccentricity(seed, inner, multiple, star_mass_kg, snow_line_au):
    """
    `seed` with an eccentricity drawn by the law of the planet it is (`orbit_elements.draw_planet_eccentricity`: the Kepler law of the systems of several planets, the Beta law of the giants), held to the largest the planets
    inside it (`inner`, in order of distance, with their own) allow: the distance the spacing pass asks of a planet with that eccentricity (`clearance_ledger.planets_needed_au`, ten mutual Hill radii from the inner
    planet's apoapsis to this one's periapsis, GEN.1797) is never past where the seed sits. A planet whose orbit would cross its inner neighbour's is made rounder by what that neighbour allows, not moved out by the pass
    to a distance no planet of that mass was drawn at. The seed's eccentricity is 0 where even a circle is closer than the rule asks (`_stability_split` then decides which of the pair stays).
    """
    with draw.bound(draw.body_stream("planet-eccentricity", seed.mass_kg, seed.formation_au, star_mass_kg)):      # the planet's own stream (GEN.1547): the build's draws are not moved by it
        eccentricity = orbit_elements.draw_planet_eccentricity(multiple, orbit_elements.MAX_ECCENTRICITY, giant=_giant(seed, snow_line_au))
    rows = _inner_rows(inner)

    def needed(e):
        return clearance_ledger.planets_needed_au(rows, seed.mass_kg, e, star_mass_kg)

    if not rows or needed(eccentricity) <= seed.distance_au:
        return seed._replace(eccentricity=eccentricity)
    if needed(0.0) > seed.distance_au:
        return seed._replace(eccentricity=0.0)
    low, high = 0.0, eccentricity                  # the largest eccentricity the rule holds: it rises with the eccentricity, so the crossing is bisected
    for _ in range(30):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if needed(middle) <= seed.distance_au else (low, middle)
    return seed._replace(eccentricity=low)


def _with_eccentricities(seeds, star_mass_kg, snow_line_au):
    """`seeds` (in order of distance) each with its eccentricity, drawn in that order and held to the planets inside it (`_held_eccentricity`)."""
    out = []
    for seed in seeds:
        out.append(_held_eccentricity(seed, out, len(seeds) > 1, star_mass_kg, snow_line_au))
    return out


def _stability_split(seeds, star_mass_kg):
    """
    `(kept, thrown)`: `seeds` (in order of distance) without the planets that cannot stand beside their neighbours by the rule the spacing pass keeps (`clearance_ledger.planets_needed_au`, GEN.1797): a planet closer than
    that to the planets inside it even on a circular orbit, in a pair that holds a giant, is thrown out if it is the lighter of the two, else it throws out the one inside it (the same law as before: the heavier throws the lighter, the
    pair `thrown` records as `(lighter, heavier)`). The pass found the same pairs too close and moved the outer one out, and a giant it moved was no longer where the giant had formed. A pair of planets with no giant is left to the
    thinning (`sculpt`) and the pass, as it was.
    """
    kept, thrown = [], []
    for seed in seeds:
        while kept:
            inner = kept[-1]
            if not (inner.runaway or seed.runaway):
                break
            needed = clearance_ledger.planets_needed_au(_inner_rows(kept), seed.mass_kg, seed.eccentricity, star_mass_kg)
            if seed.distance_au >= needed:
                break
            if seed.mass_kg < inner.mass_kg:
                thrown.append((seed, inner))
                seed = None
                break
            kept.pop()
            thrown.append((inner, seed))
        if seed is not None:
            kept.append(seed)
    return kept, thrown


def sublimation_au(luminosity_w):
    """The distance in AU inside which a blackbody would be hotter than `DUST_SUBLIMATION_K`, from the star's luminosity in watts (0 for a
    dark star)."""
    return (_SOLAR_BLACKBODY_1AU_K / tuning.DUST_SUBLIMATION_K) ** 2 * math.sqrt(max(luminosity_w, 0.0) / constants.SOLAR_LUMINOSITY)


def first_distance_au(star_mass_kg, stream=None, floor_au=0.0, median_days=None, sigma_dex=None):
    """Where a chain that has to start from nothing begins: the inner edge of the disk, a period near `OLIGARCH_INNER_EDGE_PERIOD_DAYS`
    (log-normal in dex by `OLIGARCH_INNER_EDGE_SIGMA_DEX`, [R3193, R3196]), no closer than `floor_au`; an inner system gives its own median and width
    (`INNER_FIRST_PERIOD_MEDIAN_DAYS`, GEN.1709). One normal from the stream. The period does not depend on the star, so the edge in AU goes as the cube root of the star's mass: the co-rotation
    radius of [R3196], which is a fixed period (GEN.1793; no stellar-mass term, a dust-sublimation edge would not match it)."""
    source = stream or draw
    median = tuning.OLIGARCH_INNER_EDGE_PERIOD_DAYS if median_days is None else median_days
    sigma = tuning.OLIGARCH_INNER_EDGE_SIGMA_DEX if sigma_dex is None else sigma_dex
    return max(period_to_au(median * 10.0 ** (sigma * source.gauss(0.0, 1.0)), star_mass_kg), floor_au)


def next_distance_au(distance_au, mass_kg, star_mass_kg, separation=None):
    """The distance of the next oligarch out from one of `mass_kg` at `distance_au`: `separation` mutual Hill radii further (the
    architecture's own median when not given), as the chains are built."""
    b = tuning.OLIGARCH_SEPARATION_MEDIAN if separation is None else separation
    kappa = min(b * ((2.0 * mass_kg) / (3.0 * star_mass_kg)) ** (1.0 / 3.0), 1.8)
    return distance_au * (1.0 + kappa / 2.0) / (1.0 - kappa / 2.0)


def extra_seed(previous, architecture, star_mass_kg, snow_line_au, metal_ratio, fe_h, floor_au=0.0, stream=None, gas_factor=1.0):
    """
    One more planet in an architecture's disk, for a system asked to hold more bodies than the thinning left: the next oligarch out from
    `previous` (a `Seed`, or `None` to start at the disk's inner edge, `first_distance_au`), at the isolation mass of its feeding zone and
    through the gas outcome, in the disk the architecture was built in (`architecture.disk_scatter`, `architecture.separation`).
    """
    source = stream or draw
    if previous is None:
        distance = first_distance_au(star_mass_kg, source, floor_au)
    else:
        distance = next_distance_au(previous.distance_au, previous.mass_kg, star_mass_kg, architecture.separation)
    core = planet_mass.oligarch_core_kg(distance, star_mass_kg, snow_line_au, metal_ratio, architecture.disk_scatter, architecture.separation)
    outcome = planet_mass.gas_outcome(core, distance, star_mass_kg, snow_line_au, fe_h, source, gas_factor)
    seed = Seed(distance, outcome.mass_kg, outcome.core_kg, outcome.runaway, 1, False, distance)
    return _held_eccentricity(seed, [] if previous is None else [previous], True, star_mass_kg, snow_line_au)


class Plan:
    """
    The planets a system is to hold, slot by slot: the seeds of an `Architecture` (cut to `limit` when the system is asked for fewer), and
    past the last one the next oligarchs out (`extra_seed`) for a system asked for more. `seed(i)` is the planet of slot `i`.
    """

    def __init__(self, architecture, star_mass_kg, snow_line_au, metal_ratio, fe_h, limit=None, floor_au=0.0, gas_factor=1.0):
        self.architecture = architecture
        self.gas_factor = gas_factor
        self.seeds = list(architecture.planets if limit is None else architecture.planets[:limit])
        self._context = (star_mass_kg, snow_line_au, metal_ratio, fe_h, floor_au)

    def __len__(self):
        return len(self.seeds)

    def seed(self, i):
        """The seed of slot `i`, adding oligarchs beyond the last until there is one."""
        while len(self.seeds) <= i:
            self.seeds.append(extra_seed(self.seeds[-1] if self.seeds else None, self.architecture, *self._context, gas_factor=self.gas_factor))
        return self.seeds[i]


def build(star_mass_kg, snow_line_au, metal_ratio, fe_h, outer_au, stream=None, inner=None, maximum=False, floor_au=0.0, gas_factor=1.0, disk_time_yr=scatter_rule.DISK_LIFETIME_YR, material=1.0):
    """
    The planets of a star (module docstring). Draws, in this order: the disk scatter, the inner system, the outer spacing, the thinning,
    then, for each core past the critical mass beyond the snow line, the gas and migration draws.

    Args:
        star_mass_kg (float): The star's mass, in kilograms.
        snow_line_au (float): The star's own snow line, in AU.
        metal_ratio (float): The star's Z / Z0 (`bulk_draw.metal_ratio_to_solar`).
        fe_h (float): The star's [Fe/H], dex.
        outer_au (float): The disk's outer edge, in AU (the oligarchs stop there).
        stream (draw.Stream or None): The star's own stream; `None` draws from the stream bound now.
        inner (bool or None): `True` gives the star an inner system, `False` none, `None` the observed share (`inner_system_fraction`).
        maximum (bool): The most the disk holds: an inner system, and a starting count two widths of its spread above the mean.
        floor_au (float): The closest a body forms or migrates to, in AU (`sublimation_au`).
        gas_factor (float): The factor on the chance a core finds gas (`disk_truncation.gas_survival_factor`, GEN.1475); 1 for a star with no companion inside 47 AU.
        disk_time_yr (float): The age at which the star's disk is gone, years (`disk_truncation.disk_time_yr`, GEN.1551): the time every loss of the build is recorded at.
        material (float): The factor on the disk's solids from the Planet Material setting (`planet_mass.material_scale`, GEN.2076), 1 for the disk as it was; it multiplies the drawn scatter, so the draws are the same at every setting.

    Returns:
        Architecture: The planets by distance, and what built them.
    """
    source = stream or draw
    scatter = planet_mass.draw_disk_scatter(source) * material
    if inner is False:
        chain_inner = []
    else:
        chain_inner = inner_chain(star_mass_kg, scatter, fe_h, source, force=bool(inner) or maximum, extra_sigmas=2.0 if maximum else 0.0,
                                  floor_au=floor_au, limit_au=min(snow_line_au, period_to_au(tuning.INNER_SYSTEM_PERIOD_LIMIT_DAYS, star_mass_kg)), material=material)
    separation = planet_mass.draw_separation(tuning.OLIGARCH_SEPARATION_MEDIAN, source)
    start_au = max(period_to_au(tuning.INNER_SYSTEM_PERIOD_LIMIT_DAYS * tuning.OUTER_CHAIN_START_RATIO, star_mass_kg), floor_au)
    if chain_inner:
        start_au = max(start_au, chain_inner[-1][0] * tuning.OUTER_CHAIN_START_RATIO)
    chain = chain_inner + oligarch_chain(star_mass_kg, snow_line_au, metal_ratio, scatter, separation, start_au, outer_au)
    sculpted = sculpt(chain, star_mass_kg, tuning.SCULPT_AGE_YR, source)
    sculpted = giant_impacts(sculpted, star_mass_kg, min(snow_line_au, tuning.GIANT_IMPACT_END_AU), start_au, tuning.GIANT_IMPACT_SPACING)
    merge_debris = sum(body[1] for body in chain) - sum(body[1] for body in sculpted)
    merges = sum(body[2] for body in sculpted) - len(sculpted)
    thinned, small = [], []
    for body in sculpted:
        (thinned if body[1] >= (tuning.PLANET_MIN_MASS_EARTH if body[0] < snow_line_au else tuning.PLANET_MIN_MASS_OUTER_EARTH) * _EARTH_KG
         else small).append(body)
    seeds = []
    hot_au = None
    capped_kg, capped = 0.0, 0
    for distance, core, merged in thinned:
        formed_au = distance
        outcome = planet_mass.gas_outcome(core, distance, star_mass_kg, snow_line_au, fe_h, source, gas_factor)
        if core > outcome.core_kg:
            capped_kg, capped = capped_kg + core - outcome.core_kg, capped + 1
        migrated = False
        if outcome.runaway:
            if hot_au is None and source.random() < migration_probability(fe_h):
                low, high = tuning.GIANT_MIGRATION_PERIOD_RANGE_DAYS
                distance = max(period_to_au(math.exp(source.uniform(math.log(low), math.log(high))), star_mass_kg), floor_au)
                hot_au, migrated = distance, True
            else:
                distance *= math.exp(-abs(source.gauss(0.0, tuning.GIANT_INWARD_MIGRATION_SIGMA_LN)))
        seeds.append(Seed(distance, outcome.mass_kg, outcome.core_kg, outcome.runaway, merged, migrated, formed_au))
    seeds.sort(key=lambda s: s.distance_au)
    seeds = _with_eccentricities(seeds, star_mass_kg, snow_line_au)
    seeds, swept, thrown = _clear_split(seeds, star_mass_kg)
    lost = Lost(sum(body[1] for body in chain), merge_debris, merges, capped_kg, capped, tuple((body[0], body[1]) for body in small), tuple(swept), tuple(thrown),
                snow_line_au, star_mass_kg, (), disk_time_yr)
    return Architecture(tuple(seeds), scatter, separation, len(chain), lost)


_ROGUE_MIN_KG = tuning.ROGUE_PLANET_MASS_BIN_EDGES_EARTH["terrestrial"][0] * _EARTH_KG
"""float: The least mass of a rogue planet (`tuning.ROGUE_PLANET_MASS_BIN_EDGES_EARTH`), kg: an embryo under it that the planets stir stays a bound body and is not made a rogue (`losses`)."""
STIRRED_STRETCH_FACTOR = 2.3
"""float: The ratio of semi-major axes by which the stretch a system's planets stir reaches past its innermost and outermost planet's reach band (`losses`). The 3:1 mean-motion resonance is 2.08 (3^(2/3));
GEN.1539 moved it to 2.3, inside the 2:1 (1.59) to 4:1 (2.52) range of its registered stand-in (SM1, tweak L2): the growth limit by star mass left the embryos of the stars under 0.6 solar masses
lighter than 0.1 Earth masses beyond it, which the terrestrial donor yield counts, and 2.3 brings that yield back inside its band (tests/test_rogue_yield_calibration.py)."""


def strip(architecture, stripped):
    """
    `architecture` with the planets its birth cluster pulled off taken out of `planets` and put in `lost.stripped` (GEN.1288, `cluster_unbinding`): a planet that leaves is a loss, so what the planets and the losses hold still adds up to the chain.

    Args:
        architecture (Architecture): The architecture.
        stripped (sequence): `(seed, time_yr)` for each planet pulled off, the time after the cluster formed.
    """
    if not stripped:
        return architecture
    gone = {id(seed) for seed, _time in stripped}
    kept = tuple(seed for seed in architecture.planets if id(seed) not in gone)
    return architecture._replace(planets=kept, lost=architecture.lost._replace(stripped=architecture.lost.stripped + tuple(stripped)))


def _seed_radius_earth(seed):
    """A planet's radius, Earth radii, for its Safronov number: Jupiter's for a runaway giant, a core under its envelope [R2741] otherwise."""
    if seed.runaway:
        return constants.JUPITER_RADIUS_KM / constants.EARTH_RADIUS_KM
    mass_earth = seed.mass_kg / _EARTH_KG
    return bulk_structure.envelope_radius_earth(mass_earth, max(0.0, 1.0 - seed.core_kg / seed.mass_kg))


def _loss(time_yr, kind, count, mass_kg, core_kg, distance_au, formation_au, perturber_au, perturber_mass_kg, theta, hill_au, ice_rich, fates):
    ejected, collided, bound = fates
    return Loss(kind, count, mass_kg, core_kg, distance_au, formation_au, time_yr, perturber_au, perturber_mass_kg, theta, hill_au,
                ice_rich, ejected, collided, bound)


def _reaches(planet, distance_au, star_solar):
    """Whether `distance_au` lies in the stretch `planet` reaches (`scatter.reach_band_au`: its chaotic zone, widened to the path it moved along)."""
    low, high = scatter_rule.reach_band_au(planet.distance_au, planet.formation_au, planet.mass_kg / _EARTH_KG, star_solar)
    return low <= distance_au <= high


def losses(architecture):
    """
    Every loss of `architecture` as a `Loss` (module docstring, GEN.1119), none dropped: the mass the merges did not keep (collided), the chain bodies
    below the planet minimum, the mass a core cap cut off (collided), the planets a moved giant swept and the planets a crowded giant threw out. A body is shared among ejected, collided and bound
    by `scatter.loss_fates` of the Safronov number its perturber has at the body's distance; a chain body of a rogue's least mass or more between the 3:1 resonances of the innermost
    and the outermost planet (their reach bands widened, GEN.1299) is stirred by the planet of the highest Safronov number, one under that mass or outside the stretch
    stays bound, and those are one record. A pure rule over `architecture.lost`: no draw, so the planets themselves are what `build` always made.
    """
    lost = architecture.lost
    star_solar = _kg_to_msun(lost.star_mass_kg)
    result = []
    if lost.merges:
        result.append(Loss("merge", lost.merges, lost.merge_debris_kg, lost.merge_debris_kg, None, None, None, None, None, None, None, False, 0.0, 1.0, 0.0))

    def encounter(perturber, distance_au):
        theta = scatter_rule.safronov_number(perturber.mass_kg / _EARTH_KG, _seed_radius_earth(perturber), distance_au, star_solar)
        return theta, scatter_rule.loss_fates(theta)

    if lost.capped:
        result.append(Loss("capped", lost.capped, lost.capped_kg, lost.capped_kg, None, None, None, None, None, None, None, False, 0.0, 1.0, 0.0))

    def scatterer(seed, recorded):
        """The planet that scatters `seed` (GEN.1456): the one of the highest Safronov number among those whose reach band holds the body, the neighbour the clearing recorded (`recorded`) among them and the first on a tie; every planet of the system acts on it, not the neighbour alone."""
        reaching = [p for p in architecture.planets if p is not recorded and _reaches(p, seed.distance_au, star_solar)]
        return max([recorded, *reaching], key=lambda p: encounter(p, seed.distance_au)[0])

    for kind, pairs in (("swept", lost.swept), ("thrown", lost.thrown)):
        for seed, recorded in pairs:
            perturber = scatterer(seed, recorded)
            theta, fates = encounter(perturber, seed.distance_au)
            result.append(_loss(lost.disk_time_yr, kind, 1, seed.mass_kg, seed.core_kg, seed.distance_au, seed.formation_au, perturber.distance_au, perturber.mass_kg, theta,
                                scatter_rule.hill_radius_au(seed.mass_kg / _EARTH_KG, seed.distance_au, star_solar), seed.formation_au > lost.snow_line_au, fates))
    free_count, free_mass = 0, 0.0
    bands = [(scatter_rule.reach_band_au(p.distance_au, p.formation_au, p.mass_kg / _EARTH_KG, star_solar), p) for p in architecture.planets]
    span = (min(low for (low, _), _ in bands) / STIRRED_STRETCH_FACTOR, max(high for (_, high), _ in bands) * STIRRED_STRETCH_FACTOR) if bands else None
    for distance, mass in lost.small:
        # An embryo left below the planet minimum sits where the planets' resonances pump it, not only inside a chaotic zone: a mean-motion resonance (the 3:1,
        # semi-major axis ratio 2.08, widened to `STIRRED_STRETCH_FACTOR`) of the outermost planet and of the innermost lies at the edge of what the system stirs, so the stretch between
        # those edges holds the embryo in reach of the strongest scatterer (GEN.1299, stand-in 6.195 SM1 in section 6.113).
        reach = list(architecture.planets) if span and span[0] <= distance <= span[1] and mass >= _ROGUE_MIN_KG else []
        if not reach:
            free_count, free_mass = free_count + 1, free_mass + mass
            continue
        perturber = max(reach, key=lambda p: encounter(p, distance)[0])
        theta, fates = encounter(perturber, distance)
        result.append(_loss(lost.disk_time_yr, "sub_minimum", 1, mass, mass, distance, distance, perturber.distance_au, perturber.mass_kg, theta,
                            scatter_rule.hill_radius_au(mass / _EARTH_KG, distance, star_solar), distance > lost.snow_line_au, fates))
    if free_count:
        result.append(Loss("sub_minimum", free_count, free_mass, free_mass, None, None, None, None, None, None, None, False, 0.0, 0.0, 1.0))
    for seed, time_yr in lost.stripped:
        result.append(Loss("stripped", 1, seed.mass_kg, seed.core_kg, seed.distance_au, seed.formation_au, time_yr, None, None, None,
                           scatter_rule.hill_radius_au(seed.mass_kg / _EARTH_KG, seed.distance_au, star_solar), seed.formation_au > lost.snow_line_au, 1.0, 0.0, 0.0))
    return tuple(result)


def ejection_yield(architecture, minimum_mass_earth=0.0):
    """
    `(count, mass_earth)`: the expected number and total mass, in Earth masses, of the bodies of `architecture` that end ejected, counting only those of
    `minimum_mass_earth` or more (a record that stands for several bodies counts at its mean mass). The sum over many stars is the yield per star to set
    against microlensing.
    """
    count, mass = 0.0, 0.0
    for loss in losses(architecture):
        each = loss.mass_kg / _EARTH_KG / loss.count
        if loss.ejected and each >= minimum_mass_earth:
            count += loss.count * loss.ejected
            mass += loss.mass_kg / _EARTH_KG * loss.ejected
    return count, mass
