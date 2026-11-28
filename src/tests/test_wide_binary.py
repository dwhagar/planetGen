"""
S-type (wide) binary regression tests.

Covers the physics formulas (`orbits.holman_wiegert_critical_semimajor_axis`,
`orbits.mutual_hill_radius_au`), the sampling distributions
(`wide_binary.sample_wide_binary_separation_au`/`sample_wide_binary_eccentricity`),
the per-star orbit-ceiling enforcement in `StarSystem._generate_planets`, the
cross-star clearance pruning in `StarSystem._validate_cross_star_clearance`,
and end-to-end generation/round-trip through `WIDE_BINARY_SYSTEM=True`.

Run with: pytest src/tests/test_wide_binary.py
"""
import dataclasses
import math
import statistics

import pytest

from planetgen.physics import constants
from planetgen import tuning
from planetgen.util import draw
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.generation import wide_binary
from planetgen.generation.wide_binary import sample_wide_binary_eccentricity, sample_wide_binary_separation_au
from planetgen.generation import condition_request, place_terms, validation
from planetgen.generation.comet import Comet
from planetgen.physics.orbits import hill_radius_in_pair_au, holman_wiegert_critical_semimajor_axis, mutual_hill_radius_au
from tests import render_support

STAR_TYPES = ["G2V", "M5V", "K3V", "A0V"]
TRIALS = 3


def make_config(star_type="G2V", **overrides):
    cfg = SystemConfig()
    cfg.STAR_TYPE = star_type
    for attr, value in overrides.items():
        setattr(cfg, attr, value)
    return cfg


def _outermost_planet(planets):
    for obj in reversed(planets):
        if obj.body_type != "a":
            return obj
    return None


def _orbit_edge(obj):
    return obj.upper_limit if obj.body_type == "a" else obj.distance + obj.min_orbit_distance


# ---------------------------------------------------------------------------
# holman_wiegert_critical_semimajor_axis
# ---------------------------------------------------------------------------

def test_holman_wiegert_equal_mass_circular_reference_value():
    # 0.464 - 0.380*0.5 = 0.274 exactly (see the function's own docstring).
    assert holman_wiegert_critical_semimajor_axis(1.0, 0.5, 0.0) == pytest.approx(0.274)


def test_holman_wiegert_equal_mass_moderate_eccentricity_reference_value():
    result = holman_wiegert_critical_semimajor_axis(1.0, 0.5, 0.5)
    assert result == pytest.approx(0.1178, abs=1e-3)


def test_holman_wiegert_scales_linearly_with_separation():
    ratio_at_1au = holman_wiegert_critical_semimajor_axis(1.0, 0.3, 0.2)
    assert holman_wiegert_critical_semimajor_axis(500.0, 0.3, 0.2) == pytest.approx(ratio_at_1au * 500.0)


def test_holman_wiegert_decreases_with_eccentricity():
    mu = 0.4
    a_crit_low_e = holman_wiegert_critical_semimajor_axis(100.0, mu, 0.0)
    a_crit_high_e = holman_wiegert_critical_semimajor_axis(100.0, mu, 0.7)
    assert a_crit_high_e < a_crit_low_e


def test_holman_wiegert_clamps_out_of_range_inputs():
    # mu/e outside the fit's validated range are clamped, not extrapolated
    # or raised (see the function's own docstring).
    mu_min, mu_max = constants.HOLMAN_WIEGERT_MU_RANGE
    e_min, e_max = constants.HOLMAN_WIEGERT_ECCENTRICITY_RANGE
    assert holman_wiegert_critical_semimajor_axis(100.0, -1.0, -1.0) == pytest.approx(
        holman_wiegert_critical_semimajor_axis(100.0, mu_min, e_min)
    )
    assert holman_wiegert_critical_semimajor_axis(100.0, 5.0, 5.0) == pytest.approx(
        holman_wiegert_critical_semimajor_axis(100.0, mu_max, e_max)
    )


# ---------------------------------------------------------------------------
# mutual_hill_radius_au
# ---------------------------------------------------------------------------

def test_mutual_hill_radius_hand_computed_example():
    earth_mass_kg = 5.972e24
    solar_mass_kg = constants.SOLAR_MASS_TO_KG
    # Two Earth-mass planets, both at 1 AU, around a 1 solar mass central body.
    expected = ((2 * earth_mass_kg) / (3 * solar_mass_kg)) ** (1 / 3) * 1.0
    assert mutual_hill_radius_au(earth_mass_kg, earth_mass_kg, 1.0, 1.0, solar_mass_kg) == pytest.approx(expected)


def test_mutual_hill_radius_scales_with_average_distance():
    m = 5.972e24
    central = constants.SOLAR_MASS_TO_KG
    r_at_1_1 = mutual_hill_radius_au(m, m, 1.0, 1.0, central)
    r_at_2_2 = mutual_hill_radius_au(m, m, 2.0, 2.0, central)
    assert r_at_2_2 == pytest.approx(2 * r_at_1_1)


# ---------------------------------------------------------------------------
# Separation/eccentricity samplers -- statistical sanity (randomized, so
# these check distributional shape/range, not exact values).
# ---------------------------------------------------------------------------

def test_separation_sampler_stays_in_range_and_follows_the_companions_per_decade():
    lo = tuning.WIDE_BINARY_SEPARATION_MIN_AU
    hi = 10_000.0
    samples = [sample_wide_binary_separation_au(hi) for _ in range(2000)]
    assert all(lo <= s <= hi for s in samples)

    # Moe & Di Stefano's solar-type line rises from 0.057 companions per decade at log P 3 (1.4 AU) to 0.095 at log P 5
    # (about 30 AU) and stays near that to log P 7, so the axes are denser per decade outward from 1 AU, and
    # the mid-point of log a lies above that of a log-uniform draw (G dwarf, pair of 2 solar masses).
    log_samples = [math.log10(s) for s in samples]
    assert statistics.mean(log_samples) > (math.log10(lo) + math.log10(hi)) / 2
    inside_ten = sum(1 for s in samples if s < 10.0) / len(samples)
    assert 0.15 < inside_ten < 0.45


def test_the_inner_boost_moves_weight_to_the_inner_range_only():
    plain = [sample_wide_binary_separation_au(10_000.0) for _ in range(2000)]
    boosted = [sample_wide_binary_separation_au(10_000.0, inner_boost=3.0) for _ in range(2000)]
    assert sum(s < 10.0 for s in boosted) > 1.5 * sum(s < 10.0 for s in plain)


def test_a_limit_under_the_lower_edge_gives_the_lower_edge():
    assert sample_wide_binary_separation_au(tuning.WIDE_BINARY_SEPARATION_MIN_AU / 2) == tuning.WIDE_BINARY_SEPARATION_MIN_AU


def test_eccentricity_sampler_stays_in_range_and_follows_thermal_distribution():
    e_max = tuning.WIDE_BINARY_ECCENTRICITY_MAX
    samples = [sample_wide_binary_eccentricity() for _ in range(1000)]
    assert all(0 <= e < e_max for e in samples)

    # Thermal distribution f(e) = 2e (rescaled to e_max): median should sit
    # at e_max / sqrt(2) (inverse-CDF F(e) = (e/e_max)^2 = 0.5 solved for e),
    # not e_max / 2 the way a uniform distribution's would.
    expected_median = e_max / math.sqrt(2)
    assert abs(statistics.median(samples) - expected_median) < 0.05
    # Denser at higher e than a uniform distribution would be: strictly
    # more than half the mass should sit above the halfway point.
    above_half = sum(1 for e in samples if e > e_max / 2)
    assert above_half > 0.55 * len(samples)


# ---------------------------------------------------------------------------
# Per-star orbit ceiling enforcement (StarSystem._orbit_ceiling_au /
# _generate_planets' _exceeds_orbit_ceiling checks).
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("star_type", STAR_TYPES)
def test_orbit_ceiling_falls_back_to_system_perimeter_without_a_crit(star_type):
    # Pinned False: `BINARY_SYSTEM` now rolls real chance when left at its
    # default (see StarSystem._companion), and a "close"
    # (P-type) pair's merged proxy star never sets a_crit_au either -- but
    # this test is specifically about the single-star case, so binary-vs-
    # single must not be left to chance here.
    system = StarSystem(system_config=make_config(star_type, PLANETS=False, BINARY_SYSTEM=False))
    assert system.star.a_crit_au is None
    # A place where nothing passes cuts nothing (GEN.325 cuts at the survival limit of the place's passing systems;
    # the default place is the Sun's neighbourhood, which does), so the ceiling is the perimeter alone.
    system.system_config.PLACE_TERMS = place_terms.PlaceTerms(0.0, 30.0)
    assert system._orbit_ceiling_au(system.star) == system.star.system_perimeter
    system.system_config.PLACE_TERMS = None
    assert system._orbit_ceiling_au(system.star) == pytest.approx(
        place_terms.planet_limit_au(place_terms.SOLAR_NEIGHBOURHOOD, system.star.age))


def test_tight_a_crit_stops_placement_earlier_than_system_perimeter_alone_would():
    system = StarSystem(system_config=make_config("G2V", MAX_PLANETS=True))
    star = system.star
    assert star.system_perimeter > 100  # a single star's galactic Hill sphere is astronomically large

    # An artificially tight companion-driven limit, well inside where
    # MAX_PLANETS=True would otherwise keep placing planets.
    star.a_crit_au = 1.0
    ceiling = system._orbit_ceiling_au(star)
    assert ceiling == 1.0

    planets = system._generate_planets(star, star.habitable_zone, ceiling)
    for planet in planets:
        assert _orbit_edge(planet) <= ceiling + 1e-9


def test_apply_guarantees_false_ignores_slots_and_forced_habitable_world():
    system = StarSystem(system_config=make_config("G2V", PLANETS=False))
    star = system.star
    slotted_config = make_config(
        "G2V", HABITABLE_WORLD=True,
        SLOTS=[{"type": "planet", "conditions": condition_request.conditions_of_class("J"), "moons": 0}],
    )
    system.system_config = slotted_config

    def only_the_slotted_planet(planets):
        return len(planets) == 1 and planets[0].body_type != "a" and planets[0].planet_class == "J"

    # Neither the explicit SLOTS entry (which would force a Class J planet
    # into the first slot) nor the HABITABLE_WORLD guarantee applied --
    # apply_guarantees=False means this list is fully, independently random.
    # A random list can be one lone Class J planet by chance, so only
    # require that not every draw looks like the slotted one.
    draws = [
        system._generate_planets(
            star, star.habitable_zone, system._orbit_ceiling_au(star), apply_guarantees=False
        )
        for _ in range(20)
    ]
    assert not all(only_the_slotted_planet(planets) for planets in draws)


# ---------------------------------------------------------------------------
# Cross-star clearance (_validate_cross_star_clearance) -- uses lightweight
# stub objects (duck-typed: body_type/distance/mass/lower_limit/upper_limit)
# rather than full Planet/AsteroidBelt instances, so the pruning algorithm
# itself can be tested deterministically without depending on randomized
# generation.
# ---------------------------------------------------------------------------

class _StubPlanet:
    def __init__(self, distance, mass=5.972e24, body_type="t", upper_limit=None, lower_limit=None):
        self.distance = distance
        self.mass = mass
        self.body_type = body_type
        # Only meaningful for a belt stand-in (body_type="a") -- real
        # AsteroidBelt objects have these too, and _validate_cross_star_
        # clearance's edge_au() reads upper_limit (not distance) for a
        # belt's own outer edge. Default them to `distance` itself so a
        # caller that doesn't care about belt geometry can still pass
        # body_type="a" without also having to spell out matching limits.
        self.upper_limit = upper_limit if upper_limit is not None else distance
        self.lower_limit = lower_limit if lower_limit is not None else distance


def _set_pair(system, separation_au, eccentricity):
    """Put the pair's node on an orbit of this axis and eccentricity (GEN.640 slice b: the pair is read from its node)."""
    number = system.pair_node_no()
    system.orbit_nodes = tuple(
        dataclasses.replace(node, separation_km=separation_au * constants.AU_TO_KM, eccentricity=eccentricity) if node.node_no == number else node
        for node in system.orbit_nodes)


def _wide_system_for_clearance_test(separation_au, primary_a_crit_au, secondary_a_crit_au):
    system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True, PLANETS=False))
    _set_pair(system, separation_au, 0.0)
    # A circular stand-in: the clearance rule reads the closest approach (GEN.228).
    system.primary_star.a_crit_au = primary_a_crit_au
    system.secondary_star.a_crit_au = secondary_a_crit_au
    return system


def test_cross_star_clearance_no_op_when_trivially_satisfied():
    system = _wide_system_for_clearance_test(separation_au=100.0, primary_a_crit_au=40.0, secondary_a_crit_au=40.0)
    system.primary.orbiters = [_StubPlanet(distance=5.0)]
    system.secondary.orbiters = [_StubPlanet(distance=5.0)]

    system._validate_cross_star_clearance()

    assert len(system.primary.orbiters) == 1
    assert len(system.secondary.orbiters) == 1


def test_cross_star_clearance_prunes_when_forced_close():
    system = _wide_system_for_clearance_test(separation_au=100.0, primary_a_crit_au=50.0, secondary_a_crit_au=50.0)
    # Both planets sit right at their own star's a_crit, with almost no gap
    # left between them (100 - 49.99 - 49.99 = 0.02 AU) -- guaranteed to
    # violate the Gladman threshold for any physically real planet mass.
    system.primary.orbiters = [_StubPlanet(distance=49.99)]
    system.secondary.orbiters = [_StubPlanet(distance=49.99)]

    system._validate_cross_star_clearance()

    # One of the two must have been pruned (equal margins -- either is a
    # valid outcome of the tie-break), and clearance now holds for whatever
    # remains.
    assert len(system.primary.orbiters) + len(system.secondary.orbiters) == 1


def test_cross_star_clearance_prunes_least_margin_star_first():
    # Both planets sit close to their OWN star's a_crit (so the gap between
    # them stays tiny -- 109.5 - 49.99 - 59.0 = 0.51 AU, guaranteed to
    # violate the Gladman threshold regardless of the randomly generated
    # G2V pair's exact masses), but with clearly different margins:
    # primary's margin (50.0 - 49.99 = 0.01) is far smaller than
    # secondary's (60.0 - 59.0 = 1.0) -- the primary should lose its planet
    # first.
    system = _wide_system_for_clearance_test(separation_au=109.5, primary_a_crit_au=50.0, secondary_a_crit_au=60.0)
    system.primary.orbiters = [_StubPlanet(distance=49.99)]
    system.secondary.orbiters = [_StubPlanet(distance=59.0)]

    system._validate_cross_star_clearance()

    assert len(system.primary.orbiters) == 0
    assert len(system.secondary.orbiters) == 1


def test_cross_star_clearance_terminates_when_a_list_is_exhausted():
    # Both lists start with exactly one, mutually violating, planet --
    # pruning empties one side, and the loop must terminate rather than
    # looping forever once outer_p/outer_s can no longer both resolve.
    system = _wide_system_for_clearance_test(separation_au=10.0, primary_a_crit_au=5.0, secondary_a_crit_au=5.0)
    system.primary.orbiters = [_StubPlanet(distance=4.999)]
    system.secondary.orbiters = [_StubPlanet(distance=4.999)]

    system._validate_cross_star_clearance()  # must return, not hang

    assert len(system.primary.orbiters) + len(system.secondary.orbiters) == 1


def test_cross_star_clearance_prunes_belt_as_outermost_body():
    # Regression guard: a trailing AsteroidBelt used to be skipped entirely
    # when finding a star's "outermost planet" (no discrete Hill sphere to
    # evaluate), so two belts -- or a belt and the other star's own
    # outermost planet -- could encroach on each other with no check
    # catching it at all. Fixed: a belt is now a valid "outermost object",
    # using its own upper_limit as the relevant edge, checked against the
    # fixed MIN_ASTEROID_BELT_SEPARATION buffer (a belt has no mass for the
    # Gladman mutual-Hill-radius criterion to apply to).
    system = _wide_system_for_clearance_test(separation_au=10.0, primary_a_crit_au=5.0, secondary_a_crit_au=5.0)
    system.primary.orbiters = [_StubPlanet(distance=4.0, body_type="a", lower_limit=3.5, upper_limit=4.999)]
    system.secondary.orbiters = [_StubPlanet(distance=4.0, body_type="a", lower_limit=3.5, upper_limit=4.999)]

    system._validate_cross_star_clearance()

    # 10.0 - 4.999 - 4.999 = 0.002 AU, far under MIN_ASTEROID_BELT_SEPARATION
    # -- one belt must have been pruned (equal margins -- either is a valid
    # tie-break outcome).
    assert len(system.primary.orbiters) + len(system.secondary.orbiters) == 1


def test_cross_star_clearance_leaves_well_separated_belts_alone():
    # The belt-aware counterpart to test_cross_star_clearance_no_op_when_
    # trivially_satisfied -- confirms the fix doesn't make belt clearance
    # over-eager when there's plainly enough room.
    system = _wide_system_for_clearance_test(separation_au=100.0, primary_a_crit_au=40.0, secondary_a_crit_au=40.0)
    system.primary.orbiters = [_StubPlanet(distance=4.0, body_type="a", lower_limit=3.5, upper_limit=5.0)]
    system.secondary.orbiters = [_StubPlanet(distance=4.0, body_type="a", lower_limit=3.5, upper_limit=5.0)]

    system._validate_cross_star_clearance()

    assert len(system.primary.orbiters) == 1
    assert len(system.secondary.orbiters) == 1


def test_cross_star_clearance_is_rare_for_ordinary_wide_low_eccentricity_pairs():
    """
    Statistical sanity check backing the "rarely triggers" claim in
    `_validate_cross_star_clearance`'s own docstring: real generation
    (not the forced-close stub scenarios above) should essentially never
    need to prune for an ordinary, randomly-sampled wide binary.
    """
    pruned = 0
    trials = 15
    for trial in range(trials):
        with draw.bound(f"wide-binary-prune-{trial}"):        # TEST.856: fixed streams, so the trials are the same in every run
            system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True))
        if system.binary_type != "wide":
            continue
        primary_before = len(system.primary.orbiters)
        secondary_before = len(system.secondary.orbiters)
        system._validate_cross_star_clearance()
        if len(system.primary.orbiters) < primary_before or len(system.secondary.orbiters) < secondary_before:
            pruned += 1
    # Not asserting zero (eccentric/tight draws can legitimately trigger
    # it), but it should be the rare exception, not the common case.
    assert pruned <= trials // 2


# ---------------------------------------------------------------------------
# End-to-end generation and round-trip.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("star_type", STAR_TYPES)
def test_wide_binary_system_generates_and_stays_within_bounds(star_type):
    for trial in range(TRIALS):
        with draw.bound(f"wide-binary-bounds-{star_type}-{trial}"):        # TEST.856
            system = StarSystem(system_config=make_config(star_type, BINARY_SYSTEM=True, WIDE_BINARY=True, MAX_PLANETS=True))

        assert system.binary_type == "wide"
        assert system.star is system.primary_star
        assert system.secondary_star.mass <= system.primary_star.mass
        assert system.pair_orbit is not None

        # GEN.103: the widest axis is the place's survival limit (a forced wide pair keeps at least the lower edge).
        lo = tuning.WIDE_BINARY_SEPARATION_MIN_AU
        hi = max(lo, wide_binary.wide_pair_limit_au(system.system_config, system.primary_star, system.secondary_star))
        assert lo <= system.pair_orbit.separation_au <= hi
        assert 0 <= system.pair_orbit.eccentricity < tuning.WIDE_BINARY_ECCENTRICITY_MAX
        assert system.pair_orbit.periapsis_au <= system.pair_orbit.separation_au <= system.pair_orbit.apoapsis_au

        assert system.primary_star.a_crit_au is not None
        assert system.secondary_star.a_crit_au is not None
        assert system.primary_star.a_crit_au < system.pair_orbit.separation_au
        assert system.secondary_star.a_crit_au < system.pair_orbit.separation_au

        for planet in system.primary.orbiters:
            assert _orbit_edge(planet) <= system._orbit_ceiling_au(system.primary_star) + 1e-6
        for planet in system.secondary.orbiters:
            assert _orbit_edge(planet) <= system._orbit_ceiling_au(system.secondary_star) + 1e-6

        assert render_support.text(system).strip()


def test_wide_binary_stars_share_one_age_within_both_lifespans():
    for seed in range(40):
        with draw.bound(f"wide-binary-age-{seed}"):      # TEST.737: fixed streams, so the search finds the same wide pair in every run
            system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True, MAX_PLANETS=True))
        if system.binary_type == "wide":
            break
    else:
        pytest.fail("none of 40 fixed streams drew a wide binary")
    # The pair shares one age (GEN.53), and it stays within both stars'
    # own (possibly different) lifespans.
    assert system.primary_star.age == system.secondary_star.age
    assert system.primary_star.age <= system.primary_star.lifespan * 1.001
    assert system.secondary_star.age <= system.secondary_star.lifespan * 1.001


def test_wide_binary_round_trips_through_to_dict_from_dict():
    system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True, MAX_PLANETS=True))

    data = system.to_dict()
    assert data["binary_type"] == "wide"
    assert data["is_binary"] is True
    assert data["secondary_star"] is not None
    assert data["orbit_nodes"] and "wide_binary" not in data     # GEN.640 slice b: the pair is its node

    reloaded = StarSystem.from_dict(data)

    assert reloaded.binary_type == "wide"
    assert reloaded.primary_star.mass == system.primary_star.mass
    assert reloaded.secondary_star.mass == system.secondary_star.mass
    assert reloaded.primary_star.a_crit_au == system.primary_star.a_crit_au
    assert reloaded.secondary_star.a_crit_au == system.secondary_star.a_crit_au
    assert reloaded.pair_orbit == system.pair_orbit
    assert len(reloaded.primary.orbiters) == len(system.primary.orbiters)
    assert len(reloaded.secondary.orbiters) == len(system.secondary.orbiters)
    assert render_support.text(reloaded) == render_support.text(system)


def test_close_binary_default_still_reachable_when_wide_binary_forced_false():
    system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=False))
    assert system.binary_type == "close"
    assert system.secondary is None
    assert system.binary_type != "wide"


# ---------------------------------------------------------------------------
# GEN.228: the two stars' orbit regions never overlap -- Hill sphere cap,
# closest-approach clearance, and comets kept inside each star's limit.
# ---------------------------------------------------------------------------

def test_hill_radius_in_pair_equal_masses_circular():
    # a * (1/2 / 3)^(1/3) = a * (1/6)^(1/3)
    assert hill_radius_in_pair_au(100.0, 0.5, 0.0) == pytest.approx(100.0 * (1 / 6) ** (1 / 3))


def test_hill_radius_in_pair_shrinks_at_periapsis():
    assert hill_radius_in_pair_au(100.0, 0.5, 0.5) == pytest.approx(0.5 * hill_radius_in_pair_au(100.0, 0.5, 0.0))


def test_each_star_limit_is_inside_its_hill_sphere_and_the_fit():
    for trial in range(10):
        with draw.bound(f"wide-binary-star-limit-{trial}"):        # TEST.856
            system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True))
        pair = system.pair_orbit
        heavy, light = sorted((system.primary_star, system.secondary_star), key=lambda star: -star.mass)
        total = heavy.mass + light.mass
        for star, other in ((heavy, light), (light, heavy)):
            hill = hill_radius_in_pair_au(pair.separation_au, star.mass / total, pair.eccentricity)
            fit = holman_wiegert_critical_semimajor_axis(pair.separation_au, other.mass / total, pair.eccentricity)
            assert star.a_crit_au == pytest.approx(min(hill, fit))


def test_cross_star_clearance_uses_the_closest_approach():
    # Far apart on average (200 AU) but 100 AU at periapsis: two planets at
    # 49.99 AU leave 0.02 AU between them when the stars are closest.
    system = _wide_system_for_clearance_test(separation_au=200.0, primary_a_crit_au=50.0, secondary_a_crit_au=50.0)
    _set_pair(system, 200.0, 0.5)   # 100 AU at periapsis
    system.primary.orbiters = [_StubPlanet(distance=49.99)]
    system.secondary.orbiters = [_StubPlanet(distance=49.99)]

    removed = validation.cross_star_clearance(system)

    assert len(removed) == 1
    assert len(system.primary.orbiters) + len(system.secondary.orbiters) == 1


def _comet(perihelion_au, eccentricity, orbit_type="elliptical"):
    comet = object.__new__(Comet)
    comet.orbit_type = orbit_type
    comet.perihelion_distance_au = perihelion_au
    comet.eccentricity = eccentricity
    return comet


def test_comet_apoapsis():
    assert validation.comet_apoapsis_au(_comet(1.0, 0.5)) == pytest.approx(3.0)
    assert validation.comet_apoapsis_au(_comet(1.0, 0.999, "parabolic")) == float("inf")


def test_trim_comets_keeps_only_those_inside_the_ceiling():
    comets = [_comet(1.0, 0.5), _comet(1.0, 0.99), _comet(1.0, 0.999, "parabolic")]
    removed = validation.trim_comets_to_orbit_ceiling(comets, 10.0)
    assert comets == [comets[0]]
    assert len(removed) == 2


def test_check_star_system_flags_a_comet_beyond_the_limit_and_stabilize_removes_it():
    system = _wide_system_for_clearance_test(separation_au=100.0, primary_a_crit_au=20.0, secondary_a_crit_au=20.0)
    system.primary.orbiters, system.secondary.orbiters = [], []
    system.comets = [_comet(1.0, 0.99)]
    system.secondary_comets = [_comet(1.0, 0.5)]
    system.comets[0].name = "Far Comet"
    problems = validation.check_star_system(system)
    assert [problem.body for problem in problems] == ["Far Comet"]

    report = validation.stabilize_star_system(system, allow_removal=True)

    assert report.removed == ["Far Comet"]
    assert not report.problems
    assert len(system.secondary_comets) == 1


@pytest.mark.parametrize("chunk", range(6))
def test_wide_binaries_never_overlap(chunk):
    """Sixty wide binaries (six chunks of ten, so that each is under the gate's cap and the chunks run side by side, TEST.856), comets forced on: no planet or comet orbit
    reaches the other star's region, and the system passes `check_star_system`."""
    wide = 0
    for trial in range(10 * chunk, 10 * chunk + 10):
        with draw.bound(f"wide-binary-never-overlap-{trial}"):        # TEST.856: fixed streams, so the 60 systems are the same in every run
            system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True, COMETS=True))
        if system.binary_type != "wide":
            continue
        wide += 1
        pair = system.pair_orbit
        for star, planets, comets in ((system.primary_star, system.primary.orbiters, system.comets),
                                      (system.secondary_star, system.secondary.orbiters, system.secondary_comets)):
            for body in planets:
                assert validation.reach_au(body) <= star.a_crit_au * (1 + 1e-9)
            for comet in comets:
                assert validation.comet_apoapsis_au(comet) <= star.a_crit_au * (1 + 1e-9)
        reach_p = max((validation.reach_au(b) for b in system.primary.orbiters), default=0.0)
        reach_s = max((validation.reach_au(b) for b in system.secondary.orbiters), default=0.0)
        assert reach_p + reach_s < pair.periapsis_au
        assert not validation.check_star_system(system)
    assert wide


@pytest.mark.parametrize("seed", [216, 420, 520, 738])
def test_no_body_sits_past_the_ceiling_of_the_stars_final_age(seed):
    # GEN.325: the place's survival limit falls with the star's age, so no body may sit past the ceiling of the star's age. These four streams
    # drew a planet or belt past it when the age was raised after the planets (301 to 593 AU against 275 to 285 AU); the age is now fixed first (GEN.1546).
    with draw.bound(draw.Stream(f"final-age-ceiling:{seed}")):
        system = StarSystem(system_config=make_config("G2V", BINARY_SYSTEM=True, WIDE_BINARY=True, MAX_PLANETS=True))
    for star, planets in ((system.primary_star, system.primary.orbiters), (system.secondary_star, system.secondary.orbiters)):
        for body in planets:
            assert _orbit_edge(body) <= system._orbit_ceiling_au(star) + 1e-6
