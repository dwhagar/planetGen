# tests/test_small_body_pairs.py

"""GEN.2004 slice a: the laws of a cold classical pair of near-equal small bodies (`physics/small_body_pairs.py`): the ratio law against the survey's brightness differences, the separation law inside contact and
the Hill limit, Kepler's law and the center the two go round, and the whole pair for a typical member."""

import math

import pytest

from planetgen.physics import clearance_ledger, constants, hosting_gate, relations, small_body_pairs as sbp

SUN = 1.989e30
AU = 1.495978707e11
DENSITY = 1000.0


def sphere_radius(mass_kg):
    return (3.0 * mass_kg / (4.0 * math.pi * DENSITY)) ** (1.0 / 3.0)


HEAVIER = 4.0e20
"""kg: a cold classical body of about 460 km across at one density."""


def test_only_the_cold_populations_make_a_pair_and_each_is_a_population_of_the_gate():
    assert set(sbp.PAIR_POPULATIONS) <= set(hosting_gate.SATELLITE_SHARE_CLASSES)
    assert sbp.makes_pairs("trans-neptunian-cold")
    for population in ("trans-neptunian-hot", "belt-small-body", "inner-small-body", "planet"):
        assert not sbp.makes_pairs(population)


def test_the_ratio_of_diameters_runs_over_the_surveys_range_and_is_uniform_in_it():
    low, high = sbp.COLD_DIAMETER_RATIO_RANGE
    assert sbp.diameter_ratio(0.0) == pytest.approx(low) and low == pytest.approx(10.0 ** (-1.2 / 5.0), abs=0.001)
    assert sbp.diameter_ratio(0.999999) == pytest.approx(high, abs=1e-5)
    values = [sbp.diameter_ratio(index / 1000.0) for index in range(1000)]
    assert values == sorted(values)
    assert sum(1 for v in values if v > 0.7) / 1000.0 == pytest.approx(0.706, abs=0.005)       # the survey has 20 of 24 over 0.7 (0.83): inside the error of 24 binaries
    assert sorted(values)[500] == pytest.approx(0.7875, abs=0.001)


def test_the_mass_ratio_is_the_cube_of_the_diameter_ratio_at_one_density():
    assert sbp.mass_ratio(1.0) == 1.0
    assert sbp.mass_ratio(0.8) == pytest.approx(0.512)
    assert sbp.mass_ratio(0.575) == pytest.approx(0.575 ** 3)
    for bad in (0.0, -0.1, 1.2):
        with pytest.raises(sbp.PairError):
            sbp.mass_ratio(bad)


@pytest.mark.parametrize("draw", (-0.1, 1.0, 2.0))
def test_a_draw_outside_zero_to_one_is_refused(draw):
    with pytest.raises(sbp.PairError):
        sbp.diameter_ratio(draw)
    with pytest.raises(sbp.PairError):
        sbp.separation_m(draw, 1e5, 1e5, 8e20, SUN, 44.0 * AU)


def test_the_separation_runs_log_uniformly_over_the_hill_range_and_never_outside_the_stable_zone():
    heavier_radius, lighter_radius = sphere_radius(HEAVIER), sphere_radius(0.5 * HEAVIER)
    total = 1.5 * HEAVIER
    hill = relations.hill_radius(44.0 * AU, total, SUN)
    low, high = sbp.SEPARATION_HILL_RANGE
    first = sbp.separation_m(0.0, heavier_radius, lighter_radius, total, SUN, 44.0 * AU)
    last = sbp.separation_m(0.999999, heavier_radius, lighter_radius, total, SUN, 44.0 * AU)
    assert first == pytest.approx(low * hill, rel=1e-9) and last == pytest.approx(high * hill, rel=1e-4)
    middle = sbp.separation_m(0.5, heavier_radius, lighter_radius, total, SUN, 44.0 * AU)
    assert middle == pytest.approx(math.sqrt(low * high) * hill, rel=1e-9)         # the geometric middle
    limit = clearance_ledger.moon_hill_fraction(0.0)[0] * hill
    for index in range(100):
        value = sbp.separation_m(index / 100.0, heavier_radius, lighter_radius, total, SUN, 44.0 * AU)
        assert heavier_radius + lighter_radius <= value <= min(high * hill, limit) + 1e-6


def test_a_pair_never_overlaps_and_none_is_made_when_the_orbit_has_no_room_outside_contact():
    # a body so close to its star that the Hill radius is under the two radii: nothing fits
    assert sbp.separation_m(0.5, 1.0e6, 1.0e6, 8.0e20, SUN, 0.2 * AU) is None
    heavier_radius = sphere_radius(HEAVIER)
    # a tight pair: the Hill range starts under contact, so the floor is contact
    tight = sbp.separation_m(0.0, heavier_radius, heavier_radius, 2.0 * HEAVIER, SUN, 44.0 * AU)
    assert tight >= 2.0 * heavier_radius


def test_the_period_is_keplers_third_law_with_both_masses():
    a = 2.0e7
    expected = 2.0 * math.pi * math.sqrt(a ** 3 / (constants.G * (HEAVIER + 0.5 * HEAVIER)))
    assert sbp.period_s(a, HEAVIER, 0.5 * HEAVIER) == pytest.approx(expected, rel=1e-12)
    with pytest.raises(sbp.PairError):
        sbp.period_s(0.0, HEAVIER, HEAVIER)


def test_the_two_go_round_one_center_the_lighter_one_the_farther_and_the_momenta_balance():
    a = 2.0e7
    heavier_offset, lighter_offset = sbp.barycenter_offsets_m(a, HEAVIER, 0.4 * HEAVIER)
    assert heavier_offset + lighter_offset == pytest.approx(a, rel=1e-12)
    assert heavier_offset < lighter_offset
    assert HEAVIER * heavier_offset == pytest.approx(0.4 * HEAVIER * lighter_offset, rel=1e-12)
    equal = sbp.barycenter_offsets_m(a, HEAVIER, HEAVIER)
    assert equal[0] == equal[1] == pytest.approx(0.5 * a)


def test_a_whole_pair_holds_every_law_together():
    radius = sphere_radius(HEAVIER)
    pair = sbp.draw_pair(HEAVIER, radius, SUN, 44.0 * AU, 0.5, 0.3)
    assert pair.heavier_kg == HEAVIER and pair.lighter_kg == pytest.approx(HEAVIER * pair.diameter_ratio ** 3)
    assert pair.mass_ratio == pytest.approx(pair.lighter_kg / pair.heavier_kg)
    assert pair.lighter_radius_m == pytest.approx(radius * pair.diameter_ratio)
    assert pair.lighter_radius_m == pytest.approx(sphere_radius(pair.lighter_kg), rel=1e-9)          # the radius and the mass agree at one density
    assert pair.separation_m > pair.heavier_radius_m + pair.lighter_radius_m
    assert pair.heavier_offset_m + pair.lighter_offset_m == pytest.approx(pair.separation_m, rel=1e-12)
    assert sbp.SEPARATION_HILL_RANGE[0] <= pair.hill_fraction <= sbp.SEPARATION_HILL_RANGE[1]
    assert pair.period_s == pytest.approx(sbp.period_s(pair.separation_m, pair.heavier_kg, pair.lighter_kg))
    assert pair.eccentricity == sbp.ECCENTRICITY == 0.0
    # a 460 km body at 44 AU holds its companion from a few hundred km to a hundred thousand km, the span the cold classical binaries are seen over
    spread = [sbp.draw_pair(HEAVIER, radius, SUN, 44.0 * AU, 0.5, u / 20.0).separation_m for u in range(20)]
    assert 5.0e5 < min(spread) and max(spread) < 3.0e8


def test_a_pair_about_an_eccentric_orbit_has_a_smaller_hill_sphere_and_so_a_tighter_pair():
    radius = sphere_radius(HEAVIER)
    round_ = sbp.draw_pair(HEAVIER, radius, SUN, 44.0 * AU, 0.5, 0.5)
    eccentric = sbp.draw_pair(HEAVIER, radius, SUN, 44.0 * AU, 0.5, 0.5, orbit_eccentricity=0.3)
    assert eccentric.separation_m < round_.separation_m


def test_the_pairs_of_5000_draws_follow_the_laws_with_no_pair_lost():
    radius = sphere_radius(HEAVIER)
    pairs = [sbp.draw_pair(HEAVIER, radius, SUN, 44.0 * AU, ((index * 7919) % 5000) / 5000.0, ((index * 104729) % 5000) / 5000.0) for index in range(5000)]
    assert all(pair is not None for pair in pairs)
    assert sum(1 for pair in pairs if pair.diameter_ratio > 0.7) / 5000.0 == pytest.approx(0.706, abs=0.01)
    assert sum(1 for pair in pairs if pair.mass_ratio > 0.19) == 5000         # a pair is never a body with a small moon (0.575 cubed is 0.19)
    assert min(pair.mass_ratio for pair in pairs) == pytest.approx(0.575 ** 3, rel=0.01)
