# tests/test_collision_screen.py

"""GEN.2135: the collision and crossing screen (`physics/collision_screen.py`) against hand cases and the multi-star plan's arithmetic."""

import math

import pytest

from planetgen.physics import collision_screen as cs
from planetgen.physics import constants

SUN = constants.SOLAR_MASS_TO_KG
EARTH = 5.972e24
AU = constants.AU_M


def track(key, a_au, e=0.0, mass=EARTH, radius=6.371e6):
    return cs.Track(key, a_au * AU, e, radius, mass, SUN)


def test_periapsis_and_apoapsis_follow_the_elements():
    t = track("a", 2.0, 0.25)
    assert t.periapsis_m == pytest.approx(1.5 * AU)
    assert t.apoapsis_m == pytest.approx(2.5 * AU)


def test_circular_orbits_far_apart_do_not_cross_and_eccentric_ones_do():
    assert not cs.orbits_cross(track("a", 1.0), track("b", 2.0))
    assert cs.orbits_cross(track("a", 1.0, 0.0), track("b", 1.3, 0.3))


def test_crossing_pairs_are_sorted_and_independent_of_input_order():
    tracks = [track("c", 1.3, 0.3), track("a", 1.0), track("b", 5.0)]
    assert cs.crossing_pairs(tracks) == [("a", "c")]
    assert cs.crossing_pairs(list(reversed(tracks))) == [("a", "c")]


def test_two_tracks_with_one_key_are_refused():
    with pytest.raises(cs.ScreenError):
        cs.crossing_pairs([track("a", 1.0), track("a", 2.0)])


def test_an_eccentricity_of_one_is_refused():
    with pytest.raises(cs.ScreenError):
        track("a", 1.0, 1.0)


def test_the_close_approach_classes_follow_the_distance():
    hill = 1.0e9
    assert cs.close_approach_class(5.0e6, hill, 1.0e7) == "collision"
    assert cs.close_approach_class(2.0e7, hill, 1.0e7, roche_m=3.0e7) == "disruption"
    assert cs.close_approach_class(2.0e9, hill, 1.0e7, roche_m=3.0e7) == "scattering"
    assert cs.close_approach_class(5.0e9, hill, 1.0e7) == "none"


def test_focusing_raises_the_cross_section_above_the_geometric_one():
    geometric = cs.intrinsic_cross_section_m2(6.371e6, 1.0e6)
    focused = cs.focused_cross_section_m2(6.371e6, 1.0e6, EARTH, 1.0e22, 5000.0)
    assert focused > geometric
    slow = cs.focused_cross_section_m2(6.371e6, 1.0e6, EARTH, 1.0e22, 500.0)
    assert slow > focused


def test_a_fast_pass_tends_to_the_geometric_cross_section():
    geometric = cs.intrinsic_cross_section_m2(1.0e6, 1.0e6)
    assert cs.focused_cross_section_m2(1.0e6, 1.0e6, 1.0e20, 1.0e20, 1.0e8) == pytest.approx(geometric, rel=1e-6)


def test_the_flyby_fit_reproduces_its_reference_point_and_falls_with_eccentricity():
    assert cs.flyby_cross_section_au2(1.0, 0.0, 1.0) == pytest.approx(1000.0 * math.exp(1.6))
    assert cs.flyby_cross_section_au2(1.0, 0.5, 1.0) < cs.flyby_cross_section_au2(1.0, 0.0, 1.0)
    assert cs.flyby_cross_section_au2(30.0, 0.0, 1.0) == pytest.approx(30.0 * cs.flyby_cross_section_au2(1.0, 0.0, 1.0))


def test_the_flyby_fit_refuses_a_field_speed():
    with pytest.raises(cs.ScreenError):
        cs.flyby_cross_section_au2(30.0, 0.0, 40.0)


def test_a_field_flyby_loses_few_outer_giants():
    fraction = cs.flyby_loss_fraction(30.0, 0.0, 40.0, 0.1, 1.0e10)
    assert 0.0 < fraction < 0.05


def test_the_field_star_collision_rate_matches_the_plan_arithmetic():
    rate = cs.field_collision_rate_per_star_yr()
    assert 1.0e-18 < rate < 1.0e-16


def test_a_close_pair_is_hard_and_a_wide_one_soft():
    assert cs.is_hard_binary(SUN, SUN, 1.0 * AU, SUN, 1.0e3)
    assert not cs.is_hard_binary(SUN, SUN, 3.0e4 * AU, SUN, 1.0e3)


def test_the_node_screen_compares_periapsis_with_the_summed_reach():
    assert cs.cross_system_node_screen(100.0 * AU, 60.0 * AU, 60.0 * AU)
    assert not cs.cross_system_node_screen(500.0 * AU, 60.0 * AU, 60.0 * AU)


def test_regular_orbits_forecast_forever_and_chaotic_ones_a_few_lyapunov_times():
    assert cs.predictability_horizon_yr(True, 100.0) == math.inf
    assert cs.predictability_horizon_yr(False, 100.0) == pytest.approx(cs.CHAOTIC_LYAPUNOV_TIMES * cs.LYAPUNOV_ORBITS * 100.0)


def test_the_sweep_finds_a_head_on_pair():
    hit, t = cs.sweep_pair((1000.0, 0.0, 0.0), (-10.0, 0.0, 0.0), 100.0, 200.0)
    assert hit and t == pytest.approx(90.0)
