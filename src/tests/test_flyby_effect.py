"""GEN.2180: what one encounter of the cluster's stream does to a planet (`physics/flyby_effect.py`)."""

import math

import pytest

from planetgen.physics import cluster_encounters, cluster_unbinding
from planetgen.physics import flyby_effect as fe

A, HOST, V = 1000.0, 1.0, 2.0       # AU, solar masses, km/s


def test_the_unbinding_radius_is_the_cross_section_of_the_cluster_law():
    for mass in (0.2, 0.4, 1.0):
        b = fe.unbinding_b_au(A, mass, V)
        assert math.pi * b * b == pytest.approx(cluster_unbinding.cross_section_au2(A, mass, V), rel=1e-12)


def test_the_stream_inside_the_unbinding_radius_reproduces_the_survival_law():
    # per piece of a cluster's history the mean number of encounters inside b_u (the cluster's mean star, the piece's own speed) is the rate of the survival law, duration / tau
    history = cluster_unbinding.history_of(5000.0, 3.0, 0.5)
    total = 0.0
    for duration, density, speed in history:
        b_u = fe.unbinding_b_au(A, cluster_encounters.MEAN_STAR_MASS_SOL, speed)
        total += cluster_encounters.expected_encounters(((duration, density, speed),), b_u)
    assert total == pytest.approx(-math.log(cluster_unbinding.survival_fraction(A, history)), rel=1e-9)


def test_inside_the_unbinding_radius_the_planet_is_ejected():
    b_u = fe.unbinding_b_au(A, 0.4, V)
    assert fe.apply(0.5 * b_u, 0.4, V, A, 0.1, HOST, "x").outcome == "ejected"


def test_a_perturber_through_the_planetary_system_is_escalated():
    b_u = fe.unbinding_b_au(A, 0.4, V)
    inside = 1.5 * fe.unbinding_b_au(A, 0.4, V)
    assert inside > b_u
    assert fe.apply(inside, 0.4, V, A, 0.0, HOST, "x").outcome == "escalated"


def test_a_distant_pass_kicks_the_planet_by_the_unbinding_kick_over_the_distance():
    b = 50.0 * fe.unbinding_b_au(A, 0.4, V)
    effect = fe.apply(b, 0.4, V, A, 0.0, HOST, "seed")
    assert effect.eta == pytest.approx(cluster_unbinding.UNBINDING_KICK_OVER_CIRCULAR / 50.0)
    assert effect.outcome == "kicked"
    assert effect.eccentricity > 0.0 and effect.axis_au == pytest.approx(A, rel=0.1)


def test_a_far_pass_changes_nothing_worth_storing():
    b = 1.0e5 * fe.unbinding_b_au(A, 0.4, V)
    effect = fe.apply(b, 0.4, V, A, 0.2, HOST, "x")
    assert effect.outcome == "unchanged" and (effect.axis_au, effect.eccentricity) == (A, 0.2)


def test_the_same_encounter_on_the_same_planet_gives_the_same_result_and_another_seed_another():
    b = 20.0 * fe.unbinding_b_au(A, 0.4, V)
    assert fe.apply(b, 0.4, V, A, 0.1, HOST, "s1") == fe.apply(b, 0.4, V, A, 0.1, HOST, "s1")
    assert fe.apply(b, 0.4, V, A, 0.1, HOST, "s1") != fe.apply(b, 0.4, V, A, 0.1, HOST, "s2")


def test_a_bad_input_is_refused():
    with pytest.raises(fe.FlybyError):
        fe.apply(0.0, 0.4, V, A, 0.1, HOST, "x")
    with pytest.raises(fe.FlybyError):
        fe.apply(100.0, 0.4, V, A, 1.0, HOST, "x")
