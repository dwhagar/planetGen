"""GEN.2170: a wide node's drift carried forward (`physics/wide_node_drift.py`)."""

import math

import pytest

from planetgen.physics import wide_node_drift as wd
from planetgen.physics import wide_node_history as wh

A, E0, TAU = 5000.0, 0.5, 1.0e8
YR = 1.0e9


def test_a_span_read_in_pieces_gives_the_state_and_the_events_of_the_span_read_whole():
    limit = 800.0
    whole = wd.drift_from_eccentricity(A, E0, TAU, 0.0, YR, "s", "n", limit)
    first = wd.drift_from_eccentricity(A, E0, TAU, 0.0, 0.37 * YR, "s", "n", limit)
    second = wd.drift(A, first.j_end, TAU, 0.37 * YR, YR, "s", "n", limit)
    assert second.j_end == whole.j_end and second.e_end == whole.e_end
    assert min(first.q_min_au, second.q_min_au) == whole.q_min_au
    times = [t for t in (first.crossed_yr, second.crossed_yr) if t is not None]
    assert (min(times) if times else None) == whole.crossed_yr


def test_the_angular_momentum_stays_in_range_and_the_pericentre_never_exceeds_the_axis():
    result = wd.drift_from_eccentricity(A, 0.9, 1.0e7, 0.0, 5.0e9, "s", "n")
    assert 0.0 <= result.j_end <= 1.0 and 0.0 <= result.e_end < 1.0
    assert result.q_min_au <= A * (1.0 - 0.9) and result.q_min_au >= 0.0


def test_the_same_node_gives_the_same_bits_and_another_node_another_walk():
    a = wd.drift_from_eccentricity(A, E0, TAU, 0.0, YR, "s", "n1")
    assert a == wd.drift_from_eccentricity(A, E0, TAU, 0.0, YR, "s", "n1")
    assert a != wd.drift_from_eccentricity(A, E0, TAU, 0.0, YR, "s", "n2")


def test_a_node_that_is_not_wide_or_has_no_drive_keeps_its_ellipse():
    near = wd.drift_from_eccentricity(wh.WIDE_AXIS_AU, E0, TAU, 0.0, YR, "s", "n")
    assert near.e_end == pytest.approx(E0) and near.q_min_au == pytest.approx(wh.WIDE_AXIS_AU * (1.0 - E0))
    still = wd.drift_from_eccentricity(A, E0, math.inf, 0.0, YR, "s", "n")
    assert still.e_end == pytest.approx(E0)


def test_a_quicker_drive_reaches_the_limit_more_often():
    limit = wh.lost_planet_pericentre_au(30.0)      # a planet at 30 AU is unseated inside 150 AU
    def share(tau):
        hits = 0
        for node in range(200):
            if wd.drift_from_eccentricity(A, E0, tau, 0.0, 1.0e10, "s", f"n{node}", limit).crossed_yr is not None:
                hits += 1
        return hits / 200.0
    assert share(1.0e8) > share(1.0e10)


def test_a_node_that_starts_inside_the_limit_is_crossed_at_once():
    result = wd.drift_from_eccentricity(A, 0.99, TAU, 100.0, 1.0e6, "s", "n", 100.0)       # q = 50 AU against 100 AU
    assert result.crossed_yr == 100.0


def test_a_bad_input_is_refused():
    with pytest.raises(wh.WideNodeError):
        wd.drift(A, 1.5, TAU, 0.0, YR, "s", "n")
    with pytest.raises(wh.WideNodeError):
        wd.drift(A, 0.5, TAU, YR, 0.0, "s", "n")
