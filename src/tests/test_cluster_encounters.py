# tests/test_cluster_encounters.py

"""GEN.2178: the deterministic encounter stream (`physics/cluster_encounters.py`): mean count, order-free determinism and one law with `cluster_unbinding`."""

import math

import pytest

from planetgen.physics import cluster_encounters as ce
from planetgen.physics import cluster_unbinding

HISTORY = cluster_unbinding.history_of(1.0e4, 3.0, 0.1)
B_MAX = 2000.0


def test_the_mean_count_over_many_stars_equals_the_expected_number():
    expected = ce.expected_encounters(HISTORY, B_MAX)
    counts = [len(ce.encounters("c1", star, HISTORY, 0.0, 100.0, B_MAX)) for star in range(200)]
    mean = sum(counts) / len(counts)
    assert mean == pytest.approx(expected, abs=4.0 * math.sqrt(expected / len(counts)) + 0.05)


def test_the_same_star_gives_the_same_stream_and_another_star_a_different_one():
    one = ce.encounters("c1", 7, HISTORY, 0.0, 100.0, B_MAX)
    assert one == ce.encounters("c1", 7, HISTORY, 0.0, 100.0, B_MAX)
    assert one != ce.encounters("c1", 8, HISTORY, 0.0, 100.0, B_MAX)


def test_a_span_read_in_pieces_or_in_another_order_is_the_same_stream():
    whole = ce.encounters("c1", 3, HISTORY, 0.0, 100.0, B_MAX)
    backwards = ce.encounters("c1", 3, HISTORY, 50.0, 100.0, B_MAX) + ce.encounters("c1", 3, HISTORY, 0.0, 50.0, B_MAX)
    assert sorted(backwards, key=lambda e: e.time_myr) == whole
    assert [e.time_myr for e in whole] == sorted(e.time_myr for e in whole)


def test_every_encounter_lies_in_the_span_and_inside_the_ranges():
    for e in ce.encounters("c2", 1, HISTORY, 20.0, 80.0, B_MAX):
        assert 20.0 <= e.time_myr < 80.0 and 0.0 <= e.b_au <= B_MAX and 0.1 <= e.mass_sol <= 8.0 and e.speed_kms > 0.0


def test_the_survival_fraction_is_the_unbinding_modules_own_function():
    assert ce.survival_fraction is cluster_unbinding.survival_fraction
    assert ce.survival_fraction(1000.0, HISTORY) == cluster_unbinding.survival_fraction(1000.0, HISTORY)


def test_no_density_gives_no_encounters_and_a_later_start_counts_only_the_later_part():
    assert ce.encounters("c1", 1, ((50.0, 0.0, 2.0),), 0.0, 50.0, B_MAX) == []
    assert ce.expected_encounters(HISTORY, B_MAX, from_myr=50.0) < ce.expected_encounters(HISTORY, B_MAX)


def test_the_perturber_mass_inverse_transform_spans_its_range_and_is_monotone():
    assert ce.perturber_mass_sol(0.0) == pytest.approx(0.1)
    assert ce.perturber_mass_sol(0.999999) < 8.0
    assert ce.perturber_mass_sol(0.2) < ce.perturber_mass_sol(0.8)


def test_bad_inputs_are_refused():
    with pytest.raises(ce.ClusterEncounterError):
        ce.encounters("c1", 1, HISTORY, 10.0, 5.0, B_MAX)
    with pytest.raises(ce.ClusterEncounterError):
        ce.rate_per_myr(1.0, 1.0, 0.0)
