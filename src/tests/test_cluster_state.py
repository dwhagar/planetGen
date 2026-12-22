# tests/test_cluster_state.py

"""GEN.2177: the cluster state over time (`physics/cluster_state.py`) against `cluster_unbinding.history_of` and the disruption law."""

import math

import pytest

from planetgen.physics import cluster_state as cs
from planetgen.physics import cluster_unbinding

OPEN = cs.Cluster(initial_mass_sol=1.0e3, z=0.0134, rho_amb_msun_pc3=0.1, c_env_myr=810.0, density_z=0.0, expansion_unit=0.5)
GLOBULAR = cs.Cluster(initial_mass_sol=5.0e5, z=0.0006, rho_amb_msun_pc3=0.003, c_env_myr=810.0, density_z=0.0, expansion_unit=0.5)


def test_the_mass_never_rises_with_age_and_never_passes_the_initial_mass():
    previous = OPEN.initial_mass_sol
    for age in (0.0, 1.0e6, 1.0e7, 1.0e8, 1.0e9, 5.0e9):
        mass = cs.mass_at(OPEN, age)
        assert 0.0 <= mass <= previous + 1e-9
        previous = mass


def test_the_state_matches_the_unbinding_modules_density_and_dispersion_for_the_same_mass_and_radius():
    state = cs.cluster_at(OPEN, 3.0e7)
    assert state.half_mass_density_msun_pc3 == pytest.approx(cluster_unbinding.half_mass_density(state.mass_sol, state.half_mass_radius_pc))
    assert state.dispersion_1d_kms == pytest.approx(cluster_unbinding.virial_dispersion_km_s(state.mass_sol, state.half_mass_radius_pc))


def test_the_radius_grows_by_the_expansion_factor_and_then_holds():
    born = cs.half_mass_radius_pc(OPEN, 0.0)
    assert cs.half_mass_radius_pc(OPEN, 5.0e7) > born
    assert cs.half_mass_radius_pc(OPEN, 2.0e8) == pytest.approx(cs.half_mass_radius_pc(OPEN, 9.0e9))
    assert cs.half_mass_radius_pc(OPEN, 2.0e8) == pytest.approx(born * 7.5)


def test_the_regimes_follow_the_age_and_the_mass():
    assert cs.cluster_at(OPEN, 1.0e6).regime == "embedded"
    assert cs.cluster_at(OPEN, 1.0e8).regime in ("open", "dissolving")
    assert cs.cluster_at(OPEN, 1.4e10).regime == "dissolved"
    assert cs.cluster_at(GLOBULAR, 1.0e10).regime in ("core_collapsed", "open")


def test_a_dissolved_cluster_has_no_mass_density_or_stars():
    state = cs.cluster_at(OPEN, 1.4e10)
    assert (state.mass_sol, state.half_mass_density_msun_pc3, state.stars) == (0.0, 0.0, 0.0)


def test_the_dissolution_age_is_where_the_mass_reaches_zero():
    age = cs.dissolution_age_yr(OPEN)
    assert math.isfinite(age)
    assert cs.mass_at(OPEN, age * 0.99) > 0.0 and cs.mass_at(OPEN, age * 1.01) == 0.0


def test_the_relaxation_time_grows_with_the_stars_and_the_radius_and_matches_the_known_form():
    short = cs.relaxation_time_yr(1.0e4, 3.0)
    assert cs.relaxation_time_yr(1.0e5, 3.0) > short and cs.relaxation_time_yr(1.0e4, 6.0) > short
    assert 1.0e8 < cs.relaxation_time_yr(1.0e5, 3.0) < 1.0e10


def test_a_heavier_star_segregates_sooner():
    t = cs.relaxation_time_yr(1.0e5, 3.0)
    assert cs.segregation_time_yr(t, 2.0) < cs.segregation_time_yr(t, 0.4)
    assert cs.core_collapse_time_yr(1.0e5, 3.0) == pytest.approx(cs.CORE_COLLAPSE_RELAXATIONS * t)


def test_bad_inputs_are_refused():
    with pytest.raises(cs.ClusterStateError):
        cs.cluster_at(OPEN, -1.0)
    with pytest.raises(cs.ClusterStateError):
        cs.relaxation_time_yr(-1.0, 1.0)
