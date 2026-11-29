"""
GEN.1844: the millisecond pulsars of a globular cluster follow its stellar encounter rate (`planetgen.generation.cluster_compact_binaries.encounter_rate`, `millisecond_pulsar_excess`,
`phenomenon_scatter.recycled_share`; stand-ins CB6 to CB8 of section 6.340). The encounter rate Gamma is `rho_0^2 r_0^3 / sigma` of the King model of the cluster; its pulsars are the field's share times
`1 + (CLUSTER_MILLISECOND_PULSAR_EXCESS - 1) (Gamma / Gamma_ref)^0.651`, which averages `CLUSTER_MILLISECOND_PULSAR_EXCESS` by mass over a generated cluster system; a row of the field keeps its share.
"""

import math
from types import SimpleNamespace

import numpy
import pytest

from planetgen import tuning
from planetgen.generation import cluster_compact_binaries as cluster_binaries
from planetgen.generation import clusters, component_pass, phenomenon_scatter, scatter_companions
from tests.test_gen_scatter_companions import _seeds


def _cluster(mass, radius, w0=7):
    return SimpleNamespace(mass_solar=mass, half_mass_radius_pc=radius, king_w0=w0, age_gy=11.0)


TYPICAL = _cluster(2.0e5, 5.0)
COMPACT = _cluster(1.0e6, 2.0, w0=11)
SPARSE = _cluster(2.0e4, 20.0, w0=4)


def test_the_encounter_rate_rises_with_the_density_and_falls_with_the_size():
    assert cluster_binaries.encounter_rate(1.0e6, 2.0, 11) > cluster_binaries.encounter_rate(2.0e5, 5.0, 7) > cluster_binaries.encounter_rate(2.0e4, 20.0, 4) > 0.0
    # twice the mass in one half-mass radius is more than twice the rate (rho^2 r^3 over a dispersion that rises as the root of the mass)
    assert cluster_binaries.encounter_rate(4.0e5, 5.0, 7) > 2.0 * cluster_binaries.encounter_rate(2.0e5, 5.0, 7)


def test_a_cluster_without_a_king_profile_takes_a_plummer_sphere():
    rate = cluster_binaries.encounter_rate(2.0e5, 5.0, None)
    assert rate > 0.0 and math.isfinite(rate)
    assert 0.1 < rate / cluster_binaries.encounter_rate(2.0e5, 5.0, 7) < 10.0


def test_the_field_has_no_excess_and_a_cluster_always_keeps_the_fields_pulsars():
    assert cluster_binaries.millisecond_pulsar_excess(None) == 1.0
    for cluster in (TYPICAL, COMPACT, SPARSE):
        assert cluster_binaries.millisecond_pulsar_excess(cluster) > 1.0


def test_a_denser_cluster_has_more_pulsars_per_neutron_star_at_the_fitted_power():
    low, mid, high = (cluster_binaries.millisecond_pulsar_excess(c) for c in (SPARSE, TYPICAL, COMPACT))
    assert low < mid < high
    # the encounter channel alone follows Gamma to the power of the fit: remove the field's 1 and compare two clusters
    rate = cluster_binaries.encounter_rate
    ratio = (high - 1.0) / (mid - 1.0)
    expected = (rate(COMPACT.mass_solar, COMPACT.half_mass_radius_pc, COMPACT.king_w0) / rate(TYPICAL.mass_solar, TYPICAL.half_mass_radius_pc, TYPICAL.king_w0)) ** tuning.CLUSTER_MILLISECOND_PULSAR_ENCOUNTER_EXPONENT
    assert ratio == pytest.approx(expected, rel=1.0e-9)
    assert tuning.CLUSTER_MILLISECOND_PULSAR_ENCOUNTER_EXPONENT == pytest.approx(1.5 / math.log(10.0), abs=1.0e-3)


def test_the_recycled_share_of_a_cluster_is_the_fields_times_the_excess_and_never_over_one():
    field = phenomenon_scatter.NEUTRON_STAR_RECYCLED_SHARE
    assert phenomenon_scatter.recycled_share(None) == field
    assert phenomenon_scatter.recycled_share(TYPICAL) == pytest.approx(field * cluster_binaries.millisecond_pulsar_excess(TYPICAL))
    assert cluster_binaries.recycled_share(0.5, COMPACT) == 1.0


def test_the_excess_averaged_by_mass_over_a_generated_cluster_system_is_the_registered_one():
    """The calibration of `CLUSTER_ENCOUNTER_RATE_REFERENCE` (stand-in CB8): 471 clusters of three seeds average the registered excess by mass, to 10 percent."""
    mass, excess = [], []
    for seed in (1, 2, 3):
        for cluster in clusters.generate_clusters(seed * 1000 + 7, 157):
            if cluster.profile == "king":
                mass.append(cluster.mass_solar)
                excess.append(cluster_binaries.millisecond_pulsar_excess(cluster))
    mean = float(numpy.dot(mass, excess) / sum(mass))
    assert mean == pytest.approx(tuning.CLUSTER_MILLISECOND_PULSAR_EXCESS, rel=0.10)


def test_the_generated_cluster_system_holds_the_galactic_total_of_pulsars():
    """157 clusters hold the 2,280 (790 to 5,000) millisecond pulsars estimated for the Galactic clusters (R5380), at the cluster's own neutron star rows."""
    rate = dict(((kind, subtype), value) for kind, subtype, value in component_pass.phenomenon_rates(0.08))[("neutron-star", None)]
    total = 0.0
    for seed in (1, 2, 3):
        for cluster in clusters.generate_clusters(seed * 1000 + 7, 157):
            total += cluster.expected_systems * rate * phenomenon_scatter.recycled_share(cluster)
    total /= 3.0
    assert 790.0 < total < 5000.0


def test_a_neutron_star_row_of_a_dense_cluster_is_a_millisecond_pulsar_more_often_than_one_of_the_field():
    seeds = _seeds(60000)
    field = sum(scatter_companions.phenomenon_companion("neutron-star", None, seed)[1] for seed in seeds if scatter_companions.phenomenon_companion("neutron-star", None, seed))
    cluster = sum(scatter_companions.phenomenon_companion("neutron-star", None, seed, COMPACT)[1] for seed in seeds if scatter_companions.phenomenon_companion("neutron-star", None, seed, COMPACT))
    assert cluster > field


def test_a_class_of_the_field_is_not_touched():
    assert phenomenon_scatter.row_density_divisor("neutron-star", None) == phenomenon_scatter.row_density_divisor("neutron-star", None, None)
    assert phenomenon_scatter.cluster_rate_ratio("black-hole", "stellar", TYPICAL) > 0.0
