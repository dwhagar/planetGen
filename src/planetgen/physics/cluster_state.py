# planetgen/physics/cluster_state.py

"""
Cluster state over time (GEN.2177; cluster item K1 of the multi-star plan, section 13)
====================================================================================

`cluster_at(...)` gives a bound cluster's state at any age in one pure function: its mass, half-mass radius, half-mass density, one-axis
dispersion, number of stars and regime (`embedded`, `open`, `core_collapsed`, `dissolving` or `dissolved`), built on
`open_cluster_evolution` (mass lost to stellar evolution and to disruption, the radius growing by the expansion factor) and
`cluster_unbinding` (the virial dispersion and half-mass density its history already uses), so the encounter stream (GEN.2178), the member's path
(GEN.2179) and the generator's unbinding read one cluster.

Added here: the half-mass relaxation time `t_rh = 0.138 N / ln(GAMMA_COULOMB N) sqrt(r_h^3 / (G M))` with `M = N m` the cluster's mass (Spitzer; the same as `0.138 sqrt(N) r_h^(3/2) / (sqrt(G m) ln(gamma N))`), the
core-collapse time `CORE_COLLAPSE_RELAXATIONS` relaxation times (a globular's), the mass-segregation time of a star of mass `m` (`t_rh <m> / m`),
and the dissolution age, the age at which the cluster's mass reaches zero (`dissolution_age_yr`).

The cluster's initial mass, its metallicity `z`, its place's density and environment constant (the disruption time), the standard-normal draw of its
birth density and the unit draw of its expansion are stored values of a generated cluster; the function reads them and draws nothing.
"""

import dataclasses
import math

from planetgen import tuning
from planetgen.physics import cluster_unbinding
from planetgen.physics import constants
from planetgen.physics import open_cluster_evolution as oce

MEAN_STAR_MASS_SOL = 0.4
"""float: The mean stellar mass of a cluster, solar masses. (stand-in, tier T6, tweak L0: the mean of a Kroupa-like mass function, which sets N for a given mass.)"""
GAMMA_COULOMB = 0.11
"""float: The Coulomb-logarithm factor of the relaxation time, `ln(gamma N)`. (stand-in, tier T2, tweak L0: the value of the N-body fits for a cluster with a mass spectrum, read second-hand.)"""
RELAXATION_COEFFICIENT = 0.138
"""float: The coefficient of the half-mass relaxation time. (stand-in, tier T2, tweak L0: Spitzer's, as the multi-star plan gives it, to verify.)"""
CORE_COLLAPSE_RELAXATIONS = 15.0
"""float: The core-collapse time of a single-mass cluster in half-mass relaxation times, taken at the top of the quoted few-to-15 range. (stand-in, tier T6, tweak L0: from memory, to verify.)"""
EMBEDDED_MYR = 5.0
"""float: A cluster younger than this is still embedded in its gas. (stand-in, tier T6, tweak L0: gas is cleared in a few Myr.)"""
DISSOLVING_MASS_SHARE = 0.1
"""float: A cluster under this share of its initial mass is dissolving. (stand-in, tier T6, tweak L0: the disruption law runs away once most of the mass is gone.)"""
MIN_CORE_COLLAPSE_STARS = 1.0e4
"""float: Only a cluster of at least this many stars reaches core collapse inside a Hubble time as a rule; below it the regime stays `open`. (stand-in, tier T6, tweak L0: the relaxation time of a small open cluster is short, but its mass is lost long before a collapse completes.)"""

REGIMES = ("embedded", "open", "core_collapsed", "dissolving", "dissolved")
"""tuple: The regimes `ClusterState.regime` takes."""


class ClusterStateError(ValueError):
    """An input the cluster model cannot use."""


@dataclasses.dataclass(frozen=True)
class Cluster:
    """What is stored of a generated cluster: `initial_mass_sol`, `z`, `rho_amb_msun_pc3` and `c_env_myr` (the disruption constant), `density_z` (the standard-normal draw of its birth density) and `expansion_unit` (the unit draw of its expansion)."""

    initial_mass_sol: float
    z: float
    rho_amb_msun_pc3: float
    c_env_myr: float
    density_z: float
    expansion_unit: float


@dataclasses.dataclass(frozen=True)
class ClusterState:
    age_yr: float
    mass_sol: float
    half_mass_radius_pc: float
    half_mass_density_msun_pc3: float
    dispersion_1d_kms: float
    stars: float
    relaxation_time_yr: float
    regime: str


def _checked(cluster, age_yr):
    if not cluster.initial_mass_sol > 0.0 or not math.isfinite(age_yr) or age_yr < 0.0:
        raise ClusterStateError("the initial mass must be positive and the age finite and not negative")


def mass_at(cluster, age_yr):
    """The cluster's mass at `age_yr`, solar masses (0 once disrupted): never above the initial mass and never rising with age."""
    _checked(cluster, age_yr)
    t0 = float(oce.disruption_t0_yr(cluster.rho_amb_msun_pc3, cluster.c_env_myr))
    return float(oce.present_masses(cluster.initial_mass_sol, age_yr, t0, cluster.z))


def half_mass_radius_pc(cluster, age_yr):
    """The half-mass radius at `age_yr`, pc: the birth radius grown by the expansion factor over the expansion age (the radius `cluster_unbinding.history_of` works back from)."""
    _checked(cluster, age_yr)
    return float(oce.half_mass_radii_pc(cluster.initial_mass_sol, age_yr / 1.0e9, cluster.density_z, cluster.expansion_unit))


def relaxation_time_yr(mass_sol, radius_pc, mean_star_mass_sol=MEAN_STAR_MASS_SOL):
    """`t_rh = 0.138 N / ln(gamma N) sqrt(r_h^3 / (G M))`, years, `N = M / m`."""
    if not mass_sol > 0.0 or not radius_pc > 0.0 or not mean_star_mass_sol > 0.0:
        raise ClusterStateError("the mass, the radius and the mean star mass must be positive")
    n = mass_sol / mean_star_mass_sol
    if GAMMA_COULOMB * n <= 1.0:
        return 0.0
    g = cluster_unbinding._G_PC_KM2_S2_PER_MSUN
    seconds_per_pc_over_kms = constants.PARSEC_M / 1000.0
    crossing_s = math.sqrt(radius_pc ** 3 / (g * mass_sol)) * seconds_per_pc_over_kms
    return RELAXATION_COEFFICIENT * n / math.log(GAMMA_COULOMB * n) * crossing_s / constants.SECONDS_PER_YEAR


def core_collapse_time_yr(mass_sol, radius_pc, mean_star_mass_sol=MEAN_STAR_MASS_SOL):
    """The core-collapse time, `CORE_COLLAPSE_RELAXATIONS` half-mass relaxation times, years."""
    return CORE_COLLAPSE_RELAXATIONS * relaxation_time_yr(mass_sol, radius_pc, mean_star_mass_sol)


def segregation_time_yr(relaxation_yr, star_mass_sol, mean_star_mass_sol=MEAN_STAR_MASS_SOL):
    """The time a star of `star_mass_sol` takes to sink to the core, `t_rh <m> / m`, years."""
    if not star_mass_sol > 0.0:
        raise ClusterStateError("the star's mass must be positive")
    return relaxation_yr * mean_star_mass_sol / star_mass_sol


def dissolution_age_yr(cluster, upper_yr=1.4e10, steps=60):
    """The age at which the cluster's mass reaches zero, years, by bisection on `mass_at`; `inf` if it still holds mass at `upper_yr`."""
    if mass_at(cluster, upper_yr) > 0.0:
        return math.inf
    low, high = 0.0, upper_yr
    for _ in range(steps):
        mid = 0.5 * (low + high)
        if mass_at(cluster, mid) > 0.0:
            low = mid
        else:
            high = mid
    return high


def cluster_at(cluster, age_yr, mean_star_mass_sol=MEAN_STAR_MASS_SOL):
    """The `ClusterState` at `age_yr`."""
    _checked(cluster, age_yr)
    mass = mass_at(cluster, age_yr)
    radius = half_mass_radius_pc(cluster, age_yr)
    if mass <= 0.0:
        return ClusterState(age_yr, 0.0, radius, 0.0, 0.0, 0.0, 0.0, "dissolved")
    density = cluster_unbinding.half_mass_density(mass, radius)
    dispersion = cluster_unbinding.virial_dispersion_km_s(mass, radius)
    stars = mass / mean_star_mass_sol
    t_rh = relaxation_time_yr(mass, radius, mean_star_mass_sol)
    if age_yr < EMBEDDED_MYR * 1.0e6:
        regime = "embedded"
    elif mass < DISSOLVING_MASS_SHARE * cluster.initial_mass_sol:
        regime = "dissolving"
    elif stars >= MIN_CORE_COLLAPSE_STARS and age_yr >= CORE_COLLAPSE_RELAXATIONS * t_rh:
        regime = "core_collapsed"
    else:
        regime = "open"
    return ClusterState(age_yr, mass, radius, density, dispersion, stars, t_rh, regime)
