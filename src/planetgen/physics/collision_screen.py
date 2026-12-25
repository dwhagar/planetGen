# planetgen/physics/collision_screen.py

"""
The collision and crossing screen (GEN.2135; merged item M4 of the 12-21 impact and orbit list)
===========================================================================================

One pure module that answers three questions about bodies on orbits, with no draw and no stored value: **which bodies can reach
which** (the crossing screen), **how often** (intrinsic and gravity-focused cross-sections and the rate they give) and **when**
(the closest-approach sweep on a pair's Kepler segment, through `physics/closest_approach.py`). The impactor choice of a generated
system (GEN.2151) and the 8.3 orbital update read it unchanged.

- `Track` is what the screen needs of a body: the semi-major axis, the eccentricity, the radius and the mass. `periapsis_m` and
  `apoapsis_m` give the orbit's radial reach, `reach_m` widens it by a Hill extent and `crossing_pairs` returns every pair of a
  system whose reaches overlap (the orbit-crossing test of the clearance ledger's Hill extents, applied to periapsis and apoapsis).
- `close_approach_class` names a pass by its distance in Hill and Roche units: nothing outside `SCATTERING_HILL_RADII` mutual Hill
  radii, a scattering encounter inside, a disruption inside the Roche limit and a collision inside the sum of the radii.
- `intrinsic_cross_section_m2` is the geometric `pi (R1 + R2)^2`; `focused_cross_section_m2` multiplies it by the gravitational
  focusing factor `1 + v_esc^2 / v_inf^2`; `collision_rate_per_s` is `n sigma v`; `expected_collisions` integrates a rate over an age
  for a count of targets and impactors.
- `flyby_cross_section_au2` is the published flyby fit for a planet of semi-major axis `a` and eccentricity `e` in a cluster of
  speed `v` (about 1,000 AU^2 at 1 AU and 1 km/s, rising with `a` and `v^(6/5)` and falling with `e`); the fit is for clusters, and
  `flyby_loss_fraction` scales it to a field star's speed and density.
- `is_hard_binary` is the hard or soft test of a binary against its neighbours: hard where its binding energy exceeds `m sigma^2`.
- `cross_system_node_screen` is the node screen for a close wide pair: whether the node's periapsis comes within the sum of the two
  systems' reach (outer apoapsis plus Hill margins), re-run whenever the elements change (the clearance of generation holds only at
  the stored epoch, GEN.1460).
- `predictability_horizon_yr` is how far a forecast can be trusted: regular hierarchical orbits to any horizon through the secular
  rates, chaotic or marginal ones to `CHAOTIC_LYAPUNOV_TIMES` Lyapunov times (about 10 binary orbits each).
- `field_collision_rate_per_star_yr` is the rate of a collision between unrelated field stars (the arithmetic of the multi-star
  plan, section 3.1, rechecked here).

All lengths are metres, masses kilograms, speeds m/s and times seconds unless a name says otherwise. A non-finite or non-positive
input where one is needed raises `ScreenError`.
"""

import dataclasses
import itertools
import math

from planetgen.physics import closest_approach
from planetgen.physics import constants, unit_registry

_msun_to_kg = unit_registry.converter("Msun", "kg")

SCATTERING_HILL_RADII = 3.0
"""float: A pass farther than this many mutual Hill radii is nothing, inside it a scattering encounter. (stand-in, tier T5, tweak L0: the three-Hill-radius rule of the clearance ledger and the encounter screen (GEN.109).)"""
ROCHE_DISRUPTION_FACTOR = 1.0
"""float: A pass inside this multiple of the fluid Roche limit of the larger body disrupts the smaller. (derived: the Roche limit itself carries the factor.)"""
CHAOTIC_LYAPUNOV_TIMES = 10.0
"""float: How many Lyapunov times a chaotic or marginal orbit is forecast. (stand-in, tier T6, tweak L0: a few Lyapunov times is the usual predictability limit of a chaotic orbit.)"""
LYAPUNOV_ORBITS = 10.0
"""float: A chaotic orbit's Lyapunov time in orbital periods of the pair. (stand-in, tier T6, tweak L0: the overlap region of a binary's planet is about 10 binary orbits.)"""
FLYBY_COEFFICIENT_AU2 = 1000.0
"""float: The single-star flyby fit's coefficient, AU^2 at a = 1 AU, v = 1 km/s and e = 0. (stand-in, tier T2, tweak L0: the published cluster fit, read second-hand.)"""
FLYBY_V_EXPONENT = 1.2
"""float: The fit's exponent of the speed (6/5). (stand-in, tier T2, tweak L0: the published cluster fit, read second-hand.)"""
FLYBY_E_COEFFICIENT = 1.6
"""float: The fit's eccentricity coefficient in `exp(1.6 (1 - e))`. (stand-in, tier T2, tweak L0: the published cluster fit, read second-hand.)"""
FLYBY_FIT_MAX_KMS = 5.0
"""float: The fastest cluster speed the flyby fit is used at, km/s; past it `flyby_loss_fraction` scales by gravitational focusing, `sigma` falling as `v^-2`. (stand-in, tier T7, tweak L0: the fit is for clusters; the focusing scaling to field speeds is inferred.)"""
FIELD_STAR_RADIUS_SOL = 2.0
"""float: The physical radius a field star collision counts, in solar radii. (stand-in, tier T6, tweak L0: the multi-star plan's arithmetic uses 2 solar radii for an evolved dwarf.)"""
FIELD_STAR_DENSITY_PC3 = 0.1
"""float: The stellar number density of the solar neighborhood, per cubic parsec. (measured: the local stellar census, about 0.1 per cubic parsec.)"""
FIELD_STAR_SPEED_KMS = 40.0
"""float: The relative speed of field stars, km/s. (measured: the relative dispersion the place_terms diffusion law uses.)"""


class ScreenError(ValueError):
    """An input the screen cannot use: a non-finite number, a non-positive mass or radius, an eccentricity outside 0 to 1."""


def _positive(**values):
    for name, value in values.items():
        if not math.isfinite(value) or not value > 0.0:
            raise ScreenError(f"{name} must be a positive finite number, got {value!r}")


@dataclasses.dataclass(frozen=True)
class Track:
    """What the screen reads of a body: `a_m` (semi-major axis, metres), `e` (eccentricity, 0 to below 1), `radius_m`, `mass_kg` and the mass of the body it orbits."""

    key: str
    a_m: float
    e: float
    radius_m: float
    mass_kg: float
    primary_kg: float

    def __post_init__(self):
        _positive(a_m=self.a_m, radius_m=self.radius_m, mass_kg=self.mass_kg, primary_kg=self.primary_kg)
        if not math.isfinite(self.e) or not 0.0 <= self.e < 1.0:
            raise ScreenError(f"e must lie in [0, 1), got {self.e!r}")

    @property
    def periapsis_m(self):
        return self.a_m * (1.0 - self.e)

    @property
    def apoapsis_m(self):
        return self.a_m * (1.0 + self.e)

    @property
    def hill_m(self):
        """The body's Hill radius at its semi-major axis: `a (m / 3 M)^(1/3)`."""
        return self.a_m * (self.mass_kg / (3.0 * self.primary_kg)) ** (1.0 / 3.0)


def reach_m(track):
    """The radial reach of a track, `(periapsis - Hill, apoapsis + Hill)` in metres, the Hill extents the clearance ledger uses."""
    return track.periapsis_m - track.hill_m, track.apoapsis_m + track.hill_m


def mutual_hill_m(first, second):
    """The mutual Hill radius of two tracks of one primary, `((m1 + m2) / 3M)^(1/3) (a1 + a2) / 2`, metres."""
    return ((first.mass_kg + second.mass_kg) / (3.0 * max(first.primary_kg, second.primary_kg))) ** (1.0 / 3.0) * 0.5 * (first.a_m + second.a_m)


def orbits_cross(first, second):
    """Whether two tracks' reaches overlap: one's `periapsis - Hill` is inside the other's `apoapsis + Hill` and the reverse."""
    lo1, hi1 = reach_m(first)
    lo2, hi2 = reach_m(second)
    return lo1 <= hi2 and lo2 <= hi1


def crossing_pairs(tracks):
    """Every pair of `tracks` whose reaches overlap, as `(key, key)` sorted by key, so the order never depends on the input order."""
    found = []
    for first, second in itertools.combinations(tracks, 2):
        if first.key == second.key:
            raise ScreenError(f"two tracks share the key {first.key!r}")
        if orbits_cross(first, second):
            found.append(tuple(sorted((first.key, second.key))))
    return sorted(found)


def close_approach_class(distance_m, mutual_hill, radii_sum_m, roche_m=0.0):
    """
    Name a pass by its miss distance: `collision` inside the sum of the radii, `disruption` inside `ROCHE_DISRUPTION_FACTOR` times
    the Roche limit `roche_m` (0 where there is none), `scattering` inside `SCATTERING_HILL_RADII` mutual Hill radii and `none` outside.
    """
    if not math.isfinite(distance_m) or distance_m < 0.0:
        raise ScreenError(f"the distance must be finite and >= 0, got {distance_m!r}")
    _positive(mutual_hill=mutual_hill, radii_sum_m=radii_sum_m)
    if distance_m <= radii_sum_m:
        return "collision"
    if roche_m > 0.0 and distance_m <= ROCHE_DISRUPTION_FACTOR * roche_m:
        return "disruption"
    if distance_m <= SCATTERING_HILL_RADII * mutual_hill:
        return "scattering"
    return "none"


def intrinsic_cross_section_m2(radius_a_m, radius_b_m):
    """The geometric cross-section of two spheres, `pi (R1 + R2)^2`, m^2."""
    _positive(radius_a_m=radius_a_m, radius_b_m=radius_b_m)
    return math.pi * (radius_a_m + radius_b_m) ** 2


def escape_speed_ms(mass_a_kg, mass_b_kg, radius_a_m, radius_b_m):
    """The mutual escape speed at contact, `sqrt(2 G (m1 + m2) / (R1 + R2))`, m/s."""
    _positive(mass_a_kg=mass_a_kg, mass_b_kg=mass_b_kg, radius_a_m=radius_a_m, radius_b_m=radius_b_m)
    return math.sqrt(2.0 * constants.G * (mass_a_kg + mass_b_kg) / (radius_a_m + radius_b_m))


def focused_cross_section_m2(radius_a_m, radius_b_m, mass_a_kg, mass_b_kg, v_inf_ms):
    """The gravity-focused cross-section, the intrinsic one times `1 + v_esc^2 / v_inf^2`, m^2."""
    _positive(v_inf_ms=v_inf_ms)
    v_esc = escape_speed_ms(mass_a_kg, mass_b_kg, radius_a_m, radius_b_m)
    return intrinsic_cross_section_m2(radius_a_m, radius_b_m) * (1.0 + (v_esc / v_inf_ms) ** 2)


def collision_rate_per_s(number_density_m3, cross_section_m2, speed_ms):
    """The rate one target meets impactors of that number density, `n sigma v`, per second."""
    _positive(number_density_m3=number_density_m3, cross_section_m2=cross_section_m2, speed_ms=speed_ms)
    return number_density_m3 * cross_section_m2 * speed_ms


def expected_collisions(rate_per_s, age_yr):
    """The expected number of collisions of a rate over an age, `1 - exp(-rate t)` as a probability for one target (a count when small)."""
    if not math.isfinite(rate_per_s) or rate_per_s < 0.0 or not math.isfinite(age_yr) or age_yr < 0.0:
        raise ScreenError("the rate and the age must be finite and >= 0")
    return -math.expm1(-rate_per_s * age_yr * constants.SECONDS_PER_YEAR)


def flyby_cross_section_au2(a_au, e, v_kms):
    """
    The flyby cross-section for a planet of semi-major axis `a_au` and eccentricity `e` in a cluster of speed `v_kms`, AU^2: the
    published single-star fit `1000 AU^2 (a / AU) (v / 1 km/s)^(6/5) exp(1.6 (1 - e))`.
    """
    _positive(a_au=a_au, v_kms=v_kms)
    if not math.isfinite(e) or not 0.0 <= e < 1.0:
        raise ScreenError(f"e must lie in [0, 1), got {e!r}")
    if v_kms > FLYBY_FIT_MAX_KMS:
        raise ScreenError(f"the flyby fit is for cluster speeds up to {FLYBY_FIT_MAX_KMS} km/s, got {v_kms!r}; use flyby_loss_fraction for a field star")
    return FLYBY_COEFFICIENT_AU2 * a_au * v_kms ** FLYBY_V_EXPONENT * math.exp(FLYBY_E_COEFFICIENT * (1.0 - e))


def flyby_loss_fraction(a_au, e, v_kms, density_pc3, age_yr):
    """The chance a planet is hit hard by a flyby in `age_yr`: `1 - exp(-n sigma v t)`, for a star density in stars per cubic parsec; the fit's cross-section up to `FLYBY_FIT_MAX_KMS`, scaled by focusing (`v^-2`) past it."""
    _positive(density_pc3=density_pc3, v_kms=v_kms)
    fitted = min(v_kms, FLYBY_FIT_MAX_KMS)
    sigma_m2 = flyby_cross_section_au2(a_au, e, fitted) * (fitted / v_kms) ** 2 * constants.AU_M ** 2
    rate = collision_rate_per_s(density_pc3 / constants.PARSEC_M ** 3, sigma_m2, v_kms * 1000.0)
    return expected_collisions(rate, age_yr)


def binding_energy_j(mass_a_kg, mass_b_kg, a_m):
    """The binding energy of a binary, `G m1 m2 / (2 a)`, joules."""
    _positive(mass_a_kg=mass_a_kg, mass_b_kg=mass_b_kg, a_m=a_m)
    return constants.G * mass_a_kg * mass_b_kg / (2.0 * a_m)


def is_hard_binary(mass_a_kg, mass_b_kg, a_m, field_mass_kg, dispersion_ms):
    """Whether a binary is hard against neighbours of mass `field_mass_kg` and one-dimensional dispersion `dispersion_ms`: its binding energy exceeds `m sigma^2` (a hard binary hardens on encounters, a soft one is ionized)."""
    _positive(field_mass_kg=field_mass_kg, dispersion_ms=dispersion_ms)
    return binding_energy_j(mass_a_kg, mass_b_kg, a_m) > field_mass_kg * dispersion_ms ** 2


def cross_system_node_screen(node_periapsis_m, reach_a_m, reach_b_m):
    """
    Whether a wide pair's node brings its two systems into contact: the node's periapsis is inside the sum of the two systems'
    reach (each reach the outer apoapsis plus Hill margins), metres. Run again whenever the elements change.
    """
    _positive(node_periapsis_m=node_periapsis_m, reach_a_m=reach_a_m, reach_b_m=reach_b_m)
    return node_periapsis_m <= reach_a_m + reach_b_m


def predictability_horizon_yr(regular, period_yr):
    """
    How far ahead the orbit can be forecast, years: `inf` for a regular hierarchical orbit (the secular rates carry it to any
    horizon), `CHAOTIC_LYAPUNOV_TIMES * LYAPUNOV_ORBITS * period_yr` for a chaotic or marginal one.
    """
    _positive(period_yr=period_yr)
    return math.inf if regular else CHAOTIC_LYAPUNOV_TIMES * LYAPUNOV_ORBITS * period_yr


def field_collision_rate_per_star_yr(radius_sol=FIELD_STAR_RADIUS_SOL, density_pc3=FIELD_STAR_DENSITY_PC3, speed_kms=FIELD_STAR_SPEED_KMS, mass_sol=1.0):
    """
    The rate one field star collides with another, per year: `n sigma v` with the focused cross-section of two stars of
    `radius_sol` and `mass_sol`. For 2 solar radii, 0.1 per cubic parsec and 40 km/s it is about 6e-18 per star per year.
    """
    radius = radius_sol * constants.SOLAR_RADIUS_M
    mass = _msun_to_kg(mass_sol)
    sigma = focused_cross_section_m2(radius, radius, mass, mass, speed_kms * 1000.0)
    return collision_rate_per_s(density_pc3 / constants.PARSEC_M ** 3, sigma, speed_kms * 1000.0) * constants.SECONDS_PER_YEAR


def sweep_pair(dp_m, dv_ms, radii_sum_m, window_s):
    """The closest-approach sweep of one pair over a window (`closest_approach.sweep`): `(hit, seconds to the hit)`."""
    return closest_approach.sweep(dp_m, dv_ms, radii_sum_m, window_s)
