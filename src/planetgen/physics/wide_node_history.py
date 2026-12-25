# planetgen/physics/wide_node_history.py

"""
A wide-node history law: a seeded pericenter random walk over an age (GEN.2140; orbit item P4 of the multi-star plan)
==================================================================================================================

A node (a binary or a star with a distant companion) wider than `WIDE_AXIS_AU` is no longer a fixed ellipse over the system's
age. Passing stars and the galactic tide change the pair's angular momentum, so its pericenter random-walks, and when the
walk dips the companion destabilises the planets: ejections, orbits driven into the star, planets stripped. This module returns
the smallest pericenter the walk reached and when, from the stored axis and eccentricity, with no other input than the seed.

The walk is in the scaled angular momentum `j = sqrt(1 - e^2)`, steps `sqrt(dt / tau)` of order one with `tau` the time in which
the pair's orbit changes by order unity: `1 / tau^2 = 1 / tau_stars^2 + 1 / tau_tide^2` for the two independent drivers (the
variances of a random walk and of a coherent drive add as squares of rates).

- `diffusion_time_yr` is the passing-star time. The pair survives 50 percent to the encounter limit `a_half(t) = 0.002 M sigma / (G rho_2
  t)` (the law `generation/place_terms.encounter_limit_au` already carries, [R2166]), so the time in which a pair of axis `a` is
  disturbed to order one is `tau_stars = 0.002 M sigma / (G rho_2 a)` (the same law solved for `t`).
- `tide_time_yr` is the galactic tide's: the torque per unit mass on the relative orbit is the tidal stretch times `a`, the mean motion
  `n` of the pair turns it into a change of `j` of order one in `tau_tide = n / stretch`.
- `walk(a_au, e0, tau_yr, age_yr, seed, node_id)` takes `steps` equal steps of time (`STEPS`), reflecting at `j = 0` and `j = 1`,
  and returns `Walk(q_min_au, t_min_yr, e_end)`. The same seed and node give the same walk; nothing else is drawn.
- `thermal_eccentricity(u)` is the draw of a wide binary's starting eccentricity from `f(e) = 2e` (the thermal distribution), inverse
  transform `e = sqrt(u)`; the caller supplies the uniform number.
- `lost_planet_pericenter_au(planet_axis_au)` is the pericenter below which a companion unseats a planet of that axis (about
  `PERICENTER_RATIO` times the planet's axis), the threshold the generator reads the walk against.

Pure and seeded by the system seed and the node's id; calibrated so a Sun-like system with a companion log-uniform from 1,000 to 30,000
AU puts the pericenter inside the threshold for an outer giant in the share of 10 Gyr runs the wide-binary planet-loss study gives
(30 to 60 percent lose a planet, about a quarter see one driven into the star).
"""

import dataclasses
import math

from planetgen.physics import constants, unit_registry
from planetgen.util import draw

_msun_to_kg = unit_registry.converter("Msun", "kg")

WIDE_AXIS_AU = 1000.0
"""float: Nodes wider than this are walked; closer ones are self-gravitating and keep their ellipse. (stand-in, tier T2, tweak L0: the plan's reading of the wide-binary study, the tide and passing stars strongly perturb binaries wider than about 1,000 AU.)"""
ENCOUNTER_COEFFICIENT = 0.002
"""float: The coefficient of the encounter limit (the value `tuning.ENCOUNTER_LIMIT_COEFFICIENT` carries, [R2166] eq. 1)."""
STEPS = 400
"""int: Equal time steps of one walk. (stand-in, tier T6, tweak L0: enough that a walk of order-one steps resolves a dip, few enough to be cheap.)"""
STEP_SIZE = 0.3
"""float: A step in `j` is `STEP_SIZE sqrt(dt / tau)`. (stand-in, tier T6, tweak L2: order one by the definition of `tau`, tuned to 0.3 so the planet-loss share of the calibration test, 44 percent of Sun-like systems losing an outer giant, lies in the study's 30 to 60 percent.)"""
PERICENTER_RATIO = 5.0
"""float: A companion at pericenter `q` unseats a planet of axis `a` when `q < PERICENTER_RATIO a`. (stand-in, tier T6, tweak L0: the stability limit of an S-type planet for an eccentric companion is a few times its axis.)"""


class WideNodeError(ValueError):
    """An input the walk cannot take."""


@dataclasses.dataclass(frozen=True)
class Walk:
    """The result: the smallest pericenter reached (AU), the time it was first reached (years) and the eccentricity at the end."""

    q_min_au: float
    t_min_yr: float
    e_end: float


def diffusion_time_yr(a_au, total_mass_solar, rho2_solar_pc3, sigma_kms):
    """`tau_stars = 0.002 M sigma / (G rho_2 a)`, years: the time a pair of axis `a_au` is disturbed to order one by passing stars (infinite for no density)."""
    if not a_au > 0.0 or not total_mass_solar > 0.0 or not sigma_kms > 0.0:
        raise WideNodeError("the axis, the mass and the dispersion must be positive")
    if rho2_solar_pc3 <= 0.0:
        return math.inf
    rho2_si = rho2_solar_pc3 * constants.SOLAR_MASS_TO_KG ** 2 / constants.PARSEC_M ** 3
    seconds = ENCOUNTER_COEFFICIENT * _msun_to_kg(total_mass_solar) * sigma_kms * 1000.0 / (constants.G * rho2_si * a_au * constants.AU_M)
    return seconds / constants.SECONDS_PER_YEAR


def tide_time_yr(a_au, total_mass_solar, stretch_per_s2):
    """`tau_tide = n / stretch`, years: the time the galactic tide turns the pair's angular momentum by order one (infinite for no tide)."""
    if not a_au > 0.0 or not total_mass_solar > 0.0:
        raise WideNodeError("the axis and the mass must be positive")
    if stretch_per_s2 <= 0.0:
        return math.inf
    a_m = a_au * constants.AU_M
    n = math.sqrt(constants.G * _msun_to_kg(total_mass_solar) / a_m ** 3)
    return n / stretch_per_s2 / constants.SECONDS_PER_YEAR


def combined_time_yr(tau_stars_yr, tau_tide_yr):
    """`tau` of the two drivers added as squares of rates; infinite when both are."""
    rate2 = (0.0 if math.isinf(tau_stars_yr) else 1.0 / tau_stars_yr ** 2) + (0.0 if math.isinf(tau_tide_yr) else 1.0 / tau_tide_yr ** 2)
    return math.inf if rate2 == 0.0 else 1.0 / math.sqrt(rate2)


def thermal_eccentricity(u):
    """The thermal eccentricity for a uniform `u` in [0, 1): `sqrt(u)`."""
    if not 0.0 <= u < 1.0:
        raise WideNodeError(f"u must lie in [0, 1), got {u!r}")
    return math.sqrt(u)


def lost_planet_pericenter_au(planet_axis_au):
    """The pericenter under which a companion unseats a planet of axis `planet_axis_au`: `PERICENTER_RATIO` times it."""
    if not planet_axis_au > 0.0:
        raise WideNodeError("the planet's axis must be positive")
    return PERICENTER_RATIO * planet_axis_au


def walk(a_au, e0, tau_yr, age_yr, seed, node_id):
    """
    The pericenter walk of a node of axis `a_au` and starting eccentricity `e0` over `age_yr` with the order-one time `tau_yr`,
    seeded by `seed` and `node_id`. A node at or under `WIDE_AXIS_AU`, or one with infinite `tau`, keeps its ellipse.
    """
    if not a_au > 0.0 or not 0.0 <= e0 < 1.0 or age_yr < 0.0 or not tau_yr > 0.0:
        raise WideNodeError("the axis and tau must be positive, the eccentricity in [0, 1) and the age not negative")
    q0 = a_au * (1.0 - e0)
    if a_au <= WIDE_AXIS_AU or math.isinf(tau_yr) or age_yr == 0.0:
        return Walk(q0, 0.0, e0)
    stream = draw.Stream(f"{seed}:wide-node:{node_id}")
    dt = age_yr / STEPS
    scale = STEP_SIZE * math.sqrt(dt / tau_yr)
    j = math.sqrt(1.0 - e0 * e0)
    q_min, t_min = q0, 0.0
    for step in range(1, STEPS + 1):
        j += scale * stream.gauss(0.0, 1.0)
        while j < 0.0 or j > 1.0:
            j = -j if j < 0.0 else 2.0 - j
        e = math.sqrt(max(0.0, 1.0 - j * j))
        q = a_au * (1.0 - e)
        if q < q_min:
            q_min, t_min = q, step * dt
    return Walk(q_min, t_min, math.sqrt(max(0.0, 1.0 - j * j)))
