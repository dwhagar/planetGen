# planetgen/physics/impact_satellites.py

"""
The satellite of a large small body is born from an impact (GEN.2002; TODO's ruling at 10:11 AM EST on 2026-12-10, report `reports/gen2002-scope-2026-12-10/REPORT-impact-satellites.md`)
=========================================================================================================================================================================================

The satellites of the large main-belt asteroids are not the fission pairs of the km-sized rubble piles ([R2131]: bodies of about 1 to 13 km, spun to their critical rate by the YORP effect; no body of that size exists in
this generator, the smallest planet under 500 km radius being 210 km). They are debris of large collisions that stayed bound: satellite to primary mass ratios of 1e-6 to 1e-2 (Antiope, a near-equal pair, excepted), primaries over 20 km
spinning in 4 to 7 hours, far under the angular momentum fission needs, "consistent with satellite formation during large collisions" [R2874] (Sec 2.5, 5; the simulations of [R5414]: impactors of 10 to 30 km at 3 to 7 km/s on a 100 km
target give satellites with size ratios of 10 to 25). The observed satellites orbit at about 3 to 14 primary radii, the debris disks' equivalent circular orbits at 4 to 6 [R5415].

What this module gives, as pure functions of the draws a caller makes (the caller owns the stream):

* `applies(population, diameter_m)`: which bodies take this law: the "large small body" row of the hosting gate, an inner or belt small body at or over `hosting_gate.PHOTOMETRIC_BINARY_MAX_DIAMETER_M`.
* `mass_ratio(draw)`: the satellite's mass over its primary's, log-uniform over `MASS_RATIO_RANGE`. This replaces `tuning.SMALL_BODY_MOON_MIN_MASS_RATIO` (the stand-in SBM1, a floor of 1e-3 and a power law up to a tenth of the primary), which drew the heavy end almost only.
* `orbit_radius_m(draw, primary_radius_m, lowest_m, highest_m)`: the orbit's semi-major axis, log-uniform over `ORBIT_RADII_RANGE` primary radii, held between the generator's lowest orbit (the Roche limit of the debris at `hosting_gate.SATELLITE_DENSITY_KG_M3`, which a ring and not a satellite forms inside, and the lowest stable orbit) and its stable limit; the old span ran from about the body's radius to the stable limit, so a quarter to a half of the orbits lay inside the primary's corotation radius and the moon fell into a ring (9 of 19 moons).
* `primary_spin_rad_s(draw)`: the primary's spin, a period uniform over `tuning.IMPACT_SATELLITE_SPIN_PERIOD_HOURS` (4 to 7 hours [R2874]): the impact that leaves the debris leaves the body turning fast (satellites form at post-impact spins of 10 hours or less [R5415]). The generator's own birth spin for such a body is the accretion spin (`spin.accretion_spin`: days), so a satellite 3 to 14 radii out would start inside that slow primary's synchronous orbit and fall in; at 4 to 7 hours the synchronous orbit is at 1.4 to 2.5 radii, under the orbit's floor.
* `lightest_ratio`: the least a satellite is, for `hosting_gate.lightest_satellite_kg`.

The orbit's eccentricity is the existing draw's (the tide settles it). Rows IM1 to IM3.

Stand-ins: rows IM1 to IM3 of `docs/design/research/gap-filling-plan.md` section 6.347.
"""

import math

from planetgen import tuning
from planetgen.physics import hosting_gate
from planetgen.util.checks import finite_domain

POPULATIONS = ("inner-small-body", "belt-small-body")
"""tuple: The populations of the hosting gate whose large bodies (`hosting_gate.PHOTOMETRIC_BINARY_MAX_DIAMETER_M` and over) take the impact law."""


class ImpactSatelliteError(ValueError):
    """An input the law cannot use."""


def applies(population, diameter_m):
    """Whether a body of the hosting gate's `population` and `diameter_m` meters has its satellite from an impact: a large inner or belt small body."""
    return population in POPULATIONS and diameter_m >= hosting_gate.PHOTOMETRIC_BINARY_MAX_DIAMETER_M


def lightest_ratio():
    """The lightest satellite of such a body over the body's mass (`tuning.IMPACT_SATELLITE_MASS_RATIO_RANGE`)."""
    return tuning.IMPACT_SATELLITE_MASS_RATIO_RANGE[0]


@finite_domain()
def mass_ratio(draw):
    """The satellite's mass over its primary's at the uniform `draw` in [0, 1): log-uniform over `tuning.IMPACT_SATELLITE_MASS_RATIO_RANGE`."""
    if not 0.0 <= draw < 1.0:
        raise ImpactSatelliteError("the draw must be in [0, 1)")
    low, high = tuning.IMPACT_SATELLITE_MASS_RATIO_RANGE
    return low * (high / low) ** draw


@finite_domain()
def primary_spin_rad_s(draw):
    """The spin rate, rad/s, of the primary of such a satellite at the uniform `draw` in [0, 1): the period uniform over `tuning.IMPACT_SATELLITE_SPIN_PERIOD_HOURS` hours."""
    if not 0.0 <= draw < 1.0:
        raise ImpactSatelliteError("the draw must be in [0, 1)")
    low, high = tuning.IMPACT_SATELLITE_SPIN_PERIOD_HOURS
    return 2.0 * math.pi / ((low + (high - low) * draw) * 3600.0)


@finite_domain()
def orbit_radius_m(draw, primary_radius_m, lowest_m, highest_m, radii_range=None):
    """
    The satellite's orbit radius, m, at the uniform `draw` in [0, 1): log-uniform over `radii_range` (default `tuning.IMPACT_SATELLITE_ORBIT_RADII_RANGE`) primary radii, held between `lowest_m` and `highest_m` (the generator's lowest orbit and its stable limit).

    Returns:
        float: The radius, or `None` when the held span is empty (no orbit fits).
    """
    if not 0.0 <= draw < 1.0:
        raise ImpactSatelliteError("the draw must be in [0, 1)")
    if not (primary_radius_m > 0.0 and lowest_m > 0.0 and highest_m > 0.0):
        raise ImpactSatelliteError("the radius and the orbit limits must be positive")
    low, high = radii_range or tuning.IMPACT_SATELLITE_ORBIT_RADII_RANGE
    floor, ceiling = max(low * primary_radius_m, lowest_m), min(high * primary_radius_m, highest_m)
    if not floor < ceiling:
        return None
    return math.exp(math.log(floor) + (math.log(ceiling) - math.log(floor)) * draw)
