# planetgen/physics/flyby_effect.py

"""
What one encounter of the cluster's stream does to a planet on its star (GEN.2180; cluster item K4, tier K-B, pure part)
==========================================================================================================================

`cluster_encounters.encounters` gives the stream of a star: for each encounter a perturber mass, an impact parameter `b` and a relative speed `V`. This module applies one of them to a planet of axis `a` and
eccentricity `e` about a host of mass `M`, with the same law `cluster_unbinding` holds for the loss:

* **Unbinding radius** (`unbinding_b_au`): the impact parameter at which the encounter unbinds the planet, `b_u = sqrt(sigma / pi)` with `sigma = cluster_unbinding.cross_section_au2` for the perturber's
  mass (`(40 pi / 3) G m a / V^2`), so the stream at `b_max` over many encounters reproduces `1 - survival_fraction` exactly when the perturber is the cluster's mean star (the test holds it).
* **The kick** (`kick_over_circular`): the impulse on the planet falls as `1 / b` (the direct pull of a distant passer), and equals `cluster_unbinding.UNBINDING_KICK_OVER_CIRCULAR`
  (`sqrt 2 - 1`, the speed that just unbinds a circular orbit) times the planet's circular speed at `b = b_u`: `eta = UNBINDING_KICK_OVER_CIRCULAR * b_u / b`.
* **Outcome** (`apply`): `b < b_u` the planet is `ejected` (the stream's loss, which the event record writes as an unbinding); `b < ESCALATE_OVER_AXIS * a (1 + e)` the perturber passes through the planetary
  system and the encounter is `escalated` to the patch integration (GEN.2181), not resolved here; else the planet is `kicked`: a velocity change of `eta` times its circular speed in a drawn direction at a drawn
  point of its orbit changes its axis and eccentricity (`state_vectors`), or `unchanged` when `eta` is under `NEGLIGIBLE_KICK`. The directions and the orbital phase are drawn from a stream seeded by the
  caller's seed string, so the same encounter on the same planet gives the same result.

The impulse falls as `1 / b` where the true tidal impulse falls faster (`a / b^2`) for a distant passer; the kick is therefore an upper bound for a planet well inside the perturber's miss distance.
(stand-in, tier T6, tweak L1: `ESCALATE_OVER_AXIS` and `NEGLIGIBLE_KICK`; the rest is the cluster unbinding law and the impulse approximation.)
"""

import dataclasses
import math

from planetgen.physics import cluster_unbinding, constants, state_vectors, unit_registry
from planetgen.util import draw

_msun_to_kg = unit_registry.converter("Msun", "kg")

ESCALATE_OVER_AXIS = 2.0
"""float: A perturber that passes inside this many apoapsis distances of the planet's orbit goes to the patch integration (stand-in, tier T6, tweak L1: the impulse approximation fails when the passer is within a couple of orbit radii)."""

NEGLIGIBLE_KICK = 1.0e-4
"""float: A kick under this share of the planet's circular speed changes nothing worth storing (stand-in, tier T6, tweak L1: its eccentricity change is under a ten-thousandth)."""

OUTCOMES = ("unchanged", "kicked", "ejected", "escalated")
"""tuple: What one encounter can do to a planet."""


class FlybyError(ValueError):
    """An input the effect cannot use."""


@dataclasses.dataclass(frozen=True)
class Effect:
    """The result: the `outcome`, the planet's `axis_au` and `eccentricity` after (the same when not kicked, `None` when ejected or escalated) and `eta`, the kick over the circular speed."""

    outcome: str
    axis_au: float | None
    eccentricity: float | None
    eta: float


def unbinding_b_au(axis_au, perturber_mass_sol, speed_kms):
    """The impact parameter, AU, inside which a perturber of `perturber_mass_sol` at `speed_kms` unbinds a planet of axis `axis_au`."""
    return math.sqrt(cluster_unbinding.cross_section_au2(axis_au, perturber_mass_sol, speed_kms) / math.pi)


def kick_over_circular(b_au, axis_au, perturber_mass_sol, speed_kms):
    """The kick on a planet in units of its circular speed: `UNBINDING_KICK_OVER_CIRCULAR * b_u / b`."""
    if not b_au > 0.0:
        raise FlybyError("the impact parameter is positive")
    return cluster_unbinding.UNBINDING_KICK_OVER_CIRCULAR * unbinding_b_au(axis_au, perturber_mass_sol, speed_kms) / b_au


def apply(b_au, perturber_mass_sol, speed_kms, axis_au, eccentricity, host_mass_sol, seed):
    """The `Effect` of one encounter on a planet at `axis_au`, `eccentricity` about a host of `host_mass_sol`; `seed` (a string) seeds the drawn orbital phase and kick direction."""
    if not axis_au > 0.0 or not 0.0 <= eccentricity < 1.0 or not host_mass_sol > 0.0:
        raise FlybyError("the axis and host mass are positive and the eccentricity is in [0, 1)")
    eta = kick_over_circular(b_au, axis_au, perturber_mass_sol, speed_kms)
    if b_au < unbinding_b_au(axis_au, perturber_mass_sol, speed_kms):
        return Effect("ejected", None, None, eta)
    if b_au < ESCALATE_OVER_AXIS * axis_au * (1.0 + eccentricity):
        return Effect("escalated", None, None, eta)
    if eta < NEGLIGIBLE_KICK:
        return Effect("unchanged", axis_au, eccentricity, eta)
    stream = draw.Stream(seed)
    mu = constants.G * _msun_to_kg(host_mass_sol)
    a_m = axis_au * constants.AU_M
    true = 2.0 * math.pi * stream.random()
    q = a_m * (1.0 - eccentricity)
    position, velocity = state_vectors.state_from_elements(mu, q, eccentricity, 0.0, 0.0, 0.0, true)
    circular = math.sqrt(mu / a_m)
    cos_t, phi = 2.0 * stream.random() - 1.0, 2.0 * math.pi * stream.random()
    sin_t = math.sqrt(1.0 - cos_t * cos_t)
    kick = tuple(eta * circular * c for c in (sin_t * math.cos(phi), sin_t * math.sin(phi), cos_t))
    new_velocity = tuple(v + k for v, k in zip(velocity, kick))
    elements = state_vectors.elements_from_state(position, new_velocity, mu)
    if elements["kind"] != "elliptical":
        return Effect("ejected", None, None, eta)
    return Effect("kicked", elements["semi_major_axis"] / constants.AU_M, elements["eccentricity"], eta)
