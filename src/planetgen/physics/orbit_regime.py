# planetgen/physics/orbit_regime.py

"""
An orbit regime classifier for every planet and moon of a tree (GEN.2138; orbit item P1 of the multi-star plan, section 4.2)
============================================================================================================================

A planet or moon is put in one of the regimes of `REGIMES` from its finished orbit, the tree and the limits the generator already holds. It is an
output, like the class: nothing is rolled and no game rate appears.

- `free`: no companion reaches it (the body orbits a lone star or a node with no near neighbor).
- `s_type`: a prograde orbit round one star of a pair inside `X_LOW` of the Holman and Wiegert S-type limit (`orbits.holman_wiegert_critical_semimajor_axis`).
- `s_type_retrograde`: the same for a retrograde orbit (inclination over 90 degrees), whose stable edge is `RETROGRADE_EDGE_FACTOR` times the prograde limit
  (the calibration of GEN.2139, `docs/design/research/binary-edges-calibration.md`; a retrograde planet exists only if a mechanism made the inclination,
  the share is an output of GEN.2153).
- `p_type`: a circumbinary orbit outside the Holman and Wiegert P-type limit by the same margin (`holman_wiegert_circumbinary_a_crit_au`).
- `co_orbital`: a trojan or horseshoe of a pair (`trojans.stable`: the pair's mass parameter under the critical one), with `co_orbital_kind` splitting a
  tadpole from a horseshoe by the angle at which its path closest approaches the secondary (the separatrix through L3 is at `TADPOLE_SEPARATRIX_DEG`).
- `chaotic_band`: bounded but within `X_LOW` to 1 of the critical limit, where the companion's pull is not a small perturbation (the zone of
  `docs/design/research/chaotic-triple-star-zone.md`); `era_orbits` falls from `ERA_ORBITS_AT_EDGE` at `x = X_LOW` to `ERA_ORBITS_AT_LIMIT` at `x = 1`.
- `marginal`: past the limit by up to `MARGIN` (the true edge is jagged and up to about 20 percent inside the fit, so an orbit just outside it may survive
  a time), or within the triple's Mardling and Aarseth margin; a stored collision time (a fuse, GEN.2152) belongs to a marginal orbit.
- `hopper`: a body thrown from one star of a close wide pair whose Jacobi constant opens the L1 gate (`restricted_three_body.l1_gate_open`): on its way
  out of one star's space into the other's.
- `unstable`: past the limit and its margin; the generator keeps no orbit here, so a stored one is a bug or an event's aftermath.

`classify` takes an `OrbitContext` and returns a `Regime(label, x, era_orbits)`. `x` is `a / a_crit` for an S-type orbit and `a_crit / a` for a P-type
one, so the zone is `X_LOW <= x <= 1` for both.
"""

import dataclasses
import math

from planetgen.physics import orbits
from planetgen.physics import restricted_three_body
from planetgen.physics import trojans

REGIMES = ("free", "s_type", "s_type_retrograde", "p_type", "co_orbital", "chaotic_band", "marginal", "hopper", "unstable")
"""tuple: The labels `Regime.label` takes."""
X_LOW = 0.8
"""float: The lower edge of the chaotic band as a share of the critical limit. (stand-in, tier T6, tweak L2: the smallest ratio of the GEN.2139 N-body sample (IAS15, 1000 binary orbits, 4 start phases, three mass ratios, two eccentricities, steps of 0.05) with a surviving start that MEGNO calls chaotic; `docs/design/research/binary-edges-calibration.md`.)"""
RETROGRADE_EDGE_FACTOR = 1.5
"""float: A retrograde S-type orbit's stable edge over the prograde limit. (stand-in, tier T6, tweak L2: the GEN.2139 sample's edges run 1.4 to 1.8 over the grid, 1.5 is the middle; the shape follows the known retrograde stability gain of up to about twice the prograde edge.)"""
MARGIN = 0.2
"""float: The share past the limit that a marginal orbit may stand, up to 20 percent. (stand-in, tier T2, tweak L0: the jagged edge may lie that far inside the fit.)"""
ERA_ORBITS_AT_EDGE = 100.0
"""float: Orbits of the longest period a chaotic orbit keeps its character at `x = X_LOW`. (stand-in, tier T7, tweak L3: the chaotic-zone design note.)"""
ERA_ORBITS_AT_LIMIT = 3.0
"""float: The same at `x = 1`. (stand-in, tier T7, tweak L3: the chaotic-zone design note.)"""
TADPOLE_SEPARATRIX_DEG = 23.9
"""float: A co-orbital whose closest approach to the secondary is farther than this in longitude is a tadpole, nearer a horseshoe. (derived: the separatrix of the restricted problem through L3, 23.9 degrees for a small mass ratio.)"""


class OrbitRegimeError(ValueError):
    """An input the classifier cannot use."""


@dataclasses.dataclass(frozen=True)
class OrbitContext:
    """
    What the classifier reads. `axis_au` and `inclination_deg` are the body's; `companion_axis_au`, `companion_e`, `companion_mass_fraction` (the companion's share of the pair's mass, as the S-type fit takes it) describe the node
    (`None` axis for no companion); `circumbinary` says the body orbits both stars of the pair, then `companion_mass_fraction` is the lighter star's share. `co_orbital` is `(host_mass, secondary_mass, trojan_mass)` for a body
    at a Lagrange point of a pair, else `None`. `jacobi` is `(constant, mu)` of a body that was thrown from a node, else `None`. `stability_margin` is how far inside its triple margin the node is (1 for fully
    stable, under 1 at or inside the Mardling and Aarseth margin).
    """

    axis_au: float
    inclination_deg: float = 0.0
    companion_axis_au: float | None = None
    companion_e: float = 0.0
    companion_mass_fraction: float = 0.5
    circumbinary: bool = False
    co_orbital: tuple | None = None
    jacobi: tuple | None = None
    stability_margin: float = 1.0


@dataclasses.dataclass(frozen=True)
class Regime:
    """`label` one of `REGIMES`; `x` the share of the critical limit (None where none applies); `era_orbits` the orbits of the longest period a chaotic orbit keeps its character (None outside the band)."""

    label: str
    x: float | None = None
    era_orbits: float | None = None


def co_orbital_kind(min_separation_deg):
    """`tadpole` when the path stays farther than `TADPOLE_SEPARATRIX_DEG` from the secondary in longitude, else `horseshoe`."""
    if not 0.0 <= min_separation_deg <= 180.0:
        raise OrbitRegimeError("the separation must lie in [0, 180] degrees")
    return "tadpole" if min_separation_deg > TADPOLE_SEPARATRIX_DEG else "horseshoe"


def era_orbits(x):
    """The era in orbits at `x`, falling linearly in `x` from `ERA_ORBITS_AT_EDGE` at `X_LOW` to `ERA_ORBITS_AT_LIMIT` at 1."""
    if not X_LOW <= x <= 1.0:
        raise OrbitRegimeError(f"x must lie in [{X_LOW}, 1], got {x!r}")
    return ERA_ORBITS_AT_EDGE + (ERA_ORBITS_AT_LIMIT - ERA_ORBITS_AT_EDGE) * (x - X_LOW) / (1.0 - X_LOW)


def classify(context):
    """The `Regime` of a body from its `OrbitContext`."""
    c = context
    if not c.axis_au > 0.0 or not math.isfinite(c.axis_au):
        raise OrbitRegimeError("the axis must be positive and finite")
    if c.jacobi is not None:
        constant, mu = c.jacobi
        if restricted_three_body.l1_gate_open(constant, mu):
            return Regime("hopper")
    if c.co_orbital is not None:
        host, secondary, trojan = c.co_orbital
        if trojans.stable(host, secondary, trojan):
            return Regime("co_orbital")
    if c.companion_axis_au is None:
        return Regime("free")
    if not c.companion_axis_au > 0.0 or not 0.0 <= c.companion_e < 1.0:
        raise OrbitRegimeError("the companion's axis must be positive and its eccentricity in [0, 1)")
    if c.circumbinary:
        critical = orbits.holman_wiegert_circumbinary_a_crit_au(c.companion_axis_au, c.companion_mass_fraction, c.companion_e)
        x = critical / c.axis_au
    else:
        critical = orbits.holman_wiegert_critical_semimajor_axis(c.companion_axis_au, c.companion_mass_fraction, c.companion_e)
        retrograde = c.inclination_deg > 90.0
        if retrograde:
            critical *= RETROGRADE_EDGE_FACTOR
        x = c.axis_au / critical
    if x > 1.0 + MARGIN:
        return Regime("unstable", x)
    if x > 1.0 or c.stability_margin < 1.0:
        return Regime("marginal", x)
    if x >= X_LOW:
        return Regime("chaotic_band", x, era_orbits(x))
    if c.circumbinary:
        return Regime("p_type", x)
    return Regime("s_type_retrograde" if c.inclination_deg > 90.0 else "s_type", x)
