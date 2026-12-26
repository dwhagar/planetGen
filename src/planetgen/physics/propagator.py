# planetgen/physics/propagator.py

"""
The tier rule of the position query: how far a group of bodies is moved, and by what (GEN.2159, orbit item C1, bundle B11)
==========================================================================================================================

Asking a body where it is at a time (`mass_object.MassObject.position_at`) is answered by the cheapest rule that holds for its group, and the answer names the rule so a stored
result can say what it came from. Four tiers, from the cheapest:

0. **Clockwork** (`TIER_CLOCKWORK`): each body on its own conic about the host, `kepler.universal_step`, the default and the answer of a body nothing disturbs.
1. **Secular** (`TIER_SECULAR`): the clockwork step with the orbit turned by its secular rates (`secular_rates`: the oblateness, relativity and Kozai terms the caller gives), chosen when
   the span is long against the time the rates act on (`SECULAR_TRIGGER` of the secular time), so the turning is worth carrying.
2. **Wisdom-Holman** (`TIER_WISDOM_HOLMAN`): a group that is flagged (a marginal or Kozai-flagged triple, a chaotic band, a young group) is stepped on the fixed grid of the symplectic map
   (`wisdom_holman.advance`), the grid chosen as a whole number of equal steps no longer than its default.
3. **Encounter** (`TIER_IAS15`): a pair inside `wisdom_holman.HILL_HANDOFF` mutual Hill radii, or an outside perturber (a star, a flyby), is integrated whole by the IAS15-class pass
   (`perturbed_pass.integrate`). A group the map is stepping hands what is left of its span to this pass the moment a pair comes inside that radius (checked every `HANDOFF_CHECK_STEPS` steps).

`advance` returns an `Answer` with the bodies, the tier and the integrator that moved them, the grid, the steps and `valid_until_s`, how far the answer can be carried on as a closed form
(the end of the span for clockwork and secular; `None` for a stepped group, which is asked again). Nothing here draws a random number; the same inputs give the same bits.

(stand-in, tier T5, tweak L1: `SECULAR_TRIGGER`, the tier-1 trigger, a hundredth of the secular time, the plan's figure (GEN.2159); the others are the map's and the pass's own.)
"""

import dataclasses
import math

from planetgen.physics import constants, kepler, perturbed_pass, secular_rates, state_vectors, wisdom_holman

TIER_CLOCKWORK, TIER_SECULAR, TIER_WISDOM_HOLMAN, TIER_IAS15 = 0, 1, 2, 3
"""ints: The tiers, cheapest first."""

INTEGRATORS = {TIER_CLOCKWORK: "clockwork", TIER_SECULAR: "secular", TIER_WISDOM_HOLMAN: "wisdom-holman", TIER_IAS15: perturbed_pass.INTEGRATOR}
"""dict: What each tier names as its integrator on a stored result."""

SECULAR_TRIGGER = 0.01
"""float: The span, as a share of the secular time, from which the secular rates are carried (stand-in, tier T5, tweak L1: the plan's one percent: the angles have turned a hundredth of a radian)."""

HANDOFF_CHECK_STEPS = 1
"""int: How many steps of the map are taken between looks at whether a pair has come into the encounter radius: every step (derived: the window of a close pass is a fraction of an orbit, a few steps of the map's twentieth-of-a-period grid, so a longer interval can step over it)."""


class PropagatorError(ValueError):
    """A group or span the rule cannot take."""


@dataclasses.dataclass(frozen=True)
class Answer:
    """The bodies at the end of the span (`perturbed_pass.Body`, perturbers last when there were any), the `tier` and `integrator` that moved them, the grid step `grid_s` (0 for a closed form) and the `steps`, `valid_until_s`, and the `event` (`perturbed_pass.Event`, a contact or a Roche crossing) that ended the span early, else `None`; `time_s` is then the time of the event."""

    bodies: tuple
    time_s: float
    tier: int
    integrator: str
    grid_s: float
    steps: int
    valid_until_s: float | None
    event: object = None


def _shifted(event, offset_s):
    """The pass's event with its time counted from the start of the whole span (the pass began `offset_s` in)."""
    return None if event is None else dataclasses.replace(event, time_s=event.time_s + offset_s)


def choose_tier(host_mass_kg, bodies, span_s, secular_time_s=None, flagged=False, perturbers=()):
    """The tier of the group for a span: 3 for an outside perturber or a pair in the encounter radius, 2 for a flagged group, 1 when the span reaches `SECULAR_TRIGGER` of `secular_time_s`, else 0."""
    if span_s < 0.0 or not math.isfinite(span_s):
        raise PropagatorError("the span is a finite time, forward")
    if perturbers or wisdom_holman.encounter_flag(host_mass_kg, bodies):
        return TIER_IAS15
    if flagged:
        return TIER_WISDOM_HOLMAN
    if secular_time_s is not None and secular_time_s > 0.0 and span_s >= SECULAR_TRIGGER * secular_time_s:
        return TIER_SECULAR
    return TIER_CLOCKWORK


def _clockwork(host_mass_kg, bodies, span_s):
    mu = constants.G * host_mass_kg
    moved = []
    for body in bodies:
        position, velocity = kepler.universal_step(body.position_m, body.velocity_m_s, mu, span_s)
        moved.append(dataclasses.replace(body, position_m=tuple(position), velocity_m_s=tuple(velocity)))
    return tuple(moved)


def _secular(host_mass_kg, bodies, span_s, rates):
    if rates is None or len(rates) != len(bodies):
        raise PropagatorError("the secular tier needs one rate dictionary for each body")
    mu = constants.G * host_mass_kg
    moved = []
    for body, rate in zip(bodies, rates):
        e = state_vectors.elements_from_state(body.position_m, body.velocity_m_s, mu)
        if e["kind"] != "elliptical":
            raise PropagatorError("the secular tier follows bound orbits")
        axis, ecc = e["semi_major_axis"], e["eccentricity"]
        mean = state_vectors.mean_anomaly_from_true(e["true_anomaly"], ecc) + math.sqrt(mu / axis ** 3) * span_s
        turned = secular_rates.advance_elements({"e": ecc, "i": e["inclination"], "node": e["ascending_node"], "omega": e["arg_periapsis"]}, rate, span_s)
        anomaly = kepler.solve_eccentric_anomaly(mean, turned["e"])
        true = 2.0 * math.atan2(math.sqrt(1.0 + turned["e"]) * math.sin(anomaly / 2.0), math.sqrt(1.0 - turned["e"]) * math.cos(anomaly / 2.0))
        position, velocity = state_vectors.state_from_elements(mu, axis * (1.0 - turned["e"]), turned["e"], turned["i"], turned["node"], turned["omega"], true)
        moved.append(dataclasses.replace(body, position_m=tuple(position), velocity_m_s=tuple(velocity)))
    return tuple(moved)


def _stepped(host_mass_kg, bodies, span_s):
    """The map over the span on equal steps no longer than its default, with a look for an encounter every `HANDOFF_CHECK_STEPS`; returns `(bodies, time reached, steps, grid, handed_over)`."""
    default = wisdom_holman.default_step_s(host_mass_kg, bodies)
    steps = max(1, math.ceil(span_s / default))
    grid = span_s / steps
    done, current = 0, tuple(bodies)
    while done < steps:
        if wisdom_holman.encounter_flag(host_mass_kg, current):
            return current, done * grid, done, grid, True
        take = min(HANDOFF_CHECK_STEPS, steps - done)
        current = wisdom_holman.advance(host_mass_kg, current, grid, take)
        done += take
    return current, span_s, steps, grid, False


def advance(host_mass_kg, bodies, span_s, secular_time_s=None, rates=None, flagged=False, perturbers=(), energy_tolerance=perturbed_pass.ENERGY_TOLERANCE):
    """
    The group `span_s` later by the tier `choose_tier` gives it. `rates` (one `{e, i, node, omega}` dictionary of rad/s for each body) is read only by the secular tier. A flagged group the
    map is stepping that comes into the encounter radius is handed to the pass for what is left of the span; the answer then names the tier 3 and the integrator `wisdom-holman+ias15` (the
    grid of the part the map stepped). Returns an `Answer`.
    """
    bodies = tuple(bodies)
    perturbers = tuple(perturbers)
    tier = choose_tier(host_mass_kg, bodies, span_s, secular_time_s, flagged, perturbers)
    if tier == TIER_CLOCKWORK:
        return Answer(_clockwork(host_mass_kg, bodies, span_s), span_s, tier, INTEGRATORS[tier], 0.0, 0, span_s)
    if tier == TIER_SECULAR:
        return Answer(_secular(host_mass_kg, bodies, span_s, rates), span_s, tier, INTEGRATORS[tier], 0.0, 0, span_s)
    if tier == TIER_WISDOM_HOLMAN:
        current, reached, steps, grid, handed = _stepped(host_mass_kg, bodies, span_s)
        if not handed:
            return Answer(current, span_s, tier, INTEGRATORS[tier], grid, steps, None)
        rest = perturbed_pass.integrate(host_mass_kg, list(current), span_s - reached, energy_tolerance)
        return Answer(tuple(rest.bodies), reached + rest.time_s, TIER_IAS15, f"{INTEGRATORS[tier]}+{INTEGRATORS[TIER_IAS15]}", grid, steps + rest.steps, None, _shifted(rest.event, reached))
    result = perturbed_pass.integrate(host_mass_kg, list(bodies) + list(perturbers), span_s, energy_tolerance)
    return Answer(tuple(result.bodies), result.time_s, tier, INTEGRATORS[tier], 0.0, result.steps, None, result.event)
