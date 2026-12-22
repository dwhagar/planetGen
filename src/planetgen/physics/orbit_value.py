# planetgen/physics/orbit_value.py

"""
An Orbit value type: one frozen record for a body's orbit, with everything about it derived on demand (item N1 of the 8.1 plan, built before GEN.2141)
=============================================================================================================================================================

An orbit is held today as five dataclasses and many loose columns (`system_tree.OrbitNode`, `multistar.Node`, `pair_orbit.PairOrbit`, `irregular_orbits.Orbit`, `moon_orbits.OrbitResult`, the dict of
`kepler.comet_orbital_state`), each with its own derived numbers. This is the one value the new code takes and gives. It is a **cache of an answer, never stored apart from the body's state**: the parent
link of the body (GEN.565) stays the authority, and a group of bodies sharing an orbit (a belt, a trojan swarm, a pair node) is the list of bodies `system(host)` finds under one parent plus one `Orbit`
for the group's barycentre; nothing here holds members.

* **The canonical form is the state vector** (`position_m`, `velocity_m_s` relative to the parent's centre or barycentre, at `epoch_s`) with the parent's gravitational parameter `mu`. Elements are
  derived (`elements()`), which avoids the singular cases at e near 0 and i near 0 that stored elements have.
* **`state_at(t)`** is the closed-form answer (`kepler.universal_step`): any `t`, either side of the epoch, any conic. **`valid_until_s`** is the time the closed form may be trusted to (the time the next
  perturbation, the next fuse or the forecast's horizon cuts it off); `None` is until something changes the orbit. `state_at` raises past it unless told `beyond=True`.
* **Derived on demand:** period, periapsis, apoapsis, Hill extent (with the body's own mass, `mass_kg`), a crossing test against another `Orbit` (`collision_screen.orbits_cross` on the same reaches), the regime label
  of GEN.2138 (`regime`), and the forecast basis of GEN.2141 (`forecast`, the record that says how a predicted time was found).
* **Wrappers, not rewrites.** The libraries built earlier (GEN.2135, 2136, 2137, 2140) keep plain-number arguments; `track` hands `collision_screen` its `Track`.

Units are metres, seconds and kilograms. A bound orbit has a period and an apoapsis; an unbound one has neither (`None` and `inf`).
"""

import dataclasses
import math

from planetgen.physics import collision_screen, constants, event_record, kepler, orbit_regime, state_vectors

FRAMES = ("host", "barycentre")
"""tuple: What the parent's origin is: the centre of the host body or the barycentre of the parent's group."""


class OrbitError(ValueError):
    """An orbit that cannot be built or asked."""


@dataclasses.dataclass(frozen=True)
class Orbit:
    """
    `parent` is the parent body's id and `frame` what the origin is; `mu` the central parameter G M (m^3/s^2); `epoch_s` the time of the state; `position_m` and `velocity_m_s` the state relative to the parent;
    `mass_kg` the orbiting body's own mass (0 for a test body; used for the Hill extent); `valid_until_s` where the closed form stops being trusted; `forecast` how a predicted time on this orbit was found.
    """

    parent: str
    frame: str
    mu: float
    epoch_s: float
    position_m: tuple
    velocity_m_s: tuple
    mass_kg: float = 0.0
    valid_until_s: float | None = None
    forecast: event_record.Forecast | None = None

    def __post_init__(self):
        if self.frame not in FRAMES:
            raise OrbitError(f"the frame is one of {FRAMES}, got {self.frame!r}")
        if not self.mu > 0.0 or not math.isfinite(self.mu):
            raise OrbitError("mu must be positive and finite")
        values = (*self.position_m, *self.velocity_m_s, self.epoch_s)
        if len(self.position_m) != 3 or len(self.velocity_m_s) != 3 or not all(math.isfinite(v) for v in values):
            raise OrbitError("the state is three finite numbers each for position and velocity, at a finite epoch")
        if not self.mass_kg >= 0.0 or (self.valid_until_s is not None and self.valid_until_s < self.epoch_s):
            raise OrbitError("the mass is not negative and the orbit is valid from its epoch forward")

    @classmethod
    def from_elements(cls, parent, mu, periapsis_m, eccentricity, inclination_rad, node_rad, arg_periapsis_rad, true_anomaly_rad, epoch_s=0.0, frame="host", **extra):
        """An orbit from osculating elements at `epoch_s`."""
        try:
            position, velocity = state_vectors.state_from_elements(mu, periapsis_m, eccentricity, inclination_rad, node_rad, arg_periapsis_rad, true_anomaly_rad)
        except ValueError as error:
            raise OrbitError(str(error)) from error
        return cls(parent, frame, mu, epoch_s, position, velocity, **extra)

    def elements(self):
        """The osculating elements at the epoch (`state_vectors.elements_from_state`)."""
        try:
            return state_vectors.elements_from_state(self.position_m, self.velocity_m_s, self.mu)
        except ValueError as error:
            raise OrbitError(str(error)) from error

    @property
    def bound(self):
        return self.elements()["kind"] == "elliptical"

    @property
    def period_s(self):
        """The period, or `None` for an unbound orbit."""
        return self.elements()["period"]

    @property
    def periapsis_m(self):
        return self.elements()["periapsis_distance"]

    @property
    def apoapsis_m(self):
        """The apoapsis, `inf` for an unbound orbit."""
        e = self.elements()
        return e["semi_major_axis"] * (1.0 + e["eccentricity"]) if e["kind"] == "elliptical" else math.inf

    @property
    def hill_extent_m(self):
        """The body's Hill radius at its axis, `a (m / 3 M)^(1/3)` (0 for a test body or an unbound orbit)."""
        e = self.elements()
        if e["kind"] != "elliptical" or self.mass_kg <= 0.0:
            return 0.0
        return e["semi_major_axis"] * (self.mass_kg / (3.0 * self.mu / constants.G)) ** (1.0 / 3.0)

    def state_at(self, time_s, beyond=False):
        """`(position, velocity)` at `time_s` by the closed form; past `valid_until_s` it is refused unless `beyond`."""
        if self.valid_until_s is not None and time_s > self.valid_until_s and not beyond:
            raise OrbitError(f"the closed form is valid to {self.valid_until_s}, asked for {time_s}")
        return kepler.universal_step(self.position_m, self.velocity_m_s, self.mu, time_s - self.epoch_s)

    def at(self, time_s, beyond=False):
        """The same orbit with its epoch moved to `time_s` (the state there)."""
        position, velocity = self.state_at(time_s, beyond)
        return dataclasses.replace(self, epoch_s=time_s, position_m=position, velocity_m_s=velocity)

    def track(self, key, radius_m):
        """The `collision_screen.Track` of this orbit for a body of `radius_m` (a bound orbit with a mass)."""
        e = self.elements()
        if e["kind"] != "elliptical" or self.mass_kg <= 0.0:
            raise OrbitError("a track needs a bound orbit and a body with a mass")
        return collision_screen.Track(key, e["semi_major_axis"], e["eccentricity"], radius_m, self.mass_kg, self.mu / constants.G)

    def crosses(self, other, radius_m=1.0, other_radius_m=1.0):
        """Whether this orbit's reach (periapsis and apoapsis, widened by the Hill extents) overlaps `other`'s: both about the same parent."""
        if self.parent != other.parent or self.frame != other.frame:
            raise OrbitError("two orbits are compared about the same parent and frame")
        return collision_screen.orbits_cross(self.track("a", radius_m), other.track("b", other_radius_m))

    def regime(self, companion_axis_au=None, **context):
        """The regime of GEN.2138 for this orbit about a node whose companion is at `companion_axis_au` (`None`: no companion); `context` passes the other `orbit_regime.OrbitContext` fields."""
        e = self.elements()
        axis_au = e["semi_major_axis"] / constants.AU_TO_KM / 1000.0
        return orbit_regime.classify(orbit_regime.OrbitContext(axis_au=axis_au, inclination_deg=math.degrees(e["inclination"]), companion_axis_au=companion_axis_au, **context))
