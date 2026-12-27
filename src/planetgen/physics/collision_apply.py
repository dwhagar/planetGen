# planetgen/physics/collision_apply.py

"""
Apply a collision outcome to stored bodies (GEN.2136; merged item M2 of the 12-21 impact and orbit list)
======================================================================================================

`collision_outcome.resolve` says what a collision does to two bodies as masses, radii and velocities; it has no caller. This
module is the one pure function that turns that `Outcome` and the two stored bodies into the new stored bodies and the event
row, with no draw and no database: planets, gas giants and brown dwarfs, stars and compact remnants, and rogue bodies (a body with
no primary) share it.

What `apply` returns (`Applied`):

- the surviving bodies as `StoredBody` values: mass, radius and density from the outcome; the core mass kept whole while the mantle
  is what an erosion takes first (`core_kg` of the larger parent plus the smaller's, capped at the new mass); the spin from the
  conservation of angular momentum of the two spins and the orbital angular momentum of the impact, capped at the breakup rate; the
  air and the ocean (`air_kg`, `ocean_kg`) of both parents summed and stripped by the share of the pair's mass the event lost;
- the moons: those of a destroyed body, and those of a survivor that lost `MOON_LOSS_SHARE` or more of its mass, are freed (the
  caller re-resolves them by their orbits: a freed moon is a rogue, a belt body or a captured one); the others are kept;
- `molten_restart`: whether the specific impact energy `0.5 (m_projectile / m_total) v_imp^2` melts the product (the mantle's heat
  to melt plus its latent heat, `MELT_ENERGY_J_KG`), and the body clock restarts from the event (`restart_age_yr`, GEN.2142);
- the new orbit about the primary (`Applied.orbit`, from `state_vectors.elements_from_state` at the merged position and velocity)
  when a `primary_mass_kg` is given, and nothing for a rogue;
- the stellar branch (Boss, 6:37 PM EST 12-21): a stellar merger leaves a physics-led remnant, one rejuvenated star (age the middle
  of `multistar.REJUVENATION_FRACTION_RANGE` times the system's age, no draw) or the compact remnant the outcome's kind names;
  `reresolve_planet` sends each planet of both stars to kept, ejected or swallowed by the orbit it has about the product;
- the debris, as the outcome's field, and the event row (`Applied.event`, a dict the event record of GEN.2141 stores: kind, time, the
  bodies, the outcome numbers and flags).

All lengths are metres, masses kilograms, times years unless a name says otherwise.
"""

import dataclasses
import math

from planetgen import tuning
from planetgen.physics import collision_outcome
from planetgen.physics import constants
from planetgen.physics import state_vectors
from planetgen.physics import vec3

MOON_LOSS_SHARE = 0.1
"""float: A survivor that lost this share of its mass (or more) frees its moons. (stand-in, tier T6, tweak L0: the moons' orbits are not recomputed here, so a hit that disturbs a tenth of the body is taken to unbind the outer ones.)"""
MELT_ENERGY_J_KG = 1.8e6
"""float: The specific energy that melts a rocky mantle from cold, J/kg: about 1.2e3 J/kg/K over 1,500 K plus a latent heat of 4e5 J/kg. (derived: silicate heat capacity and heat of fusion, order of magnitude, tier T6.)"""
MOMENT_FACTOR = 0.33
"""float: The moment of inertia of a differentiated rocky body over `M R^2`. (stand-in, tier T6, tweak L0: the Earth's 0.33; a giant takes its own below.)"""
GIANT_MOMENT_FACTOR = 0.25
"""float: The same for a gas giant or brown dwarf, centrally condensed. (stand-in, tier T6, tweak L0: Jupiter's measured 0.254.)"""


class ApplyError(ValueError):
    """An outcome that does not match the bodies it is applied to."""


@dataclasses.dataclass(frozen=True)
class StoredBody:
    """
    The stored state of one body: `core_kg` the core's mass, `spin_rad_s` the spin (the poles are taken as aligned, a stand-in the
    caller replaces when it keeps the tilt), `moons` a tuple of `(key, mass_kg, distance_m)`, `air_kg` and `ocean_kg` the volatile
    shells and `age_yr` the body's own clock. A star carries only its mass, radius, key and kind.
    """

    key: str
    kind: str
    mass_kg: float
    radius_m: float
    position_m: tuple = (0.0, 0.0, 0.0)
    velocity_ms: tuple = (0.0, 0.0, 0.0)
    composition: str = "stony"
    core_kg: float = 0.0
    spin_rad_s: float = 0.0
    moons: tuple = ()
    air_kg: float = 0.0
    ocean_kg: float = 0.0
    age_yr: float = 0.0

    def as_collision_body(self):
        return collision_outcome.Body(self.key, self.kind, self.mass_kg, self.radius_m, self.position_m, self.velocity_ms, self.composition)

    @property
    def density_kg_m3(self):
        return self.mass_kg / (4.0 / 3.0 * math.pi * self.radius_m ** 3)


@dataclasses.dataclass(frozen=True)
class Applied:
    """What the collision did to the stored bodies: `survivors`, the `freed` moons as `(key, mass_kg, distance_m, parent_key)`, the `debris` of the outcome, whether the product is `molten_restart` with its `restart_age_yr`, the new `orbit` (or `None`) and the `event` row."""

    survivors: tuple
    freed: tuple
    debris: object
    molten_restart: bool
    restart_age_yr: float
    orbit: dict | None
    event: dict


def _inertia_factor(body):
    return GIANT_MOMENT_FACTOR if body.kind in ("G", "B") else MOMENT_FACTOR


def _spin_after(first, second, outcome, mass_kg, radius_m, kind, impact_parameter_m):
    """The spin of the product: the two spin angular momenta plus the orbital angular momentum of the impact, over the product's moment, capped at the breakup rate."""
    v_rel = vec3.norm(vec3.sub(first.velocity_ms, second.velocity_ms))
    v_imp = outcome.numbers["v_imp"] if outcome.numbers.get("v_imp") else v_rel
    reduced = first.mass_kg * second.mass_kg / (first.mass_kg + second.mass_kg)
    angular = (_inertia_factor(first) * first.mass_kg * first.radius_m ** 2 * first.spin_rad_s
               + _inertia_factor(second) * second.mass_kg * second.radius_m ** 2 * second.spin_rad_s
               + reduced * impact_parameter_m * v_imp)
    moment = (GIANT_MOMENT_FACTOR if kind in ("G", "B") else MOMENT_FACTOR) * mass_kg * radius_m ** 2
    breakup = math.sqrt(constants.G * mass_kg / radius_m ** 3)
    return min(angular / moment, breakup)


def _melts(outcome, projectile_kg, total_kg):
    energy = 0.5 * (projectile_kg / total_kg) * outcome.numbers.get("v_imp", 0.0) ** 2
    return energy >= MELT_ENERGY_J_KG


def _rejuvenated_age_yr(system_age_yr):
    """A merger product's effective age, the middle of the rejuvenation range times the system's age: no draw, one number for one input."""
    low, high = _rejuvenation_range()
    return system_age_yr * 0.5 * (low + high)


def _rejuvenation_range():
    from planetgen.generation import multistar
    return multistar.REJUVENATION_FRACTION_RANGE


def apply(first, second, outcome, impact_parameter_m, time_yr, primary_mass_kg=None, system_age_yr=None):
    """
    Apply `outcome` (`collision_outcome.resolve` of `first` and `second`) to the stored bodies.

    Args:
        first, second (StoredBody): The two bodies as stored, in either order.
        outcome (Outcome): What `resolve` returned for their `as_collision_body()` values.
        impact_parameter_m (float): The miss distance the outcome was resolved with.
        time_yr (float): The time of the event on the body clock of its system, years.
        primary_mass_kg (float, optional): The mass of the body the pair orbits; given, the product's new orbit is returned.
        system_age_yr (float, optional): The system's age, for a stellar merger's rejuvenated age.

    Returns:
        Applied: See the module docstring.

    Raises:
        ApplyError: When the outcome names a key that is not one of the two bodies.
    """
    parents = {first.key: first, second.key: second}
    for key in (*outcome.destroyed, *(s.key for s in outcome.survivors)):
        if key not in parents:
            raise ApplyError(f"the outcome names {key!r}, which is neither {first.key!r} nor {second.key!r}")
    total = first.mass_kg + second.mass_kg
    lost = outcome.lost_mass_kg + (outcome.debris.mass_kg if outcome.debris is not None else 0.0)
    strip = min(max(lost / total, 0.0), 1.0)
    projectile_kg = min(first.mass_kg, second.mass_kg)
    melts = _melts(outcome, projectile_kg, total)
    survivors, freed = [], []
    for kept in outcome.survivors:
        parent = parents[kept.key]
        other = second if parent is first else first
        mass = kept.mass_kg
        radius = kept.radius_m if kept.radius_m is not None else parent.radius_m * (mass / parent.mass_kg) ** (1.0 / 3.0)
        stripped = lost / total >= MOON_LOSS_SHARE
        if outcome.code in ("stellar_merger", "absorbed", "tidal_disruption") and kept.kind in ("S", "X"):
            age = _rejuvenated_age_yr(system_age_yr) if (outcome.code == "stellar_merger" and system_age_yr is not None) else parent.age_yr
            body = StoredBody(kept.key, kept.kind, mass, radius if kept.radius_m is not None else parent.radius_m, kept.position_m,
                              kept.velocity_ms, kept.composition, age_yr=age)
        else:
            core = min(parent.core_kg + (other.core_kg if outcome.code in ("merger", "graze_and_merge", "erosion", "absorbed", "giant_merger") else 0.0), mass)
            air = (parent.air_kg + (other.air_kg if outcome.code != "hit_and_run" else 0.0)) * (1.0 - strip)
            ocean = (parent.ocean_kg + (other.ocean_kg if outcome.code != "hit_and_run" else 0.0)) * (1.0 - strip)
            both = outcome.code in ("merger", "graze_and_merge", "erosion", "giant_merger", "absorbed")
            spin = _spin_after(first, second, outcome, mass, radius, kept.kind, impact_parameter_m) if both else parent.spin_rad_s
            age = 0.0 if melts or kept.kind in ("G", "B") and outcome.code == "giant_merger" else parent.age_yr
            moons = parent.moons if not stripped else ()
            if stripped:
                freed.extend((key, m, d, kept.key) for key, m, d in parent.moons)
            body = StoredBody(kept.key, kept.kind, mass, radius, kept.position_m, kept.velocity_ms, kept.composition, core, spin,
                              moons, air, ocean, age)
        survivors.append(body)
    for key in outcome.destroyed:
        gone = parents[key]
        freed.extend((moon_key, m, d, key) for moon_key, m, d in gone.moons)
    orbit = None
    if primary_mass_kg is not None and survivors:
        lead = survivors[0]
        orbit = state_vectors.elements_from_state(lead.position_m, lead.velocity_ms, constants.G * primary_mass_kg)
    event = {"kind": "collision" if outcome.code not in ("stellar_merger", "giant_merger") else "merger", "code": outcome.code, "time_yr": time_yr,
             "bodies": tuple(sorted(parents)), "survivors": tuple(s.key for s in survivors), "numbers": dict(outcome.numbers),
             "flags": tuple(outcome.flags), "seed": outcome.seed, "lost_mass_kg": outcome.lost_mass_kg}
    return Applied(tuple(survivors), tuple(sorted(freed)), outcome.debris, melts, time_yr if melts else 0.0, orbit, event)


def reresolve_planet(position_m, velocity_ms, product_position_m, product_velocity_ms, product_mass_kg, product_radius_m):
    """
    The fate of a planet whose star merged into a product: the planet's state is in the common frame, and its orbit about the
    product is worked out from its position and velocity relative to it. `swallowed` when the periapsis is inside the product's
    radius, `ejected` when the orbit is not bound, `kept` otherwise with `orbit` its new elements.
    """
    relative_position = vec3.sub(position_m, product_position_m)
    relative_velocity = vec3.sub(velocity_ms, product_velocity_ms)
    elements = state_vectors.elements_from_state(relative_position, relative_velocity, constants.G * product_mass_kg)
    if elements["kind"] != "elliptical":
        return "ejected", elements
    if elements["periapsis_distance"] <= product_radius_m:
        return "swallowed", elements
    return "kept", elements
