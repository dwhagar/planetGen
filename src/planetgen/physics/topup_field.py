# planetgen/physics/topup_field.py

"""
The light top-up asteroid field: the small debris the generated systems threw out, left as thin clouds of rubble (GEN.1126, GEN.1913; docs/design/systems/region-object-store.md section 8.5, last bullets)
===========================================================================================================================================================================================================

Stage 3 of a sector's generation (`rogue_topup.plan`) makes up the sector's mass shortfall with rogue planets, never more than the Rogues level allows. The sector's light fields are a separate kind of body
(Boss, 5:41 and 5:42 PM EDT 2026-10-30: a distinct, lighter kind than a field with a real parent), and since GEN.1913 they are not the rogues' leftover: they are **the small interstellar debris that the sector's own
systems threw out**. This module is that planning step as a pure function.

**Where the mass comes from (GEN.1913, GEN.1918, TF1).** Every giant threw the planetesimals of its chaotic zone out of its system (`planetesimal_ejection`) and every outer disk a giant swept threw part of its mass out
(`swept_hand_on`: the `ejected` share); the bodies of rogue-planet mass among the disks' are made as rogues (`generation/disk_ejection`) and the rest is the debris, "counted and not drawn". The sector's budget is that
debris summed over the systems the sector holds (each system's `planetesimals_ejected_kg`, `store.sector_planetesimals_ejected_kg`), so a sector whose giants threw little out holds little. Only where the sector holds no generated system at all is there no record to read, and the budget is the stand-in
`EJECTED_EARTH_PER_SOLAR_MASS` Earth masses per solar mass of the stars the sector is expected to hold (Raymond and others 2018 [R3679], range 0.1 to 10; `standin_budget_kg`). The Rogues level does not limit the fields:
they are small bodies, the level is the ceiling of planets. What the level leaves of the sector's mass shortfall stays a shortfall.

**How heavy the bodies are (GEN.1913, TF2).** A collisional cascade leaves the number of bodies above a mass `m` as `m^-(CASCADE_MASS_INDEX - 1)`, an index of 11/6 on the mass function (a size law of `r^-3.5`;
Raymond and others section 2). The bodies run from `SMALLEST_BODY_RADIUS_M` to `LARGEST_BODY_RADIUS_KM`, the sizes the streaming instability makes planetesimals; with the density of the field machinery
(`field_dispersal.DEFAULT_DENSITY_KG_M3`) the mass of the heaviest is that of a sphere of the larger radius, held under the ledger's mass cut (`FLOOR_MASS_KG`, the cut below which a body is not its own object). A field
holds the law's mass, so its largest body is the one body expected above it (`largest_body_mass_kg`): the top of the range for every field of 1e20 kg or more (the lightest field the plan makes is 1e21 kg), lighter for a lighter field.

**What is placed.** The field has spread over a larger volume than a field with a history (`MIN_RADIUS_LY` to a light year, and its age follows from that radius, `field_dispersal.age_yr_at_radius`). It has no parent ID, no body
history and no collision event: its **origin is `unbound remnant`** (`ORIGIN`, registered, GEN.725), and it is given the same *apparent origin* and velocity a top-up rogue has (`rogue_topup.apparent_history`: where the star
that threw it would be now, marked apparent). It retires past a light year like every field (`field_dispersal.RETIREMENT_RADIUS_M`).

**How many and how heavy.** Fields are drawn one at a time, a mass log-uniform between `MIN_FIELD_MASS_KG` and `MAX_FIELD_MASS_KG`, until the budget is used; a field that would overshoot is cut to what is left, and the last of
`MAX_FIELDS` takes everything that remains however large, so **the placed mass is the budget exactly**. A budget under `FLOOR_MASS_KG` is returned as `unmatched_kg` and makes no field.

Random numbers come from the caller's stream (`rng.random()`), so the same stream gives the same plan. Stand-ins are in `docs/design/research/gap-filling-plan.md` section 6.108.
"""

import math
from dataclasses import dataclass

from planetgen import tuning
from planetgen.galaxy.age_law import AgeLaw
from planetgen.physics import belt_ledger, constants, field_dispersal, rogue_topup, unit_registry

ORIGIN = "unbound remnant"
"""str: The origin every top-up field carries: no collision event and no parent claimed; the thing it names is real since GEN.1913, planetesimals unbound from a system. [Stand-in 6.108 TF1, tier T9, tweak L0.]"""
ORIGIN_APPARENT = rogue_topup.ORIGIN
"""str: The kind of the apparent origin (`apparent`): where the star that threw it would be now, not a system."""
EJECTED_EARTH_PER_SOLAR_MASS = 1.0
"""float: The mass of planetesimals one solar mass of stars throws out of its systems, Earth masses, where the sector holds no generated system to read it from (Raymond and others 2018 [R3679], section 2: about 1, from 0.1 to 10; their estimate rests on
the one measured object). [Stand-in 6.108 TF5, tier T3, tweak L1.]"""
CASCADE_MASS_INDEX = 11.0 / 6.0
"""float: The index of the mass function of a collisional cascade, `dN/dm` proportional to `m^-index` (a size law `dN/dr` proportional to `r^-3.5`; [R3679] section 2). [Stand-in 6.108 TF2, tier T3, tweak L0.]"""
SMALLEST_BODY_RADIUS_M = 100.0
"""float: The least radius of a planetesimal the law runs to, m ([R3679] section 2: from 100 m). [Stand-in 6.108 TF2, tier T3, tweak L0.]"""
LARGEST_BODY_RADIUS_KM = 100.0
"""float: The greatest radius of a planetesimal, km ([R3679] section 2: to 100 km, the sizes the streaming instability makes). [Stand-in 6.108 TF2, tier T3, tweak L0.]"""
SPEED_KM_S_RANGE = (0.3, 3.0)
"""tuple: The rms speed the field spreads at, km/s, log-uniform (slow, so that it stays one cloud for hundreds of thousands of years). Source tier T9, tweak level L3."""
MIN_RADIUS_LY = 0.25
"""float: The least rms radius of a top-up field, light-years: it is drawn between this and the retirement radius of one light year, so it fills more volume than a field with a history. Source tier T9, tweak level L3."""
MIN_FIELD_MASS_KG = 1.0e21
"""float: The lightest field the drawing makes (a sixth of a thousandth of an Earth mass), kg. Source tier T9, tweak level L3."""
MAX_FIELD_MASS_KG = 1.2e24
"""float: The heaviest field drawn before the last one takes the rest (0.2 Earth masses: a collision field keeps 0.27 at most, IF6), kg. Source tier T9, tweak level L3."""
MAX_FIELDS = 12
"""int: The most fields in one sector's top-up; the last takes all that remains. Source tier T9, tweak level L3."""
FLOOR_MASS_KG = belt_ledger.L1_MASS_KG
"""float: The ledger's mass cut (`belt_ledger.L1_MASS_KG`, row BR17): a budget under this makes no field, and no body of a field is heavier than this, kg."""

_LY = constants.LIGHTYEAR_M
_earth_to_kg = unit_registry.converter("Mearth", "kg")
_kg_to_msun = unit_registry.converter("kg", "Msun")


def _sphere_kg(radius_m):
    return 4.0 / 3.0 * math.pi * radius_m ** 3 * field_dispersal.DEFAULT_DENSITY_KG_M3


def largest_body_mass_kg(field_mass_kg):
    """
    The mass of the heaviest body of a field of `field_mass_kg` (GEN.1913, TF2): the one body expected above it in a cascade of index `CASCADE_MASS_INDEX` between the smallest and largest planetesimal.

    The number above a mass `m` is `K m^(1 - p)` for an index `p`, so the law holds `(p - 1) K / (2 - p) (m_max^(2 - p) - m_min^(2 - p))` and the body with one expected above it is `K^(1 / (p - 1))`; it never exceeds
    the heaviest body of the range (a sphere of `LARGEST_BODY_RADIUS_KM`, under the ledger's cut). A field of 1e20 kg or more has the top of the range; a lighter one has fewer, lighter bodies.
    """
    if not field_mass_kg > 0.0 or not math.isfinite(field_mass_kg):
        raise TopUpFieldError("a field holds a positive, finite mass")
    p = CASCADE_MASS_INDEX
    top = min(_sphere_kg(LARGEST_BODY_RADIUS_KM * 1000.0), FLOOR_MASS_KG)
    bottom = _sphere_kg(SMALLEST_BODY_RADIUS_M)
    count_scale = field_mass_kg * (2.0 - p) / ((p - 1.0) * (top ** (2.0 - p) - bottom ** (2.0 - p)))
    return min(top, count_scale ** (1.0 / (p - 1.0)))


def standin_budget_kg(stellar_mass_kg):
    """The budget of a sector with no generated system to read: `EJECTED_EARTH_PER_SOLAR_MASS` Earth masses per solar mass of the stars it is expected to hold (`stellar_mass_kg`), kg."""
    if not stellar_mass_kg >= 0.0 or not math.isfinite(stellar_mass_kg):
        raise TopUpFieldError("the stars' mass must be finite and not negative")
    return _kg_to_msun(_earth_to_kg(EJECTED_EARTH_PER_SOLAR_MASS) * stellar_mass_kg)     # the divide by the solar mass is `_kg_to_msun`, kept after the multiply so the number is the same to the last bit (TEST.903)


class TopUpFieldError(ValueError):
    """An input the planner cannot use."""


@dataclass(frozen=True)
class TopUpField:
    """
    One light field the top-up places.

    Attributes:
        mass_kg (float): Its mass.
        largest_body_mass_kg (float): The mass of its largest body (`largest_body_mass_kg`, the cascade's).
        rms_speed_ms (float): The speed it spreads at.
        age_yr (float): Its age, from its radius (`field_dispersal.age_yr_at_radius`).
        radius_m (float): Its rms radius, 0.25 to 1 light year.
        position_pc (tuple): Where its center is in the sector, pc from the sector's corner.
        velocity_km_s (tuple): Its velocity relative to the local standard of rest `(U, V, W)`.
        apparent_origin (rogue_topup.ApparentOrigin): Where it seems to have come from.
        origin (str): Always `ORIGIN`.
        shape (str): Always `ball`.
    """

    mass_kg: float
    largest_body_mass_kg: float
    rms_speed_ms: float
    age_yr: float
    radius_m: float
    position_pc: tuple
    velocity_km_s: tuple
    apparent_origin: rogue_topup.ApparentOrigin
    origin: str = ORIGIN
    shape: str = "ball"


@dataclass(frozen=True)
class FieldTopUp:
    """
    The plan for a sector.

    Attributes:
        fields (tuple): The `TopUpField`s.
        placed_mass_kg (float): Their mass: the budget, less `unmatched_kg`.
        unmatched_kg (float): The budget when it is under `FLOOR_MASS_KG` (nothing is stored below the cut), else 0.
    """

    fields: tuple
    placed_mass_kg: float
    unmatched_kg: float


def draw_mass_kg(rng):
    """A field mass, log-uniform between `MIN_FIELD_MASS_KG` and `MAX_FIELD_MASS_KG`."""
    return MIN_FIELD_MASS_KG * (MAX_FIELD_MASS_KG / MIN_FIELD_MASS_KG) ** rng.random()


def draw_speed_ms(rng):
    """A spread speed, m/s, log-uniform over `SPEED_KM_S_RANGE`."""
    low, high = SPEED_KM_S_RANGE
    return 1000.0 * low * (high / low) ** rng.random()


def draw_radius_age(rng, speed_ms):
    """
    `(radius_m, age_yr)` of a field spreading at `speed_ms`: the radius uniform between `MIN_RADIUS_LY` and the retirement radius (one light year), the age the one that gives it
    (`field_dispersal.age_yr_at_radius`), so the step is reversible and the field is never past its retirement.
    """
    low = MIN_RADIUS_LY * _LY
    radius = low + rng.random() * (field_dispersal.RETIREMENT_RADIUS_M - low)
    return radius, field_dispersal.age_yr_at_radius(radius, speed_ms)


def _field(mass_kg, rng, sector_edge_pc, age_law, dispersion, placement, radius_pc):
    position = rogue_topup.place_in_sector(rng, sector_edge_pc, placement)
    speed = draw_speed_ms(rng)
    radius, age = draw_radius_age(rng, speed)
    velocity, origin = rogue_topup.apparent_history(rng, age_law, dispersion, radius_pc)
    return TopUpField(mass_kg, largest_body_mass_kg(mass_kg), speed, age, radius, position, velocity, origin)


def plan(rng, budget_kg, sector_edge_pc=tuning.DEFAULT_SECTOR_EDGE_PC, age_law=rogue_topup.DEFAULT_AGE_LAW, dispersion_km_s=rogue_topup.VELOCITY_DISPERSION_KM_S,
         placement=None, galactocentric_radius_pc=rogue_topup.GALACTOCENTRIC_RADIUS_PC):
    """
    The light fields of one sector's top-up.

    Args:
        rng: A stream with `random()`, 0 up to 1 (the caller's `draw.py` stream).
        budget_kg (float): The debris the sector's systems threw out (the sum of `disk_ejection.debris_kg` over their ejected disks), or `standin_budget_kg` where it holds no system.
        sector_edge_pc (float): The sector's edge.
        age_law (AgeLaw): The star-formation history's age law for the sector's population.
        dispersion_km_s (tuple): The local hosts' velocity dispersion.
        placement (float, optional): Override of `tuning.ROGUE_TOPUP_PLACEMENT`.
        galactocentric_radius_pc (float): The sector's distance from the galactic center, for the arc the apparent origin lies along.

    Returns:
        FieldTopUp: The fields, the mass placed and the mass under the cut.
    """
    if not budget_kg >= 0.0 or not math.isfinite(budget_kg):
        raise TopUpFieldError("the budget must be a finite mass, not negative")
    if budget_kg < FLOOR_MASS_KG:
        return FieldTopUp((), 0.0, budget_kg)
    fields, remaining = [], budget_kg
    while remaining > 0.0:
        mass = draw_mass_kg(rng) if len(fields) < MAX_FIELDS - 1 else remaining
        if mass >= remaining or remaining - mass < FLOOR_MASS_KG:
            mass = remaining                                              # a rest under the cut joins the last field
        fields.append(_field(mass, rng, sector_edge_pc, age_law, dispersion_km_s, placement, galactocentric_radius_pc))
        remaining -= mass
    return FieldTopUp(tuple(fields), math.fsum(f.mass_kg for f in fields), 0.0)
