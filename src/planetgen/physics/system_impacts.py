# planetgen/physics/system_impacts.py

"""
Where a body's impactors come from (impact solving for every body; design: docs/design/composition/impact-solving-all-bodies.md)
================================================================================================================================

`crater_history` gives every solid body the impact history the Earth's record gives, scaled by its cross section. That treats the whole sky as the Earth's. In a real system the impactors come from somewhere: the belts,
the scattered disk, the leftover planetesimals of the planets' own zone, and what the giants between them and the body let through. The late accretion of a planet's air already follows exactly that
(`late_supply`, GEN.1493: the reservoirs sent inward, followed past the bodies from the farthest in, taken by each one's chance per revolution). This module reuses it and turns the answer into a flux scale: the mass the
body takes from its own system over the mass the generic law (`impact_history.late_accreted_percent_mean`, the Earth-like leftover) would give a body of that mass. A body with an outer belt and no giant between takes more
than the generic one, a body behind a giant takes less, and a body of a system with nothing to throw takes the floor share.

A moon takes the scale of its planet (same sources, same neighbours; the focusing of the planet's own weight is left out, stated). A body whose system the caller cannot describe has scale 1.

Nothing is stored or drawn here; it is a pure function of the system's bodies and reservoirs.
"""

from planetgen.physics import impact_history, late_supply

FLOOR_SCALE = 0.05
"""float: The least flux scale: the planetesimals that never formed a belt still fall on a body whose system has none (the same floor share as `generation/late_accretion.FLOOR_SHARE`). Stand-in, tier T6, tweak L3."""
CEILING_SCALE = 20.0
"""float: The most flux scale, so that one very rich source does not bury a picture in craters. Display stand-in, tier T7, tweak L3."""


def flux_scale(planet, bodies, star_mass_solar, reservoirs, mass_earth):
    """
    The flux of impactors on `planet` over the generic law's, from the reservoirs of its system.

    Args:
        planet (tuple): `(radius_km, distance_au, mass_kg)` of the body.
        bodies (list): The same triple for every planet of its star (the body among them).
        star_mass_solar (float): The star's mass.
        reservoirs (list): `late_supply.Early` of the star: its belts, the stretches no belt is left of, the leftovers of the rocky zone.
        mass_earth (float): The body's mass, Earth masses.

    Returns:
        float: `FLOOR_SCALE` to `CEILING_SCALE`; 1 when the body has no mass or the generic law gives it none.
    """
    mass_kg = planet[2]
    generic = impact_history.late_accreted_percent_mean(mass_earth) / 100.0 * mass_kg if mass_earth > 0.0 else 0.0
    if mass_kg <= 0.0 or generic <= 0.0:
        return 1.0
    supply = late_supply.late_supply_kg(planet, bodies, star_mass_solar, reservoirs)
    return min(max(supply / generic, FLOOR_SCALE), CEILING_SCALE)
