# planetgen/physics/planetesimal_ejection.py

"""
The planetesimals a system's giants throw out (GEN.1918, GEN.1925)
===================================================================

A system's planetesimals do not all end in a belt, a planet or a moon. After the gas is gone, "planetesimals from within a few Hill radii are perturbed onto giant planet-crossing orbits and ejected"
([R3679] section 3.2: Raymond and others 2018a), and where the giant's Safronov number `Theta = q a / R` is well over 1 the encounters end in ejection and not in collision (the same rule the scatter step
uses, `swept_hand_on.ejected_share`). The generator kept no account of that mass: a belt's stretch starts past the giant's chaotic zone (`belt_origin.outer_disk`), so the zone's solids were in no ledger,
and only a disk whose giants scattered each other or moved (`belt_origin.scattering_loss_share`, `instability-depletion`) lost anything to ejection (GEN.1913 measured 1 system in 240).

**The record.** `ejected_earth(chain, stretches, ...)` is the planetesimals of the chaotic zones of a star's giants that no belt's stretch holds, times the share each giant's Safronov number throws out,
the sum held to the giants' own heavy-element budget ("we do not expect a system to eject more than its planetary budget", [R3679] section 3.2):

    ejected = min( sum over giants of  zone planetesimals * ejected_share(Theta),  sum over giants of  the core the giant grew from )

* The zone is the chaotic zone each side of the orbit (`belt_origin.chaotic_half_width_au`, the same width the giants' clearing of belts uses). A stretch inside another giant's zone, or inside a belt's stretch
  (`belt_origin.BeltOrigin.inner_au`, `outer_au`), is counted once, by the nearest giant first and by the belt (whose own ledger holds it) before any giant.
* The planetesimals are `belt_origin.planetesimals_earth`, the count a belt starts with: the disk's solids there, less the cold disk's drift loss.
* The budget is the cores of the giants, the cores the architecture grew them from (`planet_architecture.Seed.core_kg`, carried on the planet as `Planet.plan_core_kg` and on `belt_origin.Body.core_kg`); a giant no
  seed made (one a request named, or a system read back from the store) holds its own mass. A cap on the system's total, not on each zone: GEN.1918 took the isolation core of each giant's feeding zone from its own
  zone, and the trace of GEN.1925 showed that took the whole zone in 29 of 30 giants of 80 Sun-like systems (the core is built from pebbles and planetesimals, the zone's count is the planetesimals only; 22 of the 30
  giants sat more than 5% from where they formed; in 4 the figure was above the giant itself).
* The disks' own ejection stays in `scatter_fates` of the disk (`swept_hand_on`); the system's total, with this, is what a star's record holds (`StarSystem.planetesimals_ejected_kg`).

[R3679]'s range, 0.1 to 10 Earth masses of planetesimals ejected per solar mass of stars, is a check on the total, not an input.

What it leaves out (stated; stand-in rows in the gap plan): the zone is the chaotic zone of a cold belt and does not widen with the age (the resonances' slow clearing is the belts' own, `resonance_gaps`); a giant that
migrated has its zone at the distance it ended at, not along its path (`instability-depletion` is the disk's own); no planetesimal returns once ejected; the budget is the cores, not the heavy
elements of the finished giants; passing stars are not here ([R3679] has no section on them, GEN.1466 holds the later slices).
"""

from planetgen.physics import belt_origin, scatter, swept_hand_on
from planetgen.physics import unit_registry as units

_kg_to_mearth = units.converter("kg", "Mearth")
_kg_to_msun = units.converter("kg", "Msun")


def _zone(giant, star_mass_kg):
    """`(low, high)` AU of the chaotic zone of `giant`, the low end held above 0."""
    half = belt_origin.chaotic_half_width_au(giant, star_mass_kg)
    return max(giant.distance_au - half, 0.01 * giant.distance_au), giant.distance_au + half


def safronov_number(giant, star_mass_kg):
    """The Safronov number of `giant` (a `belt_origin.Body`) at its orbit, with the radius of Jupiter for a giant that has none."""
    radius_km = giant.radius_km or belt_origin.JUPITER_RADIUS_KM
    return scatter.safronov_number(_kg_to_mearth(giant.mass_kg), units.convert(radius_km, "km", "Rearth"), giant.distance_au, _kg_to_msun(star_mass_kg))


def budget_earth(giant):
    """The heavy-element budget of `giant` (a `belt_origin.Body`), Earth masses: the core its architecture seed grew it from, or its own mass where no seed made it."""
    return _kg_to_mearth(giant.core_kg if giant.core_kg is not None else giant.mass_kg)


def _free_spans(zone, taken):
    """The pieces of `zone` (`(low, high)`) that none of `taken` (a list of `(low, high)`) covers."""
    spans = [zone]
    for cut in taken:
        spans = belt_origin._subtract(spans, cut)
    return spans


def ejected_earth(chain, stretches, star_mass_kg, snow_line_au, formation_snow_line_au, metal_ratio=1.0, scatter_factor=1.0):
    """
    The planetesimals the giants of `chain` (`belt_origin.Body` list) throw out, Earth masses, by the rule of the module docstring. `stretches` are the `(low, high)` AU every belt of the star holds
    (a stretch in a belt's ledger is not counted again). Giants nearest the star first take their zone; a later giant's zone loses what an earlier one's covers.
    """
    taken = list(stretches)
    thrown = 0.0
    budget = 0.0
    for giant in sorted((body for body in chain if body.giant), key=lambda body: body.distance_au):
        zone = _zone(giant, star_mass_kg)
        spans = _free_spans(zone, taken)
        taken.append(zone)
        budget += budget_earth(giant)
        planetesimals = sum(belt_origin.planetesimals_earth(low, high, star_mass_kg, snow_line_au, formation_snow_line_au, metal_ratio, scatter_factor) for low, high in spans if high > low)
        if planetesimals > 0.0:
            thrown += planetesimals * swept_hand_on.ejected_share(safronov_number(giant, star_mass_kg))
    return min(thrown, budget)
