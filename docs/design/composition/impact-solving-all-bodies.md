# Impact solving for all bodies

Boss, 8:45 PM EST 12-22: impact solving for every body, the same rules as for the terrestrial worlds, and the objects that hit must come from somewhere. This note is the design, what the first slice builds, and where the rest sits in the 8.1 plan.

## The rule

Every solid body (planet, moon, belt member, comet nucleus, rogue planet) is hit by impactors that come from a named source in its own system or its own field, at a rate the geometry gives, over the time the body has existed, and every hit is solved by the same crater and outcome rules. No body gets a free-floating sky.

1. **Sources (where the objects come from).** The reservoirs the generator already makes: asteroid belts (primordial mass, stirring, scatter fates), the scattered disk and centaurs an outer belt threw inward, the leftover planetesimals of the rocky zone, comets of the outer reservoirs, and for a moon the same sources as its planet plus the planet's own debris (rings, other moons). For a rogue planet, the field it was ejected into (cluster or field cloud). Reused from `physics/late_supply.py` (GEN.1493), which already follows a reservoir's inward mass past the bodies from the farthest in.
2. **Delivery (how many reach a body).** Opik chance per revolution over the years the planetesimals stay on crossing orbits, with the giants in between taking or ejecting what they cross (`late_supply.fates`). A giant between a belt and a planet shields it; a planet with an outer belt and no giant takes more.
3. **Rate over time.** The lunar chronology's flux shape (`air_events.impact_flux_ratio`, `crater_history.integrated_flux_ratio`) scales the source's rate over the body's age; a source that is used up falls off as the chronology does.
4. **Size law and speed.** The Earth's cumulative size law (`air_events.impact_rate_per_gyr`), speed from the body's escape speed and its orbit (`impact_history.impact_speed_ms`).
5. **Outcome.** Crater scaling for solid ground ([R5426]: Eq. 21, 27, 28); the air's thinning of small impactors (`crater_history.reaching_share`); resurfacing that renews craters (`crater_history.retention_gyr`); for an ice-covered ocean, whether the transient crater is deeper than the shell (a breach), the volatiles delivered, and the time the hole stays open before the shell refreezes.
6. **Loss and gain.** Erosion of the air, delivery of volatiles (`impact_history.veneer_balance`) and ocean unsealing use the same stream of impacts, not a separate draw, so a world's craters, its veneer and its breach history agree.

## Built in the first slice (display only, no stored output)

- `physics/crater_history.py` (PR 7930): the crater record of a body from the Earth's rules over its age, with the air and resurfacing.
- `physics/system_impacts.py` and `web/maps/impactsources.py`: the **source scale**, the mass a body takes from its own system's belts and leftovers (`late_supply`) over what the generic Earth-like law gives a body of that mass, clamped to 0.05 to 20. The crater record multiplies its flux by it, so a body behind a giant, or in a system with no belt, shows fewer craters than one with an outer belt and no giant. A moon takes its planet's scale (the planet's focusing is left out). Used by the System Map, the 3D system view and the object page the same way.

## Not built yet (needs the clock and the stored state, so it rides the 8.1 bundles)

- A stored impact history per body (the events themselves, with times, sizes, sources) instead of a record worked out when a page is drawn: B5 (body clock) and B6 (impacts and loss with a time, GEN.2147 to 2157) are the places. The record then becomes a function of the stored events and `crater_history` only draws it.
- Ice-shell breach and delivered volatiles for ice-covered ocean bodies, with unsealing of the ocean for the time the hole stays open and the air it can build, feeding the life and water code (B6, B8a). Boss decided (8:50 PM EST 12-22) that a breach changes the stored ocean state, so GEN.2199 is a stored-output change in B6's epoch.
- Belt members, comets and rogue planets as targets (belt members need a collisional model on top: they are hit by their own belt's members, not by the planets' sources).
- Impactor sources for moons beyond the planet's (a planet's rings and sibling moons).

Every stored-output piece is a generator-epoch change and goes through its bundle's paired census, not on its own.

## Plan placement

- B6 (impacts and loss with a time) owns the stored history and the breach; this note is its design input.
- The source scale and the crater painter are display only and need no census or epoch.
- Items (filed by TODO from Boss's 8:45 PM EST 12-22 order, bundle B6, one paired census, epoch 6, goal issue 7914): GEN.2197 impactor source populations per system (belts, comets, moons, debris, with a supply ledger); GEN.2198 impact history for every body, stored as event rows, replacing the impact draws of `air_events`; GEN.2199 ice-shell breach and volatile delivery on ice-covered-ocean bodies, a breach changes the stored ocean state (Boss chose this on a card, 8:50 PM EST 12-22: the unsealed ocean meets the air for the time the hole stays open, and the air, the ocean and the life code read the changed state); GEN.2200 the crater painter reads the stored history instead of the display-only `crater_history.py`. The epoch is numbered at merge and owned by the B6 build thread, not by PR 7930.
