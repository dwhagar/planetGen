**Headline:** The planetesimals a system's giants throw out are no longer emptied by a per-zone isolation core: the system's total is held to the cores of its giants.

### Changed
- GEN.1925: `physics/planetesimal_ejection.ejected_earth` no longer takes `planet_mass.oligarch_core_kg` out of each giant's chaotic zone. The trace of 80 Sun-like systems (`reports/gen1918/gen1925-report.md`) showed that core, built from pebbles and planetesimals at the distance the giant formed, was at or over the zone's planetesimal count (planetesimals only) in 29 of 30 giants, so only 2 of 17 systems with a giant recorded anything. Now each zone's planetesimals (the belt stretches counted by the belts first, a later giant's zone less an earlier one's) are multiplied by the share the giant's Safronov number throws out, and the sum is held to the cores of the system's giants, the "planetary budget" of [R3679] section 3.2.
- The cores are the architecture's own: `planet_architecture.Seed.core_kg` is carried on the planet (`Planet.plan_core_kg`, set where the planet is made from its seed, not stored) and on `belt_origin.Body.core_kg` (new, defaults to `None`); a giant no seed made (one a request named, or one read back from the store) holds its own mass as the budget. Reuse (named): the architecture's seeds, `belt_origin.planetesimals_earth`, `chaotic_half_width_au`, `swept_hand_on.ejected_share`, the Safronov number of `scatter`; `own_core_earth` is gone.
- Check, not input: [R3679]'s 0.1 to 10 Earth masses of planetesimals per solar mass is the range the generated stars' total is read against (`reports/gen1918/gen1925-report.md`).
- Not changed: the run's draws (no draw added), the belts, the disks' own ejection, the column and its migration.

generation-output: changed
generation-affects: fill
