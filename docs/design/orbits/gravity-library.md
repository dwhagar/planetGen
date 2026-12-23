# Gravity library: one rule from the galaxy to a moon

**Status (2026-12-22):** planned for 8.1; GEN.198 is built on the next-train branch, the rest is open (DB.155, GEN.2207 to GEN.2210, MAP.443, TEST.978, DOC.132). Boss, 9:09 PM EST 12-22. The plan this note follows is `reports/gravity-library-cells-2026-12-22/plan.md`.

## What Boss asked

1. The scatter rows stay as they are. Nothing is derived instead of stored.
2. Like the light of a block, every unplanned cell that holds at least one massive object stores its gravity as a **point mass**: no vector field. Planned sectors keep their full tables and are left out. The level is the 0.25 pc cell, and rows exist only for occupied cells.
3. The motion of stars and other objects reads those point masses.
4. The gravity code that does not belong on a mass object, an orbit or a system moves into one library. Everything else moves onto those objects, so one call advances a moon about its planet and a star system about the galaxy.
5. The rule is recursive, from big to tiny, the same at every level.

## What exists

- `db/block_lights.py` (`galaxy_block_lights`): the light of the unbuilt scatter and bright-star rows, rewritten when a sector saves or a scatter is drawn or cleared. The cell gravity table copies this pattern.
- `db/gravity_sources.py`: one point mass per system, plus the unattached black holes and neutron stars, for generated sectors only (MAP.386). `db/gravity_grid.py` stores the local field of a generated sector; `galaxy/gravity_tree.py` (MAP.385, a Morton-cell hierarchy with a 0.5 pc leaf) and `galaxy/gravity_field.py` serve the map.
- `physics/gravity_field.py`: the exact sum of pull, potential and tidal tensor, with softening (GEN.198).
- The next-train branch adds `physics/gravity_tree.py` (commit d27db5420): `summarize` makes a point-mass record of a set of sources (count, summed mu, centre of mass, edge), `merge` makes a parent from children (so a merge of summaries is the summary of the union), `build` nests them into an octree and `field` reads it from big to tiny with one opening-angle rule.
- Duplicates the audit finds (the gravity robustness report): 15 Hill, 6 Roche limit, 3 Roche lobe, 8 period, 4 periapsis and 8 place-at-time definitions. Two trees (`galaxy/` and `physics/`) must become one.

## The design

**The cell record (DB.155, GEN.2207).** One row per occupied 0.25 pc cell of unplanned space: the `CellSummary` of `gravity_tree`, the count per kind (neutron star, black hole, other) and the epoch it holds at. It is written by the scatter draw, cleared and rewritten when a sector is generated (its objects are now exact) or deleted (the cell returns), in one transaction with the save, so a cell is never counted twice. A block's record is the merge of its cells'.

**The placement rule (GEN.2209).** A function of one body goes on the mass object (Hill radius, Roche limit, escape speed, state), a function of one orbit on the Orbit (elements, period, state at a time), a function of one system on the System (barycentre, members, a subsystem as one point). Only functions of many bodies or of a field go to the library: the field at a point, the near-exact and far-aggregate sum, the pair force and tide, the galactic potential, cell summaries, oblateness, secular rates, event finding, the step choice and the host description.

**One recursive rule (GEN.2210).** `sources(host, scale)` gives a body its exact members, its parent's other members as one point each, neighbouring systems as points, the cell summaries as points, then the smooth galaxy. A subsystem is one point of mass to the level above; a group that cannot be nested is flattened and integrated as N bodies. The near cells of a body are read exactly on demand when closer than the opening angle. The same function serves a moon in a planet's system, a planet in a star's, a star in a cluster and a star in the galaxy.

**Motion (GEN.2208).** The propagator (the closed-form Kepler step by default, secular rates, the splitting step, the IAS15-class step) and the cluster state take their perturbers from `sources`, so the cell summaries are one more source and not a new engine. They enter as slowly varying point masses and raise an encounter tier only when a cell is inside the screen. The mass is counted once: the smooth potential carries the halo, the gas and the stars no cell holds, and the cells carry the stored objects.

**The map (MAP.443).** The gravity map's local field outside generated sectors reads the cell summaries, so uncharted space adds its stars' mass at cell level; the tree's 0.5 pc leaf is the merge of eight cells.

## Order

GEN.2186 and GEN.2209 (pure, no output) in bundle B9, then DB.155 and GEN.2207 (storage, no epoch), GEN.2210, TEST.978, then GEN.2208 with the engine wiring (GEN.2160 to GEN.2163, one paired census and epoch), then MAP.443 and DOC.132.

## Open

- The smooth galaxy's mass share (the double-count rule) is fixed by a test in GEN.2208, not here.
- Whether a per-sector summary beside the zone grid is cheaper than the 0.25 pc level is measured by the first job of DB.155; Boss's 0.25 pc level stands unless the row count is unworkable.
