# Folded items (8.1 plan rewrite, 2026-12-22)

Boss decided the Orbit value type and merging by bundle at 7:20 PM EST 12-21; the plan thread's merge and expand table (reports/plan-8-1-rewrite-2026-12-22/plan-8-1-generation-rewrite-2026-12-22.md, part 3) was applied at the coordinator's request. Ids are permanent, so a folded item is retired in the number map as `dropped, folded into ...` and its full text is kept here, verbatim as it stood in docs/TODO.md. The surviving item names the fold, and this text and its acceptance tests are part of the survivor's done.

## GEN.2119 folded into GEN.2131

```text
- [ ] **GEN.2119 Nutrient limits on burial and biomass: phosphorus, nitrogen, iron (plan M15)**
  Liebig limits from the stored composition; could cut oxygen on some worlds, so measure.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2094.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
```

## GEN.347 folded into GEN.2163

```text
- [ ] **GEN.347 The last-collisions admin view and the test that runs the whole collision path**
  Split from GEN.143 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The admin report of design
  section 7 and a 'last collisions' admin view over child a's table; the
  cross-links from nebula-and-asteroid-field-classes.md and
  interstellar-object-rates.md to collisions-and-mergers.md; a test that
  seeds two rogues on a collision course and runs the whole update
  through the field, giant-merger and star branches. Done: the view
  lists the three outcomes of the test and the test passes.
  Prerequisites: GEN.346. Related: GEN.347.
  Also covers (duplicate) (2026-11-07, Boss approved the TODO plan): GEN.143 The orbital-event admin report, the last-collisions view and a test that runs the whole collision path.
  Moved to 8.1 by Boss, card 7:01 PM EST 12-21: the orbit engine items GEN.2159 to GEN.2170 extend it, so it comes with them in 8.1 (it was 8.3).
```

## GEN.2175 folded into GEN.2166

```text
- [ ] **GEN.2175 Live light readout and stage markers in the time-forward view (L4)**
  Orbit item L4 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12, point 4). When the forward run (GEN.2169) passes another star near a planet, the series uses the sampled positions, so the flux at the closest point (a G star at 5 AU gives about 4 percent of the Sun's flux at 1 AU, at 0.5 AU 400 percent) and its duration are real numbers. The view shows them as a live readout and stage markers beside the markers of GEN.2166, preview only (Boss, 6:45 PM EST 12-21: nothing changes in the stored world until the real clock passes the event). Durations in HMS.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 6 diagram, last, after the engine. Prerequisites: GEN.2169, GEN.2166, GEN.2172.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21, moved from 8.3 to 8.1 at 6:56 PM EST: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).
```

## GEN.1151 folded into GEN.2167

```text
- [ ] **GEN.1151 Lagrange trojans T3: whole planets and moons (Class M and Class J allowed by the mass rule) at L4 and L5 from the disc formation model only; no forced rate, the observed 5 percent upper bound (WR10) is a plausibility test only; folds in the weird-worlds W7 row**
  Epoch lock, train 8 or 9. Report
  /mnt/project-files/reports/lagrange-trojans-2026-10-30.md (not in the
  repo). Boss approved building it 10-30 7:48 PM EDT. Rule: no forced
  rate, no L1/L2/L3 bodies, stability test (m2+m3)/M under 0.0385.
  Owner: Trojans lane. Needs the formation gate from the planet
  architecture oligarch chain (solids in the 1:1 zone of a growing
  planet), which does not model it yet. Brown dwarf and star secondaries
  are allowed when the secondary is under 4 percent of the primary.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1): build after the swarm trojans (GEN.1150), in that order.
  Prerequisites: GEN.1150.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 07) (moons and orbits).
  Progress (TODO, 2026-11-21): slice A (star and giant trojans, migration 0272) merged in PR 7307, Train 52, PR 7368, merged 11:05 AM EST 11-21. Later slices stay open.
```

## GEN.2004 folded into GEN.555

```text
- [ ] **GEN.2004 Near-equal cold classical pairs are built as a pair node**
  Boss, 12:19 PM EST 12-03. Stand-ins section 6.345.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, slice d open (was Lane 07, closed).
  Filed by the TODO thread.
  Boss, 3:16 PM EST 12-09 (card): yes, belt members too. Storage (Boss, 4:46 PM EST 12-04): two equal peers on a shared centre, a free pair node. Slice a rides Train 74 (PR 7722); slice b follows.
  TODO, 2026-12-15: slice a merged in Train 74 (PR 7722); slice b (PR 7754) and slice c (PR 7818, migration 0290) rode Train 75.
  Sweep, 2026-12-20: slices a, b and c are merged (release 8.0.5194). Open: slice d, the pairs of free planets that `small_body_pairs.draw_pair` waits for (wiring register); GEN.2002's fission pairs are out of range (rescoped to impact satellites, shipped), so this slice is the free-planet pairs only.
  Boss, 12-20 (sweep card): slice d stays in 8.1 (sweep card 12).
```

## GEN.290 folded into GEN.2160

```text
- [ ] **GEN.290 An encounter search that cannot miss a pass at large steps (100 years per second)**
  Finding (orbital-encounters research, 2026-10-15, kind: gap in
  GEN.109): GEN.109 describes forces from nearby bodies but no search
  for close passes that stays safe when one step covers many years. A
  pass at speed v and distance b needs a slice well under b / v (a
  star-on-star pass at 40 km/s and 1,000 AU takes about 120 years), so a
  century in one step steps straight over it. Done: a design for
  stepping each object in slices short enough that a pass is never
  missed, or an analytic closest-approach test between the paths of
  nearby bodies over the whole step (a body with a mass at or above the
  host's, such as a black hole or a neutron star, first), so that a
  system is switched to the sub-stepped integrator only while a
  perturber is inside its Hill sphere or its planets' orbits and every
  other system keeps the cheap clockwork; the cost estimate on the
  benchmark galaxy; and a test with a seeded black hole passing a seeded
  system at a large step. Source: Boss's question of 2026-10-15 at 10:53
  PM EDT (if the orbital motion ran 100 years of movement in 1 second,
  what would the program account for when a black hole or neutron star
  got close to a planetary system, and would planets be ejected?) and
  its answer, /mnt/project-files/research/orbital-encounters/answer.md.
  Boss asked on 2026-10-15 (11:06 PM EDT) for these gaps to be filled;
  they join the Phase 2 and 3 workflow and no lane builds them yet.
  Placement: Phase 2, after GEN.109 and GEN.289. Passing bodies (black
  holes, neutron stars, any body at or above the host's mass) are
  searched first; GEN.109's Hill-sphere influence radius decides who
  joins a system's set. Boss's design (2026-10-15, 11:06 PM EDT): at
  each step in which orbital changes are calculated, a planet or moon is
  moved by the summed gravitational influence of point masses (the
  vector of the gravitational gradient of the space it occupies), the
  other planets and moons of its system counted by their point masses
  too, plus passing objects such as black holes and neutron stars, so
  planets can be captured or ejected; the orbital path comes out right
  and agrees with the pass-through-the-sphere logic (the sector-crossing
  guard of GEN.223 and GEN.265).
  Prerequisites: GEN.343. Related: GEN.105,
  GEN.109,
  GEN.110,
  GEN.115,
  GEN.223.
  Scope after the review (2026-10-16 review): deciding per system when
  to switch to the perturbed pass (passing bodies of host mass or more
  first, the system-radius filter from the first child of GEN.109), the
  cost estimate on the benchmark galaxy and the seeded black-hole test;
  the closest-approach maths comes from the library.
  Reworded to match GEN.105 (contradiction sweep, 2026-10-21, 7:45 AM
  EDT; GEN.105's Decided notes win where this item's older text
  differs): the encounter search runs inside the same visit order (tier,
  then mass band, chunk-start state) and uses the one global search
  radius (largest Hill radius, GEN.370 first) to decide who joins a
  system's set; a bound planet or moon works in its host's frame with
  the host's pull taken out (F2).
  Moved to 8.1 by Boss, card 7:01 PM EST 12-21: the orbit engine items GEN.2159 to GEN.2170 extend it, so it comes with them in 8.1 (it was 8.3).
```

## GEN.291 folded into GEN.2160

```text
- [ ] **GEN.291 A bound planet becomes a rogue planet when an encounter unbinds it: the unbind and capture test and the event log**
  Finding (orbital-encounters research, 2026-10-15, kind: missing
  behaviour): nothing in the update decides whether a planet stays
  bound; rogue planets come only from generation, never from the update.
  The design table in docs/design/orbits/orbital-updates.md (an object flung
  out is kept and flagged, never deleted) is marked to come. Done: after
  every encounter the planets' specific energy and eccentricity relative
  to their star are recomputed (state_vectors.elements_from_state
  handles hyperbolas); a planet at or above zero energy, or past the
  system's Hill radius, is flagged unbound and becomes a rogue planet
  row (kept, never deleted), a captured body gets an orbit around its
  new host, and every ejection, capture, collision and warning goes to
  the admin activity log with the event time. Collisions use GEN.110.
  Tests: a black hole passing a seeded system ejects the outer planets
  first, and the totals before and after match the rule. Source: Boss's
  question of 2026-10-15 at 10:53 PM EDT (if the orbital motion ran 100
  years of movement in 1 second, what would the program account for when
  a black hole or neutron star got close to a planetary system, and
  would planets be ejected?) and its answer,
  /mnt/project-files/research/orbital-encounters/answer.md. Boss asked
  on 2026-10-15 (11:06 PM EDT) for these gaps to be filled; they join
  the Phase 2 and 3 workflow and no lane builds them yet. Placement:
  Phase 2, last step of the orbital thread, after GEN.289, GEN.290 and
  GEN.110, and before GEN.105 is done (its parent). Boss's design
  (2026-10-15, 11:06 PM EDT): at each step in which orbital changes are
  calculated, a planet or moon is moved by the summed gravitational
  influence of point masses (the vector of the gravitational gradient of
  the space it occupies), the other planets and moons of its system
  counted by their point masses too, plus passing objects such as black
  holes and neutron stars, so planets can be captured or ejected; the
  orbital path comes out right and agrees with the
  pass-through-the-sphere logic (the sector-crossing guard of GEN.223
  and GEN.265).
  Prerequisites: GEN.290, GEN.343, GEN.346. Related:
  GEN.105,
  GEN.109, GEN.110,
  GEN.115, GEN.223, GEN.289, GEN.290.
  The unbind and capture test and the rogue-planet conversion; its
  "event log" half is calls to `record_event` (ejection, capture)
  (2026-10-16 review).
  Unified orbited-body design (GEN.550, design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md,
  coordinator 2026-10-17, 11:29 PM EDT as relayed): gets simpler: with
  one body model a planet that leaves its star changes its parent and
  keeps its row, ID and moons; there is no second `rogue-planet` table
  row to create (the design is approved, Boss's cards of 11:28 to 11:31 PM EDT).
  Moved to 8.1 by Boss, card 7:01 PM EST 12-21: the orbit engine items GEN.2159 to GEN.2170 extend it, so it comes with them in 8.1 (it was 8.3).
```

## GEN.344 folded into GEN.2160

```text
- [ ] **GEN.344 Hill-radius warnings by the gravitational criterion, to the debug and activity logs**
  Split from GEN.109 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). A warning is raised only for a
  bound or capture candidate, a deflection of at least 1 degree, or the
  same system (collisions-and-mergers.md section 3.3), not for a plain
  Hill entry (about 200 a day on a full-size galaxy; plain entries go to
  debug). Hierarchy members are exempt from mutual warnings and
  captures, a flyby inside the outermost orbit's Hill zone is flagged
  'disrupts hierarchy', and an unbound flyby warns nothing. Done: a
  warning reaches the debug and activity logs with both ids and
  positions, a seeded pair inside each other's Hill sphere warns once
  and a hierarchy pair never does.
  Prerequisites: GEN.342. Related: GEN.109.
  Moved to 8.1 by Boss, card 7:01 PM EST 12-21: the orbit engine items GEN.2159 to GEN.2170 extend it, so it comes with them in 8.1 (it was 8.3).
```

## GEN.346 folded into GEN.2160 and GEN.2136

```text
- [ ] **GEN.346 Applying a collision to the galaxy: new asteroid field, merged giant, merger-remnant star, retired bodies, events**
  Split from GEN.110 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The update step that finds
  colliding rogues with the closest-approach library (differences taken
  from sector-relative values, the 5.3 pair windows and window cap,
  pairs that include a body already consumed in the run dropped, nothing
  deleted mid-loop) and applies child a's outcome: it creates the field
  (mass_kg, formed_at, origin_event_id and a velocity, columns from
  GEN.294:m, not a second migration), the merged giant or the star
  (reported to the admin), retires the destroyed bodies under the
  object-ID rules of GEN.197, and writes each event through GEN.197's
  `record_event`. Done: two seeded rogues on a collision course go
  through the
  update to a field, a merged giant and a star, each in the event
  record.
  Unified orbited-body design (GEN.550, design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md,
  coordinator 2026-10-17, 11:29 PM EDT as relayed): gets simpler in the
  same way as GEN.291: an unbinding changes the parent link only
  (storage item DB.73).
  Prerequisites: GEN.197.
  Related: GEN.110.
  Moved to 8.1 by Boss, card 7:01 PM EST 12-21: the orbit engine items GEN.2159 to GEN.2170 extend it, so it comes with them in 8.1 (it was 8.3).
```

## GEN.2146 folded into GEN.1746

```text
- [ ] **GEN.2146 Impacts no longer take the credit for the whole extinction curve (fix H)**
  Boss, 6:00 PM EST 12-21, fix H of the age thread. `impact_kill_share` credits impacts with the whole extinction curve: split the kills between impacts and flood basalt, and recheck the 10 km and 5 km impact rates. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: any time after step 2 (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).
```

## GEN.2182 folded into GEN.2162

```text
- [ ] **GEN.2182 Dense-core collisions and mergers in a cluster (cluster item K6)**
  Cluster item K6 (`reports/multistar-orbits-2026-12-21/plan.md`, section 13). The collision screen of GEN.2135 with the core density; the outcome through GEN.2136 and the stellar-collision item GEN.2162. Not blocked: the merger outcome is decided (Boss, 6:37 PM EST 12-21: a physics-led remnant by mass, each planet of both stars re-resolved by its orbit as kept, ejected or swallowed). Tests: the collision count over a span equals the rate within Poisson scatter. Shares the paired census and golden refit of GEN.2179.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 5 engine. Prerequisites: GEN.2135, GEN.2136, GEN.2162, GEN.2177.
  Filed by the coordinator (Boss, 6:57 PM EST 12-21, card: cluster dynamics is 8.1, design and build; the design is section 13 of reports/multistar-orbits-2026-12-21/plan.md).
```

## GEN.2194 folded into GEN.2201

Boss, 8:55 PM EST 12-22 (card "Yes, all six", scan reports/robust-scan-2026-12-23/robust-generator-scan.md).

```text
- [ ] **GEN.2194 (bug) Life readings use the 1D runaway limit: every kind of a locked world at 1.25 times Earth flux reads "Declining, Dying out, conditions last about 0.1 Gyr"**
  From Boss's live observation of Eyegyumoja I (Object ID 000BAFFCF00044-0000018-003: Class M, 335 K, 1.88 g, 216 kPa, locked, 0.12 AU), found by another thread reading the code and reproducing `class_fit` on the page values; nothing was changed. `physics/life_readings.py` `_ocean_lost` uses `orbits.runaway_greenhouse_flux` (the 1D limit), while the generator since GEN.2013 uses `orbits.runaway_limit_flux` (a locked world's limit is 1.5 to 2.0 times the 1D limit). A locked world at 1.25 times Earth flux keeps its sea in generation, but the life readings flag the ocean lost at the first 0.1 Gyr brightening step, so every kind reads "Declining, Dying out, conditions last about 0.1 Gyr" (and the 0.5 Gyr trend the same way).
  Do: `_ocean_lost` uses `runaway_history.limit_flux_of` and `body_locked`, the same limit as generation. Done: a test on a locked cool-star world at 1.25 times Earth flux whose sea is kept in generation and whose readings do not flag the ocean lost; the page for Eyegyumoja I no longer reads "Dying out" for the sea. Page reading only: lock-free, no migration, no epoch.
  Version 8.1. Owner (TODO, 2026-12-22): unassigned. Plan order: bundle B3 (physics leftovers), a bug found live. Prerequisites: none.
  Filed by the coordinator (relayed by another thread, 7:57 PM EST 12-21, from Boss's live observation; the thread reproduced it by reading code, no change made).
```

## GEN.2071 folded into GEN.2202

Boss, 8:55 PM EST 12-22 (card "Yes, all six", scan reports/robust-scan-2026-12-23/robust-generator-scan.md).

```text
- [ ] **GEN.2071 Reduce Tidally Locked Worlds: a generation setting, on by default**
  Boss, 6:17 PM EST 12-16: too many planets come out tidally locked (see the closed thread Check too many tidally locked planets and GEN.2042). A setting in the generation settings section, default ON, with text that says plainly what it does: it artificially reduces how many worlds are tidally locked. Registered in GEN.725 as a stand-in with its tier and tweak level, since it is a tuning knob and not physics. Comes right after Train 75.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.
  Boss, 12-20 (sweep card): builds after GEN.2102 (card 2). Card 1 says GEN.2102 does not touch the locking law, Boss's check card (12-19, 11:19 PM EST): GEN.2102 builds F24 and F25, and this item follows it; F25 may change the locking law itself (Boss, 11:20 PM EST 12-19, see GEN.2102).
  Prerequisites: GEN.2102.
  Plan rewrite 12-22 (7:20 PM EST 12-21): prerequisite GEN.2102 added: the setting's default is decided after the F25 meter of GEN.2102, since the locking law stays (GEN.2042).
```
