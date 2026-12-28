# Version 8.1: Infinite zoom and the new generate scatters

Core design principle (Boss, 2:58 PM EST on 2026-11-08): everything in a system affects everything else in the system, by 3D position, orbit-averaged. Items GEN.1441 to GEN.1454 build it; the rules and the register of host-only paths are in [system-interactions.md](../../design/generation/system-interactions.md).

Rebuilt on 2026-10-16 as a version map (Boss, 1:07 PM EDT: one version per headline, phases inside a version, blockers one phase earlier).
[docs/TODO.md](../../TODO.md) is the master file: it holds each item's full text, and its "Plan: versions" section indexes every version.
This file gives the version's goal, its phases and each phase's build threads with every item's prerequisites in order. A phase holds independent threads: an item's blockers sit in the same thread (earlier in the list) or in an earlier phase. Where the two disagree, TODO.md wins; when an item ships, it leaves TODO.md and its row here is deleted in the same PR (the progress ledger keeps its version). Research notes and judgment calls are in [notes.md](../notes.md); the headlines and the ideas not yet filed are in [release-roadmap.md](../release-roadmap.md).

Version: 8.1

## Goal

Two headlines. Infinite zoom: one camera flies from the whole galaxy to a star system (MAP.146, done: every sub-item merged and Lane 12 checked each clause of its Done text against main, 3:20 AM EDT 2026-10-23 as the lane reported). The new generate scatters: accurate galactic generation and scattering out to the 262 kpc reach, including the halo, the satellites, the nebula stars and a realistic core (GEN.301). The version also holds the Phase 1 tail: the queue steps, reproducible galaxies, the description layer, tech levels, directives and every open bug and flaky test. A third strand (Boss, 2026-10-16, 11:57 PM EDT): the building blocks of the 9.0 composition headline, which go down to 8.1 because they change no stored value: the research lanes and designs (phase 1, GEN.431 to GEN.437 with GEN.409, GEN.425 and GEN.426), the data tables (phase 2, GEN.438, GEN.410, GEN.427, GEN.439), the star composition function (phase 3, GEN.440) and its sweep (phase 4, TEST.211); the master note is docs/design/composition/composition-model.md. The 8.1 stamp waits until all of it is done (REVISION_HOLD in scripts/bump_version.py).

## Where it stands

As of 12:34 PM EDT 2026-10-28: 1160 of 1590 items finished (73.0 percent), 430 open, 36 dropped (TEST.374 dropped as not reproduced on main, Lane 04 10:31 PM EDT as the lane reported; GEN.564 folded into GEN.764, Lane 11 7:32 PM EDT; TEST.366 dropped as no longer reproducing after #3125, Lane 04 7:20 PM EDT as the lane reported; TEST.335 dropped as not reproduced on main, Lane 04 7:14 PM EDT as the lane reported; TEST.360 and TEST.361 dropped as not reproduced on main, Lane 04 6:35 PM EDT as the lane reported; TEST.337 and TEST.339 dropped as not reproduced on main, Bug Hunt 10:41 AM EDT as the lane reported; TEST.326 dropped as a duplicate of TEST.313, TODO 4:07 AM EDT; DB.95 dropped by TODO on lane B's finding, 2:53 AM EDT: nothing reads the view and DB.94 covers free moons; PERF.162 and PERF.166 moved to the later version, Boss 12:27 PM EDT; GEN.695 to GEN.698 dropped, Boss 1:22 AM EDT: class B never has hydrogen or helium). Open by phase: phase 1 83, phase 2 44, phase 3 24, phase 4 13, phase 5 55, phase 6 29, phase 7 17, phase 8 4, phase 9 31, phase 10 2, phase 11 131, phase 12 19 (phases 6 to 11 are the composition and sky colour suite pulled in from 8.4 and 9.0 by Boss at 5:48 PM EDT; phase 12 is the headline). Only this version is being built (Boss, 7:44 PM EDT 2026-10-22); the database chain finished with DB.85 (#2582, revision 0130, no generator epoch, so epoch 51 was still free then; since, 51 to 53 are taken: GEN.307, GEN.315 slice 1 and GEN.628, and 54 is next). Closing order: the audits TEST.185, TEST.184, TEST.159 and TEST.160 (merged, re-run as TEST.283), PERF.146 (merged as #2559) with PERF.164 and PERF.165, then SEC.33 and TEST.261 in their own threads, then GEN.301. Lane queues: docs/plan/lanes.md and reports/8-1-core-queues-2026-10-22.md.

## Phase 1: Foundations and open trees

Everything with no blocker outside its own thread: the queue steps, reproducible galaxies, the description layer, tech levels, the settings page (moved up from 8.2, Boss 1:43 PM EDT), directives, housekeeping, the bugs and the backfill weeding.

### Queue, caches and performance

| ID | Item | Needs | Note |
|---|---|---|---|
| PERF.35 | An interval or chunk ledger for untouched sectors once block-first backfill lands |  | Research: ledger size at full galaxy. |

### Reproducible galaxies

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.179 | Store each sector's generation directive and attempt record with the sector |  | Left over from GEN.96. |
| DB.17 | Repair by regenerating a damaged sector from its seed when parity cannot rebuild it | GEN.179 | Research split of DB.9: the regenerate-from-seed fallback. |

### Tech levels and species

| ID | Item | Needs | Note |
|---|---|---|---|

### Description layer

| ID | Item | Needs | Note |
|---|---|---|---|

### Admin and API housekeeping

| ID | Item | Needs | Note |
|---|---|---|---|


### Generate page and directives

| ID | Item | Needs | Note |
|---|---|---|---|

### Bugs and flaky tests

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.396 | Revisit the Yerkes class III luminosity range: 50 to 1000 solar luminosities sits above many dim red giants |  | Lane 16 finding, 2026-10-16 10:00 PM EDT; any Core lane. |
| DOC.114 | Full refresh of all documents of all types against main: READMEs, design notes, plan files, reports, change notes, generated pages and help text |  | Boss, 2026-11-08. |
| DOC.117 | History sweep: read every commit, item, choice, issue and pull request, alive or dead, and add past choices, rejected paths and trends to the design documents |  | Boss, 2026-11-08. |

### Nebula data foundations

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.202 | Scattered nebulae (planetary nebulae and remnants) join the nebula index, deduplicated by object id |  | Foundations lane 1. |

### Composition research and design

| ID | Item | Needs | Note |
|---|---|---|---|

### Admin control suite

Boss (6:01 PM EDT, 2026-10-21): the admin pages, the Generate suite and the settings are one control suite, built in this order: Settings first, then the shell, job strip and palette, then Generate. Boss answered all 13 decision cards between 6:05 and 6:09 PM EDT (design note docs/design/interface/admin-control-suite.md, section 7); his answer 1 puts all of it in 8.1 phase 1. Owner of every item: the admin redesign thread.

Shape dials (Boss, 6:41 to 6:46 PM EDT, 2026-10-21; goal issue #2355): the generator's shape inputs become five dials built from one lever table (GEN.601), so the Generate suite is not built on the retiring absolute inputs. The table, flags (GEN.602), Scale (GEN.603), Structure (GEN.604), Edge (GEN.605, both forms with a unit selector: L, pc, kpc, Mpc), Halo (GEN.606), the unfilled Shape selector (GEN.608), range sources (GEN.609), the nuclear-amplitude fix (GEN.610), the pattern dial (GEN.611), the dwarf-mass law extension (GEN.612, needs Boss's sources) and the stored pins (DB.81) sit here ahead of the Generate rows; the dials panel ADM.124 follows ADM.110; Census (GEN.607) waits on GEN.545 in the galaxy laws section. The default galaxy is also smaller (Boss, 6:57 PM EDT: still a spiral, no more than half the Milky Way's size; GEN.603 states the number): a new generator epoch, with lower system counts and cost. The Shape dropdown is filled in 9.4 by UX.134 and GEN.389. The lever-table items belong to the Galaxy dials lane (the coordinator, 6:55 PM EDT); Census has no owner until GEN.545 merges (the first release has four dials; Boss, 7:01 PM EDT).

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.612 | Extend the halo, stellar-to-halo and size laws down to dwarf and ultra-faint masses (below 1e8 solar masses), so the shape dials' minimum mass is reachable |  | Shape dials (Boss 7:13 PM EDT 2026-10-21); needs Boss sources. |
| GEN.618 | The stellar-to-halo inversion gives a 6e13 solar-mass halo for 2e11 solar masses of stars, the shape dials' mass ceiling: check the Moster inversion at the top end |  | Density limits report (GEN.613). |

## Phase 2: Infinite zoom

The fly-through Galaxy Map (MAP.146) and the nebula data its tiles carry.

### Fly-through map

| ID | Item | Needs | Note |
|---|---|---|---|
| MAP.75 | The mini map as a second engine view |  | Locked second camera on MAP.64. |
| MAP.140 | Double-click on a selected object goes there and opens its information |  | GitHub issue [#714](https://github.com/dwhagar/planetGen/issues/714). |
| MAP.257 | Infinite zoom is still clunky: the zoom zones and segments other than sectors get in the way (bug) |  |  |
| TEST.135 | Big-galaxy query-budget test for the nebula reads | GEN.202 | Foundations lane 1. |
| MAP.160 | Quantise the Galaxy Map GPU buffers (deferred) |  | Deferred; MAP.147 recommendation step 3. |
| MAP.189 | The Galaxy Map opens flown in to the created sectors |  |  |


### Golden galaxy

| ID | Item | Needs | Note |
|---|---|---|---|
| TEST.182 | Put one block-first backfill into the golden galaxy |  | Split from GEN.42. |
| GEN.42 | A block-first draw for the backfill (umbrella) | TEST.182 | Same function as PERF.18 (backfill_bright_stars_around); one thread. |

### Star-system storage

| ID | Item | Needs | Note |
|---|---|---|---|

### Composition tables

| ID | Item | Needs | Note |
|---|---|---|---|


## Phase 3: New scatters: stars, nebulae and the region query

The multi-star catalogue, the stars every nebula needs and the region query the whole sphere reads through.

### Multi-star and compact systems

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.312 | Naming for trees: path codes (Aa, Ab, Ba) with branch words at wide splits, and planet stems such as Pikkita Ba I |  | Split from GEN.129. |
| GEN.313 | Orbital update of built systems: advance_orbital_phases for nodes and the GEN.109 hooks |  | Split from GEN.129. |
| GEN.129 | Multi-star systems of up to twelve stars | GEN.312, GEN.313 | GitHub issue [#777](https://github.com/dwhagar/planetGen/issues/777). Build after the GEN.128 design. |
| GEN.593 | Pulsar planets: the disc range stops short of PSR B1257+12's planets, and two of the three formation paths (a captured giant, an ablated companion) leave a pulsar with no planets |  |  |
| GEN.263 | Promote every bound compact pair to the scatter, whatever its mass |  | Multi-star systems at scatter time, Boss 2026-10-15. Step 4. Core. |
| GEN.315 | A fill builds a system from its stored members and nodes; the system pass keeps only planets, moons, belts and disks |  | Split from GEN.264. |
| ADM.128 | The admin one-off system page and the API schema offer the star count and the cap (stars and max_stars) |  |  |
| GEN.316 | Stages D and G draw a member tree for every object the fill creates, and the two-star classes are retired | GEN.315, GEN.332, GEN.640 | Split from GEN.264. |
| GEN.264 | The fill builds a system from its stored members; the system pass keeps only planets, moons and belts | GEN.315, GEN.316 | Multi-star systems at scatter time, Boss 2026-10-15. Step 5. Core. |
| GEN.669 | Residuals of the generator laws after GEN.450 and GEN.270: the star-formation profile shares and the Algol rate against their observed windows |  | Lane 03, 10:20 PM EDT 2026-10-23; no epoch until a law changes. |
| GEN.708 | White dwarf merger products draw their 0.8 to 1.1 solar mass bump: the star model gives the white dwarf its mass before the member tree, so the tree only flags 10 percent as merger products |  |  |
| GEN.707 | Register the white dwarf binary stand-ins in the gap plan registry: kind, evidence label, knobs, validity range and falsifier test for each |  |  |
| GEN.331 | Substellar companions: brown-dwarf close (the desert) and wide companions, brown-dwarf pairs and planetary-mass companions |  | Split from GEN.275. |
| GEN.640 | GEN.316 part (c): delete BinaryStarProxy, WideBinaryPair and the writers of the binary_* columns, once circumbinary and S-type planets come from the tree | GEN.332 | Split from GEN.631. |

### Nebula and young stars

| ID | Item | Needs | Note |
|---|---|---|---|

### Region query

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.376 | Region test uses the haversine form for angles under 1e-3 rad in `galaxy/region.py` |  | GEN.372 audit. |

### Superbubble density design

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.391 | Superbubbles shape the stars: the design of the bubble field as a density modulation, with its bounds and touch points checked |  | Boss 9:27 PM EDT: step 1 of the superbubble density chain; Lane 16 proposed. |

### Star composition

| ID | Item | Needs | Note |
|---|---|---|---|

## Phase 4: New scatters: components, clusters and audits

Satellites, clusters and wanderers as components, the globular cluster chain and the audits that check what the scatters make.

### Components and wanderers

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.534 | A satellite's young stars reach the system-type tables: the young-star system types name `satellite_young` |  | Residual of GEN.528: the system-type tables do not name satellite_young. Lane 16 proposed. |

### Globular clusters

| ID | Item | Needs | Note |
|---|---|---|---|

### Whole-sphere audits

| ID | Item | Needs | Note |
|---|---|---|---|
| TEST.162 | Multiplicity audit: companion states, row bookkeeping, stability, determinism, no planets in a scatter, fill reuse, motion and the census anchors | GEN.315 | Multi-star systems at scatter time, Boss 2026-10-15. Step 9. Quality. |
| TEST.164 | Catalogue type audit: type counts, region gates, the N tail, interaction consistency and group decay |  | Multi-star catalogue, Boss 2026-10-15 6:08 PM EDT. Step 20. Quality. |

### Composition proofs

| ID | Item | Needs | Note |
|---|---|---|---|

## Phase 5: New scatters: core, halo, interface update and docs

The realistic galactic core and the halo tier, the interface update for the spherical grid, the headline item and the docs that follow.

### Galactic core and halo

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.377 | Scatter limits by place for the neutron star and black hole scatter below the cut: the core and halo tiers apply to it, not one global mass cut |  | Lane 16 finding after GEN.333. |

### Interface update

| ID | Item | Needs | Note |
|---|---|---|---|
| UX.115 | Interface update: every page and control works with the spherical grid, 96-bit IDs, the new phenomena and the region queries (stage after the sphere and generation stages) |  | Interface; queued after sphere stages (Boss, 12:52 AM EDT) |
| TEST.168 | Control sweep: a browser test drives every control on every page against a spherical galaxy with 96-bit IDs | UX.115 | Quality; queued after UX.115 |

### Habitability system

Boss, 5:38 PM EDT 2026-10-23: the habitability system is finished before 8.1 is ready, five lanes now (this overrides the 8.1-only pause for these items). The model and score are built (GEN.83 to GEN.89, GEN.148, GEN.177, GEN.178, GEN.207, GEN.208, GEN.213; GEN.146 Kopparapu zones). Lane A symbols UX.101; lane B lists UX.100; lane C map MAP.143, MAP.219, MAP.220; lane D model GEN.639; lane E help text, browser tests and the radiation link question (GEN.445 stays in 9.0 until Boss decides).

| ID | Item | Needs | Note |
|---|---|---|---|

### Radiation chain for habitability (GEN.445)

Boss, 5:42 PM EDT 2026-10-23: build the entire GEN.445 chain in 8.1; testing mode, not production, so new generator epochs, database versions and API versions are fine. These 20 items moved here from 8.4 and 9.0 in dependency order. The spine (lane I, to be started): GEN.565, GEN.557, GEN.428, GEN.429, GEN.452 (part 2, PR #2613, held until now for the 8.4 epoch; it now rides the spine's first epoch), GEN.411. Side items that feed the spine: GEN.553 (lane A, after UX.101), DB.73 (lane B, after UX.100), GEN.412 (lane D, after GEN.639). Lane F, radiation constants and ozone: GEN.453, GEN.413. Lane G, bands: GEN.417, GEN.414, GEN.443. Lane H, surface dose: GEN.459, GEN.423, GEN.461, GEN.441, GEN.444. Lane E: GEN.445 with the help text and tests.

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.553 | One star-like body draw: origin, birth, state and [Fe/H], with the initial-final relation, the remnant mass, radius and age rules in one place |  |  |

### Docs

| ID | Item | Needs | Note |
|---|---|---|---|
| DOC.50 | Docs: the schema, the multi-star note and the catalogue say where the members live | GEN.264, TEST.164 | Multi-star systems at scatter time, Boss 2026-10-15. Step 10. Quality. |
| DOC.18 | Last pass: re-run the documentation sweep when the other DOC items are done and Phase 1 is complete | DOC.50 |  |

### Globular clusters

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.161 | Bright-first fill for cluster sectors |  | Globular-cluster chain. |
| GEN.326 | Blue stragglers in clusters: N_BSS scales as the core mass to the 0.4 | GEN.161 | Split from GEN.162. |
| GEN.163 | Type-B pulsar planets in globular clusters (GEN.130 follow-on) |  | Globular-cluster chain. |
| GEN.330 | Cluster-hosted compact binaries: the cluster rates replace the field fractions | GEN.163 | Split from GEN.274. |
| GEN.274 | Cluster-hosted compact binaries and runaway bookkeeping: `runaway_origin` and the compact companion left by a supernova | GEN.330 | Multi-star catalogue, Boss 2026-10-15 6:08 PM EDT. Step 18. Core. |
| GEN.297 | Calibrate the cluster generator against the Harris file: its distributions guide the laws, and no real cluster is placed in any galaxy |  | The file arrived (Boss, 3:04 PM EDT); Lane 16, cluster line. |

### Galaxy types groundwork

| ID | Item | Needs | Note |
|---|---|---|---|

### Superbubble density

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.392 | A bubble field handle on the galaxy shape: seed-carried bubbles with a box cut, a certified maximum factor and a bubble-free density read | GEN.391 | Step 2 of the superbubble density chain; Lane 16 proposed. |
| GEN.393 | The density terms apply the bubble factors at one call site per form, with a golden test that no bubble means identical density | GEN.392 | Step 3 of the superbubble density chain; waits for Lane 16's profile work so the files are not edited twice. |
| GEN.394 | The scatter bounds and the phenomena pass respect the bubble factor: a certified bound in band_majorants and per-position thinning | GEN.393 | Step 4 of the superbubble density chain; Lane 16 proposed. |
| GEN.395 | Sector build follows the bubbles: the fill count from the cell mean, star positions weighted by the factor, shown in the profile and the region query | GEN.393 | Step 5 of the superbubble density chain; Lane 16 proposed. |
| TEST.206 | Superbubble density tests: rim excess, interior depletion, old stars unchanged, scatter against fill and determinism | GEN.394, GEN.395 | Step 6 of the superbubble density chain. |

### Galaxy laws build

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.405 | Metallicity and rates by position from the galaxy's own model: the mass-metallicity relation and the local rates replace the fixed gradient and the quoted-at-the-Sun values |  | GEN.368 build, Boss approved the table 10:11 PM EDT; Lane 05 proposed for GEN.400 to GEN.403, Lane 16 or Lane 03 for GEN.404 and GEN.405 (profile.py, activity.py), any lane for GEN.406. Lane 03 proposed (coordinator 10:16 PM EDT). |
| GEN.531 | Boss's research requests from the galaxy laws research (R1 to R15): the observed stellar halo, the dwarf range, the thick disk fits and the cluster system |  | Research requests R1 to R15 of the GEN.406 note; does not gate GEN.301. |

## Phase 6: Bulk composition and the albedo records

The composition fractions that drive density, mass and gravity, stored and described, and the recording of the albedo and greenhouse values. The research, the designs and the data tables they read (the gas, materials, element and stellar tables) are in 8.1 phases 1 and 2 (Boss, 2026-10-16, 11:58 PM EDT: the building blocks of the composition headline go down to 8.1).

Moved into 8.1 from 8.4 phase 1 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Bulk composition

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.582 | Origin and present-state split: fields marked origin or state in the Field table, the draw record held until validation finishes, and the zone and class re-run from the seed | none |  |
| GEN.554 | Remnant counts follow from the mass function and the star formation history, with a kick step, and Boss's research densities become test targets | GEN.553 |  |

### Albedo and greenhouse records

| ID | Item | Needs | Note |
|---|---|---|---|

### Atmosphere tables

| ID | Item | Needs | Note |
|---|---|---|---|

## Phase 7: Surfaces, small bodies and one mixture

The ground's composition and the small bodies' composition from the bulk model, and the atmosphere's molar density derived from its partial pressures with the values that follow from it.

Moved into 8.1 from 8.4 phase 2 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Surface and small bodies

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.455 | Airless bodies and comets draw an exosphere or coma from their surface composition, temperature and the star's wind: the sodium and potassium tails and the production rates |  | Atmosphere research lane new work 6 (parts 04 section 5 and 05); generator epoch bump. Lane 03 proposed. |

### Mixture and stored values

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.594 | Each AD dataset (AD1 to AD8) ships its best possible fallback, used only when a run is told explicitly to disregard missing files |  |  |

### The Quantity call-site sweep

| ID | Item | Needs | Note |
|---|---|---|---|

## Phase 8: Ozone, haze, dust and cloud, and the stored shares

The ozone figures and the scatterers that the colour needs, each its own thread, and the columns for the surface and small-body shares.

Moved into 8.1 from 8.4 phase 3 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Ozone

| ID | Item | Needs | Note |
|---|---|---|---|

### Haze, dust and cloud

| ID | Item | Needs | Note |
|---|---|---|---|

### Stored surface composition

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.471 | Clathrate hydrates and eutectic brines for icy crusts and ocean moons: the dissociation pressures and the liquid range below 273 K |  | Body composition research lane part F item F4 (later); generator epoch bump. Lane 03 proposed. |

## Phase 9: Stored scatterers, the text and the proofs

The columns for ozone and the aerosols, the atmosphere text written from the mixture, the consistency sweeps and the docs.

Moved into 8.1 from 8.4 phase 4 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Consistency

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.688 | Generation requests name conditions, not class letters: slots and the admin class change take conditions, +habitable_world steers on the PHI-6, the directive counts is_habitable | GEN.684 | Class design step C13. |
| GEN.684 | Albedo and greenhouse come from the composition; delete the two class ranges |  | Class design step C9. |
| TEST.314 | Only classify writes the class column, and the class is recomputed when an input is edited |  | Class design step C5. |
| UX.150 | Pages, lists, search, filters, the API and the map markers show and filter by the derived class and the PHI-6 colour; the class wording and the descriptions follow the rule table |  |  |
| DOC.76 | Docs for the condition-based classes: the rule table, the planet class pages and the help |  |  |
| UX.138 | Pages, symbols and descriptions for the new rows: moons of wanderers, free brown dwarfs as stars, unbound comets | GEN.558 |  |

## Phase 10: The colour model

The physics of the colour: the blackbody colour of the star, the Rayleigh optical depth of the mixture, the colour of a solid world's air and of a giant's cloud top, all as the absolute colour (not adapted to the star).

Moved into 8.1 from 9.0 phase 1 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Atmosphere colour

| ID | Item | Needs | Note |
|---|---|---|---|

### Prerequisites of phase 11 items (moved by the TODO sweep, 2026-11-12, so each sits before what needs it)

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1559 | Rewire burn-down: every physics module, function, registry row, data file, dataset and column that the wiring guard lists as unread and not by design gets wired, retired or marked by design, class-moving ones first | none | Boss, 2026-11-11, wiring audit. |

## Phase 11: Composition and colour in the product

The colour shown in the descriptions, on the maps in place of the planet colour, the composition and radiation text of stars, surfaces and small bodies, and the documents of the colour.

Moved into 8.1 from 9.0 phase 3 by Boss, 5:48 PM EDT 2026-10-23: build the entire composition and sky colour suite now, testing mode (new generator epochs, database versions and API versions are fine). Lanes J to M take it (J bulk composition, K surfaces and small bodies, L the atmosphere mixture, haze and proofs, M atmosphere and sky colour).

### Descriptions and maps

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.446 | The descriptions state the composition of stars, surfaces and small bodies, and the radiation at the surface | GEN.444 | Boss 11:58 PM EDT; stars, surfaces, small bodies and radiation in the text. |

### Stand-in replacements

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.473 | Replace the asteroid taxon shares and the zone kernel, measured in the Solar System belt, by a derived or general distribution |  | Boss 1:43 AM EDT, Stand-in only: replace the measured Solar System taxon shares by a derived or general distribution. |
| GEN.474 | Replace the Earth rock-type library, measured on Earth, by ground types derived from the bulk composition and the melting of the mantle |  | Boss 1:43 AM EDT, Stand-in only: replace the Earth rock-type library by derived ground types. |
| GEN.1227 | Store the coma class and the dominant volatiles of an interstellar comet, so the map can colour its coma | GEN.1021 |  |
| GEN.475 | Meteorite groups become outputs and not inputs: regions of composition space reachable from the drawn bulk, with the measured groups kept as calibration | GEN.473, GEN.474 | Boss 1:43 AM EDT, Stand-in only: R3, meteorite groups as outputs of the drawn chemistry. |
| GEN.1373 | Ice giant materials: rock-heavy mixed interiors, diamond precipitation, MgO and SiO2 and water miscibility, ammonia in the superionic phase |  | |
| GEN.1500 | Mutual inclination of the orbits of the stars in a binary or triple | none | Split from GEN.1492 at Lane 06's request, 2026-11-09. |
| GEN.1552 | Bodies appear only once the star's own disk is gone: the fixed 10 Myr planet cut becomes the star's own dispersal time, with belts as the debris that follows | GEN.1551, GEN.1546 | Boss, 2026-11-11, young-stars research. |
| GEN.1554 | K and M dwarf zone edges against the greenhouse spectrum: K5V worlds are cold in the inner third of the zone | none | Boss, 2026-11-11, Class M fixes. |
| GEN.1574 | Mantle water partition as a seafloor-pressure feedback instead of the log-uniform 1 to 8 ocean mantle buffer (MANTLE_CAP_OCEANS), so the mantle takes up less when the seafloor pressure is high | GEN.1566 | Boss, 2026-11-11, water-law research. |
| UX.305 | (bug) Search facet tooltips for planet classes are empty: db/query.py (about lines 7177 and 7317) reads PLANET_CLASSES[letter]["description"], removed in GEN.1212 | none | Lane 13, 2026-11-12. |
| GEN.1622 | (bug) The climate model gives Venus 586 K (real 735 K) and Titan 114 K (real 94 K): no cloud greenhouse and no haze cooling in thick airs | none | Lane 02, 2026-11-12, deferred. |
| OPS.247 | Job engine stage 6: full-galaxy trial on the lane machine under the new engine, with its report (PERF.254's 16 GB check answered from Boss's next full-run log, nothing asked of him); absorbs the trial half of OPS.143 | none | Lane 07, 2026-11-14 |
| GEN.1382 | Ore processes build, weathering and pegmatite deposits (bauxite and laterite, REE and Li pegmatites) | GEN.1371 | |
| GEN.1383 | Ore processes build, carbonatite, kimberlite and unconformity uranium deposits | GEN.1382 | |
| TEST.686 | Real-material closing gate: a composition census over a generated sample (each new element and mineral appears where physics says and nowhere it should not) and a check that every stand-in the set added has its GEN.725 row | GEN.1383, GEN.1370, GEN.1369 | |
| GEN.1384 | Reduced-body recipes read the sulfide, nitride and carbide rows: the metal ground and the reduced taxa name pyrite, pyrrhotite, pentlandite, chalcopyrite, oldhamite, niningerite, alabandite, daubreelite, osbornite and sinoite instead of troilite and kamacite stand-ins |  |  |
| GEN.1391 | Minor core elements: Cr, Mn, P and Cu partition between the core and the mantle, read from the star element set (GEN.1360) and the core split (GEN.1364) | GEN.1364 | Lane 07 follow-on to GEN.1364. |
| GEN.1392 | Reduced cores and the dynamo energy scale: let rock FeO reach below IW-3.3 so Mercury-like Si-rich cores occur, and re-tune the compositional dynamo energy that stopped most small-body dynamos | GEN.1364 | Lane 07 follow-on to GEN.1364. |
| GEN.1395 | Tune a gas giant's carbon-to-oxygen ratio to observed Sun-like giants and to what physics expects |  | Boss, 9:43 PM EST on 2026-11-07. |

### Weight research (atmosphere)

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.483 | Source the cosmic-shoreline constants and the pressure caps by retention regime (AR4) |  | Atmosphere lane research need R4 (rows d6); replaces the seeded bracket of the DESIGN rows. |

### Tuned draws and selection models

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.510 | Tuned draw builder B2: delivery and water worlds |  | Tunable gaps report: Tuned draw builder B2: delivery and water worlds. |
| GEN.515 | Tuned draw builder B7: ground and petrology |  | Tunable gaps report: Tuned draw builder B7: ground and petrology. |
| GEN.519 | Tuned draw builder B11: aerosol amplitude |  | Tunable gaps report: Tuned draw builder B11: aerosol amplitude. |
| GEN.522 | Tuned draw builder B14: moons and Kuiper belt objects |  | Tunable gaps report: Tuned draw builder B14: moons and Kuiper belt objects. |
| GEN.523 | Tuned draw builder B15: host-star activity |  | Tunable gaps report: Tuned draw builder B15: host-star activity. |

### Physics rectification (Boss, 5:30 PM EDT 2026-10-24): belts, fields, irregular moons, overlap-free systems and the oddity table

Boss accepted the physics fix plan (reports/physics-fix-plan-2026-10-24.md) and put the physics fixes into this release: "I don't want to go forward without correcting the physics." These items moved here from 8.4. They are prerequisites of the headline GEN.301.

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1006 | Stars and bodies in one system never overlap by design: every member knows the others when any is rebuilt, then fit and adjust afterwards |  |  |
| GEN.1017 | Overlap-free stars P0: give the star tree the primary's [Fe/H] (and the build's age and mass) so the tree and the build evolve each companion the same way (replaces the dropped GEN.1007) |  |  |
| GEN.1015 | Overlap-free stars P9: delete the GEN.1004 quick fix (built_tree_clears, the clearance branch of _companions_fit, _built_stars_clear), no shim | GEN.1014 |  |
| GEN.1014 | Overlap-free stars P8: a clearance ledger and planet, moon and belt sampling from it |  |  |
| GEN.1105 | Field members (individual bodies by the belt cut rule) with `<field ID>.<rank hex>` designations, status flags, and the sector and field pages | GEN.1103, GEN.1070 |  |
| GEN.1103 | AsteroidField columns, radius derived from age, the field density leaving 0, registry text changed |  |  |
| GEN.1086 | System map and pages for irregular moons (eccentric, inclined, retrograde orbits on the moon-orbit view, a body page per irregular) and the clearance ledger taking the irregular zone as occupied space |  |  |
| TEST.660 | The moon class ranges are re-baselined with the real body counts after the last 8.1 train |  |  |
| TEST.492 | Census re-baseline for every oddity share and the prevalence suite rows (one pass after train 9) | GEN.1047 |  |

### Physics rectification: test health, constant audits and the star mass function

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.922 | The star mass function is built right: initial mass function and present-day populations match the observed curve segment by segment, for every mass range and every star-like object type (parent, replaces the one-number GEN.914 tweak) |  |  |

### Physics rectification: life classes, chemistries and their pages

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.878 | Chemistry-specific energy: the pigment's absorption band times the star's spectrum is the multiplier on LIGHT_SHARE, instead of one bolometric curve for every metabolism |  | Life chemistry review; moved to 8.1 by Boss, 8:00 PM EDT 2026-10-28. |

### Physics rectification: infrared opacity, tides and the class re-sweep

| ID | Item | Needs | Note |
|---|---|---|---|

### Physics rectification: names, designations and Object IDs

| ID | Item | Needs | Note |
|---|---|---|---|
| API.38 | API and search for local names: name is the local name, a new sector field carries the place, a typed name returns every match with its sector, an ID typed in full still opens its object |  |  |

### Physics rectification: strength, rings, trojans and small-body follow-ups

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1179 | Optional: Hoek-Brown geological strength index as a body parameter for rock |  |  |
| GEN.1175 | Porosity weakening of body strength from a sourced law instead of the placeholder exponential |  |  |
| GEN.1167 | The stellar-to-halo relation [R3181] has 0.3 to 0.4 dex more stars than [R0319] in halos of 1e10.75 to 1e11.5 and 0.06 to 0.26 dex fewer in halos of 1e12.5 to 1e14.5: compare the published fits and pick the best-supported relation |  |  |
| GEN.1204 | Dark members of an orbit tree (brown dwarf, neutron star, black hole in dark_members) store density, binding energy and the shape values the stars, rogues and comets store |  |  |
| GEN.1159 | Store ice fraction, bulk density, roundness ratio, yield strength and binding energy on planets, moons, asteroids and belt or field members (columns, migration, API version) |  |  |
| GEN.1129 | Fingerprint split: a sector's digest (GEN.58) becomes "made here" and "arrived here" so rogues landing from other sectors do not change the sector's own digest |  |  |

### Physics rectification: greenhouse refits, region runs and tests red on main

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1202 | The generator's disc gas surface density at 8 kpc is 4.3 solar masses per pc2 against 13 measured, which holds the disc cluster maximum mass too low |  |  |
| GEN.1128 | Region run command: a sphere of a given radius from a start point becomes whole sectors, cut into units of a block of sectors by the galaxy's own (shell, band) arcs, nearest bands first, with `--grow-shells K`, all writing the chart ledger |  |  |

### Physics rectification: the class-by-domain matrix and stored liquids and air

| ID | Item | Needs | Note |
|---|---|---|---|

### Physics rectification: citations and the gate's test health

| ID | Item | Needs | Note |
|---|---|---|---|

### Physics rectification: best-fit classes, orbit spacing and rogue wiring

| ID | Item | Needs | Note |
|---|---|---|---|

### Physics rectification: winds and ring darkening

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1110 | Average wind speeds by day and by night in each of the seven latitude bands: the day-to-night thermal wind from the pressure difference, zonal jets and trade winds from the equator-to-pole temperature difference and the Rossby number, faded out below about 1 kPa |  |  |

### Physics rectification: stars, spectra and climate follow-ups

| ID | Item | Needs | Note |
|---|---|---|---|

### Physics rectification: older physics follow-ups, units and the storage rows

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.820 | Residuals of the bulk iron branch table (GEN.512): the coreless branch, a slope other than 1, the 0.05 dex scatter stand-in and a larger tuning sample |  |  |
| GEN.805 | The surface dose and the habitability radiation component read the stored flare irradiation index and magnetopause (G2, step 2) | GEN.804 | Unused stored values audit (report of 10:33 PM EDT 2026-10-24), Boss 10:16 PM EDT: file each; chain GEN.800, Boss 10:35 PM EDT. |
| GEN.91 | Classes like S and V in the hot and cold zones |  |  |

### Temperature coverage, nebula composition and belt rules (rows filed in the 8.2 file by mistake, moved here)

| ID | Item | Needs | Note |
|---|---|---|---|
| TEST.582 | Temperature coverage sweep: set the Blue cut and the Green and Yellow edges on a sweep that includes cold-mean worlds with warm regions and hot-mean worlds with cool regions, then re-baseline the TEST.430 prevalence census |  |  |

## Phase 12: The headline closes

The last audits and the headline: they test the component pass, the core and the halo, so they come after phases 4 and 5.

Release gate (standing, Boss, 2026-10-21, 5:10 PM EDT): this version is not stamped until SEC.33 (the full security code audit) and TEST.261 (the full bug hunt audit) each have a dated report for it and no finding they mark blocking is open. Both are standing items: they stay open and are re-run for every major or minor version change (required whenever the major or minor version changes (8.1, 8.2 and on to 9.0 and 10.0), never for build numbers).

### The headline closes

| ID | Item | Needs | Note |
|---|---|---|---|
| TEST.261 | Release gate: a full bug hunt audit of the whole code base and its behaviour, done before every major or minor version change (8.1 first) |  | Standing release gate, Boss 2026-10-21 5:10 PM EDT; also gates every later major or minor version change, not build numbers (Boss, 8:01 PM EDT 2026-10-22). |
| TEST.380 | First live test pass of species, civilizations, polities and territories on a generated galaxy, before the 8.1 stamp |  |  |
| SEC.33 | Release gate: a full security code audit of the whole code base, done before every major or minor version change (8.1 first) |  | Standing release gate, Boss 2026-10-21 5:10 PM EDT; also gates every later major or minor version change, not build numbers (Boss, 8:01 PM EDT 2026-10-22). |
| GEN.301 | Headline of 8.1: the new generate scatters, accurate galactic generation and scattering including the halo | SEC.33, TEST.261 |  |
| GEN.1639 | (bug) The shape-setting temperature has no latent heat or convective loss, so with canonical 26Al every rocky body over about 100 km and every ice-rock body over 200 km comes out round (Proteus, Hyperion, Phoebe and Pallas analogues would be round) | GEN.1201 | Lane 04, 2026-11-12, deferred. |
| GEN.1642 | Real-gas fugacity coefficients in gas_equilibrium.solve (Peng-Robinson for the species with critical constants, stand-ins for the rest), replacing the GEN.1613 fO2 clamp | GEN.1613 | Lane 02, 2026-11-12, deferred. |
| GEN.1654 | One air closure shared by surface_air.solve, biogenic_oxygen.store_air and the stored greenhouse factor | none | Lane 02, 2026-11-12. |
| GEN.1655 | rebalance_co2 folded into surface_air's fixed-point loop instead of storing an unfinished iteration | GEN.1654 | Lane 02, 2026-11-12. |
| GEN.1664 | StarSystem.hosts (host, orbiters) becomes the one list, replacing planets, secondary_planets and member_planets (135 sites) and the 52 binary_type tests; store and load loop once | GEN.1656 | Lane 14, 2026-11-12. |
| GEN.1706 | Calibrate the Class M tier dial values by census once the phase 1 bugs are fixed | GEN.1694-1698 | Class M and Blue thread, 2026-11-14. |
| GEN.1727 | Check the lichen 256 K photosynthesis floor in the GEN.1724 report against its source paper before it is used as a refuge limit | none | research thread, 2026-11-14
| GEN.1746 | Air history events (flood basalts, impacts, snowballs) on a body-keyed random stream, mass extinctions, a life ages table, API and page | GEN.1745, GEN.1740, GEN.2142, GEN.2151 | Lane 03, 2026-11-15 |
| GEN.1781 | Doubling methane cools hydrogen-rich airs | none | Lane 02, 2026-11-17 |
| GEN.1803 | Heavy trace gases warm by their real band strengths | GEN.1621 | Lane 02, 2026-11-19 |
| TEST.822 | Job-engine tests red on main pass again | none | TODO, 2026-11-22 |
| PERF.282 | Stage 9 workers share the stellar-evolution tables | OPS.247, OPS.279 | Lane 13, 2026-11-19 |
| GEN.1836 | A wet world's albedo centres on the Earth's 0.30 | none | TODO, 2026-11-23 |
| OPS.296 | Find what removes a running job's row | none | TODO, 2026-11-23 |
| PERF.287 | The galaxy fingerprint keeps its output out of memory | none | TODO, 2026-11-23 |
| OPS.276 | Sky jobs no longer stop on an out-of-range list | none | Lane 16, 2026-11-18 |
| GEN.1844 | Cluster millisecond pulsars follow the encounter rate | none | TODO, 2026-11-29 |
| GEN.1845 | The median starting envelope of a heavy rocky core is 0.025 | none | TODO, 2026-11-29 |
| GEN.1860 | The radius valley's loss law and its period slope | none | TODO, 2026-11-29 |
| GEN.1861 | The inner core mass cap is 20 Earth masses, not 12 | none | TODO, 2026-11-29 |
| GEN.1862 | Bare cores follow a sourced Earth-like mass-radius law | none | TODO, 2026-11-29 |
| GEN.1869 | GEN.448's companion_classes and wide_binary are called only by tests | none | TODO, 2026-11-29 |
| GEN.1870 | Generated planet masses against the radial-velocity mass function | none | TODO, 2026-11-29 |
| GEN.1871 | Too few small planets at 256 to 500 days around FGK stars | none | TODO, 2026-11-29 |
| GEN.1876 | M dwarf activity lifetimes against the observed ones | none | TODO, 2026-11-29 |
| GEN.1884 | Too many debris disks around Sun-like stars | none | TODO, 2026-11-29 |
| GEN.1888 | Generated galaxies make far fewer civilizations than the design doc said | none | TODO, 2026-11-29 |
| GEN.1892 | The debris detection cut rises toward cool stars | none | TODO, 2026-11-29 |
| GEN.1893 | Remnant phenomenon rows build their stored scatter trees | none | TODO, 2026-11-29 |
| GEN.1894 | The greenhouse table is monotone in every infrared gas | none | TODO, 2026-11-29 |
| GEN.1896 | The double white dwarf merger share sits inside its source range | none | TODO, 2026-11-29 |
| GEN.1899 | The intermediate ground type has an albedo row | none | TODO, 2026-11-29 |
| GEN.1900 | The felsic ground is the haplogranite minimum the body's own alkalis fill | none | TODO, 2026-11-29 |
| GEN.1901 | The oxidized ground follows the crust's iron and the air's oxygen | none | TODO, 2026-11-29 |
| GEN.1902 | The seeded galaxy shape draw keeps to its derived limits | none | TODO, 2026-11-29 |
| GEN.1903 | An icy body's rock fraction comes from formation physics | none | TODO, 2026-11-29 |
| GEN.1904 | A comet's volatile mix comes from its formation temperature | none | TODO, 2026-11-29 |
| GEN.1905 | A stripped icy body's rock fraction comes from collisional stripping | none | TODO, 2026-11-29 |
| GEN.1906 | The CIVILIZATION_CHANCE docstring gives the measured rate | none | TODO, 2026-11-29 |
| GEN.1907 | (bug) A hydrogen giant cycles and is stored unsettled | none | TODO, 2026-11-29 |
| GEN.1908 | (bug) Two steam-start airs still depend on where they start | none | TODO, 2026-11-29 |
| GEN.1910 | Deep steam airs become class X water worlds with a supercritical envelope | none | TODO, 2026-11-29 |
| GEN.1911 | One disk temperature law for every reader | none | TODO, 2026-11-29 |
| GEN.1912 | The comet and icy-body builders pass the formation temperature | none | TODO, 2026-11-29 |
| GEN.1913 | A physical source for the top-up field mass replaces the TF1 stand-in origin | none | TODO, 2026-11-29 |
| GEN.1914 | (bug) A steam world over an ocean lost its whole air and its water | none | TODO, 2026-11-29 |
| GEN.1915 | Generated comets and icy bodies draw their noble gases from their formation zone | none | TODO, 2026-11-29 |
| TEST.866 | (bug) Two launcher tests fail together in a combined run | none | TODO, 2026-11-29 |
| PERF.294 | (bug) The nebula box read scans its tables for the largest radius | none | TODO, 2026-11-29 |
| PERF.295 | (bug) The scattered nebula read walks the scatter table on a sparse tile | none | TODO, 2026-11-29 |
| PERF.296 | (bug) Counting all systems reads every system and star row | none | TODO, 2026-11-29 |
| PERF.297 | (bug) The Systems table by name reads past its budget | none | TODO, 2026-11-29 |
| GEN.1918 | Systems record the planetesimals their giants and encounters eject | none | TODO, 2026-11-30 |
| GEN.1920 | (bug) A 1,590 K carbon world keeps 25 kPa of oxygen | none | TODO, 2026-11-30 |
| GEN.1921 | (bug) A body with several steady states takes the one its arbitrary start lands on | none | TODO, 2026-11-30 |
| GEN.1924 | (bug) A pushed belt kept its old mass and stored members with none | none | TODO, 2026-12-01 |
| GEN.1925 | Planetesimals a giant throws out are held to the giants' own cores, not a per-zone core | none | TODO, 2026-12-01 |
| GEN.1928 | (bug) The spin tide torque uses 3 where its source and the code's own Q give 3/2 | none | TODO, 2026-12-01 |
| GEN.1929 | (bug) The uncharted-system job builds a scattered star with another config than the sector fill | none | TODO, 2026-12-01 |
| PERF.299 | (bug) Sky pages of a new sector time out | none | TODO, 2026-12-01 |
| DOC.121 | Comments and docstrings across the code, then one dead-code pass | none | TODO, 2026-12-01 |
| TEST.867 | (bug) test_radiation_sweep: doubling the infrared gases cools a class N ground | none | TODO, 2026-11-30 |
| TEST.868 | (bug) test_oddities_wiring red on main since Train 65 | none | TODO, 2026-11-30 |
| TEST.831 | (bug) test_moon_composition runs over its limit | none | TODO, 2026-11-29 backfill |
| TEST.832 | (bug) test_region_order_independence runs over its limit on main | none | TODO, 2026-11-29 backfill |
| PERF.289 | Generation slowed down: tests over their limits | none | TODO, 2026-11-29 backfill |
| OPS.299 | (bug) After a reload the site health check reads HTTP 000 for about 60 s | none | TODO, 2026-11-29 backfill |
| OPS.300 | (bug) The empty-galaxy warm-up takes about 64 s for each part | none | TODO, 2026-11-29 backfill |
| OPS.302 | (bug) The backfill shows no ETA | none | TODO, 2026-11-29 backfill |
| OPS.303 | (bug) The gate line shows 0 claims and memory has no owner in the log | none | TODO, 2026-11-29 backfill |
| OPS.304 | (bug) refresh-block-lights needs run-blocks, which a New galaxy plan does not meet | none | TODO, 2026-11-29 backfill |
| OPS.305 | (bug) Stage 5 counts double (106 of 106) and stages 6 to 8 show no counts | none | TODO, 2026-11-29 backfill |
| OPS.306 | (bug) The Workers active tile reads 0 | none | TODO, 2026-11-29 backfill |
| OPS.307 | (bug) A run's cancel route is not recorded | none | TODO, 2026-11-29 backfill |
| OPS.308 | (bug) A supervisor restart does not carry a held run's live rows on | none | TODO, 2026-11-29 backfill |
| OPS.309 | (bug) The run page shows made-so-far counts by stage | none | TODO, 2026-11-29 backfill |
| OPS.310 | (bug) The update's Recording the version key step went from 14 s to 13 min | none | TODO, 2026-11-29 backfill |
| OPS.311 | (bug) test_longest_silence is red on main | none | TODO, 2026-11-29 backfill |
| OPS.313 | (bug) Run 60's page says the job process ended and nothing said how | none | TODO, 2026-11-29 backfill |
| OPS.314 | (bug) A dead run shows Running with no worker | none | TODO, 2026-11-29 backfill |
| OPS.315 | (bug) 372 jobs wait with 0 ready on dead parents and held runs | none | TODO, 2026-11-29 backfill |
| OPS.317 | (bug) The engine's _hold_while_paused ignores a halt | none | TODO, 2026-11-29 backfill |
| OPS.318 | (bug) Link.send reads EMSGSIZE on a big payload as SupervisorGone | none | TODO, 2026-11-29 backfill |
| OPS.319 | (bug) The supervisor judges a stale claim by PID only | none | TODO, 2026-11-29 backfill |
| OPS.320 | (bug) secrets_mask shows a short secret almost whole | none | TODO, 2026-11-29 backfill |
| OPS.322 | Unused imports in the queue code | none | TODO, 2026-11-29 backfill |
| TEST.840 | (bug) The queue page's phone accessibility check fails under load | none | TODO, 2026-11-29 |
| TEST.859 | (bug) The calibration fence classifies every Solar System row | none | TODO, 2026-11-29 |
| GEN.2051 | (bug) The further moons of large trans-Neptunian bodies sit outside every measured system | none | TODO, 2026-12-15 |
| GEN.2052 | (bug) A rogue planet's kind label is always Terrestrial | none | TODO, 2026-12-15 |
| GEN.2058 | The nahcolite and trona line in a drying brine is the sourced line, not a stand-in | none | TODO, 2026-12-15 |
| GEN.2063 | (bug) A giant's planet-size captured moon crashes the build for parents over about 500 Earth masses | none | TODO, 2026-12-15 |
| GEN.2065 | (bug) A moon the size rule dropped comes back bare when the moon history fails to integrate | none | TODO, 2026-12-15 |
| GEN.2066 | (bug) The compaction mass-to-radius and radius-to-density lines disagree by up to 0.6 percent under 1e20 kg | none | TODO, 2026-12-15 |
| GEN.2067 | (bug) A held moon's eccentricity is more than its heated mantle can sustain | none | TODO, 2026-12-15 |
| GEN.2068 | (bug) A body's spin passes what it can hold: a gas giant's day has no breakup check and the rocky cap is past a balanced body's limit | none | TODO, 2026-12-15 |
| GEN.2069 | (bug) The rocky spin cap is past what a balanced body holds | none | TODO, 2026-12-15 |
| TEST.959 | (bug) The site galaxy fixture of test_web_a11y takes 4,797 s alone | none | TODO, 2026-12-15 |
| TEST.960 | (bug) test_work_queue's parallel galaxy run goes past its hang guard | none | TODO, 2026-12-15 |
| TEST.963 | (bug) The world-requested redraw baseline is stale | none | TODO, 2026-12-15 |
| TEST.964 | (bug) redraw_rates.unregistered_kinds misses kinds with no ceiling | none | TODO, 2026-12-15 |
| OPS.407 | (bug) A Unix socket Redis address makes every client raise TypeError | none | TODO, 2026-12-15 |
| OPS.408 | (bug) Under cgroup v1 the memory gate sees no container limit | none | TODO, 2026-12-15 |
| OPS.410 | (bug) check-steps with --steps-json fails with a Python error on text that is not a list | none | TODO, 2026-12-15 |
| OPS.411 | (bug) The pressure report names its kills file from the last dot of the path | none | TODO, 2026-12-15 |
| OPS.412 | (bug) check-db exits 1 for a usage error | none | TODO, 2026-12-15 |
| DOC.129 | (bug) The docs site pages mark a star's type, a page number and a suspended hyphen as formulas | none | TODO, 2026-12-15 |
| API.61 | (bug) The sky route keeps the lowest ids, not the brightest | none | TODO, 2026-12-15 |
| API.62 | (bug) A polity's systems list sorts by name when order alone is given | none | TODO, 2026-12-15 |
| UX.352 | (bug) The References pages mark a star's type, a page number and a suspended hyphen as formulas | none | TODO, 2026-12-15 |
| GEN.2070 | (bug) test_binary_pair_age_and_mass raises CeilingReached from air_final for B3V and A0V binaries | none | TODO, 2026-12-18 |
| GEN.2076 | Planet Material slider: scales the material that accretes into the planets around a star | none | TODO, 2026-12-18 |
| GEN.2077 | The first system of a run that makes more than one system is a large, bright star | none | TODO, 2026-12-18 |
| GEN.2078 | (bug) Relative humidity clamps at 99 percent on a hot ocean world | none | TODO, 2026-12-18 |
| GEN.2079 | (bug) Ocean pH and water activity ignore temperature and air | none | TODO, 2026-12-18 |
| GEN.2080 | (bug) kept_shares raises ZeroDivisionError for a denormal trace share | none | TODO, 2026-12-18 |
| UX.356 | Admin option to override the generation lock-out on any section | none | TODO, 2026-12-18 |
| UX.357 | (bug) The gas giant page prints rows of zero | none | TODO, 2026-12-18 |
| UX.358 | (bug) Stellar energy received shows the usable share, not the starlight | none | TODO, 2026-12-18 |
| UX.359 | The job queue sits at the top of the Jobs page, with a better menu | none | TODO, 2026-12-18 |
| UX.360 | A Machine data page: memory, timings, disk, Linux version, URLs | none | TODO, 2026-12-18 |
| UX.361 | A DB data page: size, disk left small, space remaining large | none | TODO, 2026-12-18 |
| UX.362 | A Generated stats page: a big table of every type created | none | TODO, 2026-12-18 |
| UX.363 | The galaxy map zooms to the generated region at the closest zoom that shows it cleanly | none | TODO, 2026-12-18 |
| ADM.163 | Admin database search that bypasses the job queue | none | TODO, 2026-12-18 |
| ADM.164 | An Orbital update admin section | none | TODO, 2026-12-18 |
| ADM.165 | A Downloaded data admin page | none | TODO, 2026-12-18 |
| ADM.166 | An Idealize option on a planet's admin page, beside Regenerate | none | TODO, 2026-12-18 |
| TEST.965 | (bug) The hosted full suite does not finish and its slow files are skipped | none | TODO, 2026-12-18 |
| TEST.966 | (bug) test_deploy_scripts and the linux-update job fail on non-root log folder warnings | none | TODO, 2026-12-18 |
| TEST.967 | (bug) test_helium_fractionation is red on the hosted runner | none | TODO, 2026-12-18 |
| TEST.968 | Rerun the 400-system Class M meter and the near-miss table after Trains 75 and 76 | none | TODO, 2026-12-18 |
| TEST.969 | (bug) test_sweep_atmosphere's temperature rule is red on main | none | TODO, 2026-12-18 |
| OPS.413 | (bug) The stage number differs in three places and the description sticks at stage 4 | none | TODO, 2026-12-18 |
| OPS.414 | (bug) The massive-stars stage opening hangs after the backfill, and Resume run prints nothing | none | TODO, 2026-12-18 |
| OPS.415 | (bug) A cache warm-up must wait and retry while the galaxy is locked | none | TODO, 2026-12-18 |
| OPS.416 | (bug) Only one held warm-up may exist | none | TODO, 2026-12-18 |
| OPS.417 | The admin Clear button wipes errors, past job logs and all runs, and keeps timings | none | TODO, 2026-12-18 |
| OPS.418 | A setting for days to keep old job data | none | TODO, 2026-12-18 |
| OPS.419 | (bug) The backfill shows no progress bar in debug mode | none | TODO, 2026-12-18 |
| OPS.420 | (bug) Stale waiting queue rows 28 to 32 days old never clear | none | TODO, 2026-12-18 |
| OPS.421 | (bug) test_example_files_lint reports the runner image's own systemd units | none | TODO, 2026-12-18 |
| GEN.2084 | Retire classes H, O, P and R into Class M | none | TODO, 2026-12-19 |
| GEN.2085 | Measure the Life energy default and the oxygen sink | none | TODO, 2026-12-19 |
| GEN.2086 | Oxygen sink research: an age and crust-maturity factor on the reductant flux R | GEN.2085 | TODO, 2026-12-19 |
| GEN.2087 | (bug) Carbon dioxide on class 3 worlds ends near zero | GEN.2028 | TODO, 2026-12-19 |
| GEN.2089 | Reserved by the oxygen thread, never used | none | TODO, 2026-12-19 |
| GEN.2094 | A biosphere regulates its planet: emergent Gaia (fiction F5, index about 30) | GEN.2028, GEN.2098, GEN.2099, GEN.2129, GEN.2130, GEN.2132 | TODO, 2026-12-19 |
| GEN.2095 | Dormancy: a dormant window beside the active window (fiction F6, index 3 to 30) | GEN.2094, GEN.2105 | TODO, 2026-12-19 |
| GEN.2096 | Headline of the Earth-assumption removal: no Earth-fitted life rule is left | GEN.2107, GEN.2108, GEN.2109, GEN.2110, GEN.2111, GEN.2112, GEN.2113, GEN.2114, GEN.2115, GEN.2116, GEN.2117, GEN.2118, GEN.2131, GEN.2120, GEN.2121, GEN.2122, GEN.2123, GEN.2126, TEST.974 | TODO, 2026-12-19 |
| GEN.2097 | Every planetary body gets an air history, with a 500 Pa decision tree and a quick physical-possibility gate | GEN.2028 | TODO, 2026-12-19 |
| GEN.2098 | Weatherability is a per-planet draw (fringe F2) | GEN.2028 | TODO, 2026-12-19 |
| GEN.2099 | The weathering law follows land by a sourced exponent, not linearly | GEN.2028 | TODO, 2026-12-19 |
| GEN.2100 | Water made in place and the Al-26 water budget (fringe F11, F12) | none | TODO, 2026-12-19 |
| GEN.2101 | Mantle water cycling and the land fraction (fringe F15, F16) | GEN.2099 | TODO, 2026-12-19 |
| GEN.2102 | Zone edges shift with planet mass; rotation that is not locked (fringe F24, F25) | GEN.2038 | TODO, 2026-12-19 |
| GEN.2202 | Lock state from physics for every body: birth spin, tidal despin with the body's own Q and the air tide, resonances and time since formation; the locked share is an output, no setting (replaces GEN.2071) | GEN.2102 | TODO, 2026-12-23 |
| GEN.2103 | Day length gates the oxygen a mat exports (fringe F30) | GEN.2040 | TODO, 2026-12-19 |
| GEN.2104 | Read the sources of the removal plan and label every stand-in with a source rung and an absurdity index | none | TODO, 2026-12-19 |
| GEN.2105 | The stability library: molecules, activation energies, half-lives, solvent and pH behaviour | GEN.2104 | TODO, 2026-12-19 |
| GEN.2106 | Shadow sweep: the chemistry solver's windows beside today's windows | GEN.2105, TEST.973 | TODO, 2026-12-19 |
| GEN.2107 | Power per genome replaces the oxygen gate on complex cells (plan H1) | GEN.2090, GEN.2105, TEST.973 | TODO, 2026-12-19 |
| GEN.2108 | Temperature windows from molecular stability (plan H11) | GEN.2093, GEN.2105 | TODO, 2026-12-19 |
| GEN.2109 | Sentience from energy and pace per class, with no cap (plan H14, N2) | GEN.2091, GEN.2105, TEST.973 | TODO, 2026-12-19 |
| GEN.2110 | Complexity thresholds derived from energy per genome and cell area (plan H7) | GEN.2107 | TODO, 2026-12-19 |
| GEN.2111 | The oxygenic step from a photon budget, not the chlorophyll classes (plan H2) | GEN.2105 | TODO, 2026-12-19 |
| GEN.2112 | The oxygen store from the planet's own reductants, not Earth's 0.714 Gyr (plan H3) | GEN.2086, GEN.2111 | TODO, 2026-12-19 |
| GEN.2113 | Gated steps instead of lucky steps (plan H5) | GEN.2107, GEN.2111 | TODO, 2026-12-19 |
| GEN.2114 | Layer habitats from droplet residence time (plan H10) | GEN.2092, GEN.2108 | TODO, 2026-12-19 |
| GEN.2115 | No Boltzmann clamp: each class's own activation energy sets its pace (plan M6) | GEN.2105 | TODO, 2026-12-19 |
| GEN.2116 | An explicit chemosynthesis budget from Gibbs-energy flux (plan M8) | GEN.2105 | TODO, 2026-12-19 |
| GEN.2117 | Life classes from chemistry triples: the class solver (plan M9) | GEN.2106, GEN.2107, GEN.2108, GEN.2115, GEN.2116 | TODO, 2026-12-19 |
| GEN.2118 | Abiogenesis rate from precursor availability (plan M4) | GEN.2105 | TODO, 2026-12-19 |
| GEN.2120 | Unusual energy sources in the library: vent light, radiolysis (plan N3) | GEN.2105 | TODO, 2026-12-19 |
| GEN.2121 | Gravity, spin and shape change what a habitat can be (plan N4) | GEN.2069 | TODO, 2026-12-19 |
| GEN.2122 | Periodic habitability around variable and dimming stars (plan N5) | GEN.2095, GEN.2172 | TODO, 2026-12-19 |
| GEN.2123 | Dependent and parasitic life, same-biosphere hosts only (plan N6) | GEN.2095 | TODO, 2026-12-19 |
| GEN.2124 | (bug) Eight census draws die in generate_moons, and moons rose from 5,102 to 41,212 with 18,763 unclassed | none | TODO, 2026-12-19 |
| GEN.2125 | (bug) The air stack warms worlds with sampled water by 7 K and puts 34 over 343 K | none | TODO, 2026-12-19 |
| GEN.2126 | A fiction setting: ideas with absurdity index 50 and over, off by default | GEN.2104 | TODO, 2026-12-19 |
| TEST.970 | Measure the air stack: default census and the Abundant meter on the PR 7868 branch | none | TODO, 2026-12-19 |
| TEST.971 | Measure PR 7866: default census and a complex-cell count | none | TODO, 2026-12-19 |
| TEST.972 | Run the paired lever harness for 400 systems after PR 7868 merges | GEN.2028 | TODO, 2026-12-19 |
| TEST.973 | The life baseline before anything in the removal plan moves (phase 2) | GEN.2088 | TODO, 2026-12-19 |
| TEST.974 | Rebaseline the life stages and the prevalence bands after the removal plan (phase 8) | GEN.2117 | TODO, 2026-12-19 |
| GEN.565 | The mass object core and its three family classes: StellarObject, PlanetaryObject and SmallBody, with state and parent as data, replace the nine kind classes | none | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| DB.74 | One generic insert and load driven by the column list, one registry of kind tables, and the shared core table with three profile tables | GEN.565 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.584 | The core's kinematic record: velocity, spin axis and rate, mass and epoch in the point, and the derived columns dropped | GEN.578, GEN.565 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.578 | The point class gets the local frame and the barycentre system frame, and the system anchor is no longer the nearest star | GEN.576 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.577 | Stored planet and moon states become the state of the barycentre of the body and its own members | GEN.576 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.576 | system(host): the one function that groups bodies by their parent link and returns the barycentre sums, the central object's offset and the valid-system check | GEN.565, GEN.315 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.555 | The pair builder for any masses: planet pairs, brown dwarf pairs and a planet with its moons share one stability test | GEN.315, GEN.331, GEN.332, GEN.581, none | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.550 | Umbrella (placeholder): one recursive generation process for anything that can have something else orbiting it, from a planet with moons up to a group of star-like objects that each have a system | none | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.556 | `populate(host)`: planets, belts, comets and moons come from the class tables by one recursive routine, and the system pass is absorbed | GEN.315, GEN.555, GEN.565, GEN.581 | Moved from 8.2 by Boss, 7:01 PM EST 12-21. |
| GEN.109 | N-body influence from every object inside the largest nearby Hill sphere plus the galactic gradient, with a Hill-radius warning | GEN.343, GEN.2160 | Moved from 8.3 by Boss, 7:01 PM EST 12-21. |
| GEN.110 | Rogue planet collisions: asteroid fields, merged giants and new stars | GEN.2160, GEN.2136 | Moved from 8.3 by Boss, 7:01 PM EST 12-21. |
| GEN.570 | Field declaration: every unit-valued field of the mass object classes declares its kind and native unit, and the one field table serves the serializer | GEN.565 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| GEN.575 | Sweep the mass object classes: the 35 unit-suffixed attributes and every quantity held under two units get one declared native unit | GEN.565, GEN.570 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| GEN.571 | Replace the ad-hoc unit conversions with the registry, by file group; the golden renews once at 8.1 |  | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| GEN.587 | Replace the hand-written relation sites with the relations module, by file group; the golden renews once at 8.1 |  | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| GEN.559 | Unbound comets: a size law and a cut, composition from the comet table, derived activity and velocity |  | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| TEST.239 | Tests for the unified chain: determinism by host, representation counts per kind and level, rogue and comet rates, derived remnant shares | GEN.554, GEN.558, GEN.559 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| DB.78 | Central-object offsets replace the wobble: the reflex_offset columns, calculate_reflex_offset, the SQL mirror and the nine binary position columns go | GEN.576 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| DB.153 | Drop the redundant secondary indexes of the phenomenon tables and the prefix duplicates elsewhere (migration only) | none | TODO, 2026-12-23 |
| DB.154 | Drop the derivable columns of planets, moons and rogue_planets inside the DB.74 core-and-profile split | DB.74 | TODO, 2026-12-23 |
| DB.155 | The cell gravity table: one point-mass record per occupied 0.25 pc cell of unplanned space, in the way of the stored block lights | GEN.198 | TODO, 2026-12-23 |
| TEST.240 | Round-trip and registry tests for the mass object core: every kind's stored row round-trips, and no kind table is named in a list the registry should own | GEN.565, DB.74 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| MAP.253 | Map and scene read the parent chain: systemscene, body_positions, the browser twin orbitpositions.js and the systemmap branches drop the three origin conventions | GEN.576, DB.78, GEN.577 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| DOC.71 | Docs for the System rule: database-schema.md, the system view in docs/design and the header of system_tree.py | GEN.576, DB.78, GEN.578 | Moved from 8.2 by Boss, 7:09 PM EST 12-21. |
| GEN.339 | Generated and stored galactic velocities follow the potential: the old curve is replaced, dispersions are seeded, stored velocities are reseeded |  | Split from GEN.115. Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.115 | The galaxy's own gravity: a smooth disk, bulge and halo potential | GEN.339 | Model from Boss's "Computational Astrodynamics.md" (2026-10-07): bulge, disk and halo potential. Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.212 | Galactic move in the orbital update as NumPy batches (3 to 4 times on the whole update) |  | Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.105 | Orbital updates | GEN.115, GEN.109, GEN.110, GEN.2160 | Parent of the orbital update work. Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.292 | Run the orbital update for a stated span in one go from the command line (elapsed years) | GEN.2160 | Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.293 | Long-step rules for hypervelocity stars that leave the sector grid and for parabolic comets | GEN.2160 | Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.295 | Nebulae as point groups whose shape follows the orbital update (design and research) | GEN.109, GEN.292 | Boss 2026-10-16 1:01 AM EDT. Design only, no lane. Moved from 8.3 by Boss, 7:09 PM EST 12-21. |
| GEN.199 | Per-zone gravity grid for a sector: stored in a cache and rebuilt when the orbits update | GEN.198 | Moved from 8.3 by the 8.1 plan rewrite, 7:20 PM EST 12-21 (the engine step reads it). |
| GEN.2207 | Keep the cell gravity table in step: written at the scatter draw, rewritten when a sector is generated or deleted, never counted twice | DB.155, GEN.198 | TODO, 2026-12-23 |
| GEN.2208 | The pull of the cells feeds the motion of stars and other objects: the propagator and the cluster state read the cell summaries as one more source | GEN.2207, GEN.198, GEN.2159, GEN.2160, GEN.2210 | TODO, 2026-12-23 |
| MAP.443 | The gravity map's local field outside generated sectors reads the cell summaries, so uncharted space adds its stars' mass at cell level | DB.155, GEN.2207, GEN.199, GEN.2210 | TODO, 2026-12-23 |
| UX.365 | (bug) The class page lists only Class M's sweet spot and never the four alternatives (cold, dry, wet, hot), so a 335 K world reads "100 percent M" while the M page says 275 to 305 K | none | TODO, 2026-12-22 |
| UX.366 | (bug) "Hours a person can be outside in a day" shows 24 hours as "1 day" on a locked world's terminator belt | none | TODO, 2026-12-22 |
| UX.367 | (bug) The zone row calls the 1D inner habitable-zone edge "Hot Zone" while a locked world's sea is kept by the locked 3D limit | none | TODO, 2026-12-22 |
| GEN.2195 | (bug) Bring back a hothouse class: worlds that fit Class M only by the hot-end list get a class letter of their own again, so M means the 275 to 305 K sweet spot | none | TODO, 2026-12-22 |
| GEN.2203 | The class letter reads the finished body only: no stored fudge width, and the dials steer physical causes, never the label | GEN.684, GEN.688, GEN.2195, GEN.1706 | TODO, 2026-12-23 |
| UX.368 | (bug) The class reference page and the planet page name the hothouse class: its list, its range and which end a body fits on, so M reads as the 275 to 305 K sweet spot | GEN.2195 | TODO, 2026-12-22 |
| GEN.2196 | (bug) Adjacent asteroid belts merge into one belt | none | TODO, 2026-12-22 |
| GEN.1228 | Hematite (the oxidised ground type) reflects the same in all three bands, so a rusty world renders dark grey instead of red; give it a sourced spectrum or finer bands (bug) |  | Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B16). |
| GEN.1850 | Bound bodies get peculiar velocities and non-circular galactic orbits | GEN.339 | TODO, 2026-11-29 Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B12). |
| GEN.1930 | Stars and planets draw from separate streams in stage D |  | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.157 | The `neighbor_galaxies` table drawn from the seed (the real Local Group list is a test reference only, no shipped content) |  | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.1840 | The smallest ice mass scales with the star's mass |  | TODO, 2026-11-29 Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B2). |
| GEN.1994 | Ice cover limits the air-ocean CO2 exchange of a sealed world |  | TODO, 2026-12-04 Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B2). |
| GEN.1916 | Life's light is the surface light through the air and clouds | GEN.2111 | TODO, 2026-11-30 Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B8b). |
| GEN.1917 | Pigment bands follow a measured absorption curve |  | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.1922 | Life's energy curve per metabolism and its energy by chemistry |  | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.1493 | The air reads the dust and comet influx: late accretion from the belts and giants of the system feeds the planet's atmosphere, which needs the planet and belt generation order changed |  | Lane 06 finding in GEN.1453, 2026-11-09. Moved to 8.1 by Boss, 8:55 PM EST 12-22 (bundle B10). |
| GEN.2211 | (bug) A low-metal disk draws a belt far heavier than its own isolation mass, so belt promotion floods the system with tiny planets (Idofupfis: 194 Class D planets of about 2e20 kg) |  | TODO, 2026-12-24 |
| OPS.426 | Only one held warm-up can exist at a time | OPS.425 | TODO, 2026-12-23 |
| OPS.427 | A warm-up retries when the /galaxy page answers 503 during a generation | OPS.425 | TODO, 2026-12-23 |
| OPS.428 | (bug) The memory gate counts the unused part of every held claim as still to be taken, so units wait for memory the host has |  | TODO, 2026-12-24 |
| OPS.429 | (bug) A claim's held figure is about half the worker's real size, and the unused part is counted twice against the host |  | TODO, 2026-12-24 |
| OPS.430 | (bug) Claims are too big and self-tuning never learned them: neighborhood claims 2.7 GB and ends at 1.6 to 1.7 GB, the starting sector claims 4 GB and ends at 2.73 GB |  | TODO, 2026-12-24 |
| OPS.431 | (bug) A Redis BusyLoadingError stops a run instead of being retried |  | TODO, 2026-12-24 |
| OPS.432 | (bug) The starting-sector estimate was 8m and the unit took 3h 47m 53s |  | TODO, 2026-12-24 |
| OPS.433 | (bug) A run killed by a restart of the machine, Redis or MySQL is ended as failed and waits for `finish-run`; the supervisor should carry it on by itself | OPS.431 | TODO, 2026-12-24 |
| OPS.437 | A separate planetgen-console service is the engine's live admin page behind Apache (engine service, stage 3) | OPS.436 | TODO, 2026-12-24 |
| OPS.438 | Prove the engine service: kill and restart matrix and soak (engine service, stage 4) | OPS.434, OPS.435 | TODO, 2026-12-24 |
| OPS.439 | Optional: per-job cgroups and jobs that survive an engine restart (engine service, stage 5) | OPS.434, OPS.438 | TODO, 2026-12-24 |
| OPS.443 | Name the count kinds so a count refresh can run as a job (before OPS.440) |  | TODO, 2026-12-24 |
| OPS.440 | The count cache refresh is an engine light job, not a thread in the web process | OPS.434, OPS.443 | TODO, 2026-12-24 |
| OPS.441 | Back up now runs as an engine job (a ledger run of kind backup), not inside the web request | OPS.434 | TODO, 2026-12-24 |
| OPS.442 | The orbit, tile and smoke timers become scheduled engine runs (a Schedule duty with a stored catch-up table); the update timer stays in systemd | OPS.434, OPS.437 | TODO, 2026-12-24 |
| UX.371 | (bug) The stage number is shown differently in the header, the run list and the log |  | TODO, 2026-12-23 |
| GEN.2129 | Life cycles C2: gross and net carbon, the return flow of respiration and burial that depends on oxidant | GEN.2128, GEN.2098, GEN.2099, GEN.2039, TEST.971 | TODO, 2026-12-21 |
| GEN.2131 | Life cycles C4: nutrients limit production and burial (phosphorus, nitrogen, iron) | GEN.2129, GEN.2094 | TODO, 2026-12-21 |
| GEN.2132 | Life cycles C5: loop signs, gain and the connectivity of each world's species graph | GEN.2129, GEN.2130 | TODO, 2026-12-21 |
| GEN.2134 | Headline of the life cycles: who feeds whom is computed, not assumed | GEN.2127, GEN.2128, GEN.2129, GEN.2130, GEN.2131, GEN.2132, GEN.2133, UX.364, TEST.975 | TODO, 2026-12-21 |
| UX.364 | Life cycles C7: a page and API field showing who feeds whom, with real counts | GEN.2130 | TODO, 2026-12-21 |
| TEST.975 | Life cycles C8: close, census and rebaseline once at the end | GEN.2129, GEN.2130, GEN.2131, GEN.2132, GEN.2133, UX.364 | TODO, 2026-12-21 |
| GEN.2139 | Calibrate the retrograde stable edge and the chaotic band edge with an N-body sample | none | TODO, 2026-12-21 |
| GEN.2205 | Trojan survival limits from the N-body calibration: eccentricity, inclination, ramp and margin read a measured stability map | GEN.2139 | TODO, 2026-12-23 |
| GEN.2187 | The Orbit object: the home of all two-body orbit code, a frozen object that holds one orbit and carries every function that needs only that orbit | none | TODO, 2026-12-22 |
| GEN.2142 | Body clock: a formation-relative age for every planet and moon (age fixes A and B) | GEN.2141, GEN.565, GEN.584 | TODO, 2026-12-21 |
| GEN.2143 | Time of late events: collisional debris belts, asteroid families and instabilities start from their event (age fix C) | GEN.2141, GEN.2142 | TODO, 2026-12-21 |
| GEN.2144 | Cluster mates share an age; halo, bulge and globular populations form in short bursts (age fix D) | GEN.2142, GEN.2177 | TODO, 2026-12-21 |
| GEN.2145 | Life starts from the body: when the surface and ocean settle, not at a flat 0.1 Gyr (age fix E) | GEN.2142 | TODO, 2026-12-21 |
| GEN.2147 | Giant impact, piece 1: one stored giant impact per rocky planet (mass ratio 0.02 to 0.5) | GEN.2136, GEN.2141, GEN.2142 | TODO, 2026-12-21 |
| GEN.2148 | Giant impact, piece 2: the moon comes from the event | GEN.2147, GEN.2142, GEN.2124 | TODO, 2026-12-21 |
| GEN.2149 | Giant impact, piece 3: the impactor's composition is mixed into the target | GEN.2147, GEN.473, GEN.475 | TODO, 2026-12-21 |
| GEN.2150 | Giant impact, piece 4: a dense mantle remnant (LLSVP hypothesis) | GEN.2147, GEN.2149 | TODO, 2026-12-21 |
| GEN.2197 | Impactor source populations: for every body in a system, the objects that can hit it, how many, how big and how fast | GEN.2135, GEN.2141, GEN.2142 | TODO, 2026-12-23 |
| GEN.2151 | Impacts only from generated objects: the impactor comes from the small-body supply or a reservoir, rate from the supply | GEN.2135, GEN.2136, GEN.2141, GEN.2147, GEN.2197 | TODO, 2026-12-21 |
| GEN.2152 | Loss with a time: an unstable orbit is legal and stores when it collides, is thrown or driven in | GEN.2135, GEN.2141, GEN.2142, GEN.2151, GEN.576, GEN.583 | TODO, 2026-12-21 |
| GEN.2153 | Wire the wide-node history into the generator: planets of a wide pair are thrown, driven in or stripped with a time | GEN.2140, GEN.2141, GEN.2152, GEN.2138 | TODO, 2026-12-21 |
| GEN.2154 | Impact delivery: an impact adds elements and life chemicals the planet did not have (oxygen, carbon, nitrogen, sulfur, phosphorus, organics) | GEN.2149, GEN.2151, GEN.2157 | TODO, 2026-12-21 |
| GEN.2155 | Impact retention and loss: what survives the hit, including organics, and the oxidation shift | GEN.2154 | TODO, 2026-12-21 |
| GEN.2156 | Impact delivery feeds the air, the volatile budget, the life supply and abiogenesis | GEN.2155, GEN.2128 | TODO, 2026-12-21 |
| GEN.2157 | Apply the giant-impact outcome to the stored target: the body is made again after the hit (impact piece 8) | GEN.2136, GEN.2147, GEN.2142 | TODO, 2026-12-21 |
| GEN.2198 | Impact history for every body: each hit is a stored event from a real source, the same rules for planets, moons, dwarf bodies, belts and giants | GEN.2197, GEN.2151, GEN.2157, GEN.2141, GEN.2142 | TODO, 2026-12-23 |
| GEN.2199 | Ice-shell breach on ice-covered-ocean bodies: a breach delivers volatiles and can unseal the stored ocean | GEN.2198, GEN.2154, GEN.2155, GEN.2156 | TODO, 2026-12-23 |
| GEN.2200 | Crater painter reads the stored impact history instead of a display-only record | GEN.2198 | TODO, 2026-12-23 |
| GEN.2158 | Store and show the orbit regime, the hopper era and the chaotic zone (orbit items P7 and M5) | GEN.2138, GEN.2141, GEN.2152 | TODO, 2026-12-21 |
| GEN.2173 | Orbit stages stored on each body: from an age to an age, one set of elements, the regime and the event that began it (L2) | GEN.2141, GEN.2142, GEN.2152, GEN.2172 | TODO, 2026-12-21 |
| GEN.2174 | Climate and life response by orbit stage: air history, runaway loss, nightside collapse and the life age read the light series (L3) | GEN.2173, GEN.2097 | TODO, 2026-12-21 |
| GEN.2204 | Atmosphere retention from escape physics: a body keeps what its integrated loss leaves, not a random share, with the shoreline by regime | GEN.483, GEN.2174 | TODO, 2026-12-23 |
| GEN.2201 | Life readings from the generator's own forward climate: a stored horizon and trend for every body, one limit for every body (replaces GEN.2194) | GEN.2174, GEN.2097 | TODO, 2026-12-23 |
| GEN.2176 | A moon's shadow behind its planet as a stored annual curve with the longest dark span (L5) | GEN.2172, GEN.2173 | TODO, 2026-12-21 |
| GEN.2159 | Orbital update C1: the perturbed pass with analytic perturber tracks and the tiered span rule | GEN.2135, GEN.2137, GEN.565, GEN.576, GEN.584, GEN.583, GEN.343, GEN.2186, TEST.977, GEN.198, GEN.2189 | TODO, 2026-12-21 |
| GEN.2160 | Orbital update C2: encounter finding and resolution stages in the orbit job | GEN.2159, GEN.2135, GEN.2136, GEN.2141, GEN.343, GEN.2190 | TODO, 2026-12-21 |
| GEN.2161 | Orbital update C3a: tier-1 secular rates stored on the node rows (stored periapsis and node rates) | GEN.2159, GEN.2141, GEN.2158, GEN.2191 | TODO, 2026-12-21 |
| GEN.2162 | Orbital update C4: stellar collisions and mergers, and the fate of both stars' planets | GEN.2159, GEN.2136, GEN.2152, GEN.2160, GEN.2135, GEN.2177 | TODO, 2026-12-21 |
| GEN.2163 | Orbital update C5: event kinds flyby, hop and secular_peak written by the update, and the last-events admin view | GEN.2141, GEN.2160, GEN.2136 | TODO, 2026-12-21 |
| GEN.111 | Email the admin when two objects are inside each other's Hill radius | GEN.2160 | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.2164 | Diagram D1: an orbit-model interface (kepler, node, trojan arc, path) with samples drawn and interpolated in the browser | GEN.2138, GEN.2159, GEN.2193 | TODO, 2026-12-21 |
| GEN.2165 | Diagram D2: a pair-frame scene and a forbidden-region layer | GEN.2137, GEN.2164 | TODO, 2026-12-21 |
| GEN.2166 | Diagram D3: a forecast overlay, a predicted star pass or planet collision with its time and distance beside past events | GEN.2160, GEN.2138, GEN.2158, GEN.2169, GEN.2172 | TODO, 2026-12-21 |
| GEN.2167 | Co-orbital planets: horseshoe and quasi-satellite beyond the whole-planet trojans (optional, last) | GEN.2138, GEN.1150 | TODO, 2026-12-21 |
| GEN.2169 | One forward run for the update and the time-forward view, with a forecast endpoint (engine item C6) | GEN.2159, GEN.2141, GEN.2152, GEN.2136, GEN.343 | TODO, 2026-12-21 |
| GEN.2170 | Orbital update C3b: wide-node drift forward in time (galactic tide and passing stars) | GEN.2159, GEN.2140, GEN.2141, GEN.115 | TODO, 2026-12-21 |
| GEN.2171 | Cluster dynamics: many stars bound together, design and build (engine item C7, the headline of GEN.2177 to GEN.2183) | GEN.2177, GEN.2178, GEN.2179, GEN.2180, GEN.2181, GEN.2162, GEN.2183 | TODO, 2026-12-21 |
| GEN.2179 | A member star moves in its cluster's potential, not as a point in the galactic one (cluster item K3) | GEN.2177, GEN.115 | TODO, 2026-12-21 |
| GEN.2180 | Encounter effects on a system in a cluster: planets and companions lose, gain or collide through the stream (cluster item K4) | GEN.2159, GEN.2160, GEN.2170, GEN.2141, GEN.2136, GEN.2158, GEN.2142, GEN.2178 | TODO, 2026-12-21 |
| GEN.2181 | Local patch integration: a star in view or sent close by an encounter is integrated with the cluster stars around it (cluster item K5) | GEN.2160, GEN.2169, GEN.2177 | TODO, 2026-12-21 |
| GEN.209 | Globular clusters are parent objects for their stars and are named when their sector is filled |  | TODO, 2026-12-23 Replan (Boss, 1:06 AM EST 12-23, replan card answers): moved into 8.1. |
| GEN.2183 | The cluster in the diagram: its profile, member positions and the patch radius (cluster item K7) | GEN.2181, GEN.2164 | TODO, 2026-12-21 |
| GEN.2184 | Headline of the mass object chain: every body with mass is a point of mass under one rule set, from the smallest asteroid to the biggest black hole | GEN.550, GEN.565, GEN.555, GEN.556, GEN.576, GEN.577, GEN.578, GEN.581, GEN.584, DB.74 | TODO, 2026-12-21 |
| GEN.2188 | Oblateness (J2) read in generation: moons, rings, the Laplace plane and the Kozai and Hill screens use a giant's J2, which locks stored output (gravity item G2, read half) | GEN.2185, GEN.2186, GEN.2159 | TODO, 2026-12-22 |
| GEN.2186 | One gravity-source accessor, and one Hill and one Roche function, replacing the six Hill copies (gravity item G3) | GEN.565 | TODO, 2026-12-21 |
| GEN.2209 | One gravity library for the functions that belong to no object; every other gravity function lives in the mass object, the Orbit object or the System object | GEN.2186, GEN.2187, GEN.198, GEN.2185 | TODO, 2026-12-23 |
| TEST.976 | Long-horizon stability check: the N-body run extended to 1e6 to 1e8 years with moons, belts as sources and a binary's other star (gravity item G1) | GEN.2159 | TODO, 2026-12-21 |
| TEST.978 | Gravity same-bits and conservation checks: a cell summary equals the sum of its members, and the force on a test body equals the full-member sum within the opening angle | GEN.2207, GEN.2208, GEN.2209 | TODO, 2026-12-23 |
| DOC.132 | Gravity documentation: the design note, the gravity map page, the help text, the architecture map and the docs index kept true as the gravity items land | GEN.2210 | TODO, 2026-12-23 |
| GEN.2168 | Headline of the body clock and impacts: every body ages from its own formation and every impact is a generated event | GEN.2141, GEN.2142, GEN.2143, GEN.2144, GEN.2145, GEN.1746, GEN.2147, GEN.2148, GEN.2149, GEN.2150, GEN.2151, GEN.2152, GEN.2153, GEN.2154, GEN.2155, GEN.2156, GEN.2157, GEN.2158 | TODO, 2026-12-21 |
| DOC.130 | Add the franchise inspirations to the References page and check each against its copyright page | none | TODO, 2026-12-19 |
| DOC.131 | A tweak register page: every fiction and fringe value with its source rung, index and item | GEN.2104 | TODO, 2026-12-19 |
| GEN.2036 | (bug) A world rated blue or green lists survival gear for its gravity | none | TODO, 2026-12-10 |
| GEN.2037 | Mantle carbon from the soot line scales the outgassing constant (fringe F8) | none | TODO, 2026-12-10 |
| GEN.2038 | (bug) A locked world's hottest point is its mean times 1.109, with no heat carried to the night side (fringe F26, F27) | none | TODO, 2026-12-10 |
| GEN.2039 | The land-life weathering factor (fringe F1) | none | TODO, 2026-12-10 |
| GEN.2040 | Early photosystem II shortens the steps from first life to oxygen (fringe F29) | none | TODO, 2026-12-10 |
| GEN.2041 | Pebble flux gives two modes of planet mass (fringe F14) | none | TODO, 2026-12-10 |
| GEN.2043 | (bug) The Abundant tier makes 30 Class M worlds per 1,000 Sun-like systems against 1 in 10 | none | TODO, 2026-12-10 |
| GEN.2045 | (bug) A regular moon's Cassini tilt is taken to the planet's equator where the Laplace plane rules | none | TODO, 2026-12-10 |
| GEN.2046 | Interstellar comets and asteroid fields draw their own age, not Earth's 4.5 Gyr | none | TODO, 2026-12-10 |
| GEN.2047 | The column's stratosphere absorbs no sunlight | none | TODO, 2026-12-10 |
| GEN.2048 | (bug) The air table read a silicate-vapor air far too hot | none | TODO, 2026-12-10 |
| GEN.2049 | (bug) Large trans-Neptunian bodies hold moons at 1 in 12 instead of the measured rate | none | TODO, 2026-12-10 |
| GEN.2050 | The moons of large trans-Neptunian bodies are too heavy | none | TODO, 2026-12-10 |
| TEST.945 | (bug) test_debug_mode's standalone list names the removed worker module | none | TODO, 2026-12-10 |
| TEST.946 | (bug) The gate's MySQL watchdog calls a slow-greeting server down at once | none | TODO, 2026-12-10 |
| TEST.947 | (bug) An in-process CLI run with --quiet leaves the planetgen logger at ERROR | none | TODO, 2026-12-10 |
| TEST.949 | The pinned galaxy test runs past its cap alone | none | TODO, 2026-12-10 |
| TEST.950 | Two forced-system tests run past 900 s | none | TODO, 2026-12-10 |
| TEST.952 | pick_tests matches env inside envelope | none | TODO, 2026-12-10 |
| TEST.953 | Failure reruns drop the run's pytest options | none | TODO, 2026-12-10 |
| TEST.954 | test_search_values' helper cuts planets at 300 rows | none | TODO, 2026-12-10 |
| TEST.956 | The thin-air locked planet seed search runs past the 900 s cap | none | TODO, 2026-12-10 |
| TEST.957 | (bug) With no test Redis a test that runs a real plan writes to the product's Redis | none | TODO, 2026-12-10 |
| OPS.393 | (bug) Warm-up paging spins forever when the listing total overcounts | none | TODO, 2026-12-10 |
| OPS.399 | (bug) 17 scripts read sys.argv without argparse | none | TODO, 2026-12-10 |
| OPS.402 | (bug) Queue pressure reads the host's memory pressure inside a container | none | TODO, 2026-12-10 |
| OPS.403 | (bug) The cloud setup script imports rq | none | TODO, 2026-12-10 |
| OPS.404 | datasets.sh logs a component the log record does not know | none | TODO, 2026-12-10 |
| ADM.160 | (bug) The backup download reads the whole archive into memory and may be cached | none | TODO, 2026-12-10 |
| ADM.162 | (bug) planetgen config dies at import on a refused config.json | none | TODO, 2026-12-10 |
| SEC.59 | (bug) The log mask ends a URL password at the first @ | none | TODO, 2026-12-10 |
| SEC.60 | (bug) The Settings page and config get show the Redis URL password whole | none | TODO, 2026-12-10 |
| DB.149 | (bug) The count cache serves an old count after the last change | none | TODO, 2026-12-10 |
| DB.150 | (bug) A count started in a job process leaves a 10-minute claim | none | TODO, 2026-12-10 |
| DB.151 | Migration 0132 cannot be rerun after stopping mid-fill | none | TODO, 2026-12-10 |
| DB.152 | (bug) Renaming a rogue planet's moon leaves its sector unmarked | none | TODO, 2026-12-10 |
| UX.350 | (bug) The preview card is written non-atomically | none | TODO, 2026-12-10 |
| UX.351 | (bug) The list jump box misses rows | none | TODO, 2026-12-10 |
| DOC.127 | The Object ID example shows 10 sector digits | none | TODO, 2026-12-10 |
| GEN.2032 | (bug) The Cassini tilt of a moon is too large when its precession constant is near its node regression | none | TODO, 2026-12-09 |
| GEN.2033 | (bug) The greenhouse table strays from its model for argon, trace gases and airs of 3 bar or more | none | TODO, 2026-12-09 |
| GEN.2035 | (bug) A moon's stable range can end at 0 km, and a dropped moon comes back | none | TODO, 2026-12-09 |
| DOC.126 | (bug) The page builders hold 22 British spellings and no guard reads them | none | TODO, 2026-12-09 |
| TEST.944 | (bug) The SQL tap misses parameter locks sent through a cursor | none | TODO, 2026-12-09 |
| OPS.392 | Run the determinism files nightly on main | none | TODO, 2026-12-09 |
| ADM.159 | (bug) Restoring the oldest backup of a full folder deletes it and answers 500 | none | TODO, 2026-12-09 |
| SEC.58 | (bug) The per-username sign-in lock counts each spelling of a name apart | none | TODO, 2026-12-09 |
| GEN.2027 | (bug) The air's argon is right only at the Solar System's age | none | TODO, 2026-12-09 |
| GEN.2028 | (bug) Four rules freeze wet worlds at 255 to 262 K | none | TODO, 2026-12-09 |
| GEN.2029 | (bug) Ice in a vacuum is kept up to an unregistered 220 K | none | TODO, 2026-12-09 |
| GEN.2030 | (bug) The greenhouse table reads hot steam airs at 12,000 to 18,000 K | none | TODO, 2026-12-09 |
| DOC.123 | (bug) No item ever gets the status dropped in the TODO pages | none | TODO, 2026-12-09 |
| DOC.124 | (bug) The compaction table's text says the taper starts at 1e19 kg | none | TODO, 2026-12-09 |
| DOC.125 | (bug) The life class page writes Colour | none | TODO, 2026-12-09 |
| TEST.923 | (bug) The habitability browser test's fixture has one rated moon | none | TODO, 2026-12-09 |
| TEST.925 | (bug) test_melt_sulfur's hot body reads 0 against 1000 | none | TODO, 2026-12-09 |
| TEST.926 | (bug) test_redraw_rates' harness depends on the machine's load | none | TODO, 2026-12-09 |
| TEST.928 | (bug) circumbinary_light's close-pair factor falls below one | none | TODO, 2026-12-09 |
| TEST.929 | Every load_old_schema(N) in the tests has its fixture file | none | TODO, 2026-12-09 |
| TEST.932 | Function tests of the job engine's small functions | none | TODO, 2026-12-09 |
| TEST.933 | Function tests of the job engine's judges | none | TODO, 2026-12-09 |
| TEST.935 | (bug) 16 of 310 test names cited in stand-in-values.md do not exist | none | TODO, 2026-12-09 |
| TEST.936 | (bug) rich_galaxy_cache.key_of hashes comments and templates | none | TODO, 2026-12-09 |
| TEST.937 | (bug) The site_db build takes 1,140 s against 900 s on a 4-core box | none | TODO, 2026-12-09 |
| TEST.938 | (bug) test_near builds its galaxy per test from random sectors | none | TODO, 2026-12-09 |
| TEST.939 | (bug) test_map_black.py is missing from guard_tests.txt | none | TODO, 2026-12-09 |
| TEST.941 | (bug) test_work_units' galaxy run went past 3,840 s; its own 3,600 s limit did not stop it | none | TODO, 2026-12-09 |
| TEST.942 | (bug) The deploy health wait checks its deadline before it prints | none | TODO, 2026-12-09 |
| GEN.2009 | (bug) Aqueous alteration's full_until clamp stores C and B bodies nearly fully altered | none | TODO, 2026-12-09 |
| GEN.2011 | (bug) Carbon-rock planets get drawn FeO | none | TODO, 2026-12-09 |
| GEN.2017 | (bug) The one-off rogue planet is always a brown dwarf | none | TODO, 2026-12-09 |
| GEN.2018 | (bug) A supernova remnant's black hole core has no age or mass class | none | TODO, 2026-12-09 |
| GEN.2019 | (bug) cloud.py holds its own parsec in centimetres | none | TODO, 2026-12-09 |
| GEN.2020 | (bug) clusters.py holds unregistered literals | none | TODO, 2026-12-09 |
| GEN.2021 | (bug) Three modules hold their own Earth mass | none | TODO, 2026-12-09 |
| GEN.2022 | (bug) The API neighborhood fill backfills bright stars from the center sector only | none | TODO, 2026-12-09 |
| OPS.380 | (bug) pagerun.read counts STARTING_LIMIT from job creation | none | TODO, 2026-12-09 |
| OPS.381 | (bug) One failed Cancel look on a dead control connection stops a step | none | TODO, 2026-12-09 |
| OPS.382 | (bug) A non-object step-times.json fails every job | none | TODO, 2026-12-09 |
| OPS.384 | (bug) The disk gate holds a run only once per supervisor life | none | TODO, 2026-12-09 |
| OPS.385 | (bug) A memory kill no longer writes its killed_memory job_profiles row | none | TODO, 2026-12-09 |
| OPS.388 | (bug) beatjudge measures its wait from the last count change | none | TODO, 2026-12-09 |
| OPS.389 | (bug) Two messages read 'the run None before' | none | TODO, 2026-12-09 |
| OPS.390 | (bug) run_sector's planet counts disagree | none | TODO, 2026-12-09 |
| SEC.57 | (bug) The job argument encoder stores the MySQL password in the Redis job hash | none | TODO, 2026-12-09 |
| PERF.302 | (bug) breakpoints.Declaration.legal_cuts is rebuilt per read | none | TODO, 2026-12-09 |
| PERF.303 | A full random system takes 20 to 554 s, 96 percent in the air solver | none | TODO, 2026-12-09 |
| PERF.304 | (bug) Seed 7 sector (2,0,0) with 4 systems takes 28 minutes on one core | none | TODO, 2026-12-09 |
| UX.337 | (bug) The star mix fields total 99.98 | none | TODO, 2026-12-09 |
| UX.338 | (bug) Typed commands drop values silently | none | TODO, 2026-12-09 |
| UX.339 | (bug) Template find W38 | none | TODO, 2026-12-09 |
| UX.340 | (bug) Template find W39a | none | TODO, 2026-12-09 |
| UX.341 | (bug) Template find W39b | none | TODO, 2026-12-09 |
| UX.342 | (bug) Template find W40 | none | TODO, 2026-12-09 |
| UX.343 | (bug) Template find W41, the queue page's #history anchor | none | TODO, 2026-12-09 |
| UX.344 | (bug) Template find W42 | none | TODO, 2026-12-09 |
| UX.345 | (bug) Template find W45 | none | TODO, 2026-12-09 |
| UX.346 | (bug) Template find W48 | none | TODO, 2026-12-09 |
| UX.347 | (bug) Template find W49 | none | TODO, 2026-12-09 |
| UX.348 | (bug) search_values.value_text prints raw 4g numbers | none | TODO, 2026-12-09 |
| UX.349 | (bug) admin/stats flashes its success off-screen | none | TODO, 2026-12-09 |
| DB.140 | (bug) countcache serves a too-old answer and ignores Redis after local memory | none | TODO, 2026-12-09 |
| DB.141 | (bug) stats.bright_star_counts overcounts after deletes | none | TODO, 2026-12-09 |
| DB.142 | (bug) A sector delete or regenerate leaves drifted sectors stale | none | TODO, 2026-12-09 |
| DB.143 | (bug) An orbit refile does not refresh the edited sectors | none | TODO, 2026-12-09 |
| DB.144 | (bug) replace_star_system_content does not refresh the system summary or sector figures | none | TODO, 2026-12-09 |
| DB.145 | (bug) parity.reconcile counts a CRC-failing group record as recomputed | none | TODO, 2026-12-09 |
| DB.146 | (bug) check-db's 'and N more' counts fetched rows | none | TODO, 2026-12-09 |
| DB.147 | (bug) Renames keep no former designation | none | TODO, 2026-12-09 |
| DB.148 | (bug) update_sector skips _require_unique_name | none | TODO, 2026-12-09 |
| NAV.84 | (bug) The children tree omits node-parented planets and belts and planet-parented trojan regions | none | TODO, 2026-12-09 |
| API.60 | (bug) The nearest dense-core refusal message is circular and drops smaller-rung rows | none | TODO, 2026-12-09 |
| ADM.158 | (bug) The editor's belt save writes 8 of about 31 columns and no members | none | TODO, 2026-12-09 |
| VIEW.49 | (bug) stars_in_sphere misses the built black holes, neutron stars and quasars of generated sectors | none | TODO, 2026-12-09 |
| GEN.2024 | (bug) A world that fits no class is named Carbon dioxide world | none | TODO, 2026-12-09 |
| GEN.2025 | (bug) A close pair read back from the database has no [Fe/H] | none | TODO, 2026-12-09 |
| GEN.1993 | A carbon-grain retention law for the dry zone (S, E, K, L) | none | TODO, 2026-12-04 |
| GEN.1996 | (bug) Small bodies get the moons their draw gives them | none | TODO, 2026-12-04 |
| GEN.1998 | The moon rate of large trans-Neptunian dwarf planets | none | TODO, 2026-12-04 |
| GEN.1999 | (bug) A moon's tide rate takes the sign of its planet's spin | none | TODO, 2026-12-04 |
| GEN.2002 | A small-body binary is built as one fission pair | none | TODO, 2026-12-04 |
| GEN.2003 | (bug) A moon's eccentricity settles through its own tide history | none | TODO, 2026-12-04 |
| GEN.2008 | (bug) The air is made on the lid the body ends with | none | TODO, 2026-12-04 |
| TEST.907 | (bug) The stiff-moon tide test went vacuous after Train 71 | none | TODO, 2026-12-04 |
| TEST.908 | (bug) Small bodies near B supergiants ask for 23,000 to 49,000 K | none | TODO, 2026-12-04 |
| TEST.912 | (bug) Fifteen whole-system tests over their limit alone | none | TODO, 2026-12-04 |
| TEST.913 | (bug) The moon ring test builds 60 systems over its limit | none | TODO, 2026-12-04 |
| TEST.914 | (bug) test_generation_mix's sample takes 6,366 s against 3,000 | none | TODO, 2026-12-04 |
| TEST.916 | (bug) The VY Canis Majoris case in test_examples is not seeded | none | TODO, 2026-12-04 |
| TEST.917 | (bug) test_work_units galaxy-run test misses its limit | none | TODO, 2026-12-04 |
| GEN.1931 | (bug) The seasonal temperature map closes its energy | none | TODO, 2026-12-02 |
| GEN.1932 | (bug) A lit body keeps its own heat in its balance | none | TODO, 2026-12-02 |
| GEN.1933 | (bug) Light gases escape before the rest freeze out | none | TODO, 2026-12-02 |
| GEN.1934 | (bug) The orbital period uses both masses, not the primary's alone | none | TODO, 2026-12-02 |
| GEN.1935 | (bug) A giant's depth text reads the stored levels | none | TODO, 2026-12-02 |
| GEN.1936 | The oxygen buffer of a molten surface follows the melt's own chemistry | none | TODO, 2026-12-02 |
| GEN.1937 | One melting-curve set | none | TODO, 2026-12-02 |
| GEN.1938 | Giant ices capped at the stored 1 bar level | none | TODO, 2026-12-02 |
| GEN.1939 | Class T has no pressure floor | none | TODO, 2026-12-02 |
| GEN.1940 | Thin-shell induction takes the derived factor 1/3 | none | TODO, 2026-12-02 |
| GEN.1941 | (bug) Pre-placed bright stars take the galaxy's own abundance and comet tiers | none | TODO, 2026-12-02 |
| GEN.1942 | (bug) A star past the heaviest track node gets a NaN lifetime | none | TODO, 2026-12-02 |
| GEN.1943 | (bug) A ring's cold flag was always true | none | TODO, 2026-12-02 |
| GEN.1944 | A giant's heat refuses a missing age instead of taking 4.6 Gyr | none | TODO, 2026-12-02 |
| GEN.1945 | (bug) An airless rogue with surface water was stored at 2.725 K | none | TODO, 2026-12-02 |
| GEN.1946 | (bug) A rogue's temperature map had a day side | none | TODO, 2026-12-02 |
| GEN.1948 | (bug) The iron core adiabat is a straight line | none | TODO, 2026-12-02 |
| GEN.1949 | (bug) A rogue planet draws a star's cosmic-ray modulation | none | TODO, 2026-12-02 |
| GEN.1950 | (bug) The 20 K night floor becomes the body's own heat, then 2.725 K | none | TODO, 2026-12-02 |
| GEN.1951 | (bug) Sea relief and a water table are bounded by the body's size | none | TODO, 2026-12-02 |
| GEN.1952 | (bug) A water table is bounded by the radius | none | TODO, 2026-12-02 |
| GEN.1953 | (bug) Ground heat uses the half-space form | none | TODO, 2026-12-02 |
| GEN.1954 | (bug) The stored bands read the map | none | TODO, 2026-12-02 |
| GEN.1955 | (bug) Magnetic induction uses the conducting shell's radius | none | TODO, 2026-12-02 |
| GEN.1956 | (bug) The 4.5 Gyr no-age fallback in 13 more places | none | TODO, 2026-12-02 |
| GEN.1957 | (bug) A thick air's greenhouse runs past the star's own temperature | none | TODO, 2026-12-02 |
| GEN.1958 | (bug) A lava-family body ends under the melting point | none | TODO, 2026-12-02 |
| GEN.1959 | (bug) Sulfur fills the crust's sinks while the surface is molten | none | TODO, 2026-12-02 |
| GEN.1960 | A sourced solidus | none | TODO, 2026-12-02 |
| GEN.1961 | (bug) Diffusion-limited escape uses the rest of the air's mass | none | TODO, 2026-12-02 |
| GEN.1962 | A main light gas drags heavier gases with it | none | TODO, 2026-12-02 |
| GEN.1963 | (bug) The temperature series aliases and rings the day | none | TODO, 2026-12-02 |
| GEN.1964 | How deep starlight reaches in a thick air over ground | none | TODO, 2026-12-02 |
| GEN.1965 | (bug) Each ring draws its own stream | none | TODO, 2026-12-02 |
| GEN.1966 | (bug) A moon's climate reads its planet's year, not its month | none | TODO, 2026-12-02 |
| GEN.1967 | (bug) Work days per year count standard-year hours | none | TODO, 2026-12-02 |
| GEN.1969 | (bug) The band law spreads only the starlight's share | none | TODO, 2026-12-02 |
| GEN.1970 | (bug) Generator maths go through util.detmath | none | TODO, 2026-12-02 |
| GEN.1971 | A star above the heaviest track node holds that node's shares | none | TODO, 2026-12-02 |
| GEN.1973 | Seasons of an eccentric orbit | GEN.2172 | TODO, 2026-12-02 |
| GEN.1974 | (bug) An ice giant's radius comes from giant_structure | none | TODO, 2026-12-02 |
| GEN.1975 | (bug) Belt dose follows the field at the belt's peak | none | TODO, 2026-12-02 |
| GEN.1976 | The second hard life milestone is named for the class's energy source | none | TODO, 2026-12-02 |
| GEN.1977 | (bug) A giant's regular moons follow circumplanetary disk physics | none | TODO, 2026-12-02 |
| GEN.1978 | Small-body binary rate | none | TODO, 2026-12-02 |
| GEN.1979 | (bug) The Eggleton-Kiseleva criterion takes the source's mass ratios | none | TODO, 2026-12-02 |
| GEN.1980 | (bug) A sub-Neptune's radius includes R_atm | none | TODO, 2026-12-02 |
| GEN.1981 | (bug) Cassini state tilt sign | none | TODO, 2026-12-02 |
| GEN.1982 | (bug) A giant's own heat comes from a sourced cooling law | none | TODO, 2026-12-02 |
| GEN.1983 | (bug) The planetesimal share counts per radian, not per orbit | none | TODO, 2026-12-02 |
| GEN.1984 | (bug) A resonant pair's outer coefficient takes the outer body's own term | none | TODO, 2026-12-02 |
| GEN.1985 | (bug) The cascade ratio takes the star's mass | none | TODO, 2026-12-02 |
| GEN.1986 | (bug) Lava vapor reads the body's own rock | none | TODO, 2026-12-02 |
| GEN.1987 | (bug) One white dwarf mass-radius relation | none | TODO, 2026-12-02 |
| GEN.1988 | (bug) Trona's charge balance, and trona or natron below 305.65 K | none | TODO, 2026-12-02 |
| GEN.1990 | Life-stage carbon burial and the CO2 floor | none | TODO, 2026-12-02 |
| TEST.875 | (bug) Engine kill launcher windows and abandoned test databases | none | TODO, 2026-12-02 |
| TEST.876 | (bug) finite_domain takes dicts and complex numbers | none | TODO, 2026-12-02 |
| TEST.877 | Four low finds of the bug hunt | none | TODO, 2026-12-02 |
| TEST.878 | (bug) Sheet fill audit misses magnetopause_rp | none | TODO, 2026-12-02 |
| TEST.879 | Class M census by tier on the Train 71 head | none | TODO, 2026-12-02 |
| TEST.880 | (bug) test_finish_run_generation cases miss 900 s alone | none | TODO, 2026-12-02 |
| TEST.882 | (bug) Census sample fixture tests always hit 900 s when picked | none | TODO, 2026-12-02 |
| TEST.885 | (bug) test_melt_sulfur's seed no longer drew a lava world | none | TODO, 2026-12-02 |
| TEST.886 | (bug) test_hot_cloud_deck's seeds drew no giant | none | TODO, 2026-12-02 |
| TEST.887 | (bug) The circumbinary light bound comes from the law | none | TODO, 2026-12-02 |
| TEST.888 | Help texts tied to LIFE_SCORE_MAX and the rule file | none | TODO, 2026-12-02 |
| TEST.889 | (bug) leversliders.js rounds a number with toPrecision | none | TODO, 2026-12-02 |
| TEST.890 | (bug) The api51 page test reads AGE_KILL_THRESHOLD | none | TODO, 2026-12-02 |
| TEST.891 | (bug) test_web_generate's system test takes up to 98 s of 120 | none | TODO, 2026-12-02 |
| TEST.892 | (bug) The hostile fuzz galaxy test misses its cap | none | TODO, 2026-12-02 |
| TEST.894 | (bug) The depmap test's child inherits PLANETGEN_PROGRESS_LOG | none | TODO, 2026-12-02 |
| TEST.895 | (bug) File-list gates always run the static guards | none | TODO, 2026-12-02 |
| TEST.900 | The spelling guard reads the page scripts and compound words | none | TODO, 2026-12-02 |
| TEST.902 | (bug) runstore.py writes "10 s" by hand | none | TODO, 2026-12-02 |
| TEST.904 | (bug) test_log_records expects "30 s" | none | TODO, 2026-12-02 |
| OPS.336 | (bug) end_stage's lease of a dead holder | none | TODO, 2026-12-02 |
| OPS.337 | (bug) Five small util bugs | none | TODO, 2026-12-02 |
| OPS.338 | The command line redo | none | TODO, 2026-12-02 |
| OPS.340 | (bug) settle_lost ends a restored run failed | none | TODO, 2026-12-02 |
| OPS.341 | (bug) dataset_problems exit 1 means missing | none | TODO, 2026-12-02 |
| OPS.342 | (bug) The masker turns "password: NO" into X's | none | TODO, 2026-12-02 |
| OPS.343 | (bug) The generate update refusal ends in a traceback | none | TODO, 2026-12-02 |
| OPS.346 | (bug) drain_run held fields after the durable copy | none | TODO, 2026-12-02 |
| OPS.348 | (bug) A held run's ready units were canceled by the warm-up launcher | none | TODO, 2026-12-02 |
| OPS.349 | (bug) A killed unit with no retry is held | none | TODO, 2026-12-02 |
| OPS.351 | (bug) Fair share is charged for engine jobs | none | TODO, 2026-12-02 |
| OPS.352 | (bug) A SIGKILL that is not a memory kill does not grow the claim | none | TODO, 2026-12-02 |
| OPS.353 | (bug) A script's memory gate claim is renewed | none | TODO, 2026-12-02 |
| OPS.354 | (bug) The database probe's wait does not restart | none | TODO, 2026-12-02 |
| OPS.355 | (bug) "the host has been calm" text | none | TODO, 2026-12-02 |
| OPS.356 | (bug) The launcher takes a fresh look every turn | none | TODO, 2026-12-02 |
| OPS.357 | (bug) A launcher that lost its connection reconnects | none | TODO, 2026-12-02 |
| OPS.358 | (bug) The Queue page shows the memory gate's sentence | none | TODO, 2026-12-02 |
| OPS.359 | (bug) PLANETGEN_MEMORY_GATE=0 switches nothing off | none | TODO, 2026-12-02 |
| OPS.360 | (bug) unitstuck says "stuck twice" once | none | TODO, 2026-12-02 |
| OPS.361 | (bug) The memory-kill floor reads what the launcher records | none | TODO, 2026-12-02 |
| OPS.362 | (bug) lightjobs.claim_of errors on a missing claim | none | TODO, 2026-12-02 |
| OPS.363 | (bug) _reap names the supervisor | none | TODO, 2026-12-02 |
| OPS.364 | (bug) runline keys under planetgen: | none | TODO, 2026-12-02 |
| OPS.365 | (bug) pressurelearn records the stop minute and purges | none | TODO, 2026-12-02 |
| OPS.367 | (bug) A canceled step is not sent SIGTERM every quarter second | none | TODO, 2026-12-02 |
| OPS.368 | (bug) A failed runner kills every process of the step | none | TODO, 2026-12-02 |
| OPS.371 | (bug) Stop everything works with Redis down | none | TODO, 2026-12-02 |
| OPS.372 | (bug) Stop everything reports a process it could not signal | none | TODO, 2026-12-02 |
| OPS.373 | (bug) controls.ask waits past the client's read timeout | none | TODO, 2026-12-02 |
| OPS.374 | (bug) A dead template's running job is not lost | none | TODO, 2026-12-02 |
| OPS.375 | (bug) Stop everything finds the template and supervisor | none | TODO, 2026-12-02 |
| OPS.376 | (bug) Light job tickets do not starve a visitor's job | none | TODO, 2026-12-02 |
| OPS.377 | (bug) Cancel checks a pid is ours before signalling | none | TODO, 2026-12-02 |
| OPS.378 | (bug) Joining the waiting line is one atomic step | none | TODO, 2026-12-02 |
| OPS.379 | (bug) pid_alive answers for damaged ids | none | TODO, 2026-12-02 |
| SEC.51 | (bug) The activity log pattern ends in \Z | none | TODO, 2026-12-02 |
| SEC.52 | (bug) cachebuild trusts its marker files | none | TODO, 2026-12-02 |
| SEC.53 | (bug) A refuse marker is believed only from root or the site user | none | TODO, 2026-12-02 |
| SEC.54 | (bug) lift_lockout with an empty user lifts nothing | none | TODO, 2026-12-02 |
| SEC.55 | (bug) Ten admin read routes ask for a fresh login | none | TODO, 2026-12-02 |
| SEC.56 | (bug) assets._NAME ends in \Z | none | TODO, 2026-12-02 |
| ADM.156 | (bug) _generation_since | none | TODO, 2026-12-02 |
| ADM.157 | (bug) "Around a sector" reads a printed hex id | none | TODO, 2026-12-02 |
| API.52 | (bug) _resolved_ref's 400 example id | none | TODO, 2026-12-02 |
| API.53 | (bug) A facility PATCH with a null name answers 500 | none | TODO, 2026-12-02 |
| API.54 | (bug) A name clash answers 409 for every unique-name table | none | TODO, 2026-12-02 |
| API.55 | (bug) Sector routes check unique names and collapse whitespace | none | TODO, 2026-12-02 |
| API.56 | (bug) The star change route chooses 409 or 400 by typed errors | none | TODO, 2026-12-02 |
| API.57 | (bug) apiclient's population compat path is removed | none | TODO, 2026-12-02 |
| API.58 | (bug) The adjusted course speaks printed ids | none | TODO, 2026-12-02 |
| UX.325 | (bug) The Life and air chart key shows markup | none | TODO, 2026-12-02 |
| UX.326 | (bug) Field body counts use the shared formatter | none | TODO, 2026-12-02 |
| UX.327 | (bug) A gas rogue is drawn as a gas giant | none | TODO, 2026-12-02 |
| UX.328 | (bug) The Life and air table has one row per span | none | TODO, 2026-12-02 |
| UX.329 | (bug) Page texts never print raw exponents | none | TODO, 2026-12-02 |
| UX.330 | (bug) The Location block names the sector | none | TODO, 2026-12-02 |
| UX.331 | (bug) A facility in a sector's contents links to its page | none | TODO, 2026-12-02 |
| UX.332 | (bug) The Generate page's measure tick sits at its Auto mark | none | TODO, 2026-12-02 |
| UX.333 | (bug) Show more focuses the first new row | none | TODO, 2026-12-02 |
| UX.334 | (bug) A sector designation has 10 to 14 hex digits | none | TODO, 2026-12-02 |
| UX.335 | (bug) A system scene overtaken while loading is not failed | none | TODO, 2026-12-02 |
| UX.336 | (bug) "All shown" tells the listeners once | none | TODO, 2026-12-02 |
| NAV.82 | (bug) The course diagram's warnings and legend | none | TODO, 2026-12-02 |
| NAV.83 | (bug) The NAV page takes a phenomenon's printed id | none | TODO, 2026-12-02 |
| MAP.437 | (bug) An uncharted cell draws its hosted nebulae | none | TODO, 2026-12-02 |
| MAP.438 | (bug) systemview3d.js reads its year from unitregistry.js | none | TODO, 2026-12-02 |
| MAP.439 | (bug) The mini map strip is black | none | TODO, 2026-12-02 |
| MAP.440 | (bug) The 3D system view pans | none | TODO, 2026-12-02 |
| MAP.441 | (bug) The 3D system view stops watching for resizes | none | TODO, 2026-12-02 |
| MAP.442 | (bug) Two navy surfaces the black guard cannot read | none | TODO, 2026-12-02 |
| DB.136 | (bug) A thrown-out rogue stores its mass class | none | TODO, 2026-12-02 |
| DB.137 | (bug) The Phenomena table lists a rogue giant by body type | none | TODO, 2026-12-02 |
| DB.138 | A system's stored location text | none | TODO, 2026-12-02 |
| PERF.301 | (bug) The air history solve makes generation slow | none | TODO, 2026-12-02 |
| GEN.2218 | Giant classes I and J by composition, slice 1: register the stand-in rows GC1 to GC7 and replace the design's GEN.???? placeholders | none | TODO, 2026-12-26 |
| GEN.2219 | Giant classes I and J by composition, slice 2: the `heavy_element_fraction` quantity and the I and J rows, the old gas-dwarf T row removed and the letter T reused for the new rocky giant row | GEN.2218 | TODO, 2026-12-26 |
| GEN.2220 | Giant classes I and J by composition, slice 3: the draw reads the regime from the heavy-element share, and an ice giant never has a metallic layer | GEN.2219 | TODO, 2026-12-26 |
| GEN.2221 | Giant classes I and J by composition, slice 4: the envelope air templates, J from Jupiter and Saturn and I from Uranus and Neptune | GEN.2218, GEN.2219 | TODO, 2026-12-26 |
| GEN.2222 | Giant classes I and J by composition, slice 5: giant loss moves one class to the next by composition (J, then I or T, then a bare core), built with GEN.2213 and GEN.2204 | GEN.2213, GEN.2204, GEN.2220, GEN.2174 | TODO, 2026-12-26 |
| GEN.2223 | Giant classes I and J by composition, slice 6: the paired census, class sweep and golden in the cloud | GEN.2220, GEN.2221, GEN.2222 | TODO, 2026-12-26 |
| GEN.2224 | Classes H and P, the helium giants (H rocky, P ice-rich): a giant whose envelope is mostly helium after its hydrogen was lost to the star, built only in the giant loss slice | GEN.2213, GEN.2204, GEN.2219, GEN.2222 | TODO, 2026-12-26 |
| GEN.2231 | Fire limit from combustion chemistry, and the Class M oxygen edge decoupled from it | none | TODO, 2026-12-26 |
| GEN.2232 | Flat route shares replaced by rates from chemistry and energy | GEN.2107, GEN.2109, GEN.2225 | TODO, 2026-12-26 |
| GEN.2233 | Complexity thresholds A1 to A3 and the oxygen floors beyond the unit change; the energy build's no-cap rule covers every energy ceiling | GEN.2107, GEN.2109, GEN.2110, GEN.2225 | TODO, 2026-12-26 |
| GEN.2234 | Recipe and range clamps: extend the domain or refuse, no silent clamp | GEN.2204, GEN.2213 | TODO, 2026-12-26 |
| GEN.2235 | Earth-share normalisations of the life element inventories, the phosphate range and the locked-world greenhouse | none | TODO, 2026-12-26 |
| GEN.2236 | Hand caps on life scores and support thresholds | GEN.2225 | TODO, 2026-12-26 |
| GEN.2212 | A cheaper starlight-aloft deposit for dense steam airs, read from a table over (pressure, temperature, star), so the GEN.1964 gate can include steam | GEN.1964 | TODO, 2026-12-26 |
| GEN.2213 | One air-loss law for every body mass: a body that has air loses it to its star by integrated escape, giants included, and a hot Jupiter becomes a core | GEN.2204 | TODO, 2026-12-26 |
| GEN.2214 | Roche-lobe overflow strips a body's air without capturing the body: a planet that fills its lobe loses mass to the star and ends as a core or is destroyed | GEN.2213 | TODO, 2026-12-26 |
| GEN.2215 | Tidal spiral-in of close planets: a planet inside the star's tidal reach spirals in, is stripped on the way, or is engulfed | GEN.2213 | TODO, 2026-12-26 |
| GEN.2216 | Stellar wind and CME erosion of an unshielded air, scaled by the star's wind history and the planet's field | GEN.2213 | TODO, 2026-12-26 |
| GEN.2217 | Read-only audit: air loss for moons, small bodies, rogue planets and the planets of compact remnants and evolved hosts | none | TODO, 2026-12-26 |
| TEST.979 | (bug) test_an_air_the_damped_step_swings_across_settles_and_does_not_depend_on_the_start is red on the shared branch (key 338: 585 K from one start against 256 K from the other) | none | TODO, 2026-12-26 |
| TEST.980 | Census size presets (micro, mini, normal, full): micro in every generator test, mini on any PR that changes stored output | none | TODO, 2026-12-26 |
| OPS.444 | `planetgen engine soak`: one command that tests the job engine under semi-real conditions and ends with a written report | OPS.434, OPS.435, OPS.436 | TODO, 2026-12-26 |
| OPS.445 | Optional: run the engine soak on the 8.1 gate | OPS.444 | TODO, 2026-12-26 |
| GEN.2230 | Plate tectonics from the interior model, not a water-and-mass rule | GEN.2086 | TODO, 2026-12-26 |
| GEN.2246 | Moon and companion mass cap from the process: remove the one-tenth mass ratio and add a double-planet rule | GEN.2259 | TODO, 2026-12-26 |
| GEN.2247 | Disk mass, disk size and planet-zone edges from the observed laws with the Toomre limit as the only top | GEN.2259 | TODO, 2026-12-26 |
| GEN.2248 | Binary eccentricity and separation limits from Roche, tides and galactic disruption, not hand caps | GEN.2259 | TODO, 2026-12-26 |
| GEN.2249 | Envelope capture without mass thresholds: no bare cut below 1 Earth mass and no half-mass cap | GEN.2259 | TODO, 2026-12-26 |
| GEN.2250 | Spin limits from the body: rubble-pile barrier from density, break-up at 1.0, giant spin from contraction | GEN.2259 | TODO, 2026-12-26 |
| GEN.2251 | Planet and dwarf status by orbital clearance, not a mass cut at 0.1 and a tuned outer cut | GEN.2259 | TODO, 2026-12-26 |
| GEN.2252 | Hot Jupiter stop and the giant core cap from disk truncation and pebble flux | GEN.2259 | TODO, 2026-12-26 |
| GEN.2253 | Remnant mass and metallicity tails from the models, keeping Chandrasekhar and the TOV limit | GEN.2259 | TODO, 2026-12-26 |
| GEN.2254 | Small-body stand-ins at tier L4 replaced by computed values: late supply, trojans and the belt population edges | GEN.2259 | TODO, 2026-12-26 |
| GEN.2255 | Galaxy shape ranges as distributions with the physical edge as the only limit | GEN.2259 | TODO, 2026-12-26 |
| GEN.2256 | Stellar spin, Kraft break and other stellar bin edges as continuous laws | GEN.2259 | TODO, 2026-12-26 |
| GEN.2257 | Small hand floors and caps: albedo 0.95, tidal Q and rigidity floors, flood basalt rate, Kepler inclination dispersion, crust thickness range | GEN.2259 | TODO, 2026-12-26 |
| DOC.133 | Document the performance caps that change output: what a hit does | none | TODO, 2026-12-26 |
| GEN.2258 | Retire bad caps and limits, program: every cap that is not physics, chemistry or math comes out, area by area | GEN.2259 | TODO, 2026-12-26 |
| GEN.2259 | Provenance ledger for every cap and limit: who set it, when, the commit, the stated reason, and whether the reason was purposeful | GEN.2258 | TODO, 2026-12-26 |
| GEN.2260 | Giant occurrence from core growth against disk dispersal: no 9 AU cut and no 79 percent gas share | GEN.2041, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2261 | Terrestrial-zone solids and the giant-impact end from physics: no 0.45 AU start, no boost of 4, no 3 AU end | GEN.2247, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2262 | Dynamo from the magnetic Reynolds number: remove the quarter-core liquid shell rule | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2263 | Cloud longwave effect and the locked-world optical thickness from the column, not Earth's 288 K | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2264 | Melt fraction from adiabatic decompression: remove the 3 to 30 percent ramp over five decades | GEN.2230, GEN.2258 | TODO, 2026-12-26 |
| GEN.2265 | Albedo from the finished surface: remove the pre-air albedo ranges and the weathering draw | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2266 | Ocean phosphate limit from apatite solubility: remove the 0.01 to 1000 micromolar clamp | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2267 | Exobase temperature and star X-ray history from heating efficiency and the Rossby number, with no flux cap | GEN.2213, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2268 | Core composition and the small-body magnetic moment from partitioning, not three Solar System anchors | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2269 | Ring and moon ranges from Roche, viscous spreading and the circumplanetary disk, not the four giants' values | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2270 | Scattered-disc shares and comet classes from n-body kernels, not the Solar System's Kuiper belt | GEN.2254, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2271 | Ore and deposit counts from crust volume and fertility, with no Earth window and no cap on long windows | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2272 | Disk nitrogen chemistry: the 0.6 N2, 0.1 salts and ammonia hydrate split from equilibrium and kinetics | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2273 | Band winds from a boundary-layer drag law: remove the 2, 0.3 and 0.5 coupling placeholders | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2274 | Young-star life gate from the body's own timeline, not a flat 0.1 Gyr | GEN.2145, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2275 | Population chance placeholders become population synthesis, after populations open | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2276 | Catalogue-count pass: rates that open catalogues can count replace the audit's placeholder chances | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2277 | Production response to light and temperature from measured curves: delete the BO4 span and the light ceiling | GEN.2225, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2278 | Planet occurrence refit to a published grid, one paired census | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2279 | Multiple-star orbit laws from the measured period, mass-ratio and alignment statistics | GEN.2248, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2280 | Tidal rheology and solidus: Hashin-Shtrikman melt rigidity, then the solidus table | GEN.2257, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2281 | Birth spin and obliquity from the last impact and the Cassini state | GEN.2250, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2282 | Rocky-planet air likelihood table read from JWST results | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2283 | Measured uptake and half-saturation constants for life | GEN.2225, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2284 | Brines, sulfide melts and sulfuric acid from the NIST tables | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2285 | Tolerance-range table for microbes and animals from the literature | GEN.2105, GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2286 | Trapped-radiation belts, bulk chemistry fits and galaxy, nebula and dust fits: replace by laws, low priority | GEN.2259, GEN.2258 | TODO, 2026-12-26 |
| GEN.2289 | Molten class O, slice 3: melt fraction and the molten share of a locked world | none | TODO, 2026-12-27 |
| GEN.2290 | Molten class O, slice 4: freeze age of a young magma ocean, shared with the life start | GEN.2142, GEN.2145 | TODO, 2026-12-27 |
| GEN.2291 | Molten class O, slice 5: the molten surface as a reservoir in the epoch-stepped air | GEN.2290, GEN.2237 | TODO, 2026-12-27 |
| GEN.2292 | Molten class O, slice 6: paired census acceptance | GEN.2290 | TODO, 2026-12-27 |
| TEST.982 | Acceptance line for the late-supply and impact items: each says what a paired census must show | GEN.2258 | TODO, 2026-12-26 |
| DOC.134 | Comment pass on the keep list, section-qualified registry ids and the stale registry rows | GEN.2258 | TODO, 2026-12-26 |
| DOC.135 | Registry kinds `setting` and `display`: relabel about 120 settings and display rows so every count is honest | GEN.2258 | TODO, 2026-12-26 |
| OPS.446 | (bug) A one-off run that starts just before the engine is killed is never taken over by the next engine | OPS.444 | TODO, 2026-12-26 |
| OPS.447 | (bug) A command running when Redis stops dies with a raw redis ConnectionError traceback instead of waiting | OPS.444 | TODO, 2026-12-26 |
| OPS.448 | (bug) After a MySQL restart the engine logs a rollback InterfaceError over and over and the hand-out of jobs stalls | OPS.444 | TODO, 2026-12-26 |
| GEN.2237 | Epoch-stepped air, slice E1: state and ledger | none | TODO, 2026-12-26 |
| GEN.2238 | Epoch-stepped air, slice E2: flux library, no coupling | GEN.2204 | TODO, 2026-12-26 |
| GEN.2239 | Epoch-stepped air, slice E3: nitrogen and argon | GEN.2228 | TODO, 2026-12-26 |
| GEN.2240 | Epoch-stepped air, slice E4: the integrator | none | TODO, 2026-12-26 |
| GEN.2241 | Epoch-stepped air, slice E5: life coupling | GEN.2225, GEN.2225 | TODO, 2026-12-26 |
| GEN.2242 | Epoch-stepped air, slice E6: oxygen limit from flame physics | GEN.2240 | TODO, 2026-12-26 |
| GEN.2243 | Epoch-stepped air, slice E7: the swap (new epoch) | GEN.1745 | TODO, 2026-12-26 |
| GEN.2244 | Epoch-stepped air, slice E8: measure and census | GEN.2243 | TODO, 2026-12-26 |
| GEN.2245 | Epoch-stepped air, slice E9: docs and cleanup | GEN.2243 | TODO, 2026-12-26 |
| GEN.2310 | Re-validate the system after bodies are added or removed late: promoted belt members, trojans, irregular moons and the habitable bar | none | TODO, 2026-12-27 |
| TEST.986 | Read-only water, carbon and nitrogen inventory check on a stored census: list the bodies whose reservoirs do not close | none | TODO, 2026-12-27 |
| GEN.2311 | Record the water, carbon and nitrogen reservoirs of a body as ledger entries where they are decided, and credit dropped bodies to the lost place | TEST.986, GEN.2243 | TODO, 2026-12-27 |
| DOC.138 | Write the generation stage order from the code and add an order test | none | TODO, 2026-12-27 |
| GEN.2312 | One definition of water's freezing and critical temperatures: replace the 34 literals of 273.15 and the 647.0 and 647.1 pair | none | TODO, 2026-12-27 |
| TEST.987 | Extend the oxygen-edge guard to every class with an oxygen edge, fix the stale comment, and list every class gate quantity with its definition | none | TODO, 2026-12-27 |
| TEST.988 | Guard the shared unit stream: only listed passes of the system build may move it | none | TODO, 2026-12-27 |
