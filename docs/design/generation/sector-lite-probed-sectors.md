# Sector-Lite: Probed sectors that store what a full fill needs and make only the necessities (GEN.1927)

Status: research, written about 2:30 PM EST on 2026-12-01 for version 8.2 (TODO: "8.2 until Boss places it"); recommendation for Boss, nothing built, no code. Boss's ask (2:20 PM EST, 2026-12-01): a Sector-Lite that "stores all the data to fully generate the sector, but only generates the necessities", in game terms "Probed" (unmanned probes and such) but not "Charted". **Decided (Boss, 2:37 PM EST on 2026-12-01, answering the card in the project thread): Charted is per sector.** **Decided (Boss, 7:57 PM EST on 2026-12-01): a probe shows stars and objects only (P1); a stale probe is probed again automatically; probe reach is an admin setting for now.** Every question in section 11 is answered.

Tags: **[S]** read in the repository on main (53f013c, Release 8.0.4974), **[C]** computed here from numbers in the repository, **[I]** inferred, **[U]** not measured. No code was run for this note: the datasets the generator reads are downloaded at setup and this research session has none, so every time and size below is quoted from an earlier report, and the one number that matters most (what a star alone costs) is listed in section 12 as the first thing to measure.

Related: [reproducible-galaxies.md](reproducible-galaxies.md) (seeds, units), [generation-determinism.md](generation-determinism.md) (epochs, fingerprints), [sampling-backfill-and-resume.md](sampling-backfill-and-resume.md) (block-first draws), [region-object-store.md](../systems/region-object-store.md) (GEN.1118: charted flag, region runs, stage 3), [phenomena-catalogue-and-fill.md](../systems/phenomena-catalogue-and-fill.md) (fill stages A to K), [object-ids.md](../architecture/object-ids.md), [job-engine.md](../operations/job-engine.md).

Informs: GEN.1927 (this research). Touches GEN.1127 and GEN.1128 (chart ledger, region run), GEN.1120 (Rogues level, stage 3), GEN.1124 (stage 0 residents), GEN.1254 (scatter row IDs), GEN.251 (fill stages on their own streams). Prior art for "store a seed, build later": GEN.1116 (a rogue's donor from its seed), GEN.1161 (field members on demand), GEN.1465 (effect ledger, storage open), GEN.1674 (Class D size bodies on demand). Constraint: PERF.272 (promote belt members only when read) was REJECTED by Boss on 11-15, so this note does not defer anything inside a system that is charted; it defers whole systems' bodies, which is a different cut (section 10).

## 1. Short answers

1. **Yes, and the code is already most of the way there.** A scatter row (`bright_stars`, `phenomenon_scatter`) is "a point, a seed and a kind": no planet or moon exists around it until its sector is filled, and the fill then builds the system from the stored row and seed without touching the sector's draw stream [S: `run_sector._add_preplaced_systems`, `system_pass.py`]. A Probed sector is the same idea applied to the sector's other systems, the dim ones, which today exist only inside the fill.
2. **One obstacle, and it is the only hard part.** Today a sector's dim systems are drawn one after another from one shared stream, and each system's planets draw from that same running stream after its star [S: `run_sector.generate_sector` stage D, `StarSystem.__init__`, `_build_host`]. So system 2's star depends on how many draws system 1's planets took. A "stars first, planets later" fill cannot reproduce today's numbers, and it cannot be made to by any storage trick. The fix is to give every system its own seed and move its planets (and belts, comets, moons) onto it, the way the pre-placed systems already work (section 3). That is one new generator epoch, in the `fill` stage, and testing mode allows it.
3. **With that fix, probing and charting are exact.** A sector probed now and charted next year holds, bit for bit, what a sector charted directly holds, because "charted directly" becomes "probe, then chart in the same job": one code path, not two that must agree (section 6).
4. **What a Probed sector stores:** for each system a row with its place, its stars and their orbit tree, its name and Object ID, its seed and its population; for the sector, its count of systems and the objects the fill makes without planets (nebulae, remnants, brown dwarfs and the rest of section 5). What it does not make: planets, moons, belts, comets, their air, life and history, the rogues those systems would throw, the rogue top-up and the population pass.
5. **Savings, for a system the size of today's average [S, I]:** about 5.4 seconds of one core and about 55 KB of database for a charted system, against (my reading of the profiles, not measured) a few milliseconds and a few KB for a probed one, so roughly two orders of magnitude in time and one in storage. A 100 pc sphere is about 65,000 sectors and about 410,000 systems [C]: about 26 core-days and 22 GB charted, against a core-hour or two and a couple of GB probed [I].
6. **Recommendation: build Probed as stars only (P1), store its systems as real system rows with a `detail` flag, add a `probe` stage to the epoch list, and make charting the existing pre-placed build run over the stored rows.** A bare-planet tier (P2) is possible but its numbers are not final until later passes run, so it is not recommended now (section 10). Section 11 lists what Boss decides.

## 2. What the code does today

- **Three states of a star already exist** [S]. Unknown to the stored galaxy but known to the scatter: a `bright_stars` row (position, mass, luminosity, age, seed, `star_system_id` NULL, an Object ID since GEN.1254, its companions in `scatter_members` and `scatter_nodes`). Charted: a system built from that row, which keeps the row's ID and name (`store.give_system_uid`, `keep_charted_name`). And a sector is charted when `chart_ledger` has its row (`db/chart_ledger.py`: address, run, epoch, `charted_at`, `topped_up_at`; state `charted`, `stale` or `uncharted`).
- **A star can be charted alone** [S]: `POST /api/uncharted-systems/<id>/generate` builds a system "from its stored seed" and links it to the row. Nothing else in the sector is built.
- **The fill is a list of stages, each on its own stream** [S: `fill_stages.py`, GEN.251]: A pre-placed systems, B scattered phenomena, C the system pass (planets for remnants that can hold them), D the sector's own systems, E per-star kinds (brown dwarfs, interstellar comets, asteroid fields, planetary nebulae), F nebulae, G the neutron stars and black holes below the scatter's cut, J ejecta, H flags, K clouds. A stage's stream is `Stream(f"{stage_base}:{stage}")` and `stage_base` is one draw from the sector's own stream, so adding a kind to the end of a stage moves no other stage's draws. Stage D is the exception to the idea: inside it the draws are still one running sequence.
- **Rogue planets are not rolled** [S: `registry.py`, kind `rogue-planet`: "made by the system that threw it out (ejection_events and rogue_yield) and saved where it landed; no rate of its own"]. So a probed system, which builds no planets, throws none, and the neighbours' rogue arrivals are untouched.
- **Cost of a system today** [S: `reports/perf267-stage5-time-2026-11-15.md`]: 5.4 to 5.7 seconds a system on a mixed sample (K and G stars 12 to 20 s, a dense sector about 20 s a system), most of it the air of every planet (`surface_air.solve` and what it calls, 52 percent), gas-equilibrium Newton solves (20 percent) and belt promotion (15 percent). The star is not named in the profile. In October the same step cost 20 to 27 ms a system (`generation-performance-study.md`), so the gap a probe can save has grown by two orders of magnitude since the planet physics landed.
- **Storage of a charted system** [S: `operations/api-design-standards.md`]: about 67 KB raw and 55 KB in the database with indexes; in a measured sector moons are 55 percent of the bytes (26 rows a system), planets 22 percent (9.8), rogue planets 15 percent, stars 1.35 rows a system, comets 0.8, belts 0.9. So the star and system rows are under a tenth of a system's bytes.
- **A sector's size is already a computed number where it can be** [S: `galaxy/resolution.py`]: a capped cell's unresolved count and mass "are computed and never stored". Probed uses the same habit: what a probe can work out from the seed is not stored twice.
- **Epochs name the stages they change** [S: `tests/golden/epochs.json`]: stages `plan`, `scatter`, `fill`, `population`, `derived`; of the 150 epochs 61 changed `fill` alone. Reading their reasons by keyword, about 25 of those 61 are planet-side only (air, life, tides, classes) [I]; today each of them redraws every later star in every sector, because planets share the stream (section 3).

## 3. The obstacle, and the change that removes it

In `generate_sector`, stage D loops over the sector's configs. For each one it applies the population to the config (draws), builds a `StarSystem` (the star and companions first, then `_build_host` for the primary's planets, which draws from the running stream; member and node hosts already use streams keyed by their own numbers), then places the system (`add_system`, a sequential rejection draw against the systems already placed) [S]. Everything for system i+1 follows the planets of system i on one stream.

Three consequences [S, I]:

1. A Probed fill that skipped the planets would draw different stars for system 2 onward than the full fill draws now. Exactness is impossible without changing the draw order.
2. Any change to how many draws a planet takes, anywhere in the planet physics, redraws the stars and positions of the rest of the sector. This is the "member N moved the draws" class of red the lanes keep tracing (Lane 06, 11-24: a trojan test's seed 3 gave 0 moons after a ring coefficient changed). A star and a position should not depend on the air solve.
3. The pre-placed path already avoids all of it: `_add_preplaced_systems` binds the row's own `seed` for the length of the build, passes `primary_star_params` and the stored member tree, and "without disturbing the sector's draw stream" [S].

**The change (one epoch, stage `fill`, a lock item):** split stage D into two passes over a list of system rows.

- **D1, the probe pass.** For each of the sector's systems, in order: draw its population and star, its companion tree and its orbital phase (the draws stage D makes today before the planets), place it (the existing Hill-sphere rejection), give it its Object ID serial and its name. Every draw is star-level or place-level. Each system's seed is derived, not drawn: `seed_i = H(stage_base, "system", i)` (one hash, so the stage's stream is not moved by it). Output: a row per system, shaped like a `bright_stars` row plus its tree.
- **D2, the chart pass.** For each stored row, build the whole system exactly as `_add_preplaced_systems` does now: `StarSystem(cfg, primary_star_params=row, member_tree=tree)` bound to `seed_i`, so the planets, belts, comets, moons, air and life draw from a stream keyed by the system and nothing else.
- A direct fill runs D1 then D2 in one job. A probe runs D1 only. A chart of a probed sector runs D2 over the rows D1 stored. All three call the same two functions.

What moves: every dim system's stars, positions and planets change once at the new epoch (the stream is cut). What stops moving: after it, a planet change moves only planets, and the stars and positions of every sector stay put through every later planet-physics epoch. [I: that is the property that makes a stored probe worth keeping.]

Things D1 must also own, found by reading and each needing a test, not a belief [S]: `StarSystem.__init__` draws `galactic_orbital_phase_deg` first; the star's name; any field `Star.from_params` draws again instead of reading from the row (the `bright_stars` columns are the list to compare: `rotation_period_hours`, `nuclear_arrival_age_gy`, `metallicity_fe_h`, `velocity_*`, `member_count`, `system_mass_solar`); flags set later (runaway, hypervelocity, cluster membership, cloud effects, stage K). Fields the planets set on the star after the fact (the reflex offsets of the star's wobble, `reflex_offset_x/y/z`) are charted-only fields; the probed star holds none and gets them at chart.

## 4. What a Probed sector stores

For the sector (the `sectors` row exists, with its name and address; `sector_stats` counts the systems and stars and leaves the planet counts empty, not zero):

| Stored | Why a later chart needs it |
|---|---|
| address, name, `stage_base` (or the means to derive it: the sector's unit seed, `galaxy/seed.py`) | every stage stream is keyed from it (GEN.251) |
| the epoch the probe was made at, the run, the time | a probe is stale when an epoch since changed the `probe` stage (section 6) |
| the number of systems drawn, and the residents the draw saw (GEN.1124 stage 0) | the count is a Poisson draw whose mean is reduced by arrived residents; a later arrival must not redraw it (section 6) |
| the galaxy pins that planets read (comet abundance, rogue level, the plan's pins) | already on the plan (`galaxy_shape_pins`); a probe adds nothing, but a chart under changed pins is a different chart and says so in its ledger row |

For each system (a real `star_systems` row with `detail = 'probed'`, and `stars` rows):

| Stored | Why |
|---|---|
| position, velocity, epoch, `cell_key`, system mass | the map, region queries and nearest-system links read them |
| the stars: type, mass, radius, temperature, luminosity, age, metallicity, spin, birth mass, phase end, in the `stars` columns | what a probe shows, and `primary_star_params` at chart |
| the companion tree and its orbit nodes | `member_tree` at chart (the same tables the scatter trees use, or the system's own node tables) |
| the system's seed (63 bits, as a scatter row has) | the stream of D2 |
| population, cluster id, flags | `fill.apply` and `cluster_history` at chart |
| name, Object ID serial | a probed system must be nameable and linkable; the chart keeps both (`keep_charted_name`) |

Nothing else needs to be stored: the profile, the place terms and the cloud field are pure functions of the address and the galaxy, as they are for a pre-placed row today. **What can be recomputed from the seed is not stored twice.** A probe is also fully checkable: re-running D1 for a sector and comparing its fingerprint (GEN.58) with the stored rows is the same check `planetgen fingerprint` makes of a charted sector [S].

## 5. Stage by stage: what is a necessity

| Stage | Today | Probed (P1) | Charted adds |
|---|---|---|---|
| A pre-placed | a full system round each bright row | the star-only system of the row (no planets), keeping the row's ID | bodies from the row's seed (D2) |
| B scattered | BH, NS, remnants, planetary nebulae built from scatter rows | the objects, without any system-pass roll (the objects are cheap, [U]) | the planets of the ones that hold any (stage C) |
| C system pass | a roll for planets round remnants that can hold them | none | the roll, on its own stream `{seed}:system-pass` (already independent of order) |
| D systems | stars and planets in one sequence | D1: stars, trees, places, IDs, names | D2: everything below the star |
| E per-star kinds | brown dwarfs, interstellar comets, asteroid fields, planetary nebulae | the kinds that need no planet chain; counts for the rest [U: measure which are heavy] | the rest |
| F nebulae | the cloud field, then nebulae round the sector's hot stars | the nebula objects (they are what a probe sees from far away) | their embedded member stars, if heavy |
| G, J below-cut and ejected remnants | cheap objects | built | none |
| H flags | runaway, hypervelocity, nucleus | built (star-level) | none |
| K clouds | the cloud's effect on a placed system | membership only | the effect on planets at D2 |
| stage 3 | the rogue top-up of charted sectors | none | at chart, as today (GEN.1120) |
| rogues from donors | each charted system throws its lost bodies to other sectors | none; a probed donor throws nothing | at chart: the donor's rogues land where they land (GEN.1111, already deterministic per donor) |
| after the run | links, paths, block totals, population | links and block totals for the stars; paths for the stars only | paths for every body; the population pass |

One rule behind the table: **the probe makes everything that does not run the planet chain or depend on it**, and anything the measurement (section 12) finds heavy moves across the line without changing the design.

## 6. Upgrading Probed to Charted without changing a result

**The identity rule.** For any sector, `probe(address); chart(address)` and `chart_directly(address)` produce rows with the same fingerprint, whatever else has been charted in between and in whatever order. It holds by construction because `chart_directly` is those two calls, and it is tested (section 12). The conditions it needs:

1. **No chart-time input that probe time lacked.** Every input of D2 is a stored row field, the sector's pure-function context (profile, place terms, cluster history, cloud field) or a galaxy pin. The pins are on the plan; a chart under pins changed since the probe is a different chart, and the ledger says which pins it used.
2. **The count is fixed at probe time.** The count of systems is a Poisson draw whose mean the stage 0 residents reduce (`FillContext.resident_share`, GEN.1124, under 1e-4 of the mass [S]). Today a sector filled after a neighbour's rogues arrived can draw a different count than one filled before: a tiny existing order dependence. Under Probed the count is a stored fact. A later arrival still counts in the sector's mass for stage 3, never in the count. This is the one place where "chart in any order" is strictly better than today.
3. **Stale probes are probed again, not charted.** An epoch since the probe that changed the `probe` stage makes the probe stale (`chart_ledger.state` already has `stale`). Probing again is cheap, so a stale probe is simply redone, like a stale charted sector is regenerated by `bring_to_epoch`. Decided (Boss, 7:57 PM EST on 2026-12-01): a stale probe after a star-changing update is probed again automatically. An epoch that changed only `fill` below the stars (the planet-side 25 of 61) leaves every probe valid, which is the point of a `probe` stage in `epochs.json`.
4. **Directives are charted-only.** A `--min-habitable` or habitable-world request needs planets at the star draw (`sample_living_star`, GEN.1130); a directed sector is a full fill, never a probe.
5. **One build function for every route.** Today two routes build "a system from a stored row" and differ [S]: the sector fill sets `cfg.PLACE_TERMS` (the passing-star limits on planet and comet orbits, `place_terms.planet_limit_au` and `cloud_limit_au`), builds `cfg` from the run's arguments, and sets the cluster history; the single-system job `generate_uncharted_system_job` (`api/routes.py`) sets the cluster history only, on a bare `SystemConfig()`, so away from the Sun's neighbourhood it builds with the solar neighbourhood's place terms. Chart-one-system and chart-the-sector must be one function, `chart_system(row)`, or "the same result" is false. See finding F1.
6. **Names and IDs.** The serial is the system's rank in the sector's D1 order, fixed at probe. A name collision ranked by address can bump a probed system's name when a lower-address sector is probed later; GEN.1121 (designation history, a retired name stays reserved) already makes that legal and it already happens to charted sectors.
7. **Edits.** An admin edit to a probed star must survive a chart: edits are net diffs over the generated object (GEN.59, GEN.61, `edits.py`), so the chart builds from the row, then applies the diff. [U: needs a test with an edited probed system.]
8. **Charting one system versus the sector.** Charting a single system (the admin button, or a player flying to it) adds that system's bodies and leaves the sector `probed`; the sector becomes `charted` when its ledger row is written by a chart of every system plus the sector-level stages (phenomena, stage 3). Decided (Boss, 2:37 PM EST on 2026-12-01): Charted is per sector, so one ledger row, and charting one system is an admin tool that leaves the sector probed.

## 7. Where the probed rows live: three options

| | Where | For | Against |
|---|---|---|---|
| **A** | rows in `bright_stars`, `star_system_id` NULL until charted (the scatter shape) | the most reuse: `FillContext`, `_add_preplaced_systems`, the `uncharted-systems` API, Object IDs, nightly motion, the map's uncharted flag all exist | "bright" is wrong: the table's floors, levels (`bright_level_sol`), band counts, block lights and the `uncharted-systems` list would hold millions of dim stars; 70 modules mention it; every reader needs a `source` filter |
| **B** | a new table of probed systems with the scatter row's columns | clean meaning; shares the row type with A through one dataclass | a third source for the map, search, nearest-system, links, paths and the sky: a union in every reader |
| **C (recommended)** | real `star_systems` and `stars` rows with a `detail` column (`probed`, `charted`) and the seed | the map, pages, search, nearest links, region queries, block totals and the sky already read these tables; a probed system just has no children; the system id and Object ID never change at chart | every reader of planets must treat "no bodies" as "not surveyed", not "none" (26 modules read planets; 90 touch `star_systems`); `insert_star_system` needs a "write the children of an existing system" mode; stats need an unknown value distinct from zero |

I recommend C. The precedent is the chart ledger: the cell is charted or not, a derived state, no partial boundary. Under C a system is `probed` or `charted`, the sector is whatever its ledger says, and the unsurveyed count is a column with a state, not a number guessed as zero. Reuse is in the build, not the table: D2 is `_add_preplaced_systems`'s body over a row, and `chart_system` replaces `generate_uncharted_system_job`'s.

## 8. Savings

| | Charted (today) | Probed (P1) | Basis |
|---|---|---|---|
| time per system | about 5.4 s mixed, 12 to 20 s for K and G, about 20 s dense [S] | a few ms [U], star, tree, place, name | the profile names air, Newton solves and belts; the star is not in it |
| database per system | about 55 KB with indexes, 67 KB raw [S] | about 3 to 6 KB [I] | stars 1.35 rows a system, 8 percent of bytes for stars, belts, comets and the system row together |
| rows per system | about 50 (moons 26, planets 9.8, rogue planets 9.2, stars 1.35, belts 0.9, comets 0.8) [S] | about 2 to 3 | the same sector's counts |
| sector save | about 19 inserts a system, 16 to 25 percent of the fill (October study) [S] | about 2 to 3 | the same |

For a sphere around a point (sectors a sphere touches, before the region run's edge allowance, which adds about a quarter at 50 pc: 50 pc about 8,200, 100 pc about 65,000, 200 pc about 523,000 [S: `region-object-store.md`]; about 6.3 systems a sector at solar density [S]) [C, I]:

| Radius | Systems | Charted CPU at 5.4 s | Charted database at 55 KB | Probed database at 5 KB |
|---|---|---|---|---|
| 50 pc | about 52,000 | about 3.3 core-days | about 2.8 GB | about 0.3 GB |
| 100 pc | about 410,000 | about 26 core-days | about 22 GB | about 2 GB |
| 200 pc | about 3.3 million | about 206 core-days | about 180 GB | about 16 GB |

The probed column is limited by the star step and the save, neither measured; treat it as an upper bound of effort to confirm, not a promise. The charted column is the sampled mix of PERF.267; a dense or K and G heavy region is 2 to 4 times worse.

A second saving is not in the table: **stars stop moving when planet physics moves** (section 3). That cuts the cost of every later planet epoch for a galaxy with probes in it, because a probe needs no redo, and it removes the "who moved the draws" class of failure.

## 9. API, map, pages, jobs and tests

- **Wire and API** [S for what exists, I for the change]. `GET /api/sectors/<id>` and `/api/systems/<id>` gain `detail: "probed" | "charted"`; a probed system's `bodies` is absent, not empty, and `system_bodies` answers "not charted" (a 409 or a flag, TODO's style call). Planet and moon pages of a probed system do not exist. `POST /api/sectors/<id>/chart` and `POST /api/systems/<id>/chart` run D2 on the queue (the second is today's `/uncharted-systems/<id>/generate`, folded in). `API_VERSION` and `api-versions.json` move; no old shape is kept (testing mode, no shims).
- **Galaxy map** [S: `galaxy-map-wire-format.md`, `zoom-star-visibility.md` section 12]. A star carries one `charted` flag bit and the `uncharted` bit dims it under "Charted only". Probed needs a second bit, or a two-bit state: unknown (scatter row), probed, charted. "Charted only" keeps its meaning; a "Probed and charted" choice is added. The unknown stars already dim by the cut order; a probed star is a real star at full light.
- **Pages.** A probed star has a star page (`/object/star:{id}`, which today exists for charted stars only) with its spectral class, mass, age, companions and "not yet charted" where the planets would list. The sector page counts stars and says the planets are unsurveyed. The sky view's `charted` tier (`meta.charted`) is the list of stars with pages; probed stars join it.
- **Stats and search.** `sector_stats` and `sector_facets` keep star counts and facets for a probed sector; planet counts, `habitable_worlds`, `total_mass_kg` stay NULL (not zero), and `galaxy_totals` sums only what is known and says how many sectors it could not count. Search for a planet never matches a probed system; a "systems with a habitable world" count is a charted count and labelled so.
- **Jobs** [S: region runs, `region_run.next_units`]. A region run gains `--depth probe|chart`; the units are the same 27-sector arcs, and the engine's profiles (`profile_by` expected systems, PERF.268 weights) are kept per depth, because a probe unit and a chart unit differ by two orders of magnitude. A chart run over probed cells uses `skip` as today to leave charted ones out. A sphere can be probed to a large radius and charted to a small one: the "charted sphere inside a probed sphere" of Boss's region idea.
- **Admin.** Probe reach (the probed sphere's size) is an admin setting for now; a player's reach comes later (decided, Boss, 7:57 PM EST on 2026-12-01). Generate page: a depth choice; `regenerate` on a probed sector re-probes; `DELETE contents` returns the sector to unknown (the ledger row goes, as `forget_sector_fill` does).
- **Kill and resume.** The existing kill harness (`tests/kill_harness.py`) gets a probe unit and a chart unit; D2 is a pure function of a stored row, so a lost chart unit is re-run.
- **Tests that guard the design:** the identity test (probe then chart equals direct, by fingerprint, for a fixed set of seeds and star types); the decoupling test (change the number of draws a planet takes by monkeypatch: every star row and position is unchanged); the order test (chart sectors in two orders, same fingerprints); the stale test; the edit test; a golden for the probe stage alone.

## 10. How much to probe: P1, P2 and what is not recommended

- **P1, stars only (decided, Boss, 7:57 PM EST on 2026-12-01).** Everything above. The player sees the stars, their companions, the nebulae and remnants, the systems' names and places. This is the cheapest tier and exactly what the stored data supports.
- **P2, bare planets (out for now, Boss, 7:57 PM EST on 2026-12-01).** `Planet(defer_climate=True)` already builds a body's mass and orbit without air, class or moons (GEN.1282), and "class comes last" (GEN.1752) is Boss's rule, so a probe could show "a body of 300 Earth masses at 5 AU" as a probe's transit or radial-velocity finding. But a body's orbit is final only after `validate_system`, the settle pass (`_settle_to_final_age`: secular exchange, Kozai, tides, resonant chains) and belt promotion, and its mass can change through the late accretion pass; a P2 value stored early would differ from the charted one, which breaks "without changing results" for exactly the fields a player would trust. Doing P2 right means running all of the orbit-side passes and none of the air-side, which is a second split of the planet build and is not measured. **Do P1 first; decide P2 from the P1 measurement (what share of a system the air side really is).**
- **Not recommended: compute-only probes (store nothing).** The seed makes the stars recomputable, but the map, search, nearest-system links, region queries and block totals need rows, and the cost of recomputing a region's stars on every view is the cost this design removes. The recomputation stays as the check (section 4).
- **Not recommended: deferring belt members or Class D bodies inside a charted system.** PERF.272 was rejected; GEN.1674 keeps its tail-body rule; a charted system is fully built.
- **Not recommended: partial sectors** (region-object-store.md section 6, item 7, "only built if Boss asks"). Probed is a depth, not a shape: a sector is whole, probed or charted.

## 11. Recommendation and what Boss decides

**Recommendation.** Build P1 as in sections 3 to 9, in this order (working titles, TODO assigns numbers and owners):

1. **Measure (no output change).** Per-phase seconds of 200 systems from the debug log's phases (`primary star generation`, `companion star generation`, `planet generation attempt`) and the Stats page's seconds per object (`object_timing_stats`); the star-versus-planet field audit (run a system with `PLANETS=False` and with planets from one seed and diff every star field). Confirms or kills the "two orders of magnitude" and finds any star field a planet sets.
2. **Decouple the stream (lock item, one `fill` epoch).** D1 and D2, the per-system seed, one `chart_system`, the single-system job folded into it (which also fixes F1). Direct fills unchanged in kind, changed in numbers once. Golden and epoch renewal follows Boss's rule (once, at 8.1; this is 8.2 so it takes its own).
3. **Store (schema).** `detail` and the seed on `star_systems`, the probe stage in the epoch record and `bring_to_epoch`, `chart_ledger` depth, `sector_stats` unknown values.
4. **Jobs and API.** `--depth`, the probe and chart units and profiles, `POST .../chart`.
5. **Map and pages.** The state bits, "Probed" in the filters, the star page for a probed star.
6. **P2 decision** from step 1.

**Questions for Boss** (plain words; the first is the only one that changes the design). All four are answered:

1. **Is "Charted" per system or per sector? Decided (Boss, 2:37 PM EST on 2026-12-01): per sector.** One ledger row, a probed sector is charted whole, and charting one system is an admin tool that leaves the sector probed. (The per-system option was: a player charts the star they fly to and the sector counts as charted when all are.)
2. **What does a probe show? Decided (Boss, 7:57 PM EST on 2026-12-01): stars and objects only.** Stars and companions, nebulae, remnants and brown dwarfs; no planets until the sector is charted, and the bare-planet tier (P2) is out.
3. **Probes that go stale? Decided (Boss, 7:57 PM EST on 2026-12-01): probed again automatically** when an update changes the stars.
4. **Do you want the probed sphere larger than anything charted?** It is the use this design is for (a 200 pc probe around a 50 pc chart costs about 16 GB and a core-hour or two probed, against about 180 GB and 206 core-days charted [I]); say if the sphere sizes should be admin settings or the player's reach. **Decided (Boss, 7:57 PM EST on 2026-12-01): probe reach is an admin setting for now**, the player's reach later.

## 12. Findings, risks and what is not verified

**Findings** (for TODO to file; I filed nothing):

- **F1 (bug candidate): charting one star alone builds a different system than the sector fill would.** `generate_uncharted_system_job` builds with a bare `SystemConfig()` plus population and cluster history; the sector fill (`_add_preplaced_systems`) also sets `PLACE_TERMS` and builds `cfg` from the run's arguments. `PLACE_TERMS` limits the widest planet orbit (`place_terms.planet_limit_au`), the widest wide pair (`wide_axis_limit_au`) and the comet cloud (`cloud_limit_au`); without it they use `SOLAR_NEIGHBOURHOOD`. So the same row gives different planets and comets by route, away from the Sun's place. It is not a Sector-Lite problem but Sector-Lite cannot be exact until it is one function. [S: `api/routes.py` `generate_uncharted_system_job`, `run_sector._add_preplaced_systems`, `generation/system.py` lines using `PLACE_TERMS`; I did not run both routes to show the planets differ, so call it "reads as a bug" until a test does.]
- **F2: stage 0's resident share is a small existing order dependence** (section 6, point 2).
- **F3: planet-physics epochs shift every later star in a sector today** (section 3), the cost this design removes.

**Risks.**

- A star field set by planet code that this note missed would make probe and chart disagree. Step 1's audit and the identity test catch it before any schema work; the decoupling test is permanent.
- The nightly orbital update moves scatter points and systems; probed systems are system rows and join it, which at millions of probed rows is a cost to measure [U].
- A dense core cell (`CellResolution.capped`) already limits what a cell makes; probe and chart share that cap, nothing new.
- Sector paths (`settle_after_run`) and links are written once per run for the sector and its neighbours; probing a sector next to a charted one must re-link the charted one's nearest-system lists. They are derived and re-run by the existing after-run step [S], but the step has to learn the probed state.
- The rogue top-up and rogue arrivals: a chart later adds rogues to neighbours, including charted ones. It is additive and already how charting any new sector behaves (GEN.1111, GEN.1120), and the Rogues level's measure was 43 to 67 percent of a sector's generation time (`reports/perf136-rogue-cost-2026-11-09.md`), which stays a chart-time cost.

**Not verified.** The cost of a star, a tree, a place and a save per system; the size of a probed system's rows; which of the stage E and F objects are heavy; whether any star field is set by planet code beyond the reflex offsets; whether every consumer of "systems" copes with a system that has no bodies (the audit is step 3's first task); the 25 of 61 count (a keyword read of epoch reasons); the 100 pc and 200 pc totals use today's sampled mix and the solar-density 6.3 systems a sector, and a real galaxy's sectors vary by 6 times.
