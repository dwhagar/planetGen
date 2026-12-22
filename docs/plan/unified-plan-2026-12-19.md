# The unified plan: Class M, the air, and the life rules (2026-12-19)

Boss, 12-19: go through every document for planned changes, fiction and fringe ideas included, the obstacle report and the life fixes; reorganize the docs, archive what no longer applies, put the plan into the full TODO list, and put the priority on applying every discussed change. This page is that plan. [../TODO.md](../TODO.md) still holds each item's full text; this page holds the order. The measured facts behind the order are in [../design/habitability/class-m-obstacles-and-fix-ranking.md](../design/habitability/class-m-obstacles-and-fix-ranking.md); the rows that remove Earth-fitted life rules, with every fiction and fringe tweak, are in [../design/habitability/earth-assumption-removal-plan.md](../design/habitability/earth-assumption-removal-plan.md).

Priority order (Boss, 12-19): PR 7867, PR 7868, the measured small fixes, the frozen-sea and water-cover work, the life gate (GEN.2090), Gaia, dormancy. The air history for every body (Boss, 9:16 AM EST) starts as soon as PR 7868 merges. Times are EST.

## The order

"Needs" means the item waits for it. Nothing here is built unless the status says a PR exists. Counts that say INFERRED are reasoning from the funnel, not a measurement.

| Order | Work | Items | Status | Needs | Why this place |
|---|---|---|---|---|---|
| 1 | Retire classes H, O, P and R into Class M | GEN.2084 | PR 7867 open | none | Most certain and cheapest: it acts on a label, so the gain is arithmetic (default 9 to about 29; Abundant about 42.5 to about 62 per 1,000, INFERRED) |
| 2 | The air stack, then its measurement | GEN.2012 to 2016, 2023, 2026, 2028, 2031, 2034, 2044; TEST.970 | PR 7868 open; no census or meter yet | merge with order 1 | The only open fix aimed at frozen seas (102 of 227 candidates). Alone it loses bare M (48 to 38 on the Earth analog); with order 1 the M family goes 94 to 114. Run TEST.970 on its branch first |
| 3 | The oxygen, energy and sink study | GEN.2085, GEN.2086 | PR 7869 open, docs only | none | Measured: no sink or source lever adds Class M. Merge any time; build nothing from it |
| 4 | Measured small fixes | GEN.2087, GEN.2088, GEN.2124, GEN.2125, GEN.2078, GEN.2079, GEN.2033 | filed, none built | GEN.2125 before or just after order 2 | Each acts on a measured loss or blocks a clean census: CO2 near zero on class 3 worlds (4 of 7), the meter reading energy 0, 8 draws dying in generate_moons, a +7 K overshoot, a hot ocean's humidity and pH |
| 5 | An air history for every planetary body | GEN.2097 | filed | order 2 merged | Boss 9:16 AM EST 12-19; replaces the 11-16 skip under 500 Pa with a physical-possibility gate and a 500 Pa decision tree; touches the same air_history files as order 2 |
| 6 | Frozen seas and water cover | GEN.2038, GEN.2098, GEN.2099, GEN.2100, GEN.2101, GEN.2102, TEST.972, then GEN.2037, 2039, 2040, 2041, 2103 | filed; harness has run 14 of 400 systems | order 2; TEST.972 measures each | The biggest measured losses with no fix in progress: frozen seas (45 percent) and the water-cover cut (39 percent). Measure by the paired harness, then keep only what beats noise |
| 7 | The life gate | GEN.2090, 2091, 2092, 2093; TEST.971 | PR 7866 open, CI partly red, unmeasured | TEST.971 | The top life gap (complex cells need oxygen in every class). Order inside the PR for life: 2090 (index 15), 2091 (25), 2093 (45), 2092 (42, the least safe) |
| 8 | Gaia: a biosphere regulates its planet | GEN.2094 | filed | orders 2 and 6 (GEN.2098, GEN.2099) | The one item that acts on the frozen-sea parking by physics from the life side; emergent only, with a burial sign check first |
| 9 | Dormancy | GEN.2095, then GEN.2122, GEN.2123 | filed; needs a schema field | order 8, GEN.2105 | Keeps life through a snowball or a hot spell; the Alien egg is the test case |
| 10 | Baseline and the stability library | TEST.973, GEN.2104, GEN.2105, GEN.2106 | filed | GEN.2088 | Phase 2 of the removal plan is the measurement that does not exist yet; reading and registry labels come before any rule is removed |
| 11 | Remove the HIGH rules | GEN.2107 to GEN.2114 | filed | order 10 | Each merges alone with a before and after meter; replaces the first forms in PR 7866 |
| 12 | Remove the MEDIUM rules, the class solver | GEN.2115 to GEN.2119 | filed | order 11 | The class rewrite from chemical stability; the largest piece, staged |
| 13 | New rows | GEN.2120 to GEN.2123 | filed | order 10 | Energy sources, spin and shape, periodic stars, dependent life |
| 14 | The fiction setting and references | GEN.2126, DOC.130, DOC.131 | filed; the Inspirations page is in PR 7866 | order 7 | Index 50 and over stay off by default; copyright pages must be checked first |
| 15 | Close and rebaseline | TEST.974, GEN.2096 | filed | orders 11 to 14 | New prevalence bands; "sentience is rarest" stays a check, not a cap |

Order 4 to 9 are Class M and life work that Boss's priority list names; orders 10 to 15 are the removal plan. The admin, queue, generator and test items already filed on 12-18 keep the order of [lanes.md](lanes.md) (their threads run one at a time, Train 75 and 76 first); this page does not move them.

## Life cycles, body clock, impacts and multi-star orbits (added 2026-12-21)

Boss, 5:49 PM to 6:37 PM EST 12-21: all of this is 8.1, the multi-star engine and its diagram included (they were 8.3 until Boss said "move both into 8.1" at 6:56 PM EST 12-21); cluster dynamics (GEN.2171, design and build, Boss 6:57 PM EST) comes last of the orbit items. Plans: life cycles (`reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`), body ages (`reports/body-ages-2026-12-21/body-ages-report.md`), multi-star orbits (`reports/multistar-orbits-2026-12-21/plan.md`) and the merged list impact and orbit (`reports/impact-orbit-merge-2026-12-21/merged-items.md`), all in the project's shared folder and not in the repo. They are inserted into the order above, not appended to it, and none of them shares a thread with the Class M chain or the air history work. The mass object chain goes first in the orbit work (step 0), because the engine, the event record and the outcome function read its state vector.

| Where | Work | Items | Meter |
|---|---|---|---|
| Now, beside whatever runs (no output change) | Life cycles C0 measure and C1 close the ledger | GEN.2127, GEN.2128 | reports and tests only |
| Between orders 7 and 8: after TEST.971 and the frozen-sea items (order 6), before GEN.2094 | Life cycles C2 gross and net carbon, C3 shared fuels | GEN.2129, GEN.2130 | one paired meter each, apart from the weathering changes |
| Order 8, with GEN.2094 | Life cycles C5 loop signs (GEN.2094 reads them) | GEN.2132 | reports |
| After GEN.2094 | Life cycles C4 nutrients | GEN.2131 | paired meter |
| After the physics leftovers (thread 12 of the 12-20 finish plan), step 0: the mass object chain first | Boss's goal (7:03 PM EST 12-21): all objects are points of mass under one rule set, from the smallest asteroid to the biggest black hole (headline GEN.2184). The whole unified orbited-body chain, moved from 8.2 by Boss at 7:01 PM EST 12-21: GEN.565 (mass object core, one state vector and one `advance` per body), GEN.576 `system(host)`, GEN.577, GEN.578, GEN.581, GEN.584, GEN.583 `reparent` (already 8.1), then GEN.555, GEN.556, GEN.550 and DB.74; with the older orbit parents the engine extends (GEN.343, GEN.344, GEN.290, GEN.291, GEN.346, GEN.347, GEN.109, GEN.110, moved from 8.3 at the same time). Boss added at 7:09 PM EST 12-21: all orbit and chain dependencies move to 8.1 too: the chain follow-ups GEN.570, GEN.571, GEN.575, GEN.587, GEN.559, TEST.239, TEST.240, DB.78, MAP.253 and DOC.71 (from 8.2), and the orbit parent GEN.105 with GEN.339, GEN.115, GEN.212, GEN.292, GEN.293 and GEN.295 (from 8.3). Only GEN.111 (the admin e-mail) stays in 8.3 because it needs the SMTP settings of 8.2 accounts (USR.3) | GEN.565, GEN.576 to GEN.578, GEN.581, GEN.584, GEN.555, GEN.556, GEN.550, DB.74; GEN.343 and the other children of GEN.105, then GEN.339, GEN.115, GEN.105 and the chain follow-ups | the chain touches stored values (planet states become barycentre states, DB.74 table revision), so it has its own paired census, epoch and migration; not in the Class M meter's thread |
| Step 0b, right after the mass object chain | Gravity robustness: one gravity-source accessor and one Hill and one Roche function replacing the six Hill copies (Boss, card 7:05 PM EST 12-21) | GEN.2186 | none (pure) |
| Step 5, with the engine; step 5b after it | Gravity robustness: integrator tests with the engine's first thread (TEST.977); then the long-horizon stability check (TEST.976, runs beside any thread) and the J2 oblateness of giants and fast rotators (GEN.2185) | TEST.977; TEST.976, GEN.2185 | GEN.2185 paired census and epoch |
| After the physics leftovers (thread 12 of the 12-20 finish plan), step 1 | Pure libraries, one PR each, no epoch: collision and crossing screen, collision apply function, restricted three-body library, orbit regime classifier and its edge calibration, wide-node history law | GEN.2135, GEN.2136, GEN.2137, GEN.2138, GEN.2139, GEN.2140 | none |
| Step 2 | Event record (schema first), then the body clock with the writers of late-event times; then age D and E and fix H | GEN.2141, GEN.2142, GEN.2143, then GEN.2144, GEN.2145, GEN.2146 | one paired census and epoch for the clock and events |
| Step 3 | Giant impact (pieces 1 to 4 and the outcome on the target), impacts from generated objects and the planet-spacing fuses | GEN.2147 to GEN.2152, GEN.2157 | one paired census and epoch for the group |
| Step 3b | Wide-node history wired in, orbit regime stored and shown | GEN.2153, GEN.2158 | its own paired census (wide-companion systems only), before the final census |
| Step 4 | Delivery of elements and organics by impacts, retention and loss, feed to air, volatiles, life supply and abiogenesis | GEN.2154, GEN.2155, GEN.2156 | paired census |
| Last, with the final rebaseline | Life cycles C6 trophic ladder, C7 page and API, C8 rebaseline | GEN.2133, UX.364, TEST.975, then GEN.2134 and GEN.2168 | rebaseline once |
| Pure step 1, then with the generation steps | Light at each orbital stage: the light series library (pure, step 1), orbit stages stored (step 3), climate and life response by stage (step 3b, after the air history thread), a moon's annual shadow curve (with the stages); the live readout is in the diagram step | GEN.2172, GEN.2173, GEN.2174, GEN.2176 (GEN.2175 in 8.3) | paired census, hot-ocean and frozen counts |
| Step 5 engine, after the pure libraries, the event record and the generation steps (GEN.2141, GEN.2152, GEN.2158); step 6 diagram, last | Orbital update C1 to C6 (C3 split into C3a, C3b; C6: one forward run for the update and the system view's time control), then diagram D1 to D3, the live light readout and co-orbital planets (optional); C7 cluster dynamics (GEN.2171 over GEN.2177 to GEN.2183, design and build, Boss 6:57 PM EST): K1 and K2 are pure libraries in step 1, K3 a locked generation step, K4 to K6 engine items after the engine, K7 the diagram, and the whole cluster stack comes last, step 7 | Engine: GEN.2159 to GEN.2163, GEN.2169, GEN.2170; diagram: GEN.2164 to GEN.2166, GEN.2175; GEN.2167 optional; GEN.2171 and GEN.2177 to GEN.2183 step 7 (GEN.2177, 2178 in step 1), last | none beyond the generation meters (the engine writes events and reads stored bodies; run its tests changed-file only) |

A stellar merger leaves a physics-led remnant (one rejuvenated star or a remnant by mass) and each planet of both stars is re-resolved by its orbit as kept, ejected or swallowed (Boss, card 6:37 PM EST 12-21); it is built into GEN.2136 and GEN.2162.

## What each tweak became

Every fiction and fringe tweak discussed in the reports now sits in a filed item and a table of the design notes:

- **Fringe formation ideas F1 to F35** (reports/fringe-earthlike-formation-2026-12-10.md): F8, F26 and F27, F1, F29, F14 were filed on 12-09 as GEN.2037 to GEN.2041; F2 is GEN.2098, the weathering exponent [R0009] is GEN.2099, F11 and F12 are GEN.2100, F15 and F16 are GEN.2101, F24 and F25 are GEN.2102, F30 is GEN.2103. F7 (giant impacts strip air) is realism that loses worlds and F9, F10 and F32 are sink changes measured to add nothing, so they are not filed; F17 to F20, F34 and F35 are retired as rebutted. The table is section 4 of the obstacle note.
- **Fiction F1 to F4** are built in PR 7866 as GEN.2090 to GEN.2093; **F5 (Gaia)** is GEN.2094 and **F6 (dormancy)** is GEN.2095. They register as stand-ins when built.
- **The 21 fiction ideas, ranked most scientific to least**, and the rule that those under index 50 are on by default behind an "inspired by fiction" tag and those at 50 and over sit behind the fiction setting (GEN.2126), are section 4 of the removal plan.
- **The xenomorph** (the first two Alien films only): egg stasis feeds dormancy, the parasitoid and the eusocial hive feed GEN.2123 and GEN.2109; acid blood, fast growth and cross-origin hosts are excluded. The filter table is section 3 of the removal plan.
- **The source ladder** (Verified, then Reality by index, then Fiction by index, then Excluded), the standing assumption that every life type could reach every stage, and the rule that Gaia is a feature are section 1 of the removal plan.

## What was reorganized and archived (2026-12-19)

| Change | Where |
|---|---|
| The lanes board had 700 lines about lanes that closed on 12-15. Moved whole to the archive; `lanes.md` now shows the order of threads only | [../archive/lanes-board-history-2026-12-19.md](../archive/lanes-board-history-2026-12-19.md) |
| The standing process rules (reuse before building, wiring rule, stand-in tiers, pragmatic tweaks and the rest) lived at the foot of the lanes board. Moved to their own page | [standing-rules.md](standing-rules.md) |
| Two new design notes in `habitability/` | [class-m-obstacles-and-fix-ranking.md](../design/habitability/class-m-obstacles-and-fix-ranking.md), [earth-assumption-removal-plan.md](../design/habitability/earth-assumption-removal-plan.md) |
| Fifty new items filed with ids, a version row and a number-map row each; the open air-stack and lever items gained a plan order | [../TODO.md](../TODO.md), [todo-number-map.md](todo-number-map.md), [releases/version-8-1-zoom-and-scatters.md](releases/version-8-1-zoom-and-scatters.md) |
| GEN.2081 to GEN.2083 and OPS.422 had shipped on main without a number-map row; rows added and the next free ids moved up (GEN.2127, TEST.975, DOC.132, OPS.423) | [todo-number-map.md](todo-number-map.md) |

Not moved, and why. The planning notes that are history but still linked from many pages (`notes.md`, `execution-notes.md`, the research notes in `docs/design/research/`) stay where they are: each has a status line and many pages point at it, so moving them breaks links without helping a reader. Older design notes that were replaced by newer ones already carry a `history` or `superseded` status in the design index. The project-file reports that this plan draws on (`reports/*-2026-12-19.md`) stay in the shared folder as the evidence; the design notes carry what the generator needs from them.

## Honest ceiling

With orders 1 and 2 I expect the Abundant Class M family near 60 to 80 per 1,000 against the target of 100 (INFERRED, not measured). If the target stays at 100, the pool of 227 candidates is the cap, as the 12-15 handoff said. Science stays near 0. None of the life work (orders 7 to 15) changes what makes a world Class M, except through oxygen, Gaia's weathering and burial, and dormancy's survival of a snowball.
