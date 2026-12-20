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

## What each tweak became

Every fiction and fringe tweak discussed in the reports now sits in a filed item and a table of the design notes:

- **Fringe formation ideas F1 to F35** (reports/fringe-earthlike-formation-2026-12-10.md): F8, F26 and F27, F1, F29, F14 were filed on 12-09 as GEN.2037 to GEN.2041; F2 is GEN.2098, the weathering exponent (Abbot 2012) is GEN.2099, F11 and F12 are GEN.2100, F15 and F16 are GEN.2101, F24 and F25 are GEN.2102, F30 is GEN.2103. F7 (giant impacts strip air) is realism that loses worlds and F9, F10 and F32 are sink changes measured to add nothing, so they are not filed; F17 to F20, F34 and F35 are retired as rebutted. The table is section 4 of the obstacle note.
- **Fiction F1 to F4** are built in PR 7866 as GEN.2090 to GEN.2093; **F5 (Gaia)** is GEN.2094 and **F6 (dormancy)** is GEN.2095. They register as stand-ins when built.
- **The 21 fiction ideas, ranked most scientific to least**, and the rule that those under index 50 are on by default behind an "inspired by fiction" tag and those at 50 and over sit behind the fiction setting (GEN.2126), are section 4 of the removal plan.
- **The xenomorph** (Alien 1979 and Aliens 1986 only): egg stasis feeds dormancy, the parasitoid and the eusocial hive feed GEN.2123 and GEN.2109; acid blood, fast growth and cross-origin hosts are excluded. The filter table is section 3 of the removal plan.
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
