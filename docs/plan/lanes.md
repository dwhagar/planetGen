# Lanes board

There are no lanes. Every lane thread was closed by Boss on 2026-12-15 (5:11 PM EST), and work now runs ONE THREAD AT A TIME (Boss, 10:19 PM EST 2026-12-15): a thread takes one task, finishes it and retires, and the next starts. The coordinator keeps the TODO job (items, ids, docs, merges of lock-free PRs). This page shows the order of those threads. The full lanes board as it stood on 2026-12-19, with every lane, retirement order and rename, is archived in [../archive/lanes-board-history-2026-12-19.md](../archive/lanes-board-history-2026-12-19.md); the standing rules that came with it are in [standing-rules.md](standing-rules.md); lane numbers and old names are in [lane-designations.md](lane-designations.md). The order of the Class M, air and life work is [unified-plan-2026-12-19.md](unified-plan-2026-12-19.md).

Updated: 2026-12-19 4:00 PM EST (the unified plan). The execution plan page reads the table below: the first column is the step of the thread, and a thread leaves the table when its items merge.

Standing order (Boss, 1:53 PM EST 2026-12-18): build everything left for 8.1 and streamline as much as is safe, with changed-file checks only per PR; one full suite (`scripts/run-full-suite.sh`) and one full census once at the end, then debug from that baseline. Priority of the Class M and life work (Boss, 12-19): 7867, 7868, measured small fixes, frozen-sea and water-cover work, the life gate, Gaia, dormancy.

| Lane | Doing now | Gate | Next |
|---|---|---|---|
| Step 1: Fix stalled massive-stars stage | OPS.414, OPS.419, OPS.413, OPS.417 first part (running at 12-18) | changed-file tests | OPS.415, OPS.416, OPS.418, OPS.420 |
| Step 2: Merge the Planet Material slider | GEN.2076 (PR 7858) | hosted CI red only on the downloads CeilingReached | Train 75 |
| Step 3: Trains | Train 75 (PR 7839, gate not finished), Train 76 (PR 7857, a draft stacked on Train 75) | the shared golden gate, then the full census | GEN.2071 right after Train 75; TEST.968 after Train 76 |
| Step 4: Class M label and air stack | GEN.2084 (PR 7867) and the air stack (PR 7868, GEN.2012 to 2016, 2023, 2026, 2028, 2031, 2034, 2044), merged as a pair | TEST.970 (default census and Abundant meter on the 7868 branch, in the cloud) before 7868 merges | GEN.2085 and GEN.2086 (PR 7869, docs only) |
| Step 5: Measured small fixes | none started | per-fix changed-file tests | GEN.2087, GEN.2088, GEN.2124, GEN.2125, GEN.2078, GEN.2079 |
| Step 6: Air history for every body | none started; waits for PR 7868 | air history tests | GEN.2097 (500 Pa decision tree, physical-possibility gate) |
| Step 7: Frozen seas and water cover | none started | TEST.972 (paired lever harness, 400 systems, after 7868) | GEN.2038, GEN.2098 to GEN.2103, then GEN.2037, 2039, 2040, 2041 |
| Step 8: The life gate | PR 7866 (GEN.2090 to 2093), CI partly red, unmeasured | TEST.971 (census and complex-cell count) before merge | GEN.2091, 2093, 2092 as measured; DOC.130 |
| Step 9: Gaia, then dormancy | none started; wait for the air stack, GEN.2098 and GEN.2099 | sign check on the burial feedback | GEN.2094, GEN.2095 |
| Step 9b: Life cycles C0 to C3, C5 | none started; C0 and C1 can start beside any thread | C0 and C1 change no output; C2, C3 one paired meter each | GEN.2127, GEN.2128 now; GEN.2129, GEN.2130, GEN.2132 before GEN.2094 |
| Step 10: Admin overhaul, queue and generator items | none started | changed-file tests | UX.359 to UX.362, ADM.163 to ADM.166; GEN.2075, GEN.2077, UX.356 to UX.358, UX.363; GEN.2072, GEN.2073, UX.353 to UX.355; TEST.965 to TEST.967, TEST.969, OPS.421, GEN.2070 |
| Step 11: Removal plan, phases 0 to 3 | none started | TEST.973 baseline first | GEN.2104, GEN.2105, GEN.2106 |
| Step 12: Removal plan, phases 4 to 8 | none started | a before and after Class M meter per merge | GEN.2107 to GEN.2123, GEN.2126, DOC.131, TEST.974, then GEN.2096 |
| Step 13: The 8.1 generation bundles, merged BY BUNDLE (Boss, 7:20 PM EST 12-21; order, objects and items in docs/plan/8-1-bundles-2026-12-22.md): B4a the Orbit core (GEN.2187, the home of all orbit code), B4b propagators, event finder, secular rates, light and schema (GEN.2189 to 2191, GEN.343 IAS15 class), B5 body clock and events, B6 impacts and loss with a time, B6b wide-node history, B7 light by orbit stage, B8a life cycles, B8b Earth-assumption removal, B9 and B10 the mass object chain (phase A output unchanged, phase B stored states, after the life bundle by Boss's 7:36 PM EST decision; a second card asks whether the chain goes before the clock), B11 the engine, B12 galaxy-level changes, B13 diagram, B14 cluster stack, B15 gravity robustness, then B16 close and rebaseline | none started; waits for thread 12 | each bundle merges alone with one paired census and, where stored output changes, one epoch; a red in a later bundle does not hold an earlier one | B4a and B4b beside B1 to B3; then B5 to B8b; then B9, B10; then B11 to B15; last B16 |
| Step 14: Life cycles C4, C6 to C8 | none started; C4 after GEN.2094, the rest last | one paired meter, then the final rebaseline | GEN.2131, GEN.2133, UX.364, TEST.975, GEN.2134, GEN.2168 |

Merged: Docs pass e (PR 7854), TEST.935 (PR 7736), the GitHub test run for PRs (PR 7855), GEN.2074 Life Abundance slider (PR 7856), GEN.2082 and GEN.2083 (PR 7865), OPS.422 (PR 7864).
