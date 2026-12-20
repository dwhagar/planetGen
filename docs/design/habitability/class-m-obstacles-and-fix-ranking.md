# Class M: where worlds are lost, every fix against it, and the ranking

Status: research, taken up as the order of work in [../../plan/unified-plan-2026-12-19.md](../../plan/unified-plan-2026-12-19.md) (Boss, 2026-12-19). Counts are measured on stored worlds and by the paired Earth analog unless a line says INFERRED. Nothing here was run again to write this note; the numbers come from the census of 12-18 (main `7746b54`), the oxygen, energy and sink study (GEN.2085, 12-19), the air stack's PR 7868 body and the first physics thread's finds of 12-09.

The design the label change rests on is [condition-based-planet-classes.md](condition-based-planet-classes.md) and [class-m-abundance-tiers.md](class-m-abundance-tiers.md). Life-stage gaps (producers to sentience) are in [earth-assumption-removal-plan.md](earth-assumption-removal-plan.md), not here.

## 1. Where Class M worlds are lost (measured)

Sun-like meter, Abundant tier, 400 systems, 12-18:

| Step | Worlds | Loss at the step |
|---|---|---|
| Rocky, in the ecosphere | 446 | |
| 0.4 to 6 Earth masses, with ground, 0.75 to 2 g | 227 | gravity and mass |
| Water covers 20 to 95 percent | 138 | 39 percent |
| Liquid surface ocean | 67 (the oxygen study counts 110 open seas of the 227) | 51 percent |
| Class M | 16 candidates (18 M worlds) | 76 percent of the 67 |

Of the 227 candidates: 102 have an ice-covered ocean, 8 are dry, 7 frozen, 110 have an open sea. Of the 110: 61 hold 1 kPa or more of oxygen; 20 sit outside the producers' temperature span (12 cold at 258 to 269 K, 8 hot at 350 to 430 K); 17 have no oxygen-making producers (7 where class 3 won, 5 young stars still at abiogenesis, 4 lifeless, 1 class 6); 12 rose late or hold under 1 kPa. Of the 7 class 3 takeovers, 4 carry 0.01 to 0.8 Pa of CO2.

Default 5,000 census: Class M 9, R 18, O 2, H 0, P 0. Science tier: 0 of 400.

### Ranked obstacles

| Letter | Obstacle | Size | Evidence |
|---|---|---|---|
| A | Frozen seas: worlds parked at 255 to 262 K with an ice lid | 102 of 227 candidates (45 percent), the biggest single loss | measured |
| B | Water cover and no open sea (138 to 67); overlaps A | 71 more in the funnel | measured |
| C | Oxygen not made: outside the producers' temperature span 20, no oxygenic producers 17, late or under 1 kPa 12 | 49 of 110 open-sea worlds | measured |
| D | The class label too narrow (H, O, P, R split one habitable family) | R 18 and O 2 beside M 9 in the default census | measured |
| E | Temperature gate: locked and red dwarf worlds miss on the hottest region (322 to 338 K against 310 K); a locked world at 1 bar passes only if its mean is under 279.5 K | 3 of 3 Earth-air worlds in the 300-system sample | measured (12-09) |
| F | CO2 above 1 kPa in the inner strip (8 of 16 inner-third ocean worlds) and CO2 near zero on class 3 worlds | small | measured |
| G | Oxygen already over-supplied: 31 of 102 risen worlds sit at the 35.5 kPa cap | a ceiling on oxygen levers, not a loss | measured |

Life formation (default 5,000, 12-18): first producers on 10,641 bodies, multicellular 920 (9 percent), complex cells 431, technological 1. The biggest drops are producers to multicellular (91 percent lost) and the oxygen gate on complex cells (BO7). Only 1 civilization in 5,000 systems.

## 2. Every fix against the obstacles

| Fix | Status | Hits | Measured effect |
|---|---|---|---|
| PR 7867 (GEN.2084): H, O, P, R into M | open | D | Count only: default 9 to about 29 (INFERRED from 9 + 18 + 2); Abundant about 42.5 to about 62 per 1,000 (INFERRED) |
| PR 7868, the air stack (GEN.2012 to 2016, 2023, 2026, 2028, 2031, 2034, 2044 and the table refit) | open | A, B, E, partly C | Earth analog only: M 48 to 38 of 400, R 14 to 76, O 32 to 0; M, O and R together 94 to 114 (stored baseline 75). Median +7 K with sampled water, 34 worlds over 343 K (was 23), 273 fail the M mean (was 202). Earth's own water lands on Earth (288.5 K, 101.9 kPa). No census or meter yet |
| PR 7869 (GEN.2085, 2086): energy and sink study | open, docs only | G, C | Energy 0, +0.4, +1.0: M 15, 18, 18. Sink x0.5 to x6: window counts 45, 49, 47, 45, 41, 31. Adds nothing to M |
| GEN.2088: the meter reads the Life energy default | filed | measurement | The meter reads 42.5 at energy 0; at the default it is about 51 per 1,000 (INFERRED from 15 against 18) |
| GEN.2087 (bug): CO2 near zero on class 3 worlds | filed, not built | C, F | 4 of 7 class 3 takeovers |
| PR 7866 (GEN.2090 to 2093): oxygen-free route, other body plans, aerial habitat, pressure-aware heat limit | open, CI partly red | life formation | Not measured. By its reasoning none moves Class M |
| GEN.2094 Gaia, GEN.2095 dormancy | not built, wait for the air stack | A, life | none yet; 2095 needs a schema field |
| GEN.2037, 2039, 2040, 2041 (fringe F8, F1, F29, F14) | filed, harness built, 14 of 400 systems run | B, F, C | Unmeasured. One test seed showed carbon /10 and land x3 turning a Class M world into V (CO2 under 0.5 Pa kills oxygenic life) |
| GEN.1954, 1931, 1950, 1969, 2038 temperature map and the locked-world verdict | physics review queue | E | unmeasured |
| Census bug: 8 draws die in generate_moons (seeds 51023, 51545, 52066, 52297, 53187, 53296, 54007, 54414) | filed as GEN.2124 | none for M | 0.16 percent of draws; moons rose 5,102 to 41,212 with 18,763 unclassed |

## 3. Ranking: what is most likely to work

A fix works for Class M if it acts on a large measured loss, is physics and not a tuned dial, and has already shown a gain.

1. **PR 7867.** Most certain and cheapest: it acts on a label, so the gain is arithmetic. It raises the count, not the number of habitable worlds, and does nothing for Science.
2. **PR 7868 together with 7867.** It attacks obstacle A (45 percent) and E with physics. Alone it LOSES bare M (48 to 38 on the Earth analog) because sampled-water worlds warm into R. The size on the 102 frozen seas is unmeasured. Outside the inner strip a thawed world needs over 1 kPa of CO2 (INFERRED from 12-09), so the gain is mostly inner strip.
3. **GEN.2087 and the producers' temperature span.** Small and cheap; the 12 cold worlds may be freed by the thaw (INFERRED).
4. **Life energy at +0.4 and the meter fix (GEN.2088).** The gain was taken when the default moved; the meter fix changes the reading, not the galaxy. Boss then set the default to +0.7 (3:47 PM EST 12-19).
5. **Temperature map and locked-world fixes (E).** Likely real for red dwarfs, unmeasured, and the locked-world law nearly closes M to locked worlds; needs a Boss choice.
6. **Carbon, land and PSII levers (GEN.2037, 2039, 2040).** Unmeasured and tuned dials; the one seed went the wrong way. The Class M lever thread found no lever past the zone edge that beat noise.
7. **Oxygen sink changes and source scaling.** Measured: no gain. Do not build for M.
8. **PR 7866 for Class M.** No effect expected; it is for life formation. Order for life: 2090 (index 15), 2091 (25), 2093 (45), 2092 (42, least safe).

Honest ceiling (INFERRED): 7867 plus 7868 give an Abundant M family near 60 to 80 per 1,000 against the target of 100. If the target stays at 100 the pool of 227 candidates is the cap, as the 12-15 handoff said. Science stays near 0.

## 4. Fringe and fiction ideas against the obstacles

Each fringe idea carries the id it was filed under. "Likely gain" is INFERRED from the funnel. Full reasoning is in the fringe report (`reports/fringe-earthlike-formation-2026-12-10.md`).

| Idea | Item | Hits | Likely M gain | Source and reliability |
|---|---|---|---|---|
| F26 and F27: heat redistribution replaces hottest = mean x 1.109 | GEN.2038 | E | medium for red dwarfs and locked worlds | [R2434], a 2014 heat-transport study (abstracts read) |
| F2: weatherability is a per-planet draw | GEN.2098 | A | medium | physics, sourced |
| Weathering exponent in land [R0009]; the law is linear in land today | GEN.2099 | A, B | medium | physics |
| F1: land life enhances weathering (about 3x) | GEN.2039 | A, F | low to medium; can hurt | a 2016 land-life weathering study |
| F8: soot-line mantle carbon | GEN.2037 | F | low, inner third only; a supply cap may bind | Li 2021 |
| F29: early photosystem II (about 3.5 Ga) | GEN.2040 | C | low to medium | a 2019 photosystem-age study, debated |
| F30: day length gates oxygen export | GEN.2103 | C | low | one mat study |
| F11 and F12: water made in place, Al-26 water budget | GEN.2100 | B | medium; nothing else touches the 39 percent water-cover cut | speculative to confident |
| F15 and F16: mantle water cycling, land fraction | GEN.2101 | B | low to medium | physics |
| F24 and F25: zone edges shift with mass; rotation not locked | GEN.2102 | E, pool | low to medium; the zone-edge moves of GEN.1807 gave +3 to +5 per 400, the only lever past noise | physics |
| F14: pebble-flux mass mode | GEN.2041 | pool size | low; the harness cannot test it | a 2019 pebble-accretion study |
| F7: giant impacts strip air | not filed | loses worlds | negative; realism, not a gain | physics |
| F9, F10, F32: mantle redox with mass, volcanic supply with age, methane loss oxidising | not filed | G, C | none (sink changes measured no gain) | sourced; do not build for M |
| F19, F20, F34, F35, F17, F18 | retired | | none | rebutted |

The life-stage plan (phases 0 to 8, 21 ranked fiction ideas) acts on life formation, not on what makes a world Class M. Class M feels it only through oxygen (C), the climate feedback (Gaia, A) and the survival of producers (dormancy). The one row that acts on a Class M loss with no fix in progress is the water-cover cut (F11, F12, now GEN.2100).
