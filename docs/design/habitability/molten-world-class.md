# A molten world class: a surface that is rock melt (design, 12-26)

**Status: design, Boss chose 6:51 PM EST 12-26 ("Yes, file and design it"). Boss chose the letter O on a card at 6:53 PM EST 12-26. Slices 3 to 6 are not built, no census was run.** Items GEN.2287 to GEN.2292; slices 1 and 2 (GEN.2287, GEN.2288) were built and merged as PR 8013 while this note was in review, GEN.2289 to GEN.2292 are open in docs/TODO.md. Numbers marked RECALLED were written from memory and must be read from the source before anything is built on them (tier and tweak as in GEN.725).

## 1. Why a class

The generator already stores a molten surface: `surface_liquid_world._lava` sets `surface_liquid` to `basalt_melt`, `komatiite_melt`, `rhyolite_melt` or `peridotite_magma` (the ids in `LAVA_IDS`) when the body's mean surface temperature is at or above that melt's liquidus (`surface_liquids.json`, `melting_k`: rhyolite 1,250 K, basalt 1,473 K, komatiite 1,900 K, peridotite 2,150 K; tiers T3 and T4, RECALLED). The class ladder (`planet_class_fit.json`, 22 rows) never reads it. Today a molten body lands wherever its air and gravity put it: N (10 bar, 400 K and over), Q, Z, A, or, with no air, S, C or D, or in no letter at all. A mini census finding of 12-26: about 0.13 percent of rocky bodies are molten, all old lava worlds, none under 3.7 Gyr. A surface that is liquid rock is a different place from a hot desert with air, so it gets a class of its own.

## 2. The rule: what makes a body this class

Physics only, no Earth anchor. A terrestrial body is in the class when its surface is molten:

1. **The key is the stored surface liquid.** `surface_liquid` is one of `LAVA_IDS`, and its stored cover `surface_liquid_fraction` is at least one half (MC1 below). The temperature test already lives in `_lava`: the mean surface temperature, from the heat balance of starlight, interior heat and tide through the greenhouse table, against the liquidus of the ground's rock, with the pressure floor of one bar (a lava surface holds in its own vapour). No new threshold temperature is added; the thresholds are the registered liquidus rows of `surface_liquids.json`.
2. **Melt fraction, slice 2.** Between the solidus (basalt near 1,270 K, RECALLED) and the liquidus the surface is a slush. To first order the melt fraction is `phi = (T - T_solidus) / (T_liquidus - T_solidus)`, clipped to 0..1 (stand-in MC2, tier T5, L0, a linear lever rule; the real curve is not linear). A surface behaves as a liquid once `phi` passes the rheological transition near 0.4 (the critical melt fraction at which a crystal mush loses its network, RECALLED, tier T3, MC3). The class threshold becomes `phi >= MC3`, not `phi = 1`, once `phi` is stored. Until then the key is the liquidus, which is the stricter edge and so only under-counts the slush.
3. **Cover, slice 3.** The stored lava covers the whole surface because the key is the mean temperature. A locked world with a molten day side (55 Cnc e, K2-141 b, CoRoT-7 b, weird-worlds W13) has a mean under the liquidus and a day side over it. Slice 3 stores the molten share of the surface from the day and night temperatures the locked-world code already makes, and the class holds when that share is at least one half (MC1, a stand-in, tier T5, L0: the point where more of the surface is liquid than solid). A world with a smaller molten patch is not in the class: Io (mean about 130 K, patches of lava, sulfur air) stays Class A, whose own gate says the interior heat resurfaces the ground.

This keeps the class a plain function of stored values, as GEN.2191 asks: no dial, no fudge width, no stored letter.

## 3. Two populations, one rule

**Old lava worlds** (the 0.13 percent): a heat balance that keeps the surface over the liquidus for Gyr. Close to the star, or a hot tidal flux. These are the steady case; the class reads the present state.

**Young magma oceans.** Every rocky body starts molten from accretion and giant-impact heat. How long it stays so is a heat-balance question, not a number: the ocean loses heat by radiating through whatever air it holds. Past the runaway-greenhouse limit (the Simpson-Nakajima limit, about 280 W/m2 outgoing for a steam air, RECALLED, the same flux `atmosphere_state` already finds for steam worlds) the ocean cannot radiate away its heat faster than that, so it stays molten for tens to hundreds of Myr; outside the limit it freezes in about a Myr to a few Myr ([R1246, R1766], RECALLED, not opened; the two ocean paths of the second paper). The freeze age is therefore **the age at which the net outgoing flux at the surface first drops below the flux that holds the surface at the rheological transition temperature**, stepped on the epoch schedule. It is the same event GEN.2145 needs for the life start (the surface and ocean have settled), so one stored `magma_freeze_age_gyr` feeds both. A body younger than its freeze age is Class O; a body older is judged by its air as today. A late giant impact (GEN.2147) restarts the clock from its molten state.

Because the present generator builds a system at the star's stored age, young magma-ocean planets appear only around young stars, in young star fields and after a stored late impact. That is why the mini census sees none under 3.7 Gyr and sees old lava worlds only: the young population has no members yet. It is a prediction of the design, to be checked by the census in item GEN.2292, not a promise.

## 4. How it sits beside the other classes

The fit ladder works by conditions graded one by one, and a body takes the class that needs the fewest values moved. A molten body that has a 12 bar air at 1,800 K would need no moves for N and none for O, and the tie falls to "more conditions, then the letter", which is fragile. So the design uses a **hard gate, like `kind` and `air`**: a new `molten` gate (`true` for O, `false` for every terrestrial row, `null` for the giants), read from the stored cover. A molten body can only be O; a cool body can never be O.

| Class today | What changes for a molten body |
|---|---|
| N hot dense, Q hot, Z hot thin-air | Cannot hold a molten body. N's 400 K floor and Z's 1,500 K ceiling already say "hot air world, not a lava one"; the gate makes that exact. |
| A volcanic world (SO2 3 percent, interior heat melts rock) | A hot lava surface with a sulfur air is O. A cool body resurfaced by volcanism (Io) stays A. |
| S, C, D airless | An airless body that is molten (a magma ocean with only its own thin vapour) is O, not S, C or D. Its air, when any, is the rock vapour of `mixture_lava`. |
| G, F, M, L, K, E, W, B, U, Y, X | Unchanged; they need a cool surface and a solvent, which a molten body does not have. |
| I, J, T, H, P (giants, GEN.2218 to GEN.2224) | Unchanged: `kind g`. A stripped core is a terrestrial body and may become O after loss. |

Life: no class of `life_classes.json` runs on a lava surface (water, acid, CO2, hydrocarbon and ammonia solvents, 255 to 395 K windows), so Class O worlds hold no life. The check is a test, not a special case (item GEN.2288).

## 5. The air

The air of a Class O body is the vapour over the melt (`physics.mixture_lava`: Na, K, SiO, O2, Fe) plus whatever the interior has degassed: CO2, CO, H2O, SO2 (JWST sees a likely CO2/CO air over 55 Cnc e, RECALLED). In the epoch-stepped air design (docs/design/composition/epoch-stepped-air.md, GEN.2237 to GEN.2245) the molten surface is a **reservoir**: while it is molten, water, CO2 and oxidised iron dissolve in the melt and are held at the melt's solubility (the magma-ocean redox the code already carries in `magma_ocean_redox`); when it freezes at the freeze age the dissolved volatiles leave the melt in one outgassing event, the first big step of the air history. Two consequences: the air of a young body is set by the melt's solubility law, not by a drawn share; and a Class O body's present air is the equilibrium vapour at its surface temperature, which is the term the air model needs at the lowest boundary. The class itself reads the finished air and cover; it adds no air value of its own.

## 6. Stand-ins to register (GEN.725, one PR, item GEN.2287)

| Row | Value | Tier, tweak | Note |
|---|---|---|---|
| MC1 | molten cover of at least one half | T5, L0 | where liquid outweighs solid on the surface |
| MC2 | melt fraction linear between solidus and liquidus | T5, L0 | lever rule, first order |
| MC3 | rheological transition at melt fraction 0.4 | T3, L0 | RECALLED, read before use |
| MC4 | freeze age from the outgoing flux limit | T3, L0 | RECALLED from [R1246, R1766] |

The liquidus and solidus temperatures stay in `surface_liquids.json` (one place, not copied).

## 7. What moves stored output

The class letter of every molten body, the new stored `surface_melt_fraction`, `surface_liquid_fraction` for locked worlds and `magma_freeze_age_gyr`. The first slice moves about 0.13 percent of rocky bodies from N, Q, Z, A, S, C or D to O; the young population moves nothing until a freeze age is stored. Needs the paired census and epoch with the 8.1 rebaseline (bundle B16); none is run now.

## 8. Build slices

1. **GEN.2287** register MC1 to MC4 (docs only).
2. **GEN.2288** class O: the `molten` gate in `planet_class_fit.json`, the `lava_surface` quantity in `planet_classes` and `class_domains`, the class page (`web/lib/classref.py`), the sheet and flavor wording; a test that no life class accepts a lava surface.
3. **GEN.2289** melt fraction and locked-world cover: store `surface_melt_fraction` and the molten share from the day and night temperatures.
4. **GEN.2290** freeze age of a young magma ocean from the heat balance, stored, read by GEN.2145 for the life start.
5. **GEN.2291** the molten surface as an air reservoir in the epoch-stepped air, with the outgassing event.
6. **GEN.2292** the paired census acceptance: count of O by age and by old or young, the changes by class, the Class M count unchanged.

## 9. Decision (answered)

The letter: O is the only free letter (H and P to the helium giants, R to the hothouse class of GEN.2195, T to the rocky giant). The old O was retired into M by GEN.2084, so O is reused as T was. Boss chose O at 6:53 PM EST 12-26.
