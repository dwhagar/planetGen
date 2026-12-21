# Equipment sets the colors: caps per category, a shared kit, and a low-gravity band (design, not built)

Status: built (GEN.2082 equipment-capped colors and the shared kit, GEN.2083 the low-gravity band and the rigs), from Boss's messages of 12-18 in the thread "List equipment needs versus Blue rating". Code: `physics/equipment.py` (`domain_caps`, `kit_ceiling`, `kit`, `_mobility`), `physics/habitability.py` (`core_scores`, `suitability_score`, `Bands.gravity`), `physics/protection_limits.py`. Tests: `tests/test_equipment.py`, `tests/test_habitability.py`. Table of today's gear and colors: [survival-equipment-fields.md](survival-equipment-fields.md) 5.1 to 5.4 and 5.2b. Differences from the first design, all on purpose: the rig edge is 0.37 g and not 0.38 g, so that Mars (0.378 g) needs no rig, which is what "down to Mars" says; a middle option, the antigravity rig, sits between nothing and the powered frame on the high side (Boss, 4:45 PM EST 12-18); the tether edge is a fixed 0.03 g and does not read the body's radius yet; the shared-kit step finds no item covered by another (section 4); a species keeps the domain caps but not the kit ceiling.

## 1. What Boss asked for

1. **Blue means a human needs nothing more.** A Blue category asks for no equipment. Green asks only for minor gear (cooling clothes, cold-weather clothes). The equipment decides part of every category's color.
2. **Caps by gear** (Boss's words): any pressure adaptation is Yellow at best, since even the gas-mix mask is the most cumbersome gear; gravity gear is Yellow at best; air supply cannot be Blue; a recommended dust filter may stay Blue, any other air filter may not; radiation cannot be Blue if any equipment is needed.
3. **A low-gravity band** (today only high gravity is scored): gravity too low for healthy living gets an artificial gravity rig (the gravity frame, so a person can move to heavier gravity as needed); gravity so low that a person cannot control an ascent (the Moon) gets magnetic boots.
4. **A shared kit, found like common factors.** Work out each category's gear (factor it), find the gear that serves more than one category or outranks another piece (the common factor, the "shared or greater" gear), and keep the per-category lines and an overall kit. The overall kit helps set Suitability's color.

## 2. Caps (rule A)

A category's color is the worse of its score's color (today's bands) and the **cap** its gear sets. A cap never raises a color.

| Category (equipment slot) | Gear | Best color it allows |
|---|---|---|
| Pressure (air pressure) | any: gas-mix mask for dense air, pressure suit, diving suit, mixed-gas rig, armored suit | Yellow |
| Gravity | powered frame, gravity rig, magnetic boots | Yellow |
| Gravity | vehicle only, or no gear helps | Red |
| Temperature | clothing only (body level 1) | Blue (caps nothing; Boss, 12-21) |
| Temperature | any suit (body level 2 to 4) | Yellow |
| Temperature | sealed, heat-shielded, armored suit or vehicle (level 5 and 6, and level 3) | Red |
| Air supply | any required supply (gas-mix mask, own air, mixed gas, isolated air) | Green |
| Air filters | a recommended dust filter alone | Blue |
| Air filters | any other filter or scrubber, required dust filter or seals, chemical-barrier suit | Green |
| Radiation | any radiation gear or UV clothing, required or recommended | Green |
| Radiation | a shelter or hardened habitat required | worse of the dose band and Yellow |

Where today's score is already lower (a Red pressure of 6 kPa), nothing changes. The new effect is at the top: a world that needs a mask is no longer Green or Blue for pressure, a 1.3 g world with a recommended frame is no longer Green, and a Blue dose that still asks for sun-cover clothing is Green.

## 3. Low gravity (rule B)

Research (searched 12-18): there is no human data between 0 and 1 g. NASA's own statement is that it is unknown whether long exposure to gravity between 0 and 1 g is tolerable, and nobody knows the least gravity that prevents the bone, muscle and heart losses of microgravity; 1 g is the only level known to be well tolerated, and the Moon (0.17 g) and Mars (0.38 g) are the lowest levels any plan treats as a long stay. So every number below is a stand-in (source tier "educated guess from physics", tweak L3), registered in `stand-in-values.md` when built, and open to Boss's change.

| Surface gravity | Score color | Gear | Why |
|---|---|---|---|
| 0.75 to 1.25 g | Blue | none | the high edge today is 1.25 g (1 / 1.25 = 0.8, taken a little wider) |
| 0.37 to 0.75 g | Green | none | down to just under Mars (0.378 g), the lowest level planned for a long stay |
| 0.2 to 0.37 g | Yellow | gravity rig | too low for healthy living; a person must be able to reach heavier gravity |
| 0.03 to 0.2 g | Yellow | gravity rig and magnetic boots | the Moon (0.17 g): a standing jump rises about six times higher and the descent cannot be controlled |
| under 0.03 g | Red | tether and vehicle only (the rig and boots too) | a standing jump (about 2.5 m/s) exceeds escape speed on a body of a few kilometers |
| 1.25 to 1.5 g | Green | antigravity rig (recommended) | the high side: a light rig that takes some weight off |
| 1.5 to 2 g | Yellow | antigravity rig (required) | |
| 2 to 3 g | Yellow | powered frame (required) | the heavy kit, where the rig is not enough |
| over 3 g | Red | vehicle only | no suit or frame helps |

The gravity rig and the antigravity rig are light and easy to put on and keep on (Boss, 12-18); a powered frame is not. The Red edge stands for a rule of physics: a person flies off when the escape speed of the body is under a standing jump's speed (`sqrt(2 g R)` under about 2.5 m/s). The built edge is a fixed gravity, 0.03 g, for a body of a few kilometers; reading each body's own radius is left for later. The score reaches 0 a decade past the Red edge, as the other bands do.

## 4. The shared kit (rule C: factor, find the common factor, keep the rest)

The picture is integers. Each category's need is **factored** into its gear; the gear that appears in more than one category, or that outranks gear in another, is the **common factor**.

1. **Factor.** For each category compute its own gear, as `equipment.compute` already does per slot: the lowest item on its ladder that meets the limit (body 1 to 6, supply 1 to 4, shelter 1 to 2, radiation suit 1 to 3, frame, rig, boots, filters).
2. **Common factor.** Every item serves a set of categories (`Item.domains`, section 5.2b) and sits on a ladder. Item A **covers** item B when A serves every category B serves and A is at or above B on B's ladder (a pressure suit covers a gas-mix mask and an insulated suit; a hardened habitat covers a shielded shelter and a pressure suit's categories). The shared kit is the set of items no other item covers, taken over all categories (the greatest common cover, as the greatest common divisor is the largest number that divides both).
3. **Overall equipment** is that shared kit plus the single-category items it does not cover. It is what a person carries to stand anywhere on the world.
4. **Per category** the line lists the items of that category not covered by an Any item, with the Any items named once under Any (the display of PR 7862 lists an Any item under every non-Blue row; this changes it to once, if Boss wants).
5. **Suitability.** The overall kit's weight class sets a ceiling on Suitability: no gear, Blue; clothing only, Green; any suit or mask, Yellow; a sealed, armored or habitat-grade kit or a vehicle, Red. The ceiling is added to Suitability's existing ceiling from the five core domains (`suitability_ceiling`), so it only ever lowers it.

As built: each domain's gear is already the lowest that meets its limit and the gear nests (a body level does everything the lower ones do; a pressure suit carries its own air; a hardened habitat is one value that outranks a shielded shelter), so no item of the line is covered by another: the overall kit is the line itself, and `equipment.kit` says which of it is shared (the Any items) and which is of one domain, with the ceiling the whole kit puts on Suitability. The weight classes are in `equipment.kit_ceiling`; the human visitor's Suitability is held under it, and a species' is not (its own gear rows are not adapted to it, so at home it would carry a kit it does not need). The caps of section 2 are in `equipment.domain_caps` and apply to a species too, read from its own gear.

Worked examples (today's gear): Mars (0.6 kPa, -60 C, hardened pressure suit, dust seals, habitat recommended) shares one pressure suit across Pressure, Temperature and Air; the overall kit is that suit plus seals plus the recommended habitat, and Suitability is capped Red. A cold Earth-like world at -10 C needs cold-weather clothing alone: Temperature is Green, nothing else changes, Suitability is Green.

## 5. What it changes in the product

- **Stored output changes.** Domain colors, scores and the overall PHI-6 change for worlds the caps and the low band touch (Pressure is Yellow at best for any world that needs a mask, so such a world is Yellow overall and no longer counts as habitable), so this is a generator epoch with a golden and census refresh in the end-of-train renewal; `rescore-habitability` re-derives them from stored conditions with no regeneration. No migration: the new gravity gear is new values (3, 4, 5) of the stored `eq_mobility` column.
- **Code shape.** `equipment` imports `habitability`, so `habitability` reads the caps through a function-level import (`equipment_levels`), once per scoring (`phi4`).
- **Species.** A species' `Bands` and tech table reuse the same caps with its own limits.

## 6. Decisions of Boss (4:43 PM EST 12-18)

1. A recommended item counts as needed equipment for the Blue caps, except a recommended dust filter (card option 1).
2. The low-gravity edges of section 3 as tabled: Blue from 0.75 g, rig under 0.38 g, boots under 0.2 g (card option 1; the built rig edge is 0.37 g, see the status above).
3. Open: whether an Any item is listed once under Any or under every non-Blue row. Built: under every non-Blue row, as before.
