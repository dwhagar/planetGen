# Giant classes I and J by composition, not mass (design, GEN.????)

Status: design, Boss chose 12-26: heavy-element share at 0.5; the old gas-dwarf class T folded into I; the letter T reused for the new rocky giant. Awaiting his read of the whole. Nothing is built, no census was run. Item numbers are placeholders ("GEN.????") until the coordinator assigns them. Numbers marked READ were read in a source this session; RECALLED means from memory and not re-opened (tier T2 until a read pass).

## 1. The order

Boss, 12-26: Class I and Class J share one size range (the lowest low and the highest high of the two today). They differ mainly by composition. Class J has a metallic hydrogen interior and takes Jupiter's and Saturn's atmosphere as its template. Class I has a rock and ice core and takes Uranus's and Neptune's as its template. Also: what are our other giant classes, and do they change.

## 2. What the code does today

| Piece | Where | Today |
|---|---|---|
| Class rows | `physics/data/planet_class_fit.json`, `planet_classes.json` | Only three giant-kind classes: T (under 10 Earth masses), I (10 to under 35), J (35 and up). The cut at 35 is a stand-in ("misplaces fewest ... 15 percent"). |
| Interior kind | `giant_interior.draw_interior` | By composition already: hydrogen-helium share under `ICE_GIANT_ENVELOPE_LIMIT` 0.5 draws `_ice_giant`, else `_gas_giant`. The design note (giant-interiors.md section 3) says so and says the class letter is not the decider (GEN.645). |
| Regime of the draw | `giant_draw.regime_of` | By mass: 20 Earth masses or less is ICE (`tuning.GIANT_NO_GAS_CORE_MAX_EARTH`), else GAS. It sets the heavy-element law, the envelope Z range (`ENVELOPE_Z`) and the ice shares. |
| Heavy-element mass | `giant_draw._heavy_mass_earth` | ICE: 0.75 to 0.95 of the mass, uniform. GAS: [R0710] law, M_Z = 14.7 + 0.09 (M - 14.7), scatter 0.66 of the prediction, held to 0.01 to 0.9 of the mass (`giant_radius.heavy_mass_earth`). |
| Mass supply | `physics/planet_mass.py` | A core that finds gas runs away to at least 30 Earth masses (`GIANT_RUNAWAY_MIN_MASS_EARTH`); one that does not stays under about 20 (`GIANT_NO_GAS_CORE_MAX_EARTH`). Nothing is drawn between 20 and 30. |
| Body type | `planet_type.py` | gas = envelope share 0.5 or more (PT2), transitional below it. The same 0.5 line. |

So three tests disagree. The class says "ice giant" by a mass cut; the interior says it by H/He share; the draw says it by a different mass cut (20). COMPUTED here from `giant_radius.heavy_mass_earth` (the law with its scatter, not the mass function): the share of GAS-regime bodies whose hydrogen and helium are half the mass or more (so draw a gas-giant interior) is 0.50 at 30 Earth masses, 0.55 at 35, 0.60 at 40, 0.80 at 60, 0.97 at 100 and 1.0 from 200. Below 35 Earth masses about half of the runaway giants have a gas-giant interior and are called class I; at 35 to 60 about 40 to 45 percent have an ice-giant interior and are called class J (the "overlap of 30 to 60" the October note names). The existing memory-note finding that 127 of 209 class I bodies held under 5 percent water (class-descriptions-vs-code, 11-12) is the same fault from the other side.

## 3. The four real planets (the templates)

| | Jupiter | Saturn | Uranus | Neptune |
|---|---|---|---|---|
| Mass, Earth masses | 317.8 | 95.2 | 14.5 | 17.1 |
| Hydrogen and helium share of mass | about 0.85 to 0.96 (RECALLED) | about 0.67 to 0.85 (RECALLED) | 0.09 to 0.24 (H/He 1.25 to 3.5 Earth masses, READ [Helled 2022, arXiv 2205.04100]) | 0.09 to 0.24 (1.6 to 4.15 Earth masses, READ, same) |
| Deep interior | metallic hydrogen with helium rain; compact core under about 6 Earth masses, possibly none; a dilute core to about half the radius, heavy elements 8 to 50 percent (READ, same) | metallic hydrogen; no compact core; dilute core to about 60 percent of the radius, 15.5 to 20.8 Earth masses of heavy elements; upper envelope Z 0.028 to 0.084 (READ) | rock core 11 to 13.3 Earth masses under a superionic then ionic water shell; no metallic hydrogen mentioned (READ) | core 13 to 15.5 Earth masses, same layers; no metallic hydrogen (READ) |
| Helium mole fraction (air) | 0.136 +- 0.005; Y 0.238 (Galileo probe, READ [arXiv 2006.13869 Table 2]) | 0.110 +- 0.020; Y 0.199 +- 0.031 (Koskinen and Guerlet 2018, READ); an older 0.033 is the outlier | 0.150 +- 0.025; Y 0.265 +- 0.031 (Voyager era, READ) | 0.19 +- 0.03 without N2, Y 0.324; 0.15 with 0.3 percent N2 (READ); poorly constrained |
| C/H against protosolar | 4.02 +- 0.98 (READ) | 8.98 +- 0.34 (READ) | 80 +- 20 (READ) | 80 +- 20 (about 72 from CH4 at 87 times solar, READ) |
| N/H, S/H against protosolar | N 2.7 to 4.5; S 3.1 (READ) | N about 3 (lower limit); S about 13, uncertain (READ) | NH3 and H2S depleted above the clouds; deep value unknown (lower limits only, READ) | same |

Reading of the table: the real planets leave a gap in heavy-element share between Saturn (about 0.2 to 0.3) and Uranus (about 0.8 to 0.9). The Solar System draws no line inside it. Exoplanets fill it ([R0710]: heavy-element share 0.5 at about 32 Earth masses, scatter 0.66). The line the code already uses everywhere else, one half of the mass in hydrogen and helium (`GAS_MIN_ENVELOPE`, `ICE_GIANT_ENVELOPE_LIMIT`, `bulk_structure.GIANT_ENVELOPE_FRACTION`), sits in that gap and is the natural cut. It is a design stand-in (T6, L0: it is Boss's PT2).

## 4. Proposed rule

**One composition number decides I against J: the heavy-element share Z_p of the whole body (all elements heavier than helium, core and envelope, over total mass).** It is already known at class time (`giant_draw` has the heavy-element mass; the stored bulk fractions give it back: metal + rock + water + ice + envelope x envelope_z).

* **Class J:** a giant (kind g) with Z_p under 0.5 (hydrogen and helium over half the mass). Its interior has a metallic hydrogen layer (the interior code already puts one in a gas-giant interior, moving the level up when pressure is short), over a dilute core and a compact core of rock and ice, or none.
* **Class I:** a giant (kind g) with Z_p of 0.5 or more, **and every body that was the old class T, the gas dwarf** (Boss 12-26: folded into I), **except the rocky ones, which are the new T** (section 7b). Its interior is a rock core, a water, ammonia and methane mantle (ionic then superionic), and a molecular envelope. **It has no metallic hydrogen layer.**
* **Same mass range:** both rows have the same mass condition, none: the floor is where giants start (the kind gate, a core of `GIANT_CORE_CRITICAL_MASS_EARTH`, 9, beyond the snow line, or any body over 20 Earth masses) and the top is what the mass law gives, the deuterium limit (the top is what the mass law gives, the deuterium limit). The mass cut at 35 goes. Composition does the work; the law makes J common at 100 Earth masses and up and I rare there (section 2: 3 percent of 100 Earth mass draws, none above 200), without a class rule doing it.
* **The old class T (gas dwarf) is retired into I** (Boss 12-26, card option 2). Its worlds are I by the kind gate, whatever the mass. **The letter T is reused (Boss 12-26) for the rocky giant** (section 7b): same letter, new meaning, so a stored T must be refilled, never read as the old gas dwarf.
* **Where the line is from:** it is the existing 0.5 of three modules; no new constant. The fit machinery needs one new quantity, `heavy_element_fraction`, with a fudge width at 0.5 from `scripts/build_fudge_table.py` (the shoulder is the width of the edge, so a body near 0.5 may be named by the neighbour, as every other edge does). It is derived from the stored fractions, no new column.

Why not "the drawn layers decide" (a metallic layer is present): the layer depends on the metallization pressure, drawn log-uniform 40 to 200 GPa (D1). A body of 30 to 60 Earth masses at the line would be I or J by that draw alone, a dice roll on a class. A rough shell estimate (P_base = G M M_env / (4 pi R^4)) puts Neptune's envelope base at about 25 GPa (under 40, no metal) and a 40 Earth mass body with 20 Earth masses of hydrogen and helium at about 90 GPa (inside the range): the layer follows the hydrogen mass, which the 0.5 line already tracks. So the composition number is the cause and the layer is the consequence; the design enforces that consequence in the interior (section 5).

## 5. What changes in the draw and the stored values

1. **The heavy-element draw comes before the regime, and the regime is read from it.** `regime_of(mass)` is replaced by `regime_of(Z_p)`: ICE if Z_p is 0.5 or more, else GAS. The order inside `draw_giant` becomes: heavy-element mass (by origin: a core that found no gas takes the 0.75 to 0.95 law, a runaway giant the [R0710] law; origin is already known as `formation.runaway`), then regime, then the envelope Z, then the radius and interior. The draw order changes, so it is an epoch change.
2. **`_ice_giant` never makes a metallic envelope.** Its `metallic_envelope` branches are removed; an envelope that reaches the metallization pressure stays molecular and mixed with ices (the real ones do not metallize; Neptune's base is about 25 GPa by the estimate above). **`_gas_giant` always has the metallic layer** (it does already; a test locks it).
3. **The class rows** drop the mass cut and the T row; I and J carry only the kind gate and `heavy_element_fraction` (I: min 0.5; J: lt 0.5). A small body with a thin hydrogen envelope (Z_p near 1) is I by the same rule. The `basis` text changes from "35 Earth masses, the cut that misplaces fewest" to the composition line. The class pages and the phrase of I ("a thick hydrogen and helium envelope over an interior of rock, metal and the ices its disk gave it") are rewritten to "a rock and ice core under a thin hydrogen, helium and methane envelope" and J's to "mostly hydrogen and helium over a layer of metallic hydrogen".
4. **Stored output that moves:** `planet_class` of giants (I and J swap by composition), the interior kind, layers and their pressures (ice giants lose any metallic layer), bulk fractions, density and the radius of the bodies whose regime flips (the radius method differs: tables for a GAS body, structure for an ICE one, GEN.1974), the envelope metallicity and so the air of the same bodies, the derived rows (descriptions, class interest). No new column.

## 6. The atmosphere templates

The air of a giant is drawn by `mixture_giant` (recipe rows f, enrichment `f5` from [R4352] and the metallicity of `giant_draw.ENVELOPE_Z`). The template is two things: the metal enrichment range and the helium share. The chemistry (clouds, quench, hydrides below 300 K) already follows.

| | Today | Template |
|---|---|---|
| Enrichment of the envelope, times the star's Z | ICE 5 to 30; GAS 1 to 8 (stand-ins, the code's own docstring says "until a source gives the law") | **J: 3 to 10** (Jupiter 4.0 +- 1.0, Saturn 9.0 +- 0.3 in C/H, READ; the range of the two). **I: 20 to 100** (Uranus and Neptune 80 +- 20, READ; the lower end kept at the old stand-in's 20 for a lighter hot Neptune, widest range wins). Tier T1 for the J anchors, T2 for I's lower half; tweak L1. |
| Helium | the host's natal share `ratios.y_envelope` for both | **J: depleted by helium rain** where the one-bar temperature is cold enough (`helium_depletion`, already built: Jupiter Y 0.234 against natal 0.27; Saturn 0.199). **I: natal to slightly enriched** (Uranus 0.265, Neptune 0.32, READ, poorly constrained): no rain, the molecular envelope keeps the natal value. Already the behaviour; a test pins it. |
| Dominant carrier | methane at cold temperatures (mixture_giant) | J at Jupiter's 1 bar (166 K): CH4/H2 about 2e-3 and the NH3 and H2S clouds; I at Neptune's (72 K): CH4 at a few percent with NH3 and H2S depleted above their cloud (the NH4SH deck): the "template" is a test, not a table. |
| Conversion check | | `ENVELOPE_Z` is a mass fraction in multiples of the star's Z, the data are C/H enrichments. At 80 times, the mass fraction is r / (1 + r) with r = 80 x 0.019 = 1.5, which is 0.6, above `MAX_ENVELOPE_Z` (0.5) and above `z_out = min(envelope_z, 0.5)` in `_ice_giant`. Slice 4 sets the conversion (a COMPUTED one, not a tuned one) and raises or documents the cap. |

**Acceptance tests (the templates as tests):** a drawn I of Neptune's mass, one-bar temperature and a Sun-like star: H2/He/CH4 within the READ ranges (He mole fraction 0.15 to 0.19, C/H 60 to 100 times). A drawn J of Jupiter's and of Saturn's mass: He mole fraction 0.11 to 0.14, C/H 3 to 10 times, NH3 and H2S present at 1e-4 order. Within the scatter the stand-ins carry, not exact.

## 7. The other giant classes, one by one

Only three classes have kind g. The review also covers the classes beside them and the types the literature names. Source for the list of theorized types: the Wikipedia list of planet types (stored copy) and the Helled review above.

| Class or type | Today | Call |
|---|---|---|
| **T, gas dwarf** (under 10 Earth masses, rock and ice under H/He) | Mass cut at 10, said to be the bound chain's critical core mass. The tuned `GIANT_CORE_CRITICAL_MASS_EARTH` is 9.0, not 10 (GEN.1396 nudge). | **Retire into I; the letter is reused for the rocky giant** (Boss 12-26). A gas dwarf is a rock and ice core under a thin H/He envelope: the same composition as I. Its description ("a solid interior of rock, metal and some ice under an air of mostly hydrogen and helium") moves into I's class text as the low-mass end. Moves: stored old T becomes I, or the new T where the body is rocky (derived refill); text, tests and class pages that name T; the T-specific pins (GEN.1939 gas dwarf count, Gas dwarf class M-strip notes) are re-pointed to I below 10 Earth masses. Cost: the "gas dwarf" name is lost as a class; it stays on the sheet as the body type (transitional) and in the class text. |
| **B, small hot world** | Terrestrial kind; B is gravity under 0.5 g, above 273 K, with air (planet_class_fit.json). Boss 10-24: B never has H/He. | **Keep, unrelated to stripped cores.** A stripped core of 5 Earth masses or more is over 0.5 g, so it is not B. (Correction: an earlier line of this doc and of the loss report sent stripped cores to B.) It lands in S (airless, 1.5 Earth masses and up), V (2 g and air) or the hot classes by its own conditions: no new letter needed. |
| **N hot dense, Q hot, X water world** | terrestrial kind, hydrogen under 30 percent etc. | **Keep.** None is a giant; X's "supercritical envelope with no ground" sits beside I (the water-rich side) and stays a terrestrial-kind water world; check at the census that a 5 to 10 Earth mass water-rich body is not also I. |
| **Hot Jupiter** | J, by composition; Sudarsky colour classes (`giant_colour.SUDARSKY_EDGES_K`) are a colour, not a class letter. | **Keep as J.** No new letter: a hot Jupiter is Jupiter's composition and the air chemistry (regime rows h1 to h5) already differs. |
| **Super-puff** (Kepler-51 b, c, d) | A planet type (`planet_type` super-puff, GEN.1343), not a class; classed as T or I by mass and composition. | **Keep.** After this change a puff over 10 Earth masses is I by Z_p, honest to its composition. |
| **Helium planet** (hot giant or Neptune that lost its hydrogen; hypothetical, GJ 436 b candidate; Hu, Seager and Yung 2015, recalled) | Helium history exists (`helium_fractionation`, GEN.1527 for sub-Neptunes). | **No class.** A flag from the loss history: the stored helium mass fraction already says it. Falls out of section 8. |
| **Chthonian planet** (a close giant stripped to its core) | Never happens: no giant is touched by loss above 20 Earth masses. | **Not a letter**: after loss it is a terrestrial-kind body named by its conditions (S, V, N, Q), section 8. |
| **Mega-Earth, soot planet, hycean** | Not giants (mass 10 or more of rock; a carbon-rich low-density small planet; a water ocean under hydrogen). | **Outside this change.** Hycean is already the stored water state `hycean`. Soot planets need the carbon-rich disk work of GEN.1268-1276; ask later. |
| **Brown dwarfs** | Not planet classes (`_brown_dwarf`, own object type). | **Keep.** The mass top of I and J is below the deuterium limit; no change. |
| **Saturn-type "dilute core" giants** | One interior kind (`gas_giant`) with a compact core present or not. | **Keep.** Already drawn (D3, D4). It is interior, not class. |

Recommendation (T since changed by Boss): **change I and J; fold T into I; keep B, the terrestrial hot and water classes; add no letters.** Candidates for a later card, only if Boss wants them: a letter for the helium planet and one for a "Saturn-type" (dilute-core) giant; neither has data to set its condition from yet.

### 7b. Recommended new class: the rocky giant

Inside class I the heavy elements are not all ice. The generator gives a giant that formed inside the snow line no ices (`_ice_shares` returns none), so its heavy elements are all rock and iron: a hot Neptune or mega-Earth, no water, no ammonia, no methane in the interior. The November class audit already found 127 of 209 class I bodies holding under 5 percent water, which the phrase "the ices its disk gave it" does not describe. Uranus and Neptune (water-rich, ices about half the heavy mass) are the template of I; the rocky ones are a different body.

**Recommendation: split I by the ice share of its heavy elements.** I keeps the ice-rich bodies (ices over about a tenth of the heavy-element mass, Uranus and Neptune and their kind). **A new class T, the rocky giant (Boss 12-26: the letter is T, just freed),** takes Z_p of 0.5 or more with the ices under that line: a rock and iron core under a hydrogen and helium envelope, the mega-Earth and the hot Neptune. The condition is one more stored quantity (ice and water share of the heavy elements, from the stored fractions). Letter: T (Boss). The line at a tenth is a T6 stand-in to be set from the census. Cost: the same refill as the main change, one more row.

Other recommendations: a helium giant (envelope helium over half, after loss) gets class H (Boss decided 12-26, section 7c); hot Jupiters, super-puffs and Sudarsky types stay J or I with the temperature on the sheet.

### 7c. Helium giants: two classes, split by core (Boss 12-26)

Boss's call (12-26): add the class now, because the generator should be realistic; and the work belongs to the redesign that builds the gravitational atmosphere loss (GEN.2213, GEN.2204), so the helium class is a rung of that loss ladder and is built there.

* **Item GEN.2224** (PR 7986; needs GEN.2213, GEN.2222 (the class ladder J, then I or rocky T, then bare core) and GEN.2204). **Letter:** H is the working name (free since GEN.2084 released H, O, P, R); the letter is chosen with Boss at build.
* **The loss law must keep hydrogen and helium separate** (hydrogen escapes first), so a close Neptune-mass giant can end with a helium-dominated envelope.
* **Split (Boss 12-26: split class H).** Free letters: on main `reserve` holds H, O, P, R, but R is claimed by the unmerged PR 7971 (GEN.2195, Boss 12-21: R is the hothouse class again, which removes R from `reserve`), and T is taken again by the rocky giant. Open PRs checked 12-26 (7971, 7919, 7838, 7980 to 7986): no other letter is claimed. Same ice line as I against T (ices about a tenth of the heavy-element mass): **rocky-core helium giant = H** and **ice-rich helium giant = P** (Boss's choice, 3:03 PM EST 12-26). **Only O is left free** after this design and PR 7971.
* **Rule:** a giant (kind g) whose envelope is helium-dominated: the helium share of the envelope's hydrogen and helium, Y/(X+Y), is 0.5 or more. New stored quantity `envelope_helium_share` (the stored `envelope_helium` over the stored envelope; it exists in the bulk fractions, `BulkFractions.envelope_helium`). Natal gas is about 0.27 and the real planets 0.20 to 0.32 (section 3), so the line is far above anything drawn without loss: it is a stand-in, T6, L0, set from what the loss law makes (the helium history of [R2839] says a planet loses at least half its envelope to reach 0.4).
* **Exclusive:** the other giant rows (I, J, T) gain `envelope_helium_share lt 0.5` so a helium giant fits only H or P, which differ by the ice share of the heavy elements, the quantity that separates I from T (the fit takes the narrower description on a tie; this makes it exact).
* **Where it comes from:** only through loss. Hydrogen leaves faster than helium in a hydrodynamic outflow, so the envelope's helium share rises as the envelope shrinks (`helium_fractionation`, GEN.1527, already follows this for sub-Neptunes). No body is H until the loss law covers giants and sub-giants, so the row is empty at first by design; the paired census counts them. Candidates in nature: GJ 436 b (Hu, Seager and Yung 2015, recalled), the hot Neptunes; a stripped white dwarf is a different object (not a planet class).
* **Air:** already differs by chemistry, no methane without hydrogen, carbon as CO and CO2, a white or grey colour; the acceptance test is that a drawn H has CO/CO2 over CH4.

### 7d. Every combination of hydrogen, helium, ice and rock (Boss, 12-26)

Axes: what the envelope is (hydrogen-dominated, helium-dominated, none), how much of the mass is heavy elements (Z_p under or over 0.5), and what the heavy elements are (ice-rich, as Uranus and Neptune, or rock-and-iron-rich, as a mega-Earth).

| Envelope | Z_p | Heavy elements | Real or physically allowed | Class |
|---|---|---|---|---|
| Hydrogen (with metallic hydrogen deep) | under 0.5 | ice-rich or rocky core (the core is a small share, the metallic layer dominates) | Jupiter, Saturn, most exoplanet giants | **J** |
| Hydrogen, no metallic layer | 0.5 or more | ice-rich | Uranus, Neptune, hot Neptunes, sub-Neptunes with ices | **I** |
| Hydrogen, no metallic layer | 0.5 or more | rock and iron, ices under about a tenth | mega-Earths, hot Neptunes formed inside the snow line | **T** (rocky giant) |
| Helium (hydrogen lost) | any | ice-rich | GJ 436 b candidate; made by loss of a Neptune-mass giant | **P** |
| Helium (hydrogen lost) | any | rock and iron, little ice | a rocky giant or hot Neptune after loss | **H** |
| Helium | under 0.5 | any | possible only for a giant that lost most of its hydrogen but kept its mass: a Saturn-mass hot giant, rare | **H** (the rule is the helium share alone) |
| Thin hydrogen, under 10 Earth masses | 0.5 or more (about 0.9 or more) | ice or rock | sub-Neptunes, gas dwarfs | **I** or **T** by the ice share (old T folded in) |
| None (bare or air only) | about 1 | rock and iron | stripped cores, super-Earths | not a giant: S, V, N, Q, etc. by conditions |
| None (bare) or a steam or supercritical water envelope | about 1 | ice-rich | water worlds, ocean planets | not a giant: **X** |
| Hydrogen with a metallic layer | 0.5 or more | any | not allowed: the hydrogen is too little and too mixed with ices to reach the pressure (Neptune's base is about 25 GPa) | none (the design forbids it) |
| Hydrogen, no metallic layer | under 0.5, below about 20 Earth masses | any | an edge: too little gas to metallize; the interior code forces a metallic layer (it moves the level up); the census counts how often | J for now; measure |

Reading: **five giant letters cover every combination that is both real and not yet a terrestrial class: J, I, T, H, P.** The two things left out on purpose: the core's make-up inside J (ice-rich or rocky, a few percent of the mass under a metallic layer, an interior fact, not a class) and the water-rich bodies with no hydrogen at all (X already). I recommend **no further class**; the one soft spot is the last row, which the paired census checks.

## 8. Fit with the giant loss rule (GEN.2204 and the loss thread, report section 6 of reports/atmosphere-loss-coverage-2026-12-26)

Boss chose to build envelope loss above 20 Earth masses (hot Jupiters can become cores) with GEN.2204. The composition class fits it directly and a mass cut would not:

* Loss takes hydrogen and helium and leaves the heavy elements, so **Z_p rises as a giant evaporates**. J becomes I the moment hydrogen and helium fall under half the mass, then a bare core when the share is under 0.2 percent (`BARE_BELOW`; Boss 10-24: a stripped core is at least 5 Earth masses), which the class rows name by its conditions as a terrestrial body (S, V, N, Q; not B, which is under 0.5 g). Two variables carry the whole ladder, the heavy-element share and the helium share of what envelope is left: J, then H where the helium share passes a half, then I (or T where the ices are few), then a bare core; with the old mass cut, a J that lost half its mass would jump to I by mass at 35 whatever it still held.
* **Order, as the loss report requires:** the loss needs the final orbit and age, so it runs in the settle pass (`planets.settle_giant` / `settle_envelope`), after the draw. The pass hands the new mass and heavy-element mass to `giant_draw.settle`, which redraws the interior from `settle_stream` and makes the air again; the class is read from the settled composition (class is last, GEN.1752). The loss reads the radius (R^4 to R^6 on the XUV branch, R^10 on boil-off) including `inflation_rj`, so the radius is set first and read at each step (GEN.1480 pattern).
* **One loss law, per species (Boss 12-26).** The giant loss is not a separate rule beside the thermal one: it is ONE law that adds, for each species (hydrogen, helium and the heavier gases separately), three channels from the same inputs: (a) the star's pull on the outer layer (Roche-lobe and tidal overflow, `roche.roche_lobe_fraction`; the Erkaev correction of the energy-limited rate), (b) the XUV- and heat-driven hydrodynamic outflow (`envelope_escape`, Kubyshkina 2018, extended past 20 and 30 Earth masses), and (c) the loss of particles that reach escape velocity at the top of the atmosphere by chance, Jeans (thermal) escape of the fast tail, already in `thermosphere` and `mixture_escape` (GEN.738, GEN.693) for the rocky families, extended to the giant families and species. Per species matters twice: hydrogen leaves first (the helium share rises, class H), and the light species are Jeans-limited at the cold top of a giant while the heavy ones are held. Channels are summed per step at the radius and exobase temperature of that step; the hydrodynamic channel replaces Jeans where the outflow is bulk (the Jeans parameter under about 2 to 3), the standard hand-off (recalled, T2; to verify). This law also replaces the draw rows d1 to d5 of GEN.2204 for rocky bodies, so one function serves rocky air, sub-Neptune and giant envelopes.
* **Interface:** a function `giant_loss.stripped(planet)` returns the mass and heavy-element mass left, or "a bare core". It uses `envelope_escape` (extended past the 20 and 30 Earth mass cut, the P1 of that report). It is not designed here; only what it must hand back is fixed.
* `settle` today only handles table-sized giants (`DrawnGiant`); an ICE-regime giant is not in it. The loss slice extends `settle` to ice-regime bodies (they are the ones that lose first, being small).

## 9. Stand-ins to register in GEN.725 (rows to add)

| New row | What | Tier | Tweak |
|---|---|---|---|
| GC1 | I against J line: hydrogen and helium half the mass (same value as PT2 and `ICE_GIANT_ENVELOPE_LIMIT`; one constant) | T6 | L0 |
| GC2 | J envelope enrichment 3 to 10 times the star's Z | T1 (Jupiter and Saturn C/H, READ) | L1 |
| GC3 | I envelope enrichment 20 to 100 times | T2 | L1 |
| GC4 | Ice giants have no metallic hydrogen layer | T7 (inferred from Uranus and Neptune models, READ) | L0 |
| GC5 | Old class T retired into I: no mass edge at 10 (the kind gate is the floor) | T6 | L0 |
| GC7 | New class P, the ice-rich helium giant: helium over half of the envelope, ices over the line | T6 | L0 |
| GC8 | New class H, the rocky helium giant: helium over half, ices under the line | T6 | L0 |
| GC6 | New class T, the rocky giant: ices under about a tenth of the heavy-element mass | T6 | L3 (set from the census) |

Existing rows reused: `ICE_GIANT_ROCK_FRACTION_RANGE` (D4.4, open), `WATER_SHARE_OF_HEAVY`, `HEAVY_FRACTION` (0.75 to 0.95; Uranus and Neptune measure 0.76 to 0.91, READ; keep).

## 10. What moves stored output (needs census and epoch; do not run one now)

* Epochs (Boss 12-26: any number of new epochs may be made; nothing goes to production until 8.1 is released and the generator fixes are in): each slice that changes the draw takes its own epoch, so slices 3, 4 and 5 need not share one. No census or epoch run until Boss says go.
* Generator epoch bump: the draw order changes (section 5 point 1). It is a **gen-lock** item and rides one train, one table and baseline PR per train.
* Paired census of the default size: giant counts by class (I and J), the share of I at 30 to 100 Earth masses (expected to fall to about 0 to 3 percent above 100), the 10 to 35 Earth mass bodies (expected: those with a gas-giant interior now J), interior-kind agreement with the class (expected 100 percent; today about 50 percent in the 30 to 60 band), radii of regime-flipped bodies, the air of I and J against the template tests of section 6.
* Tests to rewrite: the class-row tests and sweep, `test_giant_class_words`, `test_giant_dynamo`, `test_gas_giant_depth`, class pins.
* Derived refill: stored `planet_class`, descriptions and class-interest rows of every giant.

## 11. Build plan, slices (each one PR, one thread at a time, Sonnet 5.5)

1. **Docs and registry (this PR).** The design, GC1 to GC5 rows.
2. **Composition quantity and rows.** `heavy_element_fraction` in `planet_classes.json` quantities, the fudge width, the domain, I and J rows with the kind gate only, the old T row replaced by the rocky-giant T row (ices under the line, Z_p of 0.5 or more), the text. Pure rule; with the old draw it already gives class by the stored composition. Needs the derived refill only.
3. **Draw: regime from composition.** Heavy mass first, `regime_of(Z_p)`, `_ice_giant` loses the metallic branch, tests that interior kind, regime and class agree. Epoch.
4. **Atmosphere templates.** GC2 and GC3 ranges, the Z conversion and cap, the acceptance tests of section 6. Epoch (same train as slice 3).
5. **Giant loss and class H** with GEN.2204 and GEN.2213 (the loss redesign thread) (report P1): the extended envelope loss, `settle` for ice-regime bodies, the ladder J, I, bare core. Epoch 8 of bundle B7.
6. **Paired census, class sweep, golden** in the cloud, after the 8.1 build ends (Boss: no census yet).

Slices 2 and 3 are sequential; 4 can be built beside 3.

## 12. Decisions for Boss

Both answered by Boss, 12-26: (1) the deciding variable is the heavy-element share, line at 0.5; (2) Class T is folded into I.
