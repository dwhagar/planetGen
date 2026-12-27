# Where belts come from, a scatter phase, and how many Class D bodies a system needs

Status: plan (Boss asked 4:19 PM EDT 2026-10-30 and confirmed the three defaults of section 9 at 4:37 PM EDT; nothing built). No generator code changed. Asked for by Boss: (1) plan the items that make belts evolve and record on each belt where we think it came from (we know, because we made it); (2) where asteroid belts come from and what makes them; (3) whether systems need more Class D bodies given how many Sol has; (4) whether system generation needs an asteroid / dwarf planet scatter phase. Builds on `belt-evolution-and-body-ledger-2026-10-30.md` (the "ledger draft") and `reports/belt-root-cause-2026-10-30.md`.

Evidence tags: [S] read this session (arXiv abstract opened, cited); [REPO] read in the repo or measured from it; [R] recalled, not opened: the building lane reads the source before using the number, and registers a stand-in in GEN.725 (tier and tweak level) if it still cannot. The Solar System is a test target, never an input.

## 1. Short answers

1. **Origin is a stored fact.** Every belt (and outer disc) gets an `origin` cause and a `formation` record written by the generator when it is made, shown on the belt page as one sentence ("the leftover of a planet that never grew here, stirred by the giant at 5.2 AU"). The cause list is section 3.
2. **What makes a belt** is one thing in physics: a planetesimal population that did not finish growing into a planet, or was ground or scattered after. Five causes cover it (section 3). Today the generator has none of them; a belt is a 10 percent roll on a light slot.
3. **Class D:** the generator makes almost no dwarf-planet-size bodies, and it cannot make the outer ones at all. This is a real gap, but the cure is **not more Class D planets on the planet list**. It is the ledger's L1 tier of each belt and outer disc, where Sol's hundreds of 100 km to 1,000 km bodies live (section 5).
4. **A scatter phase belongs in generation**, as a step after the giants are placed and before the belts are finalised (section 6). It is the same step that tells a belt which part survives, which part becomes a scattered disc, and where the Trojans, Centaurs and resonant swarms sit.

## 2. What Class D is (my reading, stated because the docs disagree)

* **Today's definition [REPO]:** `physics/data/planet_classes.json`, row D "Small icy body": surface pressure under 10 Pa **and** water or ice at least 1 percent of the mass. Size is not in the rule. The class is derived from the finished body (epoch 121), so a Class D body is whatever small airless icy world the generator builds.
* **Older docs [REPO]:** `mass-object-class.md` and `small-bodies-composition.md` say Class D is "radius 50 to 500 km, so 100 to 1,000 km across" and "frozen hydrocarbons and ice". `tuning.PLANET_CLASSES["D"]` still carries that wording. Treat the radius as the **intended scale** and the conditions as the **rule**.
* **What can be Class D in generation [REPO]:** a planet must be at least `PLANET_MIN_MASS_EARTH = 0.1` Earth masses (Mercury is 0.055), and beyond the snow line at least `PLANET_MIN_MASS_OUTER_EARTH = 0.6016`. Lighter oligarchs are "the debris of a belt". The whole 50 to 500 km range is 1e-6 to 1e-3 Earth masses. **So no planet-list entry can be a 50 to 500 km body.** Class D appears only on (a) moons, and (b) planets of 0.1 Earth masses and up that are airless and at least 1 percent water, which is rare and is not what the class name means.
* **My reading for the redesign:** keep the conditions rule, and add that the class applies to any ledger body (belt member, dwarf planet, moon) with the same conditions. A 1,000 km icy dwarf planet and a 100 km icy moon are both D. Bodies below the dwarf-planet mass line (about 1e19 kg, section 5.2) are "minor bodies" with no class letter. Boss to confirm (section 9, question 1).

## 3. What makes a belt: the origin causes

Each cause is a rule the generator can apply and a sentence it can print. A belt can have several; the stored `origin` is the dominant one, `history` lists the rest.

| Code | Cause | Physics | Evidence |
|---|---|---|---|
| `failed-growth` | **A planet that did not finish.** Solids stall because the next oligarch would exceed the isolation mass, or a giant's growth starved the zone. | The inner disc forms planetesimals; where growth is stopped, the mass stays as a population. The planet architecture (GEN.728) already holds the chain; a gap or unfinished tail in it is a belt. | Planetesimals formed big, around 100 km and up, then the belt's size distribution has a bump near 100 km [S: Morbidelli et al., "Asteroids Were Born Big", [R3147]; Weidenschilling, [R0971] gives the same 100 km peak]. |
| `giant-stirring` | **A giant excites it.** Mean-motion resonances and the chaotic zone around a giant raise eccentricities until bodies collide with each other (grinding) or hit a planet or the star. Growth never completes, and the zone is cleared of what drifts into resonance. | Chaotic zone half-width about 1.3 a (m/M*)^(2/7) [R: [R4727]]; resonance positions a (q/p)^(2/3) [S physics]; ledger draft section 2.3. | Main belt gaps at 3:1, 5:2, 2:1 [R]. |
| `instability-depletion` | **A giant instability or migration swept it.** Jupiter's Grand Tack or a Nice-type scatter removes most of a belt and implants bodies from elsewhere. | Survival of a few percent; implants of outer-disc bodies into the inner belt. | [R4603] [R], Levison and Morbidelli, who deliver KBOs during the instability, [R2654] [S]. |
| `outer-disc` | **The cold leftover beyond the last giant.** Solids too sparse and orbital times too long to build a planet. A Kuiper-type belt. Self-stirring by its own largest bodies (Pluto-size) sets the grinding. | Kenyon and Bromley: KBOs form in a massive disc, then substantial collisional grinding and dynamical ejection [S: [R2325]]. Mass today in Sol: 0.0197 +/- 0.003 Earth masses [S: [R3538]]; 0.010 Earth masses for the classical part [S: Bernstein et al., [R0362]]. | Herschel DEBRIS: 17.1 percent of F-K stars show cold discs, most at 7 to 40 AU blackbody radius; the data fit "all stars born with a narrow belt that then grinds", with Sol's own belt near the population median, so half of stars have depleted theirs or formed less [S: [R4081]]. |
| `collisional-debris` | **The rubble of a destroyed planet** or a giant collision, one composition family, differentiated shards. Also transient hot dust. | A rare event, not a standing population. | DEBRIS: hot dust under 4 AU "likely transient events" [S: [R4081]]. |
| `captured` | A belt around a pulsar or white dwarf from a disrupted disc or scattered survivors (already used for pulsar planets). | Mass-loss destabilisation, ledger draft 2.5. | Existing repo rows. |

What makes it **go away or change** over time, already in the ledger draft: collisional grinding ([R4785], `belt_mass.py`, built but not called), Yarkovsky drift, star events (engulfment keeps the surviving outer part, mass-loss widening, companion truncation).

**Link to exoplanet evidence.** Debris around known planet hosts: 10 cool discs around 37 hosts, 29 +/- 9 percent for Sun-like hosts, consistent with the 20.2 +/- 2.0 percent DUNES rate [S: Herschel exoplanet-host sample, [R2894]]. That paper also finds more dust with lower planet masses and lower metallicity, which fits `giant-stirring` and `instability-depletion`: heavy planets sweep their belts, light ones leave them. Another paper finds no significant correlation between radial-velocity planet presence and disc properties [S, title seen only: [R4822]], so the link is weak and stays a stand-in: **use the architecture's outcome as the driver, do not impose a correlation**. The correlation then falls out of the model, and the test is whether it appears.

### 3.1 How the generator picks the cause (rule, not a roll)

Run after the planet architecture (GEN.728) has the final chain and giant history:
1. **Inner belt candidates:** every gap in the oligarch chain where the next mass step is below the isolation mass, and the zone between the snow line and the first giant. Each gets `failed-growth`. If a giant lies within the chaotic-zone ratio of the zone, add `giant-stirring`: mass multiplied by a survival factor that falls with giant mass.
2. **Instability flag:** the architecture already moves and scatters giants. If it moved a giant through the zone, apply `instability-depletion` (survival stand-in about 0.01 to 0.3, widest range until read).
3. **Outer disc:** past the last giant, always built from the disc solids out to a disc edge (stand-in), then ground by Wyatt for the star's age. Occurrence of a **detectable** cold disc is then an output, to be compared with [R4081] and DEBRIS (17 percent F-K) as a check, not an input. Where the generator already stores the GEN.787 descriptor, that descriptor becomes the outer disc's summary and the two stop being separate things.
4. **Rare cause:** `collisional-debris` at a small stand-in rate per system age tied to the system's dynamical history.
5. Write `origin`, `formation_snow_line`, and a one-line history for the belt page.

Stand-ins this section adds: survival factors, the disc edge, the stirring factor (all T2 or T3, L0 to L1 until read).

### 3.2 What a belt may hold: the cold-disk loss and the isolation cap (GEN.1261)

Two limits on the solids a stretch starts with, both before the giants act (`belt_origin._trace`):

- **Cold-disk loss.** Past the snow line only a share of the disk's solids grew into planetesimals; the pebbles of the rest drifted in. Pebbles become planetesimals at `PEBBLE_CONVERSION_PER_ORBIT` (0.01) of their mass an orbit and fall in over `1 / (0.55 Z Omega)`, with `Z = 0.01` times the star's metal ratio; the two compete, per unit of time (an orbit is `2 pi / Omega`), so the share that becomes planetesimals is `zeta / (zeta + 2 pi 0.55 Z)`, 0.22 for a solar disk (GEN.1983: it was `zeta / (zeta + 1.1 Z)`, about one half, which set a rate per orbit against one per radian and counted a 2 twice in the drift speed) and the same at every radius (both rates scale with the orbital frequency). The share multiplies the solids past the snow line of every belt; inside it the planetesimals formed in place. Stand-ins BG17 to BG19.
- **Isolation cap on a gap.** A stretch that held more solids than the isolation mass at its centre ([R2430], `formation.isolation_mass_kg` with `OLIGARCH_SEPARATION_MEDIAN` spacing and the disk's own density) would have grown the planet, so the chain would not have the gap. A gap belt's solids are the lesser of the disk's solids in it and that mass.

The belts are made of the disk the planets grew in: `belt_birth.build` takes the architecture's `disc_scatter` (0.7 dex, [R0114]), where it used the median disk.

Measured (240 F5, G2 and K2 main-sequence systems, 80 each, `reports/gen1261-belt-shares-2026-11-05.md`): the loss step cut the median present mass of an outer disk from 10 to 2 Earth masses and the isolation cap cut the largest gap belt from 3.2 to 0.6; the share of systems with a belt did not move (inner 11 percent, cold 70 percent), and the share with a cold belt of 0.1 Earth masses or more (detectable) went from 69 to 67 percent. The loss step alone does not bring the cold share to the observed 14 to 20 percent: what is left is the streaming-instability threshold, which lets only some disks make planetesimals at all.

### 3.3 Belts that touch are one belt (GEN.2196)

Boss, 12-22: if two belts share a border, or no planet's orbit separates them, they are one belt. A belt is a stretch of the disk the planets left unfinished; two stretches that no planet stands between are one stretch of that disk, however the rules that found them cut it. `belt_origin._joined` runs after the candidates are found (gaps, the tail, the outer disk, the snow-line bump, a rubble belt) and before any is traced:

- **Which join.** Consecutive candidates (nearest the star first) join when no body of the chain has its distance between the inner edge of the first and the outer edge of the second. The tail and the outer disk meet at the growth limit, so a chain that ends in a rocky planet has one belt from the tail's inner edge to the disk's edge; a snow-line bump or a rubble belt that overlaps or lies beside a stretch with no planet between joins it. A rubble belt that holds a planet's orbit of its own stays apart from both neighbours (the planet is between its sides). A gap is always between two planets, so two gaps never join.
- **What the joined belt starts with.** The sum of what the parts started with (each part with its own cold-disk loss and isolation cap, `_formed_earth`), counting once a stretch that two parts both hold. Mass is conserved: `_trace` then takes the giants' clearing and the instability from the whole stretch, weighted by the disk's own density, as for any belt.
- **Which cause it keeps.** The outer disk where one part is that (the belt that reaches past the last giant is the disk the scatter step, the debris dust and the hand-on read), otherwise the part that started with the most. The other causes are its `co_causes`, and its sentence says what it took in ("It also takes in the unfinished end of the planet chain ...", `join_text` of `belt_origins.json`).
- **Where it is drawn.** A belt of one stretch is drawn at its inner edge, as before. A joined belt is drawn at the distance with half of its planetesimals inside it (`_center_au`), so its size law (icy past the snow line), its makeup and its temperature are those of where its solids are: a tail with a disk past it holds most of its solids cold.
- **Planets from its members.** `tuning.BELT_PLANETS_PER_BELT` (ten, a cost limit) stays per belt, so a system where a tail with round bodies joined a disk promotes fewer planets than it did when the two promoted ten each.
- **Stand-ins.** None: the rule has no number. The `MIN_ASTEROID_BELT_SEPARATION` strip that GEN.1673 put between the tail and the disk is gone with it (`_spaced` is deleted, no shim).
- **What it changes.** Systems whose chain ends in a rocky planet and so had a tail and an outer disk now have one belt where they had two; the belt count drops by that many and the member lists of the two are one ledger. Generation output changes (`generation-affects: fill`).

## 4. Counting Sol, so we know what to compare to

[R] unless marked. Orders of magnitude; the lane reads the surveys.

| Population | Bodies of 100 km and up | Bodies near 400 km and up ("round" scale) | Largest |
|---|---|---|---|
| Main belt | about 200 to 250 | 4 or 5 (Ceres, Vesta, Pallas, Hygiea; Interamnia nearly) | Ceres, 940 km |
| Jupiter Trojans | about 25 to 30 | none | Hektor, about 220 km |
| Kuiper belt and scattered disc | order 1e5 [R: [R0362] fits, [R1439]; the Bernstein paper puts the classical mass "predominately in the form of ~100 km bodies", S] | roughly 15 to 20 candidates (Pluto, Eris, Haumea, Makemake, Gonggong, Quaoar, Sedna, Orcus, Salacia, Varda, Huya about 410 km [S: [R3917]]) | Eris and Pluto, about 2,300 km |
| Moons of 50 to 500 km radius | about 25 to 30 (Saturn: Mimas, Enceladus, Hyperion, Phoebe, Janus; Uranus: Miranda, Puck; Neptune: Proteus, Nereid, Larissa; others) | only a few at the top | Tethys, 530 km |
| IAU dwarf planets | 5 (Ceres, Pluto, Eris, Haumea, Makemake) | | |

The cold classical belt has **no objects of 400 km or more**; its size distribution has an exponential cutoff there [S: OSSOS, [R2288]]. The big bodies are in the excited (scattered) population, which is the point of section 6. 

## 5. Do systems need more Class D? Yes, but as ledger members

### 5.1 What the generator does today [REPO]
* No planet can be lighter than 0.1 Earth masses (0.6 beyond the snow line). Dwarf planets as planets: **zero**.
* `DWARF_PLANET` exists only as a moon-parent kind and a composition draw (`moon_composition.py`, `small_body_composition.draw_icy_body`). Nothing makes a dwarf planet in a belt or an outer disc.
* There is no outer disc at all, so the part of Sol with the most dwarf planets does not exist in any system.
* Belts carry no members, so a belt with Ceres in it is a belt with nothing in it.
* I could not run the census this session: the stellar data files (SC1 isochrones) are not on this machine, so the per-star counts of Class D from a sample run are not measured. The Class D count per system from the code above is not zero only through moons and the rare airless icy planet. The building lane takes the number from `scripts/test.py` census once the data are fetched; section 7 item 1.

### 5.2 Population model (recommended)
Do not add Class D to the planet slot loop. Draw them from the belt and disc size laws:

* `N(>D) = N100 (D / 100 km)^(-q)` per population, with the slope `q` and the cutoff from the size-law note (`small-body-size-laws.md`: main belt cumulative q 3.0 from 5 to 40 km (Ivezic's differential 4) and a steeper stand-in above, see `belt_ledger.ROCKY_LAW`; Kuiper bright slope, hot and cold from [R1439] [REPO table]).
* `N100` from the belt mass and size law, not typed in; the top body is the order statistic `N(>D) = 1` (ledger draft 3.1). Test target: main belt with 0.0005 Earth masses gives a Ceres-size top body and 200 to 250 bodies of 100 km and up; Kuiper-type with 0.02 Earth masses gives order 1e5 bodies of 100 km and up and the 15 to 20 round candidates.
* **Dwarf planet line:** a body is a dwarf planet when its mass is above the hydrostatic mass for its composition (ice about 1e20 to 1e21 kg, rock above that, ledger draft 3.2) and the orbit-clearing number is under the planet line. The count follows from the size law; **do not put a count in as a target**.
* **Class D label:** applied to every L1 body that is airless and at least 1 percent ice (conditions rule). The rocky ones inside the snow line are Class C or A by the rules the planet classes already hold, or have no letter if they are under the dwarf line.
* **What the user sees:** a rich outer disc lists tens of individual dwarf planets; a main-belt analogue lists Ceres-class bodies; a thin belt lists none. Mass is conserved.

Expected effect, order of magnitude for a Sun-like star with a Sol-like outer disc: from zero dwarf planets per system to about 5 to 20, and L1 members (the 1e19 kg and up cut recommended in the ledger draft section 11.1, rule E, cap 300) from none to tens or hundreds per rich disc. For an M dwarf the disc is lighter and the count falls with it; for a system where `instability-depletion` happened the inner belt has a few and the outer more.

### 5.3 Moons
Sol has about 25 to 30 moons in the 50 to 500 km radius range, mostly irregular captured moons and small regular ones. The moon draw already has a `captured` row. The scatter phase (section 6) is the natural source for captured irregular moons (giants capture scattered bodies); if the moon counts are low after the architecture lands (GEN.921 already tracks moons), tie capture to the same event.

## 6. The scatter phase

**Yes, system generation needs one.** Without it the outer disc would be one flat ring and there would be no reason for a dwarf planet to be on an eccentric orbit, for Trojans to exist, or for a belt to be partly emptied. Boss's idea fits the physics.

What it does, once per system, after the architecture, before belts are finalised and before validation:
1. **Inputs:** final giants (mass, a, e), their migration history, the outer disc (mass, edge) and each inner belt.
2. **Scatter fraction:** the fraction of each disc that was scattered is a function of the last giant's mass and migration extent (stand-in; Levison et al. [S: [R2654]] needs Neptune scattering and a disc truncated at about 30 to 35 AU for the observed structure). A system whose giants never moved keeps a cold disc and no scattered population; a system with a Nice-type instability makes a hot population.
3. **Outcome classes** (each a tag on a ledger member and a share of the disc mass): `cold-classical` (stays, low eccentricity and inclination, no large bodies, as OSSOS), `hot-classical`, `resonant` (3:2 and 2:1 with the outer giant), `scattered-disc` (high eccentricity, perihelion near the giant), `detached`, `centaur` (crossing the giants), `trojan` (1:1 with a giant, L4 and L5), `ejected` (leaves the system; contributes to rogue and interstellar bodies, which the generator already has).
4. **Implant:** a small share of outer bodies is implanted into the inner belt (the C and D taxon mix in Sol's outer main belt) and a share is captured as irregular moons.
5. **Write** the mass shares, the tags on the L1 draw, and one history line ("when the outer giant moved from 18 to 30 AU it scattered 82 percent of the disc").

The step is a rule over the architecture's own events; it needs no N-body run. A sparse fast check (does a drawn scattered body cross a giant's Hill sphere within the system age) can be a test, not a runtime cost.

**Where the swept mass goes (GEN.1308, built).** `belt_origin` already takes the giant's work out of an outer disk (`cleared_earth`, `scattered_earth`), so the disk's own mass is never lowered a second time. The mass it lost is shared by the two rules above that do not depend on where the swept band lies (the ejected share `1 - exp(-Theta / THETA_EJECT)`, the rest by `SWEPT_SPLIT`; `physics/swept_hand_on.py`) and handed on: the ejected part to the rogue builders (the bodies of it heavy enough to be rogue planets by the disk's size law become one `disk` loss of `StarSystem.ejected_losses`; the rest is interstellar debris, counted and not drawn), the implanted part to the inner belt nearest the disk's inner edge (`AsteroidBelt.receive`: primordial mass that is ground down with the rest of it), and the captured part to the planets, which are caught from it before the disk's own mass is touched (`irregular_moons.take_from_disks`). The scattered disk, the centaurs, the detached bodies and the trojans hold their share in `other`: no object holds it yet (the trojans have their own item). The sum of the parts is the mass the disk lost, which a test checks. Stand-ins: section 6.210 of the gap-filling plan.

**Limits to name:** no direct observation of how many other systems did this. Exoplanet evidence is indirect (debris discs at 7 to 40 AU, Fomalhaut-type narrow rings). We declare the scatter fraction a stand-in (tier educated guess from physics, tweak L1 to L3) and keep it a single registered row.

### 6.1 Built: the loss past the outermost planet (GEN.1341)

GEN.1092: the spans a giant clears from a belt come from `physics/resonance_gaps.py` (`belt_map`, the chaotic zone and the mean-motion resonance widths of the giant's mass and eccentricity at the system's age), not from constants of `belt_origin`. `belt_origin.cleared_spans` returns them for a belt stretch; `semi_major_axis_au(table, u, cleared)` draws a member's axis outside them and `AsteroidBelt.cleared_spans` carries them to the member draw. The Yarkovsky cut of that module is not applied to stored members (all are far above the cut).

`belt_origin` has a shaping cause `planet-scattering`. A system with an instability level above 0 and two giants or more lost belt mass past its outermost giant: the stretch of the disk that starts at or beyond that giant and lies inside its reach (apoapsis plus 3 chaotic half-widths) loses the share `instability x (1 - exp(-Theta / 10))`, where Theta is the Safronov number of the giant (row SX3, the escape-speed-to-orbital-speed ratio squared, [R5138] [R5139] [R5141] [R5140]). No share is tuned to the observed cold share. A system with one giant, or none, or a stretch outside the reach, is untouched. Registry rows BG20 and BG21 in section 6.97 of the stand-in values.

### 6.2 Built: a companion star cuts the disk (GEN.1451)

A star with a bound companion (`radiation_field.companions_of`) holds a disk only inside the radius where the companion's tide takes over: `physics/disk_truncation.py` takes `0.733` of the host's Roche lobe at the companion's periastron (the lobe from the fit of [R1222]), and the nearer of that and the stability limit `Star.a_crit_au` is `star_disk_limit_au`. `belt_origin.build(disk_limit_au=...)` cuts every candidate stretch there before its mass is worked out, so a belt inside a close companion holds the solids of the stretch that is left (before this, the stretch was cut after, and kept the mass of the whole disk). A lone star has no limit and gives the belts of before. The outer disk's scatter shares read the cut edge. Limits: registry rows DT1 to DT4 (section 6.250 of the gap plan): the companion's orbit as it is today, only giants clear spans (a smaller planet's chaotic zone lies inside its keep-out), and a companion's secular excitation of a belt is not built.

## 7. TODO items

| Item | What | Owner and train (best guess, can move) |
|---|---|---|
| GEN.1087 | Census of Class D and dwarf-size bodies | Aux 3, now |
| GEN.1060 | Research read (extended with the sources here) | Sources 2, now |
| GEN.1088 | belt_origin.py | Planets 1 |
| GEN.1089 | scatter.py | Core 4 |
| GEN.1090 | dwarf_population.py (retired by GEN.1092 as a duplicate of `body_status.py` and `belt_ledger.py`) | Sources 2 |
| GEN.1091 | Class D wording (docs only) | Aux 2, done: the wording is a conditions rule, stated in mass-object-class.md, small-bodies-composition.md, D-small-bodies-moons.md, unified-system-barycentre.md and the comment on `tuning.PLANET_CLASSES["D"]` |
| GEN.1068, GEN.1069 | Belt birth and storage carry the origin (lock) | Planets 1 and Sources 2, train 15 |
| GEN.1092 | Wire scatter and origin (lock) | Sources 2 with Planets 1, train 16 |
| GEN.1082 | Captured moons from the scatter step wait for the census | with GEN.921 |

The belt chain itself is in [belt-evolution.md](belt-evolution.md).

## 8. Stand-ins and tier

| Value | Tier | Tweak | Replace by |
|---|---|---|---|
| Survival factors for `giant-stirring` and `instability-depletion` | educated guess from physics | L1 | [R3681, R4603] |
| Disc edge and scatter fraction | educated guess from physics | L1 to L3 | [R2654] simulations; DEBRIS fit |
| `collisional-debris` rate | educated guess from needed output | L3 | transient-dust statistics |
| Cut for L1 members | design | L0 | Boss decision in ledger draft 11.1 |
| Dwarf-planet mass line | confident unverified | L0 | Bierson and Nimmo |

## 9. Questions for Boss (defaults taken; change on his word)

1. **Class D scope.** Default: the class stays "small, airless, at least 1 percent ice", and applies to belt members and dwarf planets as well as moons. The alternative is a new class letter for dwarf planets of belts, leaving D for moons only.
2. **Where dwarf planets live in lists.** Default: they appear on the system page as members of their belt or outer disc, not in the planet list.
3. **Scatter phase size.** Default: a rule over the architecture's events with stored mass shares, no N-body run.

## Sources
* Mass of the Kuiper Belt, [R3538] [S]
* OSSOS exponential cutoff, [R2288] [S]
* Asteroids Were Born Big, [R3147] [S]
* Towards initial mass functions for asteroids and KBOs, [R0971] [S]
* Bernstein et al., size distribution of trans-Neptunian bodies, [R0362] [S]
* Kenyon and Bromley chapter, [R2325] [S]
* Levison et al., Kuiper belt structure during the instability, [R2654] [S]
* Sibthorpe et al., DEBRIS Sun-like sample, [R4081] [S]
* Herschel exoplanet-host sample, [R2894] [S]
* Huya occultation, [R3917] [S]
* Repo: `physics/data/planet_classes.json`, `tuning.py` (PLANET_MIN_MASS_*), `composition/small-bodies-composition.md`, `architecture/mass-object-class.md`, ledger draft, belt root-cause report.

**The gas a close companion leaves (GEN.1475).** A companion inside 47 AU also hastens the dispersal of the disk's gas: about two thirds of close (under 40 AU) binaries lose their disks in under 1 Myr, against 10 to 20 percent of wide binaries and single stars ([R5225], ApJ 745, 19), and the planet occurrence inside 47 AU (+59/-23) is 0.34 of that of wider binaries and single stars ([R5220], AJ 152, 8), both read second-hand from the abstracts. The generator holds no disk lifetime to shorten; the one place gas acts is the chance a core past the critical mass finds gas left (`planet_mass.gas_outcome`). `disk_truncation.gas_survival_factor` is 0.34 for a star whose nearest companion (or, for a close pair's proxy, its two stars) is inside 47 AU and 1 for every other star, and multiplies that chance (stand-ins CD1 and CD2, section 6.264). It is the same draw as before, so a lone star or a wide pair draws exactly as it did, and the rocky planets of a close-companion star are unchanged: about 21 percent of solar-type stars lose about 66 percent of their giants, about 14 percent fewer giants and 0.8 percent fewer planets in all (`reports/gen1475-close-companion-disk-lifetime-2026-11-11.md`). Thinning the rocky planets to the same 0.34 (the whole observed occurrence) would take about 14 percent of all planets and is not built; it is Boss's call.
