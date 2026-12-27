# The 8.2 onward bundles (2026-12-23)

Boss (1:06 AM EST 12-23) answered all seven cards of the replan (https://claude.ai/artifact/EaE5qpsMbeeSuZiXe9Y4Hw, "Version plan 8.2 onward: scan and replan") with option 1. This page is the bundle layer of that plan for versions 8.2 to 8.4, in the way [8-1-bundles-2026-12-22.md](8-1-bundles-2026-12-22.md) is for 8.1: bundles are labels, not items, so no new item ids were needed. Each bundle merges alone with its own paired census and, where stored output changes, one epoch; the golden and Earth analog baseline is renewed once per version that changes generated output, in that version's last generation bundle. A version bumps only on Boss's word and only after SEC.33 and TEST.261 report clean; physics and generator work come first inside a version and before every population item; no backward-compatibility shims.

The bundles are named C1 onward to keep them apart from 8.1's B1 to B16. Item ids are the ones in [TODO.md](../TODO.md); the version files hold the rows.

## What the seven cards decided

1. GEN.1930 (separate star and planet streams) moved into 8.1 bundle B12, which already redraws the galaxy once.
2. GEN.389 goes back to 9.4 with its chain (GEN.380 to 387); 8.1 keeps GEN.111, GEN.157 and GEN.209.
3. GEN.1917 and GEN.1922 moved into 8.1 bundle B8b beside GEN.1916.
4. The settlements and population chain moved into 8.4: POP.16, POP.29, GEN.798, DB.103 to DB.106, GEN.774 and POP.25 to POP.28 left 8.2; POP.30, POP.31, GEN.799, MAP.312 and API.50 left 8.3.
5. GEN.864 and GEN.865 (sentient life per life class) moved into the 8.2 generator tail (C1); the 9.5 version retired.
6. Version 8.3 stays as a small version, "The moving galaxy, shown".
7. VIEW.4, API.17, OPS.16 and OPS.17 were restored in TODO.md under the same ids; VIEW.2, VIEW.3, GEN.95 and GEN.537 retire as split (GEN.537 became GEN.538 to 540). The eight shipped rows (NAV.4, NAV.56, UX.144, MAP.416, 418, 420, 421, 422) left the version files. GEN.1292 moved from later to 8.2 C7.

Two things the filing had to settle because the approved plan did not hold together at item level: VIEW.46 moved from 8.3 to 8.2 C7, because GEN.1292 needs it and no item may need a later version (8.3 is 7 items, not 8, and 8.2 is 80, not 81); and POP.17 (the first settlement item) needs POP.30 (the population simulation), so C15 is split in two: C15a, the population simulation and resource scan, builds before C14, and C15b, the resource pages and console look, after it.

## The bundles

| Bundle | Items | Needs | Output | Census, epoch |
| --- | --- | --- | --- | --- |
| C1 Generator tail (5) | GEN.1927, GEN.1849, GEN.1466, GEN.864, GEN.865 | 8.1 B16 (golden renewed once, there) | Yes | One paired census per slice, one epoch (GEN.864 and GEN.865 change sentient draws) |
| C1b Derived fields and flavor (5) | GEN.1434, GEN.1438, GEN.1435, GEN.1436, GEN.349 | 8.1 B9 (GEN.570, 571 Quantity); the GEN.1430 data file is on main | No (GEN.1435 off equals absent) | Changed-file tests |
| C2 Fictional materials, default off (21) | GEN.1408, GEN.1409, GEN.1410, DB.116, ADM.143, API.42, API.49, GEN.1411, GEN.1412, GEN.1413, GEN.1414, GEN.1415, DB.117, UX.293, ADM.144, ADM.145, ADM.146, ADM.147, ADM.155, TEST.699, DOC.110 | C1 | Only for galaxies that turn it on | TEST.699 proves off equals absent, so no epoch on default galaxies; one migration (DB.116, DB.117) |
| C3 Accounts, roles, invitations (the headline) (15) | USR.26, USR.28, USR.3, USR.5, USR.4, USR.6, USR.2, USR.1, USR.27, USR.12, USR.14, USR.8, USR.11, API.6, ADM.139 | SEC.32 (merged); the settings page and Owner tier from 8.1 | No | Security audit first |
| C4 Bookmarks and the signed-in interface (10) | UX.45, UX.46, UX.47, UX.48, UX.92, USR.7, UX.179, UX.206, API.36, PERF.134 | C3 | No | Browser tests |
| C5 Sensor view (10) | UX.273, MAP.394, MAP.395, MAP.396, UX.286, UX.287, TEST.629, DOC.107, MAP.141, MAP.156 | none | No | Browser tests |
| C6 Console look foundation (3) | UX.130, UX.131, UX.265 | none (UX.130 brief needs Boss approval) | No | Contrast tests |
| C7 Sky foundations (11) | VIEW.4, VIEW.6, VIEW.8, VIEW.11, VIEW.12, VIEW.13, VIEW.26, VIEW.39, VIEW.40, VIEW.46, GEN.1292 | 8.1 B12 (GEN.115 for VIEW.46) | No | Unit tests; VIEW.46 and GEN.1292 move no stored value |
| C8 Update records and pages (3) | DB.57, GEN.1293, MAP.216 | 8.1 B11, B12 | DB.57 migration | Changed-file tests |
| C9 Map layers (3) | MAP.193, MAP.235, MAP.307 | 8.1 B12 | No | Browser tests |
| C10 Console look tables (1) | UX.132 | C6 (UX.131) | No | Contrast tests |
| C11 New worlds (4) | GEN.358, GEN.360, GEN.362, GEN.363 | 8.1 final | GEN.358 yes, the rest is drawing code | Paired census and epoch for GEN.358 |
| C12 Regions and change plans (6) | GEN.302, MAP.212, ADM.59, ADM.60, ADM.61, ADM.82 | none (foundations for 8.6) | No | Changed-file tests |
| C13 Storage foundation (12) | POP.16, POP.29, GEN.798, DB.103, DB.104, DB.105, DB.106, GEN.774, POP.25, POP.26, POP.27, POP.28 | C11 | New tables, no draws yet | One migration set |
| C15a Population and resource scan (5) | POP.30, POP.31, GEN.799, MAP.312, API.50 | C13 | Yes (head counts, resource scores) | One census |
| C14 Settlements (17) | POP.17, POP.18, POP.19, POP.20, POP.21, POP.47, POP.22, POP.23, POP.40, POP.41, POP.42, POP.43, POP.44, POP.45, POP.46, DB.110, TEST.381 | C13, C15a (POP.17 needs POP.30), GEN.864 | Yes, new rows fixed until 9.2 | One census, one epoch |
| C15b Resource pages and console look (3) | TEST.386, UX.223, UX.268 | C14, C15a | No | Browser tests |

Version of each bundle: C1 to C7 are 8.2 (80 items), C8 to C10 are 8.3 (7 items), C11 to C15b are 8.4 (47 items).

## Items by bundle

### C1 Generator tail (5), version 8.2

- GEN.1927: Research: Sector-Lite, probed sectors that store what a full fill needs and make only the stars now
- GEN.1849: Free brown dwarfs leave the rogue planet rows for a star-like table
- GEN.1466: Galactic tide and passing stars on the outer edge of a system: the local galactic field sets the Oort-type cloud, the outer limit and the stability of very wide companions
- GEN.864: Sentient life per life class: sentient species and civilizations draw from the life class scores of a world
- GEN.865: Sentient life draws from the life classes, so every sentient world is rated for the kind of life that built it

### C1b Derived fields and flavor (5), version 8.2

- GEN.1434: Derived sky and clock fields from physics: gravitational time dilation, the host's sky size, the eclipse calendar and the solar-lens focus distance
- GEN.1438: Flavor tree tests: classless gates, quantities exist, every line reachable, coverage per life class and scope, order independence, plain words, settings pruning
- GEN.1435: Ancient works setting: tag the derelict, wreck, megastructure and signal lines (57 of 82) and a per-galaxy on/off choice at galaxy planning, on the same screen and storage as the fictional materials setting
- GEN.1436: Natural signal resolution: sensor readings for unknown-origin signals that resolve to a cause (pulsars, giants with volcanic moons, masers)
- GEN.349: API output and stored-column readers take Quantity; the grep test fails on a hand-written conversion factor; the old helpers are removed

### C2 Fictional materials, default off (21), version 8.2

- GEN.1408: Fictional materials part 1: the fiction table (the four fictional materials only: Kyber crystal, Solar crystal, Aurora crystal and Tritanium; each with its kind, default inclusion and default name)
- GEN.1409: Fictional materials part 2: name rules (a custom name per material, allowed characters, length, uniqueness, and the fallback to the default name)
- GEN.1410: Fictional materials part 3: the settings object and its config default (per-material include flag and custom name)
- DB.116: Fictional materials part 4: the galaxy_fiction table and the plan write (the chosen settings are stored with the galaxy at generation time; migration)
- ADM.143: Fictional materials part 5: the Generate page fields, the CLI flags and the docs table for the per-material setting and custom names
- API.42: Fictional materials part 6: read routes for a galaxy's fiction settings and the galaxy page line
- API.49: Default system settings as a JSON file format: the inputs a user can set when a system is created (for example the kind of star to look for)
- GEN.1411: Fictional materials part 7: the biomass index (the gate for the three life-gated crystals)
- GEN.1412: Fictional materials part 8: the material label resolver (shows the custom name, or the default, or nothing when the material is off)
- GEN.1413: Fictional materials part 9: the crystal occurrence stage (draws where Kyber, Solar and Aurora crystal occur; takes the epoch)
- GEN.1414: Fictional materials part 11: the crystal rows and their GEN.725 registry rows
- GEN.1415: Fictional materials part 12: Tritanium rows and the reduced-body ore law
- DB.117: Fictional materials part 10: the per-body rare-material table (migration)
- UX.293: Fictional materials part 15: pages, body JSON and the search filter show the included materials with their chosen names
- ADM.144: Fictional materials part 17: edit custom names after generation
- ADM.145: Fictional materials admin page A: list the four materials with default state and name from config.json and the galaxy's stored state
- ADM.146: Fictional materials admin page B: set the config.json defaults (on or off and default name per material) through the settings writer, with backup and audit
- ADM.147: Fictional materials admin page C: show how many bodies hold each material
- ADM.155: Default recipe as a JSON file with a "Set as default" button, a reset-or-hot-update prompt when the shipped default changes, and every recipe stored as a named JSON file with its creator
- TEST.699: Fictional materials part 19: the toggle invariance and off-equals-absent suite (a galaxy with a material off is identical to one made without it)
- DOC.110: Fictional materials part 20: reference docs and help for the setting

### C3 Accounts, roles, invitations (the headline) (15), version 8.2

- USR.26: Roles in sessions, API keys and route guards; the Owner rules; the accounts CLI
- USR.28: Account tokens: one issue-and-redeem library for invite, first-password, reset, email-change and owner-transfer links
- USR.3: SMTP settings in the admin config
- USR.5: Email loop for setting and resetting passwords
- USR.4: Invite-only sign-up by unique link
- USR.6: Owner transfer
- USR.2: Accounts with roles: user, moderator, admin and Owner
- USR.1: User accounts
- USR.27: Admin Users page: list accounts, promote, demote, disable and delete
- USR.12: Permission catalogue and one `can()` check: user, moderator, admin and Owner as data
- USR.14: Move every route, page and command from "is admin" checks to permission checks
- USR.8: Every signed-in user can generate a one-off system
- USR.11: A "home" field on user accounts: where the Galaxy Map zooms to when it opens
- API.6: User-level API keys, owned by the account that created them, that can read but not upload
- ADM.139: In the admin console, an option to look at and reset manually edited items that were generated (8.2)

### C4 Bookmarks and the signed-in interface (10), version 8.2

- UX.45: Bookmark management
- UX.46: Wiping the galaxy wipes the bookmarks
- UX.47: A bookmark manager: list, rename, sort, group and delete
- UX.48: Charted regions as bookmarks that frame and outline the region
- UX.92: A Bookmark button for planets, moons and belts
- USR.7: A user-level interface with bookmarks
- UX.179: Sitemap entries and an Open Graph image for object pages (optional, can wait)
- UX.206: Link-preview (SEO and social) images for pages with a rendered image or map view are a cached snapshot of that view
- API.36: Optional: a region_names search table and a "Go to" box, refilled when the naming key changes (regions chain, step 6)
- PERF.134: The admin page shows the tile cache and can clear it: tiles per level, bytes, built and visited counts, the build queue, and clear and build-now actions

### C5 Sensor view (10), version 8.2

- UX.273: Sensor (Rendered) view for every item: a rendered picture of the selected item, painted from its stored properties and Object ID seed
- MAP.394: Map info panel: selecting an object on the Galaxy, Sector or System Map opens its Sensor view in the info panel
- MAP.395: Sensor pictures for the kinds with none: belt as a grain field, comet nucleus with coma and tail, rogue planet as a cold world with internal heat
- MAP.396: Sensor pictures for systems and for sectors, regions, galaxies and clusters: a top-down orrery plate and a star-field and gas patch from stored counts
- UX.286: Sensor view: a dotted line through the middle of a planet, moon or star along its axis of rotation, read from the stored spin axis and axial tilt
- UX.287: Sensor view: magnetic field lines drawn for a planet, moon, star or neutron star from its stored field strength and dipole orientation, when it has a field
- TEST.629: Browser test: every kind in the property sheet shows a Sensor view on its page and in the map info panel, with the readout line and the estimate label where an input is not stored
- DOC.107: Docs: the Sensor view (what it shows for each kind, the estimate labels, the API route) in the help and the design notes
- MAP.141: Context around the selection: faint neighbours, and the sectors above and below
- MAP.156: View one layer or a range of layers top-down from the galaxy view, as a secondary option

### C6 Console look foundation (3), version 8.2

- UX.130: Console design brief: colours, type, panel shapes and iconography, approved by Boss
- UX.131: Console tokens, type and base template in both themes
- UX.265: Look and theme preference: a look (cockpit, chart, phosphor) times a theme (system, light, dark), stored on the account and in the browser, chosen in Preferences and the gear menu

### C7 Sky foundations (11), version 8.2

- VIEW.4: Constellation names in the name generator
- VIEW.6: Settle the handedness of the generated galaxy before mapping real sky coordinates
- VIEW.8: A dust model for the sky: the galactic extinction law and `nebulae.extinction_av`
- VIEW.11: Photometry library: apparent magnitude, bolometric correction, blackbody colour and the extinction law
- VIEW.12: Sky catalogue: the stars an observer sees, with direction, brightness and light-time
- VIEW.13: Galactic band: the glow of the unresolved stars and dust along each line of sight
- VIEW.26: System sky S7b: a one-off command for sectors charted earlier: build the sky tiers on demand (Generate console and CLI)
- VIEW.39: System sky S21 (optional): aberration of the observer's motion, default off
- VIEW.40: System sky S22 (optional): cross-fade between the Galaxy Map's stars and the sky at the system, after the continuous zoom
- VIEW.46: The dust layer's thickness comes from the galaxy potential's vertical force (GEN.115) and the 40 pc floor goes
- GEN.1292: The central molecular zone as a gas ring in the dust model: the ring of galaxy.core_gas (GEN.282) adds its extinction toward the galactic centre (later)

### C8 Update records and pages (3), version 8.3

- DB.57: The update records what it moved: a replace-each-run table of previous and new positions
- GEN.1293: The orbital update runs registered steps: another domain (population, politics, trade) registers a step that receives the galaxy time step dt and a named draw stream, and the run calls them in a fixed order
- MAP.216: Admin page of the objects that moved in the last update, with the movement vector and a map ghost of the old position

### C9 Map layers (3), version 8.3

- MAP.193: Show every object's axis of rotation, direction of rotation and axial tilt
- MAP.235: Superbubbles as a registered Galaxy Map layer: a toggle, a hover name and radius, and a key row
- MAP.307: Stations and facilities become points of interest: interest reasons for the map mark and its menu filter

### C10 Console look tables (1), version 8.3

- UX.132: Console look for buttons, form fields and tables, by tokens only

### C11 New worlds (4), version 8.4

- GEN.358: GEN.94's rules and the four exotic-environment additions reach planet formation
- GEN.360: Asteroid fields and belts render from their uid: one seeded generator in a shared asteroidfield.js for dust, rocks and heroes
- GEN.362: Rocks are instanced meshes in chunks with three levels of detail, within a frame budget
- GEN.363: Belt bodies move on the GPU: the vertex shader solves Kepler from per-instance elements

### C12 Regions and change plans (6), version 8.4

- GEN.302: A region object: a sphere, box, shell, band, wedge or set of sectors, and the systems and phenomena inside it
- MAP.212: A region selection tool on the Galaxy Map and the Sector Map, for admin actions
- ADM.59: Change plan store: save, load and list plans, and mark them stale
- ADM.60: Apply, undo and audit a plan: one job, one activity-log entry per operation
- ADM.61: Edits survive repair and regeneration: replay the journal after a sector is rebuilt from its seed or from parity
- ADM.82: Unit finalizer: validate a system or sector, write it in one transaction, correct only a clashing name and derived columns, or reject with reasons

### C13 Storage foundation (12), version 8.4

- POP.16: Design: settlements and nation-states on a planet with a technological civilization (the tech gate, nation count and dominance laws, the city size law, the city to nation draw, space ports), with the sources and stand-in tiers
- POP.29: Design: the world population simulation from habitability scores and the trade routes between spaceports (partner selection, hop runs, the global route list, the map filters, the nearest-route query)
- GEN.798: Design: resource locations (what counts as a valuable resource, how a belt, field, giant or icy body is scored, the sources and the stand-in tiers)
- DB.103: Storage for nation-states and cities: tables, Object IDs, column units and the migration
- DB.104: Storage for a government's territory: homeworld system, growth state and a territory history, ready for 9.2 to make it dynamic
- DB.105: Storage for world population and the global trade route list: tables, Object IDs, column units and the migration
- DB.106: Storage for resource locations: grade, mass estimate and score per resource for belts, fields, giants and icy bodies, with column units and the migration
- GEN.774: Settlement draw streams: the named draw.py streams for nation count, dominance, city sizes, city names, city positions and the city to nation assignment, and their stand-in registry rows
- POP.25: Option: how many space-faring governments the galaxy has (a number, or natural), on the Generate page, the CLI, the API and the stored plan
- POP.26: Generate toward the requested number of space-faring governments by tilting the odds that a species becomes space-faring (nothing forced, nothing cancelled), homeworlds spread apart, and report what came out
- POP.27: Territories of several worlds and sectors: every government's homeworld is inside its territory, a government that really reaches only its own system holds one system and the page says why, and the check is a test
- POP.28: Show the governments: the option and result on the Generate page and galaxy page, a government page with its worlds, systems and sectors, and the territories overlay legend

### C15a Population and resource scan (5), version 8.4

- POP.30: World population simulation from habitability scores: population, carrying capacity and growth state for every world with a civilization, as its own command and galaxy stage
- POP.31: Population on the pages and API: world population, capacity and share of capacity on the planet, species and polity pages
- GEN.799: Resource scan: compute the grade, mass and score of every resource for belts, fields, giants and icy bodies from their stored composition, as its own command and galaxy stage
- MAP.312: Resource locations become points of interest: interest reasons for valuable asteroid belts and fields, icy bodies and giants, each with its own row in the map menu filter
- API.50: Default planet settings as a JSON file format: the inputs a user can set for the planets of a created system

### C14 Settlements (17), version 8.4

- POP.17: Which worlds get settlements: the tech gate and the planet inputs (habitable land area, carrying capacity) for a species whose civilization is dated
- POP.18: Nation-states on a planet: how many, their land shares, names, governments, power and which are dominant
- POP.19: Cities: the capital and the ten largest cities of a planet, their populations, names and positions on land
- POP.20: Cities belong to nation-states: a probability draw weighted by city size and nation dominance, with the capital in the dominant nation
- POP.21: Station and space port scatter: orbital stations, space ports and starbases placed for each nation and polity from the tech gate, as stored facilities
- POP.47: Station and vessel places are physics-checked: a station or ship is placed only in orbit inside the stable fraction of the body's Hill radius, at a Lagrange point, in a belt or at rest at a point in a frame, and an unstable orbit is refused
- POP.22: The settlements stage: its own command, its place in the galaxy run and the rescan rules
- POP.23: Pages and API for nations, cities and ports: the planet page sections, nation and city pages, species and polity links
- POP.40: Species traits take radiation tolerance, pressure and air tolerance, thermal range and day length from the homeworld (G1, step 1)
- POP.41: Facility ratings (health, housing, maintenance, resources) read the host's dose, pressure, air and temperature (G1, step 2)
- POP.42: Facility need and upkeep read the equipment kit the host requires (eq_body_*, eq_rad_suit*, eq_gas_filter, eq_co2_scrub, eq_dust, eq_supply*, eq_shelter*, outside_hours) (G1, step 3)
- POP.43: Settlement and facility pages say why: the species traits and the host's dose, air and kit behind each rating (G1, step 4)
- POP.44: Register the facility constants (_WEIGHTS, FACILITY_HOST_RICHNESS, FACILITY_KIND_SIZE, FACILITY_RATING_*) in the GEN.725 registry with tier and tweak level (G6, step 1)
- POP.45: A facility's richness reads the host's stored composition and resource scores instead of a per-type constant (G6, step 2)
- POP.46: Politics constants as settings and registry rows: the reach cap (100 ly), the hysteresis margin, the contested ratio, the cohesion gain and loss, the split threshold and the city growth spread, each with tier and tweak level in GEN.725
- DB.110: Storage for dynamic politics: the journal table (what, old value, new value, cause, step number), lock flags on polities, nations and cities, and a cohesion column on polities, with units
- TEST.381: First live test pass of nations, cities and ports on a generated galaxy, before the 8.4 stamp

### C15b Resource pages and console look (3), version 8.4

- TEST.386: First live test pass of the resource locations on a generated galaxy, before the 8.4 stamp
- UX.223: Resource pages: belts, fields, giants and icy bodies show their resources, and lists, search and the API filter and sort by resource and score
- UX.268: Console look on panels, dialogs and the one status chip (with its symbol or word), by tokens only

## The other versions, unchanged internally

- 8.5 Courses around gravity wells (29), 8.6 Edit everything (32), 8.7 Help and console look (17): dependency notes only. 8.5 phase 1 (saved courses) needs C4 (USR.7); phase 2 uses the evaluator GEN.198 (8.1 B4b) and the halo and satellite switches GEN.538 to 540 and 620; phase 4 (trade routes) needs C15a. 8.6 uses the change-plan library from C12 and the roles from C3; its 22 ADM items build as five bundles: approval and locks, specification forms, editors that make plans, regeneration, and civilization edits (ADM.130, 131 and 133 need C14). 8.7 is documentation and three look layers and can run beside 8.6.
- 8.8 Deep sky (13): GEN.209 left for 8.1 B14. GEN.239, 246, 248, 249, 255 and 256 add stars or clouds, so they share one census and one epoch.
- 8.9 Remote build (29): recipes and the upload chain (API.10 to 19, 29, 30, 34) first, then OPS.16 and OPS.17 (restored) with the backup, restore and repair chain (ADM.88 to 91, DB.42, OPS.55, TEST.180, DOC.56).
- 9.0 (17): proofs and the headline first, then the view from a planet (needs C7), then the gravity map, which reads the 8.1 cell table (MAP.443).
- 9.1 (12): waits on spakr's API; DOC.118 and DOC.119 cost nothing and can go out as soon as API.43 and 44 exist. 9.2 (12) needs C14, C15a and the 8.1 engine. 9.3 (6) needs 8.5's vessel storage (DB.111, NAV.77). 9.4 (15) is Galaxy types, with GEN.389 back in its chain; it has its own galaxy epoch and golden renewal. 10.0 (11) needs 8.6 and C3. Later (13): GEN.1292 left for C7 and GEN.157 left for 8.1.
- 9.5 retired: GEN.864 and GEN.865 moved to C1.
