# planetGen Roadmap

## How to use this document

This file tracks **open work only**. Finished work is not listed here:
`CHANGELOG.md` and git history are the record. For how things work today,
read the code and the reference docs (`src/stellarObjects/schema.sql` and
`docs/reference/database-schema.md` for the schema, `docs/reference/api.md` and
`docs/reference/html-interface.md` for the web interface,
`docs/design/galaxy/galaxy-coordinate-system.md` for galaxy geometry).

Each open item says what's wrong (the observed symptom), where to start
looking, and what "done" means, so it can be picked up cold. Items with
open questions for Boss state the default taken; the work can start on
that default.

### IDs

- Every item has an ID made of its category and a number, `CAT.N`, for
  example `MAP.16`. The number is a plain count within the category,
  like the database schema version: the first item in a category is
  `.1`, and each new item, subitem or bug takes the next number. There
  are no deeper levels (no `MAP.2.1`); an item's place in the tree is
  shown by indenting it under its parent, not by its ID. The categories
  are in the table below.
- IDs are permanent. Nothing is renumbered, and an ID is never reused.
  When an item ships, delete it here (the changelog is the record) and
  describe the change in the PR's `changes/` note; its ID stays taken. A
  finished item that still has open subitems stays as a checked line so
  its subitems keep their place.
- A new ID is one more than the highest ever issued in its category,
  finished items included.
  [plan/todo-number-map.md](plan/todo-number-map.md) lists every ID
  issued so far and the next free number in each category. It also maps
  the old running numbers (1 to 111, used until 2026-10-01 in the
  changelog, commits, PR titles and older docs) and the dotted tree IDs
  used briefly on 2026-10-01 (such as `MAP.2.1.1`, in PRs #189 and
  #190) to these IDs.

### Where new work goes

- A new feature is a new item, or a subitem (indented under the item it
  extends, with its own next number).
- A bug is a subitem of the item whose feature it breaks, marked
  "(bug)". A bug in something with no item here is a top-level item in
  its category, marked "(bug)" (for example UX.15).
- Everything Boss reports from live observation of the running app is a
  bug, never a feature or an enhancement (Boss, 8:44 PM EDT 2026-10-22):
  file it as a bug item marked "(bug)", whatever the wording (a layout
  note, a name, a missing control, a slow stage, an implausible number).
- The project is in early alpha (Boss, 2026-10-15 5:27 PM EDT): the
  current database schema is not a constraint on any item. Redesign
  tables, columns and layouts as the work needs, with one migration or a
  fresh galaxy.

### Sources and stand-ins (Boss, 8:16 PM EDT 2026-10-29, full build in 8.1)

- Physics found in research still wins: a primary source that has been
  read beats everything below it.
- A secondary source (a paper that cites a paper, a review, a table in
  another work) is accepted by default. Hand-tuning is the alternative
  when nothing is built, so a secondary value is better than a tweak.
  Label it 2ND-HAND in the registry row and name the citing work; if the
  primary is read later, the primary replaces it.
- A stand-in is fine where a value is needed and no source gives it, as
  long as it is indexed and registered in the stand-in registry (GEN.725)
  with its tier and tweak level (L0 to L4), so later research can replace
  it. An unregistered constant is the only thing not allowed.
- This relaxes how strictly a thing must be sourced before it is built,
  not how stable the generator must be. The earlier rules still hold:
  verified wins over unverified, two verified sources in doubt means the
  newest, two in question means the widest range, nothing fixed from the
  Solar System or the Milky Way.
- Where an older item says a source must be verified first, that a
  stand-in is not allowed, or that a physics piece waits for a version
  after 8.1, the newer rule wins and the item is read with this change.

### Investigation log

- Every test or investigation on an item gets a dated comment on its goal issue, whether it fixes, fails or cannot reproduce (Boss, 2026-10-16,
  11:48 PM EDT: "I want to keep issues having a running history of what we do and why"). A bug that could not be reproduced, or that needs
  more information, is flagged so in the item (a "Status" line) and in a comment headed with the item ID and the words "Could not reproduce"
  or "Needs information", giving the date and time in EDT, what was run (the number of runs, the load, the inputs), the result, and the
  failure text needed next time. The comment is the history; the item says only the latest status.
- A goal issue with an item that waits on information (a Boss answer, a research request, a new sighting) carries the yellow `Needs Information`
  label and a comment that says what is needed and why (Boss, 2026-11-07, 1:44 PM EST). The TODO thread keeps it current: the label comes off
  when the last such item on that issue is answered or closed.

### Links

- This file is the only place that links an item to its design document,
  on its own line under the item:
  `Design: [docs/design/x.md](design/x.md), section N`. Design documents
  don't list item IDs.
- The version files in [plan/](plan/) are the other place that lists
  item IDs: each version file has a table of its items per thread and
  phase (see "Plan: versions" below). File a new item into one thread's
  table of one phase in the same PR, and delete its row when it ships.
- Code tags cite the ID: `TODO(MAP.16): what to do here`. Grep
  `"TODO(MAP."` for an area, or `"TODO(MAP.16)"` for one item.
- `changes/` notes, PR titles and commit messages cite the ID, for
  example "Galaxy Map: stages (MAP.16)".

### Categories

| ID | Covers |
|---|---|
| UX | Web pages, the site shell, menus, page content |
| MAP | Galaxy Map, Sector Map, System Map |
| NAV | Navigation and travel (NAV page, courses, speeds) |
| GEN | Generation and physics (stars, systems, phenomena, galaxy model) |
| PERF | Speed, caching, bulk generation and parallel work |
| DB | Schema and migrations |
| API | The JSON API |
| ADM | Admin tools: editing, overrides, Generate page |
| SEC | Security |
| TEST | The test suite itself: new tests, test infrastructure, CI test jobs |
| USR | User accounts |
| OPS | Installers, hosting, CI, releases |
| DOC | Documentation and project process |
| VIEW | The view from a planet |
| POP | Population and politics |

## Background

The long-term goal is a fully populated galaxy (every sector, system,
planet, moon and belt) stored in MySQL and browsed through a web
interface served from Apache. The original roadmap phases are all done:
object-graph serialization, the relational schema and migrations, CLI
tools writing to the database, lazy galaxy-scale generation from a
density skeleton, and the Flask API (`src/html/api/`) with server-rendered
pages served by the same app (`src/html/web/`): Galaxy, Sector and System
maps, search, NAV, admin auth and wiki publishing.

## Plan: versions

Boss (2026-10-01 23:53Z) asked for the open work to be planned in
phases, with this file as the master and index. Phase 0 (every bug and
the groundwork) was finished on 2026-10-09 and is now version 8.0. Boss
(2026-10-16, 1:07 PM EDT) rebuilt the tiers as a version map: one version
per release, one plan file per version, starting at 8.1, which is the old
Phase 1 we were building. A version has one or more phases (Boss, 1:09 PM
EDT: one version can have several phases when there is too much, with a
logical breakdown), each with a theme and its build threads. Every open
item below is in exactly one thread of one phase of one version, and a
blocker is done in the phase before: in an earlier position of its own
thread, in an earlier phase of its version or in an earlier version; the
threads of one phase are independent work trees that lanes can build side
by side. Each version file gives the goal, the phases with their themes,
the threads with their order and prerequisites, and any open questions;
[plan/notes.md](plan/notes.md) keeps the research notes, the files
several items share and the judgment calls, and
[plan/release-roadmap.md](plan/release-roadmap.md) holds each version's
headline, what it needs and the ideas not yet filed. The whole-sphere work
(GEN.233 onwards, the phenomena catalogue and the fill) has its own plan,
[plan/intergalactic-space-plan.md](plan/intergalactic-space-plan.md). This
file keeps each item's full text. A new item goes into a version file's
table in the same PR that files it.
When an item ships, its row leaves the version file and is copied into
[plan/progress-ledger.md](plan/progress-ledger.md) in the same PR: the
progress bar on every version of the version plan counts finished items
from that ledger (Boss, 2026-10-16), and the build fails if a retired
item has no row there.

| Version | Plan | Headline |
|---|---|---|
| 8.1 | [version-8-1-zoom-and-scatters.md](plan/releases/version-8-1-zoom-and-scatters.md) | Infinite zoom and the new generate scatters |
| 8.2 | [version-8-2-accounts-and-invitations.md](plan/releases/version-8-2-accounts-and-invitations.md) | User accounts, bookmarks and API keys, with the foundations for later versions |
| 8.3 | [version-8-3-moving-galaxy.md](plan/releases/version-8-3-moving-galaxy.md) | The moving galaxy |
| 8.4 | [version-8-4-new-worlds.md](plan/releases/version-8-4-new-worlds.md) | New worlds and the first settlements |
| 8.5 | [version-8-5-courses-around-gravity-wells.md](plan/releases/version-8-5-courses-around-gravity-wells.md) | Courses that bend around gravity wells |
| 8.6 | [version-8-6-edit-everything.md](plan/releases/version-8-6-edit-everything.md) | Edit everything |
| 8.7 | [version-8-7-console-and-help.md](plan/releases/version-8-7-console-and-help.md) | Full help for all pages |
| 8.8 | [version-8-8-deep-sky.md](plan/releases/version-8-8-deep-sky.md) | Deep sky objects |
| 8.9 | [version-8-9-generate-anywhere.md](plan/releases/version-8-9-generate-anywhere.md) | Remote build |
| 9.0 | [version-9-0-composition-and-atmosphere-colour.md](plan/releases/version-9-0-composition-and-atmosphere-colour.md) | Composition, atmosphere colour and the view from a planet |
| 9.1 | [version-9-1-wiki-integration.md](plan/releases/version-9-1-wiki-integration.md) | The game's manual, linked |
| 9.2 | [version-9-2-politics-and-territories.md](plan/releases/version-9-2-politics-and-territories.md) | Politics and territories |
| 9.3 | [version-9-3-ships-and-stations.md](plan/releases/version-9-3-ships-and-stations.md) | Ships and stations |
| 9.4 | [version-9-4-galaxy-types.md](plan/releases/version-9-4-galaxy-types.md) | Galaxy types |
| 9.5 | [version-9-5-life-classes.md](plan/releases/version-9-5-life-classes.md) | Life classes and sentient life |
| 10.0 | [version-10-0-roles-and-permissions.md](plan/releases/version-10-0-roles-and-permissions.md) | Roles and permissions |
| later | [version-later-future-features.md](plan/releases/version-later-future-features.md) | Future features (not scheduled) |

Version 8.0 is the finished Phase 0 and has no file. Version "later" holds
possible future features that belong to no version yet (multiple
galaxies).

Version: the next revision is 8.1 (Boss, 2026-10-09 18:12Z: no 8.1 until
Phase 1 is complete; Phase 1 is now version 8.1). Boss (23:07Z) put the
fly-through Galaxy Map (MAP.146 and MAP.147 to MAP.155) into it as the
main feature that earns the 8.1 bump, and on 2026-10-16 (1:07 PM EDT) added
the new generate scatters, accurate galactic generation and scattering
including the halo (GEN.301), as the second 8.1 headline. 8.1 is complete
only when all its phases are done; until then every release stays on 8.0
(`REVISION_HOLD` in `scripts/bump_version.py`), and the TODO thread flips
the hold when Boss declares it complete.

Headline features (Boss, 2026-10-16, 1:07 PM EDT): 8.1 infinite zoom
(MAP.146) and the new generate scatters (GEN.301), 8.2 user accounts with
sign-up by an email invitation only an admin can send (USR.1), 8.3 the
orbital update system (GEN.105), 8.5 courses that bend around gravity wells
(NAV.59), 8.6 edit everything (ADM.57), 9.0 phase 2 the view from a planet (VIEW.18),
with the gravity map (MAP.167) as the third phase,
10.0 roles and permissions with user edit requests and moderators
(USR.25, Boss 1:43 PM EDT). 9.0 composition and the atmosphere colour (GEN.421, Boss,
11:25 PM EDT: the seminal feature of 9.0; 11:58 PM EDT: composition of every
body, star and atmosphere is its joint headline, with the radiation derived
from it, and the building blocks go down to 8.1; everything planned for 9.0 before
split between 8.9, the backups chain and the sky data, and 9.1, the view
from a planet, 11:26 PM EDT); multiple galaxies is a possible future
feature. Boss (5:44 PM EST on 2026-11-05) approved 8.7 (Full help for all pages), 8.8 (Deep sky objects, with every rare-star item kept in it) and 8.9 (Remote build, with the backup chain; the sky research moved to 8.2 as foundations of the view in 9.0). Boss (5:36 PM EST on 2026-11-05): the main features of 8.2 are user accounts, bookmarks and API keys, and the rest of 8.2 is the foundations for later versions (the tile caching, the gravity grid, settlements). Boss (5:31 PM EST on 2026-11-05) folded 9.1 into 9.0: the view from a planet
(VIEW.18), the gravity map (MAP.167) and the dynamic population and trade
are now phases 2 and 3 of 9.0 (the dynamic population and trade moved to 9.2 at 6:00 PM EST on 2026-11-05), and 9.2 onward keep their numbers. Reorganized (Boss, 5:15 PM EST on 2026-11-05) against the open
items: 8.4 is now New worlds and the first settlements, and the gravity map
(MAP.167, the third phase of 9.0) is built across 8.2 (grid foundations
MAP.383 to MAP.386, PERF.72, PERF.243), 8.3 (GEN.198, GEN.199, MAP.387,
API.24), 8.5 (the Sector and System Map layers MAP.168, MAP.169, UX.94) and
9.0 (the parent and the optional Galaxy Map layer MAP.170); nothing of it
lands in 8.1. A
headline feature carries a `Headline: VERSION (name).` line in its item;
`scripts/build_todo_docs.py` reads it and shows, in every plan page, each
headline with all the open items it needs in build order. Every release in
CHANGELOG.md opens with a **Headline:** line (Boss, 2026-10-10); the TODO
thread adds one to each newly stamped release.

Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
"Apply all 29", as the coordinator reported it): the "position N of M"
numbers are dropped from every owner line that cited the lane assignment
of 2026-10-17, 10:06 AM EDT (105 owner lines); the lanes report
/mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md holds the
order, and the TODO owner lines no longer repeat it, because the numbers
there disagreed with the report's rows after its revisions.

Boss's list of 2026-10-01 23:53Z (`new todos.txt`, with research notes;
the files are in the project's shared files under `todo-tasks/research/`)
became these items:

| # | Boss's item | ID |
|---|---|---|
| 1 | Store every sector's backfill level (-1, lowest L_sun, 0) | GEN.44 (done, PR #425) |
| 2 | Rogue planets after systems and phenomena; expanded rows span the table | UX.24 (done, PR #487) |
| 3 | Rogue planet gas giant vs terrestrial probability | GEN.45 |
| 4 | Rogue planet octant and a map symbol link | UX.25 (done, PR #490) |
| 5 | Edit and admin buttons as a button menu | UX.26 (done, PR #558) |
| 6 | Rogue planets dim, barely noticeable | MAP.82 |
| 7 | "Mark Rogue Planets" keeps its highlight while on | MAP.83 |
| 8 | Rogue planets smaller unmarked, bigger and clickable marked | MAP.84 |
| 9 | System and nav buttons in one row, nav folding into a menu | UX.27 |
| 10 | Icons instead of words on buttons (investigate) | UX.28 (done, PR #490) |
| 11 | Star names at most two words | GEN.46 (done, PR #370) |
| 12 | Every comet's type shown with a link | UX.29 (done, PR #487) |
| 13 | Planet information without the Markdown render | UX.30 (absorbed into UX.105) |
| 14 | System edit as a quick menu, not a long panel | UX.31 |
| 15 | Planet rows show class only | UX.32 |
| 16 | Filter phenomena by type and class | UX.33 |
| 17 | No nebulae being created | GEN.47 (done, PR #419) |
| 18 | 3D galaxy, arc pick, no sector lines (other galaxy-map items edited to match) | MAP.85 |
| 19 | Filled sectors translucent, colored by their stars; blocks averaged | MAP.86 (done, PR #432) |

Done before this plan: the bug round (MAP.17 to MAP.19, MAP.26, MAP.37,
MAP.43 to MAP.51, UX.15, UX.16, UX.19, UX.20, ADM.9), login security
(SEC.1, SEC.20 to SEC.28), the database-call work (PERF.6, PERF.12 to
PERF.17), parallel generation (PERF.7, PERF.8), the round Boss set at
14:41Z (PERF.5, UX.13, UX.14, MAP.15, MAP.30, MAP.2, GEN.23, PERF.3,
PERF.4, PERF.9, PERF.10, ADM.5 to ADM.8) and the OPS, ADM and TEST
build of the evening.

## UX: Web pages

Boss's UX reference for this section is "Responsive Web Design
Standards" (Boss's notes of 2026-10-01; a copy is in the project's
shared files at `ux-standards/`). The rules from it that apply here:
size classes by width (compact under 600 px, medium 600-839, expanded
840-1199, desktop 1200+), not by device; viewport media queries only for
the top-level frame and container queries for everything inside it; on
medium and wider screens a menu must not stretch across the screen like a
phone's; text columns capped at 45-75 characters, but a map or canvas may
use the full width; touch targets at least 44-48 px on coarse pointers
(`pointer: coarse`), smaller is fine for a mouse; spacing and type sized
with `clamp()`.

- [ ] **UX.43 A visual design built like a pilot's starmap and navigation console**
  Boss (2026-10-07 11:47Z): "All design elements should be built from
  the ground up to look like, as much as possible, a starmap and
  navigational system that a space pilot might use." Done: a design
  brief (colours, type, panel shapes, iconography) approved by Boss,
  then the base template and shared components restyled to it in both
  themes, with contrast and reduced motion kept.
  Research (2026-10-09, map-ui-and-frontend-libraries.md): reuse the
  rating chip and palette for the habitability tiers so the site has one
  status component. Add the measured token table
  (map-ui-and-frontend-libraries.md section 3.3) as the starting brief,
  the rule that pairing every colour with a symbol, word or shape is
  part of done, and "B612 Mono or the system monospace stack for
  readouts, tabular figures" (open question for Boss, default: self-host
  B612 Mono for numbers and designations only); `--line` is a new token
  beside `--border`. Selection and caution are both amber, by aviation
  custom and never in the same place (default: accept).
  Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
  chunks and shared work): this item is now the umbrella and is done
  when its subitems are: UX.130, UX.131, UX.132. UX.43 is a
  Boss-approved design brief followed by a restyle of the base template
  and every shared component in both themes, with contrast and reduced
  motion kept.
  Scope after the review (2026-10-16 review): this item is the umbrella
  of the design brief Boss approves (child a), the tokens, type and base
  template in both themes (child b) and the look of the shared
  components (child c).
  Boss decision (5:54 PM EST on 2026-11-05): Glass cockpit is the
  default look; the Chart room and Phosphor looks are selectable
  (UX.265, UX.266, UX.267, TEST.623).
  Prerequisites: UX.130, UX.131, UX.132, UX.266, UX.267, TEST.623, UX.268, UX.269, UX.270.

- [ ] **UX.45 Bookmark management**
  Boss (2026-10-07 11:47Z): "Bookmark management system." Today
  bookmarks are kept per browser by `bookmarks.js` (NAV.40). Done when
  its subitems are.
  Prerequisites: none.

  - [ ] **UX.46 Wiping the galaxy wipes the bookmarks**
    Boss (2026-10-07 11:47Z): "When a galaxy is wiped all bookmarks are
    wiped too." Done: bookmarks are stamped with the galaxy seed, and a
    page load that finds bookmarks for another seed (after a reset or
    new galaxy) drops them; a test covers it.
    Research (2026-10-09, map-ui-and-frontend-libraries.md): change
    "stamped with the galaxy seed" to "seed plus a per-wipe instance id"
    (system ids restart after a wipe, seeds can repeat); `galaxy_shape`
    has no `created_at` or instance column, so the item needs a small
    migration.
    Needs the saved-list store, which holds the galaxy instance stamp
    that this item compares (2026-10-16 review).
    Prerequisites: none.

  - [ ] **UX.47 A bookmark manager: list, rename, sort, group and delete**
    Done: a Bookmarks page listing every bookmark with its kind and
    place, where each can be renamed, grouped, sorted, opened on its map
    and deleted, and the list can be exported and imported as a file.
    Research (2026-10-09, map-ui-and-frontend-libraries.md): add import
    validation (size, count, kind whitelist, same-origin relative `url`
    only; `bookmarks.js` `urlOf` returns `entry.url` unvalidated into an
    `href`) and a move up / move down path (WCAG 2.5.7); drag and drop
    optional.
    Scope after the review (2026-10-16 review): the Bookmarks manager
    page over the saved-list store (sort, group, open on its map, export
    and import with validation, move up and down).
    Prerequisites: UX.46.

  - [ ] **UX.48 Charted regions as bookmarks that frame and outline the region**
    Boss (2026-10-07 11:47Z): "Clusters of contiguous generated content
    gets added to a system bookmark which will zoom in as close as it
    can to see all sectors in the group and highlight the shape of the
    region specifically." Done: every contiguous group of charted
    sectors gets a system bookmark (kept up to date as sectors are
    charted) that opens the Galaxy Map fitted to the group with its
    outline highlighted.
    Research (2026-10-09, map-ui-and-frontend-libraries.md): regions are
    server-derived (`GET /api/galaxy/regions`), not localStorage;
    contiguity is face adjacency (open question for Boss, default:
    sectors touching only along an edge or corner are not contiguous);
    the outline is the coplanar-merged edge set.
    Scope after the review (2026-10-16 review): a system bookmark per
    region kept up to date, framing the region and highlighting its
    outline; the grouping and outline come from the endpoint of MAP.190,
    so this item needs MAP.190.
    No grouping or API of its own: the bookmark per charted group (kept
    up to date as sectors are charted) and the highlighted outline on
    open, from the library of MAP.190 (2026-10-16 review).
    Boss (2026-10-16, 7:24 PM EDT): dislikes the outlined blocks marking
    charted space and wants colour and opacity highlighting instead, so
    the region highlight here is a fill (the same as MAP.238), not an
    outline.
  Decided (Boss, contradiction sweep card, tapped 7:26 AM EDT 2026-10-21
  and "Drop it", as the coordinator reported it): MAP.190 no longer
  returns an outline edge set, so the highlight here is only the fill
  (as MAP.238) from the region's sectors and bounding box; the
  "coplanar-merged edge set" outline text above no longer applies.
    Prerequisites: UX.47. Related: MAP.237.

- [ ] **UX.92 A Bookmark button for planets, moons and belts**
  Foundations lane 1 (2026-10-10, after NAV.8, PR #1095): bookmarks
  cover star systems only today. Add a Bookmark button on each body's
  anchor on the system page, so a planet, moon or belt can be
  bookmarked; the bookmark's link target is /object/<ref>, which
  redirects to the system page and the body's anchor. Done: a body can
  be bookmarked and listed in the bookmark manager (UX.47) with its
  kind; a test covers it. Small. Phase 2 unless Foundations lane 1 says
  otherwise.
  Prerequisite: UX.45. Related: UX.47.

- [ ] **UX.115 Interface update: every page and control works with the spherical grid, 96-bit IDs, the new phenomena and the region queries (stage after the sphere and generation stages)**
  Boss (2026-10-16, 12:52 AM EDT): "also we need to run an interface
  update on everything once this is done so all the controls work
  properly, then run the ADM update chain since our admin pages need
  desperately to be streamlined and fixed, they aren't very usable."
  Done: after the sphere and generation stages finish, an audit walks
  every public and map page (Galaxy Map, Sector Map and sector page,
  System Map and system page, planet, moon and belt pages, phenomena and
  nebula pages, search, nearby, navigation and courses, bookmarks,
  account, help, API pages) and, for each control, checks it against the
  spherical address (shell, band, wedge), 96-bit object IDs (inputs,
  URLs, copy and paste, display width, bookmarks, search), the new
  phenomena, scatter rows, satellites, clusters and wanderers beyond the
  disk, and the region queries (NAV.45, NAV.60, NAV.61); the result is a
  page-by-page list of controls with working, broken or missing, and
  every defect is filed as an item or fixed in the same pass when it is
  a one-line fix. The open map, navigation and interface items of the
  Interface queue (the MAP, NAV, UX and API items) finish before the
  audit starts, so it checks the finished pages. Queued, not started:
  Interface and Quality stay idle until the sphere and generation stages
  finish (Boss, 12:27 AM EDT) unless Boss says earlier.
  Owner: unassigned (was Lane 12) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Prerequisites: NAV.61.
  Related: UX.114, MAP.207, MAP.121, API.26, NAV.60.
  TODO, 2026-11-29: owner now Lane 14. The control sweep (TEST.168, PR 7598) found only the slow belt members (PERF.293, fixed). Still to audit: map pointer controls at region scale, region-query layers with thousands of regions, and the phone placement of the mini map (reports/ux115-audit-2026-11-29/audit.md).

- [ ] **UX.130 Console design brief: colours, type, panel shapes and iconography, approved by Boss**
  Split from UX.43 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). A design note in docs/design (with
  its README row in the same PR) that fixes the pilot's-console look:
  the measured token table of map-ui-and-frontend-libraries.md section
  3.3 as the starting brief, `--line` as a new token beside `--border`,
  B612 Mono or the system monospace stack for readouts (default:
  self-host B612 Mono for numbers and designations only), selection and
  caution both amber but never in the same place, the rule that every
  colour is paired with a symbol, word or shape, and the habitability
  tiers reusing the rating chip so the site has one status component.
  Done: the note, with a mock page in both themes, approved by Boss.
  Boss decision (5:54 PM EST on 2026-11-05): the brief is approved as
  the Glass cockpit look (cyan interactive, amber selection and caution,
  dark space chrome, B612 Mono for numbers and designations); the Chart
  room and Phosphor looks stay available to users as selectable looks,
  each in light and dark.
  Boss decision (5:55 PM EST on 2026-11-05): moved to 8.2 with the
  preference plumbing (UX.265) and the tokens (UX.131) so the console
  look begins early and 8.7 is not one lump.
  Prerequisites: none. Related: UX.43.

- [ ] **UX.131 Console tokens, type and base template in both themes**
  Split from UX.43 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Put the approved brief into the base
  template and the token files: the colour and `--line` tokens for light
  and dark, the monospace readout type and its self-hosted font, panel
  and frame shapes in the shell, reduced motion kept. Done: base.html
  and the token files use the brief, a contrast test (the project
  checker) passes on both themes for every token pair, and nothing
  outside the shell changes shape yet.
  Boss decision (5:54 PM EST on 2026-11-05): build the tokens as a look
  (cockpit, chart, phosphor) times a theme (system, light, dark), with
  cockpit as the default look; this item builds the cockpit look and the
  structure, and the other two looks are UX.266 and UX.267; the
  preference plumbing is UX.265 (8.2).
  Boss decision (5:55 PM EST on 2026-11-05): moved to 8.2 beside UX.265
  (the look and theme preference), so every later look is a token layer.
  Prerequisites: UX.130. Related: UX.43, UX.265.

- [ ] **UX.132 Console look for buttons, form fields and tables, by tokens only**
  Split from UX.43 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Restyle the shared components onto
  the tokens of child b: buttons and form fields, tables, panels and
  dialogs, the one rating and status chip (with its symbol or word), the
  icon sprite and the map controls' chrome, each with a visible
  non-colour cue. Done: every shared component uses the tokens, the
  browser layout and colour tests pass in both themes, reduced motion is
  honoured, and a before-and-after screenshot of the main pages is
  attached.
  Boss decision (5:54 PM EST on 2026-11-05): restyle by tokens only, so
  the Chart room (UX.266) and Phosphor (UX.267) looks are stylesheets
  and need no component change; the browser colour tests run for all six
  combinations (TEST.623).
  Boss decision (5:55 PM EST on 2026-11-05): the console work is spread
  across versions: this item is now buttons, form fields and tables only
  (8.3); panels, dialogs and the status chip are UX.268 (8.4), the icon
  sprite and the maps' chrome are UX.269 (8.5), the admin pages are
  UX.270 (8.6); the Chart room and Phosphor layers (UX.266, UX.267) and
  the six-combination tests (TEST.623) come last in 8.7.
  Prerequisites: UX.131. Related: UX.43.

- [ ] **UX.134 Generate page: the galaxy type shows what the seed drew and can be pinned**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The create-galaxy form shows "Galaxy type: auto
  (drawn from the seed)" with a list to pin spiral, barred spiral,
  lenticular, elliptical, irregular or dwarf; pinning fixes the family
  and never a size or count. After creation the page shows the drawn
  family, the stellar and halo mass and the family's main numbers. Done:
  a browser test pins each family and sees it in the stored shape; auto
  shows the drawn one; the field macro (UX.125) and the help text name
  every option; the limit sliders of UX.116 are unchanged.
  Outlines (Boss, 2026-10-16, 9:00 PM EDT): the pin list and the
  drawn-family read-out show each family's outline from UX.135 beside
  its name, so the user sees roughly what the model looks like before
  creating the galaxy.
  Lands in the Start a new galaxy task of the admin control suite: needs
  ADM.110 (done, #2498).
  Update (TODO thread, 2026-10-21): Boss (6:46 PM EDT) asked for a Shape
  selector now, unfilled: GEN.608 adds the lever-table row (key `shape`,
  flag `--shape`) and the dropdown with one entry, Spiral, in 8.1. This
  item then fills that same dropdown with the families and their
  outlines; it does not build a second control, and the pin flag is
  `--shape`.
  Prerequisites: GEN.389. Related: UX.116, UX.125,
  DOC.13, ADM.110.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **UX.137 The Generate page, the settings and the command line set the halo and the satellite galaxies switches, each through its own command, and say what they are**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." Done: the Generate page and the
  settings page show the two switches as two controls (both default
  off), each with a one-line plain explanation that halo and satellite
  galaxies are separate, each running its own command (GEN.539, GEN.540)
  as a step; turning one on offers the commands that will run (the step
  list, with its estimate); turning one off says that nothing is deleted
  and nothing stored is hidden; the command line and the API set them
  through the same commands. Owner: unassigned (was Lane 12) (proposed).
  Owner: the admin redesign thread (Boss, 2026-10-21, 6:01 PM EDT;
  thread 'Admin pages redesign (2026-10-21)'). This replaces any earlier
  owner line on this item (it was Lane 12's, free; Lane 12 confirmed 6:02
  PM EDT as the lane reported; the row stays in 8.5). Needs the Generate
  tasks it lands in: ADM.110 (Start a new galaxy) and ADM.111 (Scatter),
  per the admin control suite report.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  the halo control also offers the halo reach (a value with L, pc, kpc
  or Mpc, default the 262 kpc ceiling) and shows the expected rows and
  time before it runs; the satellite control is on or off only; turning
  one off says that generation stops and nothing stored is deleted or
  hidden (card 7); a switch is disabled with the reason for a galaxy
  below the halo threshold or with no satellites in its draw.
  Prerequisites: GEN.539, GEN.540. Related: GEN.539, GEN.540, UX.116,
  ADM.110, ADM.111.
  Pending detail (Boss, 2026-10-21, 9:26 PM EDT, a sub-option to the
  switch decision, "admin should have the ability to switch off halo's
  to a made galaxy but it would be destructive and actually remove them
  from the database and make all halo cells invalid addresses"): the
  halo control offers the destructive removal as a separate, confirmed
  admin action, distinct from the non-destructive switch-off, showing
  what will be deleted; the specifics wait for the design thread's
  report.
  Decided (Boss, 2026-10-21, 9:26 to 9:29 PM EDT, cards 9 to 11, section
  "Sub-option to card 7" of
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  the admin page offers "switch off and remove" as one chained action
  for the halo and for the satellites (a separate removal command
  underneath, GEN.620): a Review step lists the counts of generated
  rows, facilities and hand edits that will go, a typed database name
  confirms, a backup is offered first, and it runs as a queued job; this
  replaces the pending detail above.

- [ ] **UX.138 Pages, symbols and descriptions for the new rows: moons of wanderers, free brown dwarfs as stars, unbound comets**
  Part of GEN.550 (Boss's request, 2026-10-17, 11:19 and 11:21 PM EDT as
  the coordinator relayed). Design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md (the design thread 'Unify star-like objects (2026-10-17)'; now docs/design/architecture/unified-star-like-objects.md, approved by Boss's eight cards on the design draft, taps 11:28 to 11:31 PM EDT, 2026-10-17, as the coordinator relayed (each the draft's recommended option)). Owners are Boss's card D7. U12 of the draft. The class pages, the
  map symbols (a moon of a rogue is new; the 'Mark Rogue Planets'
  setting and the rogue display follow the new rows) and the
  descriptions for what U4, U8, U9 and U10 produce; GEN.446's text for
  stars, surfaces and small bodies covers the composition sentences. Do:
  a rogue planet page lists its moons, a free brown dwarf reads as a
  star, an unbound comet page shows its size, composition and activity.
  Done: each new row has a page, a symbol and a description in every
  output, with the representation audit TEST.159 counting them. Owner: proposed, not assigned by D7 (the draft proposes the interface lane), 8.4 phase 4.
  Standing rules for the whole chain: NO FIXED CONTENT (nothing copied
  from the Solar System or the Milky Way), the database schema is not a
  constraint, no backward-compatibility shims, every draw through the
  one wrapper `util/draw.py` (GEN.56), every recalled source verified by
  a lane before use under the standing source rules, and any change to a
  drawn value bumps the generator epoch (OPS.56 rule).
  Prerequisites: GEN.558. Related: GEN.550, GEN.446, TEST.159.
  Prerequisite GEN.559 lifted (TODO, 2026-11-12): moved to 8.2 under Boss's 9:19 PM EST plan; this item does not wait for it.

- [ ] **UX.143 A dedicated page for every kind of item: star, planet, moon, belt, comet, each phenomenon, nebula, cluster, system, sector and region, reached from its Object ID**
  Boss, 2026-10-21, 6:12 PM EDT, as the coordinator relayed (8.2):
  "there should be a 'view' button to view a dedicated page for every
  possible item with detailed information on that specific item". Today
  there are pages for a sector (`/sector/<id>`), a system
  (`/system/<id>`), a phenomenon, an uncharted star and phenomenon, a
  class, a polity and a species, and `/object/<ref>`
  (src/planetgen/web/system_pages.py) resolves some object references.
  Do: one registry of every object kind the site draws or lists (the
  kinds of the object index, DB.79: star, planet, moon, belt, comet,
  asteroid field, each phenomenon type, nebula, cluster, system, sector,
  region), one route that takes the 96-bit Object ID and renders that
  kind's page, and one detail template per kind with the detailed
  information of that item (all stored and derived facts in plain words
  with units from the unit registry, no fixed content, the description
  text), so nothing the maps can select is without a page. Done: a test
  fails for any kind in the registry without a page; every kind's page
  renders for a generated example and for an unknown ID (a clear
  not-found page); the page shows the item's name, kind, ID and facts;
  the docs list the routes. Phase: 8.2 phase 2. Owner: unassigned (was Lane 12) (the
  coordinator, about 4:08 AM EDT 2026-10-22 as the lane reported, after
  Lane 12 went idle; filed from Boss's 8.2 design notes, 6:10 and 6:12 PM
  EDT 2026-10-21). Order inside Lane 12's queue: UX.143 first (MAP.254
  and UX.144 both need its pages), then MAP.254, then UX.144. The Admin
  redesign lane builds the admin shell and header palette (ADM.92,
  ADM.118) and does not touch the item pages or the viewers' info box;
  if both change the shared header layout, whichever merges second
  rebases.
  Progress (Lane 12, UX.143 part 1 merged as #2432, about 5:35 AM EDT
  2026-10-22 as the lane reported): stars, planets, moons, belts and
  comets have /object/<ref> pages, with the registry
  `item_pages.page_kinds()` held equal to `objectref.KINDS` by a test;
  sector, system and phenomenon references still go to their own pages.
  Open for the later parts: facility pages, and nebula, region and
  cluster pages (not in the reference kinds yet). Lane 12 does MAP.139
  with MAP.254 next as one PR.
  Progress (Lane 12, relayed 12:52 PM EDT 2026-10-22 as the lane's clock
  reads, with #2485): still open are the facility pages (a facility is
  not in the reference registry) and the cluster and region pages.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 12
  held it before; this replaces any earlier owner line).
  Plan (6:20 PM EST on 2026-11-05): moved from 8.2 to 8.8 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): not a foundation of anything; it fits the deep sky
  pages and takes load off 8.2.
  Prerequisites: none. Related: DB.79, UX.141, MAP.139, UX.144, MAP.254.

- [ ] **UX.179 Sitemap entries and an Open Graph image for object pages (optional, can wait)**
  Boss's ask, 12:43 AM EDT 2026-10-24 (message
  cmsg_01RuNTFUNB92A8cm5CbojQAi4dRxcfhF9DdeTRzuf3HXzq): planet and star
  details move out of the dropdown into a dedicated page; the sector
  contents become summary tree lists (stars, planets, moons) tree-linked
  to their parents; every thing gets a dedicated details page that shows
  its rendered example, property table and paragraph text. Filed from
  the design draft design-drafts/object-detail-pages-2026-10-24.md
  section 4 (label D12) at 12:47 AM EDT. Web, API and docs only: no
  generator change, no epoch, no migration, no wipe. Version: 8.2,
  Decided (Boss, 1:30 AM EDT 2026-10-24, card B1: D12 stays in 8.2). Owner: the
  Detail pages lane (a new lane, to be started; check nobody started it
  first). Do: sitemap entries and an Open Graph image for object pages.
  Optional; belongs to 8.2. Done: the sitemap lists the object pages and
  a shared link shows the image.
  Research (2026-10-09, Image split out): The image half is now UX.206
  (Boss, 8:19 PM EDT 2026-10-24): the Open Graph image is a cached
  snapshot of the page's rendered view or map view. This item keeps the
  sitemap entries.
  Prerequisites: none.

- [ ] **UX.206 Link-preview (SEO and social) images for pages with a rendered image or map view are a cached snapshot of that view**
  Boss, 8:19 PM EDT 2026-10-24 (message
  cmsg_01RuNTFUNB92A8cm5CbojQAiHAYnXa7XwrhJHvc3pY8X4j, relayed by the
  coordinator): "new TODO for v8.2, SEO image thumbnails for pages that
  involve a rendered image or map view should be a snapshot of that map
  view, cached as needed so it doesn't have to regen it each time."
  Version: 8.2. This is the image half of UX.179 (sitemap entries and an
  Open Graph image for object pages): UX.179's image becomes this
  snapshot. Do: for every page that shows a rendered image or a map view
  (the galaxy map, a sector, a system map, a planet or moon render, a
  star), the `og:image` and `twitter:image` tags point to a snapshot of
  that view, rendered once and cached on disk (keyed by the page, the
  view and the build or epoch that changes the picture, so a changed
  world or a new render re-renders it and nothing else does), served
  with long cache headers, with a size that link previews accept (about
  1200 by 630); a page with no rendered view keeps the site default
  image from ADM.44's SEO settings. The first request for a missing
  snapshot renders it once (a queued job, never inside the page request)
  and serves the default image until it exists; the admin page lists the
  snapshot cache beside the tile cache (PERF.134) and can clear it.
  Done: a test fetches a planet page and a sector page and finds an
  og:image URL that returns a PNG or JPEG of the view; a second fetch
  does not render again (cache hit); changing the object invalidates
  only its snapshot. Owner: the Detail pages lane (with UX.179), after
  it starts; overlaps the 8.2 tile cache work only in the cache
  directory and the admin listing, which this item reuses. Related:
  UX.179, PERF.134, ADM.44, MAP.158.
  Prerequisites: UX.179. Related: UX.179, PERF.134, ADM.44, MAP.158.

- [ ] **UX.223 Resource pages: belts, fields, giants and icy bodies show their resources, and lists, search and the API filter and sort by resource and score**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" The object pages of belts,
  fields, giants and icy moons gain a Resources section (a table of
  resource, grade in percent, mass in kg or tonnes, difficulty and
  score, absent resources hidden), a resource score in the at-a-glance
  table, and the explanation of how it was worked out; the belt, planet
  and moon lists and the search page gain filters and sorting by
  resource kind and minimum score (with UX.214's score filters); the API
  returns the same fields. Done: pages and lists for a sample galaxy and
  a browser test of the filter. Version 8.4, phase 2. Owner: Aux 6
  style. Rules: draws through draw.py; stand-ins get GEN.725 registry
  rows with tier and tweak level; every number has a unit or scale
  (GEN.772) and a column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: GEN.799. Related: UX.214, UX.143, UX.187.

- [ ] **UX.260 Later: an all-sky 'sky from this star' page: the whole sky seen from a chosen star, as a map of the celestial sphere**
  Boss, 5:36 PM EST on 2026-11-04, approved filing this as later with no
  lane (galaxy projection survey, report section 8, method 'all-sky').
  Do: a page that draws the sky as seen from a chosen star on a
  projection of the sphere; it shares its data with the System View sky
  (VIEW.19 to VIEW.40) and the 9.0 sky chart (VIEW.15). Done: decided
  when it is scheduled. Not scheduled, no owner. Goal #3241. Filed by
  the TODO thread.
  Deferred to later versions (Boss, 11:08 AM EST on 2026-11-07, from the defer list): out of 8.1 and its phase, kept in the plan, nothing deleted.
  Prerequisites: none.

- [ ] **UX.265 Look and theme preference: a look (cockpit, chart, phosphor) times a theme (system, light, dark), stored on the account and in the browser, chosen in Preferences and the gear menu**
  Boss (5:54 PM EST on 2026-11-05) chose the Glass cockpit look as the
  pilot's console default and wants the other two looks, Chart room and
  Phosphor, available to users as selectable themes. Mockups with
  measured token values:
  /mnt/project-files/mockups/pilot-console-2026-11-05/. Do: extend the
  existing light and dark switch into two settings. The look is an
  attribute on the page root next to the theme attribute; the account
  stores both (a migration only if the preferences table lacks the
  columns), a visitor's choice is kept in the browser, and the
  Preferences page and the gear menu offer both. Until the console
  tokens land (UX.131) only the current look is offered, so nothing
  changes on screen; the plumbing is built early so every later look is
  a stylesheet and nothing else. Cockpit is the default look and system
  the default theme. Done: the choice survives sign-out and a new device
  for a signed-in user, a test covers each of the 3 x 2 values being
  applied to the page root, and the help page lists them.
  Prerequisites: USR.7. Related: UX.43, UX.131, USR.7.

- [ ] **UX.266 Chart room look layer: the daylight-chart tokens of the mockup as a second look, in light and dark, with the shared components restyled by tokens only**
  Boss (5:54 PM EST on 2026-11-05) chose the Glass cockpit look as the
  pilot's console default and wants the other two looks, Chart room and
  Phosphor, available to users as selectable themes. Mockups with
  measured token values:
  /mnt/project-files/mockups/pilot-console-2026-11-05/. Do: add the
  Chart room look as a token layer on top of UX.131 and UX.132 (no
  component rewrite), using the measured values in
  look-2-chart-room.html, selectable through the look setting. Every
  text pair keeps a contrast of at least 4.5 to 1 and every control
  border at least 3 to 1 in light and dark, and every colour keeps its
  symbol, word or shape. Approved to ship in 8.7, built last.
  Boss decision (5:55 PM EST on 2026-11-05): approved to ship in 8.7,
  built last.
  Prerequisites: UX.131, UX.132, UX.265. Related: UX.43, UX.265, UX.268, UX.269, UX.270.

- [ ] **UX.267 Phosphor look layer: the single-hue phosphor tokens of the mockup as a third look, in light and dark, with the shared components restyled by tokens only**
  Boss (5:54 PM EST on 2026-11-05) chose the Glass cockpit look as the
  pilot's console default and wants the other two looks, Chart room and
  Phosphor, available to users as selectable themes. Mockups with
  measured token values:
  /mnt/project-files/mockups/pilot-console-2026-11-05/. Do: add the
  Phosphor look as a token layer on top of UX.131 and UX.132, using the
  measured values in look-3-phosphor.html, selectable through the look
  setting; the light theme of this look is the paper-and-ink reading of
  the same hue. Same contrast and non-colour-cue rules as the Chart room
  layer. Approved to ship in 8.7, built last.
  Boss decision (5:55 PM EST on 2026-11-05): approved to ship in 8.7,
  built last.
  Prerequisites: UX.131, UX.132, UX.265. Related: UX.43, UX.265, UX.268, UX.269, UX.270.

- [ ] **UX.268 Console look on panels, dialogs and the one status chip (with its symbol or word), by tokens only**
  Boss (5:55 PM EST on 2026-11-05) approved all three console looks in
  8.7 with the Chart room and Phosphor built last, and asked for the
  console work to be built out as a plan and spread back to 8.2 (Glass
  cockpit is the default look; mockups and measured tokens:
  /mnt/project-files/mockups/pilot-console-2026-11-05/). Do: restyle the
  panels, dialogs and the one rating and status chip onto the console
  tokens of UX.131, each with a visible non-colour cue, for the cockpit
  look in light and dark; written so a later look is only a token layer.
  Done: the shared panel, dialog and chip templates use the tokens only,
  the browser colour tests pass in both themes, and a before-and-after
  screenshot is attached. Split from UX.132 so the console work spreads
  across versions.
  Prerequisites: UX.132. Related: UX.43, UX.132.

- [ ] **UX.269 Console look on the icon sprite and the maps' chrome (Galaxy, Sector and System Map controls), by tokens only**
  Boss (5:55 PM EST on 2026-11-05) approved all three console looks in
  8.7 with the Chart room and Phosphor built last, and asked for the
  console work to be built out as a plan and spread back to 8.2 (Glass
  cockpit is the default look; mockups and measured tokens:
  /mnt/project-files/mockups/pilot-console-2026-11-05/). Do: put the
  icon sprite and the map controls' chrome (toolbars, layer panels, key
  rows, hover cards) onto the console tokens for the cockpit look in
  light and dark, each with a visible non-colour cue; the map's own star
  and orbit colours do not change. Done: the browser layout and colour
  tests pass in both themes for the three maps and a screenshot is
  attached. Split from UX.132.
  Prerequisites: UX.268. Related: UX.43, UX.132.

- [ ] **UX.270 Console look on the admin shell and admin pages, by tokens only**
  Boss (5:55 PM EST on 2026-11-05) approved all three console looks in
  8.7 with the Chart room and Phosphor built last, and asked for the
  console work to be built out as a plan and spread back to 8.2 (Glass
  cockpit is the default look; mockups and measured tokens:
  /mnt/project-files/mockups/pilot-console-2026-11-05/). Do: put the
  admin shell and the admin pages built in this version onto the console
  tokens for the cockpit look in light and dark, with the same
  non-colour cue rule, so the editors land already in the console look.
  Done: the admin pages use the tokens only and the browser colour tests
  pass in both themes. Split from UX.132.
  Prerequisites: UX.268. Related: UX.43, UX.132.

- [ ] **UX.271 The polity history page: a timeline of its territory, cohesion, splits and trade totals, and the journal feed on the API**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: a page for each
  polity with its history (territory size, cohesion, splits, the
  contested frontiers, trade totals) and an API route listing the
  journal rows for a polity, a nation or a city with the usual scopes.
  Done: the page, the route, the units on every number, and the page
  tests.
  Prerequisites: POP.50, POP.51. Related: POP.24.

- [ ] **UX.286 Sensor view: a dotted line through the middle of a planet, moon or star along its axis of rotation, read from the stored spin axis and axial tilt**
  Boss (11:19 AM EST on 2026-11-07), on the Sensor (Rendered) view: "use a dotted line through the middle of the object to show its axis of rotation". Do: in the Sensor view of a planet, moon or star, draw a dotted line through the centre along the stored spin axis (spin_axis_x, y, z, with axial_tilt_deg for the tilt against the orbit), extended a little past the poles; a body with no stored axis shows no line and no invented one; the readout line says "axis from the stored spin". Done: the line is on every body kind that stores an axis, the direction matches the stored values (test with a tilted and a retrograde body), and a body without an axis shows none. Lock-free, no migration, no epoch. Goal issue #5430. Version 8.2. Owner: none yet (a waiting lane takes it, confirmed with TODO; Lane 13's sky and view work is the natural fit). Filed by the TODO thread.
  Prerequisites: none. Related: UX.273, MAP.395, GEN.1350.

- [ ] **UX.287 Sensor view: magnetic field lines drawn for a planet, moon, star or neutron star from its stored field strength and dipole orientation, when it has a field**
  Boss (11:19 AM EST on 2026-11-07), on the Sensor (Rendered) view: "add a rendered magnetic field lines display for the planet, star, or other object, matching the strength and orientation of its magnetic field, if one exists". Do: draw dipole field lines (the standard dipole line shape, a few lines in each of several longitudes, thickness or opacity by strength) around the object, oriented by the stored dipole tilt against the stored spin axis and scaled by the stored moment or field (a log scale, with the readout line stating the stored value and its unit); a body with no stored field shows no lines and no invented ones, and a body with a field but no stored orientation shows lines along the spin axis labelled "orientation not stored" until GEN.1350 lands. Done: the lines appear for every body kind that stores a field, their scale and tilt follow the stored values (tests with a strong, a weak and a tilted case), and none for a body without a field. Lock-free, no migration, no epoch. Goal issue #5430. Version 8.2. Owner: none yet. Filed by the TODO thread.
  Prerequisites: none (runs after GEN.1350 for the tilt). Related: UX.273, UX.286, GEN.1350.

- [ ] **UX.273 Sensor (Rendered) view for every item: a rendered picture of the selected item, painted from its stored properties and Object ID seed**
  Boss asked for it with the Chart View fixes (PR 5208, 6:40 PM EST on
  2026-11-05, as the lane reported) and answered the design questions
  at 6:46 PM EST on 2026-11-05, option 1 on all four: S1 every kind in
  the property sheet gets a Sensor view (facilities wait for 9.3); S2
  the object page first panel plus the map info panel on selection; S3
  the framework and the already-painted kinds in 8.2, the data polish
  (MAP.280 to MAP.284) stays in 9.0 phase 1; S4 a short "Sensors show
  ..." readout line under the picture. Design:
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md.
  Umbrella: done when the sub-items are done. Version 8.2. Owner: none
  yet. Filed by the TODO thread.
  Prerequisites: none. Related: UX.143, UX.275, UX.276, MAP.394, MAP.395, MAP.396, TEST.629, DOC.107.

- [ ] **UX.274 Streamline the View menu: one Menu grouped by task with search, counts and a reset row, the same builder on the Galaxy, Sector and System Maps**
  Boss asked for it after the Chart View menu group of PR 5208 (6:40 PM
  EST on 2026-11-05, as the lane reported) and answered the design
  cards at 6:50 PM EST on 2026-11-05, option 1 on all four: one Menu
  grouped by task with search, counts and a reset row; the same shared
  builder on all three maps; the foundation (registry fields, shared
  builder, guard test) in 8.2 so the 8.3 and 8.4 layers use it; the
  Galaxy Map rewiring and the search box in 8.5 beside UX.269; named
  presets later. Design:
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md.
  Umbrella: done when the sub-items are done. Version 8.5. Owner: none
  yet. Filed by the TODO thread.
  Prerequisites: none. Related: UX.269, UX.277, UX.278, UX.279, UX.280, UX.281, TEST.630, DOC.108.

- [ ] **UX.280 Galaxy Map Menu rewired onto the shared builder: Chart View with its wedge, grid, stem and side strip controls tucked beneath it and greyed until it is on, Color by, Center, the steps and the charted-regions list**
  View menu (Boss, 6:50 PM EST on 2026-11-05, option 1 on all four
  design cards; design
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md
  sections 4 and 5). Do: move the hand-written controls of
  galaxymap3d.py onto the builder (UX.278) under the four headings; keep
  the selectors the browser tests use; restyle with the console tokens
  (UX.269). Version 8.5. Lock-free, no migration, no epoch. Owner: none
  yet. Filed by the TODO thread.
  Prerequisites: UX.269. Related: UX.274.

- [ ] **UX.281 View menu search box, Reset to default row and the common row: find a setting, a reset that shows only when something has changed, the few common switches always visible**
  View menu (Boss, 6:50 PM EST on 2026-11-05, option 1 on all four
  design cards; design
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md
  sections 4 and 5). Do: the search box ("Find a setting") over UX.279
  with the matches announced to screen readers ("5 matches"), the Reset
  to default row that appears only when a setting differs, the common
  row at the top of Show (stars, nebulae, labels, black holes, Chart
  View); touch targets of at least 44 px, visible focus, state not shown
  by colour alone, reduced motion respected. Version 8.5. Lock-free, no
  migration, no epoch. Owner: none yet. Filed by the TODO thread.
  Prerequisites: UX.280. Related: UX.274.

- [ ] **UX.282 Named View presets (Simple, Habitable worlds, Civilizations) as a small drop-down at the top of the View menu**
  View menu (Boss, 6:50 PM EST on 2026-11-05, option 1 on all four
  design cards; design
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md
  sections 4 and 5). Do: three or four presets that each set many
  switches and can be tweaked afterwards, placed once every layer has a
  heading (UX.277); Boss chose this for later. Version later. Lock-free,
  no migration, no epoch. Owner: none yet. Filed by the TODO thread.
  Prerequisites: UX.281. Related: UX.274.

- [ ] **UX.324 The population summary says how many life worlds reached the technological stage**
  One line: N life worlds, M at the technological stage, K refused at placement.
  Version 9.2. Owner (TODO, 2026-11-27): unassigned (was Lane 15).
  Filed by the TODO thread.

- [ ] **UX.325 (bug) The Life and air chart key shows markup**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.326 (bug) Field body counts use the shared formatter**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.327 (bug) A gas rogue is drawn as a gas giant**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **UX.328 (bug) The Life and air table has one row per span**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.329 (bug) Page texts never print raw exponents**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **UX.330 (bug) The Location block names the sector**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **UX.331 (bug) A facility in a sector's contents links to its page**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **UX.332 (bug) The Generate page's measure tick sits at its Auto mark**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.333 (bug) Show more focuses the first new row**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.337 (bug) The star mix fields total 99.98**
  Bug hunt pages PR.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.338 (bug) Typed commands drop values silently**
  Bug hunt pages PR.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.339 (bug) Template find W38**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.340 (bug) Template find W39a**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.341 (bug) Template find W39b**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.342 (bug) Template find W40**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.343 (bug) Template find W41, the queue page's #history anchor**
  Widened: a guard checks every page anchor.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.344 (bug) Template find W42**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.345 (bug) Template find W45**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.346 (bug) Template find W48**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.347 (bug) Template find W49**
  Cleanup template find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.348 (bug) search_values.value_text prints raw 4g numbers**
  Use format_number.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **UX.349 (bug) admin/stats flashes its success off-screen**
  Rule: every flash is drawn in one place at the top, and the redirect goes to the top.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.350 (bug) The preview card is written non-atomically**
  `web/seo_pages.py` `og_card` can serve an empty read while it writes.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **UX.351 (bug) The list jump box misses rows**
  A past-end jump drops the range filter; Z-A skips names that start with the jump text; a systems Z-A jump ending in z, Z or 9 shows nothing (collation bound).
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **UX.352 (bug) The References pages mark a star's type, a page number and a suspended hyphen as formulas**
  The fault is in `util/chem.split` (bug hunt find 94); the scan of the pages changes only the 5 false marks. Branch local/ux352, 59 chem tests and the page test pass; low, end of the bug hunt queue.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **UX.353 (bug) The planet page life summary is a list written as a paragraph**
  Boss, 6:35 PM EST 12-16: the summary (Life here is Class 1a ... Also living here ... Conditions suit ...) reads as a paragraph; render it as lists. Same work as UX.354, UX.355 and GEN.2073.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.354 (bug) The life detail legend shows raw HTML as text**
  Boss, 6:35 PM EST 12-16: the stage key and the mass extinction key print markup such as `<li><span class=life-air-key life-air-stage-key>` as text; fix the escaping.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.355 (bug) The life history lists are 37 lines of repeated text**
  Boss, 6:37 PM EST 12-16: the Mass extinctions bulleted list and the ages of life numbered list (one line per extinction, repeated text, 4.51 to now Gyr, 1.50 to 1.50) want one table (age, cause, percent killed, age of life span, length) or a timeline.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.356 Admin option to override the generation lock-out on any section**
  Boss, 5:31 PM EST 12-17: an admin-only option that overrides the generation lock-out on any section and forces entry into the sector, galaxy, search and so on.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.357 (bug) The gas giant page prints rows of zero**
  Boss, 5:34 PM EST 12-17: the Class I page prints lines like Most germane the gas can hold 0.000 molecules per hydrogen atom at most for arsine, hydrogen selenide, MgH, CaH, NaH, LiCl, LiF, AlCl, PN and phosphaethyne. Drop all-zero rows or collapse them into one Negligible line, and show small values in scientific notation.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.358 (bug) Stellar energy received shows the usable share, not the starlight**
  Algini Sratas II (12-18): the row shows the 6 percent LIGHT_SHARE (68.3 W/m2, `habitability_world.energy_flux_w_m2`, life's usable power) where the real starlight is 1,138 W/m2. Show the real flux and name the usable share separately.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.359 The job queue sits at the top of the Jobs page, with a better menu**
  Boss, 1:05 PM EST 12-18 (admin redesign, item 1): the job queue at the top of the Jobs page with a better menu there; the pure data that sits there now moves to the new Data pages (UX.360 to UX.362).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.360 A Machine data page: memory, timings, disk, Linux version, URLs**
  Boss, 12-18 (admin redesign, item 2): a Data page for the machine it runs on.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.361 A DB data page: size, disk left small, space remaining large**
  Boss, 12-18 (admin redesign, item 2): the database size; the disk left in a small font and the space remaining in a large font.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.362 A Generated stats page: a big table of every type created**
  Boss, 12-18 (admin redesign, item 2): every type created with its count, and the unique names, which move here from the Jobs page.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.363 The galaxy map zooms to the generated region at the closest zoom that shows it cleanly**
  Boss, 1:38 PM EST 12-18: the Galaxy Map opens zoomed to the region or regions that were generated, at the closest zoom that shows the generated areas cleanly. No earlier map auto-zoom item exists.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **UX.364 Life cycles C7: a page and API field showing who feeds whom, with real counts**
  Slice C7 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. A "Life cycles" panel on the world page: who feeds whom, with real mol-per-year counts and a status line per loop (Boss likes real-count status lines), and a `cycles` field in the `life_air` API (add the API row and bump the API version if the schema changes). Durations in HMS. No generator output change.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, after GEN.2130. Prerequisites: GEN.2130.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

## MAP: Galaxy Map, Sector Map, System Map

MAP.2 with MAP.22 and MAP.23, MAP.15 and MAP.30 shipped in PR #234.

- [ ] **MAP.120 Bright-star backfill from the Galaxy Map's block, slab and wedge menus**
  Boss (2026-10-03 05:38Z): "Add bright star backfill to block menus in
  galactic view." Done: the admin menu on a block, slab or wedge runs
  the bright-star backfill for it as a job.

- [ ] **MAP.141 Context around the selection: faint neighbours, and the sectors above and below**
  Boss (GitHub issues [#718](https://github.com/dwhagar/planetGen/issues/718) and [#716](https://github.com/dwhagar/planetGen/issues/716)): "When selecting a slab we should
  still be able to see what is behind it and around it faintly just like
  in the other views" and "When viewing a sector you should also be able
  to see what is above and below it in the same style as what is around
  it, and the ability to select the sector below it. Also remember not
  to put sector clicking on the absolute boundaries of the galaxy."
  Done: while a slab, block or sector has focus, the objects around it
  are drawn faintly in every direction, including the sectors above and
  below, which can be selected; no click lands on the galaxy's absolute
  boundary. Issue #716 was labelled bug but is a new view, so it sits
  here.
  Research (2026-10-09, map-ui-and-frontend-libraries.md): use one
  shared `contextOpacity(region, focus, camera)` with MAP.121; the
  blocker fade formula is in design doc section 5.4.
  Folded (2026-10-09, fly-through-view-distance.md): the faint context
  around the selection is folded into MAP.149 (the near field), built as
  part of the fly-through (MAP.146).
  Built in part (2026-10-09): The faint-context rule is built as part of
  MAP.149 (PR #1141, static/nearfield.js). Nothing draws the faint
  neighbours or the sectors above and below yet, so this item stays open
  for the drawing and the selection of the sector below. Lane 2 builds
  it with MAP.150, MAP.148 and MAP.155.
  Owns drawing the faint context regions once for every map (2026-10-16
  review).
  Owner: unassigned (was Lane 12) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Boss (2026-11-07): moved from 8.1 to 8.2 so 8.1 stays on generation.

- [ ] **MAP.145 A sky and Galaxy Map drawing rule for neighbour galaxies**
  An extended sprite with computed magnitude and size and a
  surface-brightness cut at about 23 mag/arcsec^2; the Magellanic Clouds
  are recomputed per observer, M31 and farther need only one stored
  direction.
  Scope after the review (2026-10-16 review): the sprite rule for
  neighbour galaxies reads `galaxy_components` for the Clouds and
  Sagittarius and the file of GEN.157 for the rest, and says how it
  hands over to the points of MAP.207.
  Prerequisite: GEN.157.
  Design: [docs/design/galaxy/multiple-galaxies.md](design/galaxy/multiple-galaxies.md)

- [ ] **MAP.156 View one layer or a range of layers top-down from the galaxy view, as a secondary option**
  Boss (2026-10-09 23:17Z): "I should be able to from the galaxy view
  select a single layer (or range of layers) to view top-down. It should
  not be a main option." Done: from the Galaxy Map the user can pick one
  layer or a range of layers (layers are the vertical slices of the
  galaxy, the same layers the Generate page fills) and see only those
  looking straight down on the galaxy plane. The choice sits in a
  secondary place (a menu entry or the advanced section of the control
  panel), never as a main control or a step the user must take to move
  around, and it is off by default so the free camera of MAP.146 is what
  opens. Leaving it restores the previous view. Decided (Boss, 2026-10-09 23:18Z, "default is approved"): a two-handle
  layer range in the "Show" menu, top-down camera with the same
  vertical-fade rules as the rest of the map, stars and sectors outside
  the range hidden.
  Prerequisites: none. Related: MAP.146, MAP.150 (done, #1382), MAP.141, MAP.122,
  ADM.29.
  Owner: unassigned (was Lane 12) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Boss (2026-11-07): moved from 8.1 to 8.2 so 8.1 stays on generation.

- [ ] **MAP.160 Quantise the Galaxy Map GPU buffers (deferred)**
  Source: docs/design/interface/galaxy-map-wire-format.md (section 5, from section
  5.6 of map-ui-and-frontend-libraries.md). The 52 bytes a star in
  section 5.6 is the GPU buffer, not the download, so quantising it (to
  about 20 to 24 bytes) saves GPU memory and the re-upload on each tile
  arrival, not network bytes; not measured on a real GPU. Done: colour,
  scalars and flags in `setStars` are byte-quantised, and a client that
  appends the new tile's stars instead of rebuilding every star is
  considered with it. Decided (Boss, 2026-10-10 18:44Z, defaults
  approved; default defer until a real
  phone or GPU measurement shows the upload matters): build it?
  Detail (2026-10-09, galaxy-map-wire-format.md): also considered here:
  the client appends the new tile's stars instead of rebuilding and
  re-uploading every star on each tile arrival (3,200 stars is a 166 KB
  upload, 11,000 is 572 KB each time), and `tileStars` copies an object
  per generated star. Optional.
  Owner: unassigned (was Lane 12) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Prerequisites: none. Related: MAP.147, MAP.159, MAP.109.
  Design: [docs/design/interface/galaxy-map-wire-format.md](design/interface/galaxy-map-wire-format.md)

- [ ] **MAP.167 Gravity map: a heat map of the gravitational field inside a sector (the seminal feature of 9.0)**
  Boss (2026-10-10 20:57Z): 'Since we have point mass vectors to
  calculate orbits, I would like to be able to show a gravitational map
  of a sector, probably using colors and calculating it per zone. I
  would like to be able to show the gravitational gradients of the
  vector field as kind of a heat map of the inside of the sector.' Boss
  made it the seminal feature of 9.0 (phase 3 roll-out), with the
  foundations in phase 2. Umbrella: it is done when a viewer opens a
  sector, switches on the gravity layer and sees the pull, the well
  depth or the tidal strength as coloured zones with a legend, and the
  same layer on the System Map; subitems GEN.198, TEST.131, PERF.72 and
  GEN.199 (phase 2), then API.24, MAP.168, MAP.169 and UX.94 (phase 3),
  with MAP.170 (Galaxy Map layer) later.
  Note (2026-10-10): Boss (22:14Z) asked that the size of each gradient
  measure be built from the preset minimum movement values of the
  orbital update system (THRESHOLDS_M in physics/position.py: galactic
  0.01 mpc, about 2 AU; system 0.01 AU; planetary 100,000 km). The
  umbrella carries the rule for all layers: gradient step and zone size
  come from those thresholds, and the legend names the scale in use. See
  docs/design/orbits/gravity-map.md.
  Headline: 9.0 (the gravity map).
  Prerequisites: GEN.199. Related:
  GEN.105, NAV.6.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the title
  and the sentence calling the gravity map "the seminal feature of 9.0
  (phase 3 roll-out)" are superseded by the version headline list (Boss,
  2026-10-16, 11:25 and 11:26 PM EDT): 9.1 is the view from a planet
  (VIEW.18) with the gravity map as its second feature, and 9.0 is
  composition and the atmosphere colour.
  Gravity grid study done (PERF.72, Lane 23) (5:02 PM EST on
  2026-11-05): Report reports/perf72-gravity-grid-cost-2026-11-05.md.
  Build items filed: MAP.383 (decide first: GEN.115 smooth potential
  versus generated stars would double count), MAP.384 kernel, MAP.385
  hierarchy, MAP.386 system point mass, MAP.387 cache, PERF.243 perf
  guard. Open question for MAP.167 to MAP.170: whether the volume view
  is wanted at the core; it is a queued job there (about 2 minutes for
  1,000 sectors), not an interactive layer. Needs Boss's word when the
  layer is built.
  Boss decision (5:14 PM EST on 2026-11-05): the gravity map is built so
  it lands by 9.1, with the foundations spread back: 8.2 holds the
  double-count decision (MAP.383), the kernel (MAP.384), the interaction
  lists (MAP.385), the point mass per system (MAP.386), the perf guard
  (PERF.243) and the cost study close-out (PERF.72); 8.3 holds the
  evaluator (GEN.198), the per-zone grid (GEN.199), the cache and stamps
  (MAP.387) and the route (API.24), because they ride on the orbital
  update and the galaxy potential (GEN.115); 8.5 holds the Sector and
  System Map layers and the wording (MAP.168, MAP.169, UX.94), because
  courses around gravity wells use them; 9.0 keeps this parent and the
  optional Galaxy Map layer (MAP.170). Nothing of it lands in 8.1: only
  generation aspects that directly impact 8.1 do. The 8.2 items read
  stars already generated and change no generated output.
  Boss decision (6:36 PM EST on 2026-11-05): the gravity map shows the
  TOTAL field: the generated stars plus the smooth galaxy added (the
  local-only option is not offered). The cache from MAP.384 to MAP.387
  holds the local part per sector and galaxy/gravity_cache.py adds the
  smooth galaxy at the zone. Owner: unassigned (was Lane 23) (builds MAP.168, MAP.169 and
  API.24 on that chain)
  Design: [docs/design/orbits/gravity-map.md](design/orbits/gravity-map.md)

- [ ] **MAP.170 The Galaxy Map gravity layer: the galaxy potential and region aggregates, coarse and optional**
  Later (phase 3+): a coarse gravity layer on the Galaxy Map drawn from
  the galaxy's smooth potential (GEN.115) and the per-region mass
  aggregates (MAP.151), so the spiral arms, bulge and halo show as
  wells; only if the cost study (PERF.72) says it is cheap enough.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1): keep it, coarse and optional.
  Prerequisites: none. Related: MAP.167.

- [ ] **MAP.183 Optional, default not built for the first release: near-view P and Q nebulae from the seeded field below about 250 pc**
  Boss (2026-10-10 22:01Z): review the cloud density against the real
  Milky Way and decide how to manage it so things stay visible. From the
  research (docs/design/systems/nebula-density-vs-reality.md section 9, PR
  #1188; report
  /mnt/project-files/research/nebula-map-visibility/density-report.md):
  classes P and Q are implicit in the seed (291,000 clouds of 0.2 to 1.6
  pc) and are invisible beyond about 250 pc. Done if built: below about
  250 pc the near view draws them from the seeded field with a per-tile
  cell budget. Default: not built for the first release. Owner:
  Foundations lane 2 if Boss asks.
  Prerequisites: none. Related: DB.24, MAP.173.
  Design: [docs/design/systems/nebula-density-vs-reality.md](design/systems/nebula-density-vs-reality.md)

- [ ] **MAP.193 Show every object's axis of rotation, direction of rotation and axial tilt**
  GitHub issue [#1227](https://github.com/dwhagar/planetGen/issues/1227)
  (Boss, 2026-10-12 23:52Z): "For all objects show their axis of
  rotation, direction of rotation, and the axial tilt. Also should be
  able to see the vectors of motion, but I think that's in another item
  already." Done: the System Map and the object pages draw the spin
  axis, the direction of rotation and the axial tilt for every star,
  planet, moon and compact object, each toggled in the layer menu; the
  motion vectors are drawn by the same layer menu (no existing item
  draws them: they come with the orbital-update work, GEN.105). Owner:
  Foundations lane 2, after the fly-through map.
  Scope after the review (2026-10-16 review): the spin-axis, direction
  and tilt drawing and the motion-vector drawing; the toggles are
  registered layers.
  Prerequisites: none. Related: GEN.105, GEN.139, ADM.36, MAP.169.

- [ ] **MAP.207 The Galaxy Map draws satellites, clusters and wanderers as points beyond the disk outline**
  Step 9 of the whole-sphere train. Components (the Clouds, Sagittarius,
  dwarfs, clusters) and wanderers (hypervelocity stars, kicked neutron
  stars) are drawn as points where the outline ends, with no change to
  the shading of the sectors. Map code uses `galaxy/spherical.py` and
  `galaxy/frame.py`, never `geometry.py`. Done: a visitor flying out of
  the disk finds the Magellanic Clouds where the data puts them, and
  nothing is drawn for the empty halo cells. Owner: Interface. Nebulae hosted by pre-placed stars show through the nebula
  items (MAP.172 to MAP.181) from their scatter rows (GEN.241).
  Prerequisites: none.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **MAP.212 A region selection tool on the Galaxy Map and the Sector Map, for admin actions**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. An admin draws or types a
  region (sphere by centre and radius, box, shell, band, wedge, or the
  sectors in view) on the Galaxy Map and the Sector Map, sees it
  outlined with a count of the systems and phenomena inside, and passes
  it to an admin action (a density edit, a regeneration). Done: the tool
  on both maps (browser test), the count from the region object, and the
  hand-off to the actions of ADM.73 and ADM.80.
  Unchanged in scope; it passes a GEN.302 region and shows the count,
  and the outline of the sectors in view comes from Span (2026-10-16
  review).
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: GEN.302. Related: ADM.57, NAV.45.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **MAP.216 Admin page of the objects that moved in the last update, with the movement vector and a map ghost of the old position**
  Split from MAP.192 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). An admin page lists the objects
  that moved in the last update with a link to each on the Galaxy or
  Sector Map; each entry shows how far the object moved and in what
  direction as a vector; the ghost of the previous position is drawn on
  the map on request. Done: the page, the vector and the ghost, read
  from child a's record; the list stays until the next update runs.
  Scope after the review (2026-10-16 review): the admin page of moved
  objects and the ghost data; the "show ghosts" toggle is a registered
  layer.
  Prerequisites: DB.57. Related: MAP.216.
  Folded in (2026-11-07, Boss approved the TODO plan): MAP.192 See the objects whose positions changed in the last orbital update. Its Done line: that page, the vector and the ghost, from the update's own record.

- [ ] **MAP.218 Galaxy Map density control: a readout for everyone, an editor for admins over any region, with preview, confirm and undo**
  Split from MAP.119 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). On the Galaxy Map info panel
  guests and users see a static readout ('Expected density: 6.3 systems
  per 4 pc sector (x1.0)'); an admin also gets a number field, a
  log-scale range, 'Reset to 1.0' and quick steps (x0.5, x2), a live
  preview (the map re-colours with the draft multiplier; 'Expected
  systems in view', 'N filled sectors unaffected'), a confirm dialog
  listing scope, old and new value and counts, and an undo toast with a
  history list. The scope is the slab or block in view, passed to child
  b as a region. Done: the panel for both audiences, the admin edit
  calling `set_override`, and a browser test that edits, previews,
  confirms and undoes on a seeded galaxy.
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): ADM.73 folded in. The edit also covers any region, not
  only the slab or block in view (Boss, 2026-10-16, 1:07 PM EDT,
  headline of 8.6, ADM.57): the admin picks a region of any shape with
  the tool of MAP.212, sets a multiplier from 0.1 to 10, previews the
  effect over it, confirms and can undo; the override table of DB.38
  holds it and every later fill reads it; each change is logged; and a
  test shows that two overlapping regions combine in a stated order.
  Prerequisites: ADM.94, GEN.302, MAP.212. Related: MAP.218.
  Folded in (2026-11-07, Boss approved the TODO plan): MAP.119 Expected star density editable by admins on the Galaxy Map. Its Done line: the info panel shows expected density; admins can edit it for the slab or block in view, stored as an override that later fills use and logged.

- [ ] **MAP.232 Names for the big features: spiral arms, bar, bulge, halo, satellites and clusters**
  Boss (2026-10-16, 2:30 PM EDT): "Oh do we have map labels anywhere in
  our TODO lineup?" Checked the open and finished items, the design
  notes and the code: no. Only three small label pieces exist: the
  compass and neighbour sprite labels of `sectorscene.js`, the course
  markers' text sprites in `galaxymap3d.js`, and the HTML labels laid
  over the system view (`systemview3d.js`); the design notes carry no
  label placement, collision or zoom rule. Done: through the label
  engine, the galaxy's large features show their names at the zooms
  where they are readable: the arms, the bar, the bulge, the halo and
  disc, the satellites and wanderers (MAP.207) and the clusters and
  dwarfs of `galaxy_components` (GEN.237), with the names from the
  galaxy model and the component table (a small data table where the
  model has none), each a kind with its own toggle. A browser test
  checks one of each kind.
  Prerequisites: MAP.207. Related: GEN.237, GEN.209, MAP.145.

- [ ] **MAP.235 Superbubbles as a registered Galaxy Map layer: a toggle, a hover name and radius, and a key row**
  Split from MAP.234 (2026-10-16, 7:21 PM EDT). Superbubbles (GEN.254)
  are drawn always on as faint great circles with no toggle, no picking
  and no hover. Done: they are a layer on the MAP.217 registry (menu
  entry, URL key, legend row from the registry), on by default, off on
  request; hovering one names it and gives its radius and centre; it is
  a picker layer so a click selects it. Needs the registry (MAP.217).
  The key text itself is MAP.234. Owner: unassigned (was Lane 12).
  Superbubble density, Decided (Boss, 2026-10-16, 9:38 PM EDT): once the
  stars follow the bubbles (GEN.391 to GEN.395), the drawn layer is an
  explanation and debug overlay, not how bubbles are shown. Keep this
  layer, off by default; MAP.236 stays at lower priority.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): where the
  Done line says the layer is "on by default", Boss's 2026-10-16, 9:38
  PM EDT answer wins: the layer is off by default and on request.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 12
  held it before; this replaces any earlier owner line).
  Update (Lane 12, MAP.234 #3978) (2026-10-30 6:14 AM EDT): The Key is
  merged; a test now requires every new layer to have a legend line, key
  line or stated reason. Territory balls have no line yet because they
  are not drawn. The superbubble toggle and hover is this item.
  Prerequisites: none. Related: MAP.234, MAP.217, GEN.254.

- [ ] **MAP.242 The Galaxy Map and its key draw what the family has: arms and bar only where they exist, a spheroid shell, a lens or a clumpy body**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The skeleton prisms read the component list
  (GEN.379): no arm layer on an elliptical or a lenticular, the bar only
  when the family has one, an iso-density shell for a spheroid, a clumpy
  body for an irregular; the key row names the family; the labels of
  MAP.232 name only the features the family has. Done: browser tests on
  a small galaxy of each family show the right layers, with no arm layer
  on an elliptical and the family's name in the key.
  Outlines (Boss, 2026-10-16, 9:00 PM EDT): the key row for the family
  shows its outline from UX.135 beside the family's name.
  Prerequisites: GEN.389. Related: MAP.232, MAP.234, MAP.235.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **MAP.248 The maps and pages follow the plan configuration: with the halo or the satellite galaxies off, nothing is drawn, picked or offered beyond the configured boundaries**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." Done: the Galaxy Map and the
  pages read the boundaries and the two switches from the plan
  configuration (GEN.538); with a switch off nothing new is generated
  beyond its boundary and the stored halo or satellite content stays
  drawn, searchable and routable, and the layer toggles stay (each
  switch independent of the other), "Show on Galaxy Map" and the
  uncharted address pages for an address outside the configured
  boundaries say it is outside the generated galaxy and which switch is
  off (not just "outside the galaxy") when nothing is stored there, the
  tiles carry the stored content and nothing is generated for them, and
  the pick and the zoom hand-off of MAP.243 are not offered where
  nothing exists; with a switch on everything of MAP.207, MAP.243 and
  MAP.239 works as built in 8.1; a browser test per combination of the
  switches.
  Owner: unassigned (was Lane 12) (proposed).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 12
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.538, GEN.539, GEN.540. Related: GEN.538, GEN.539,
  GEN.540, MAP.207, MAP.243, MAP.239.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  card 7: switching a switch off only stops generation; the maps and
  pages do NOT hide stored content. They show, search and route whatever
  is stored and generate nothing new beyond the boundaries; an address
  that is refused is one with nothing stored (decision 2). The browser
  test per combination of the switches checks both a galaxy generated
  with a switch on and then switched off (content still drawn,
  searchable and routable) and one that never had it on (nothing there).
  Decided (Boss, 2026-10-21, 9:26 to 9:29 PM EDT, cards 9 to 11, section
  "Sub-option to card 7" of
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  after a removal the region's cells answer "outside the generated
  galaxy: the halo was removed" (or satellites), saved references
  (bookmarks, saved courses) show as removed, and the tiles and the
  query caches stop serving the region once the deletion epoch is bumped
  (GEN.620).
  Blocked (2026-10-09): Lane 12 (11:27 AM EDT 2026-10-28 as the lane
  reported): cannot start. Its prerequisites GEN.538 (plan
  configuration), GEN.539 (halo command) and GEN.540 (satellite command)
  are still open and nothing in the code reads such a configuration, so
  there is no switch to follow. Unowned until they land; Lane 12 takes it
  then.

- [ ] **MAP.253 Map and scene read the parent chain: systemscene, body_positions, the browser twin orbitpositions.js and the systemmap branches drop the three origin conventions**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY7 of the note. Proposed owner, not assigned by a card: Lane 12
  for the browser and Lane 14 for the Python. Do:
  `web/maps/systemscene._star_around` (three branches),
  `physics/body_positions.positions_at`, its browser twin
  `html/static/orbitpositions.js` and the `systemmap.py` branches use
  the parent chain and `system(host)`; the single star, close binary and
  wide binary conventions go. The Python and the JS must stay in step
  (`tests/test_js_unit.py` checks them against each other). Done: the
  system map draws the same scene and the Python and JS positions agree
  by test.
  Built code waiting for its caller (audit research, relayed 8:03 PM EDT
  2026-10-22 as the lane's clock reads): `physics/body_positions.py` is built and
  tested but no production Python imports it yet; this item is one of its planned callers. Boss (8:04 PM
  EDT): code built for a pending feature stays.
  Prerequisites: GEN.576, DB.78, GEN.577. Related: GEN.550, GEN.552,
  GEN.315, GEN.565.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (maps).
  Moved to 8.2 with the barycentre items it needs (GEN.576 to GEN.578), under Boss's 9:19 PM EST plan (TODO, 2026-11-12).

- [ ] **MAP.280 Cloud layer, terminator and cover on solid worlds; cloud-deck worlds paint the deck as the surface**
   Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Research (2026-10-09, Owner 6:36 PM EDT): Owner (TODO, 6:36 PM EDT
  2026-10-24, coordinator request): Aux 10 (Map nodes) after MAP.287
  (#3130), when DB.96 merges; nobody has started it.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 10) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Status (TODO, 2026-11-09): built since this was filed: MAP.350 bakes a white cloud layer, a veil and a haze contrast into the ground texture, and MAP.277 gives the limb glow and the body's day and night line. Still open here, and this item now also holds the two render items filed by mistake as duplicates (MAP.417 and MAP.419, dropped): (a) a world in vapour or hycean state, or under an opaque deck (Venus, Titan), paints the cloud or haze deck as the surface, tinted by the atmosphere colour, not the ground under a contrast wash; (b) a separate cloud sphere (a second alpha texture on a slightly larger sphere that turns slightly faster) with a day and night terminator from the star direction, near tier only, painted once and cached (about 128 KB per body, one extra draw call). Report reports/render-belts-haze-clouds-2026-11-09.md. Boss (6:11 PM EST on 2026-11-09): not needed in 8.1. Follow-ups MAP.416 (census first), MAP.418 (colour by material), MAP.420 (haze shell), MAP.421 (giants), MAP.422 (info panel line).
  Prerequisites: DB.96.

- [ ] **MAP.281 Giant chemistry bands once the band strengths exist**
   Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Research (2026-10-09, Owner 6:36 PM EDT): Owner (TODO, 6:36 PM EDT
  2026-10-24, coordinator request): Aux 10 (Map nodes) after MAP.287
  (#3130), after MAP.275 and GEN.422 (4c, Aux 1).
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 1) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: none.

- [ ] **MAP.282 Life tint: the pigment colour of the life chemistry, faint, on worlds rated Yellow or better; life that is not green mixes in the colour of its own evolutionary chemistry**
  Stand-in until sourced by GEN.670. Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Research (2026-10-09, Owner 6:36 PM EDT): Owner (TODO, 6:36 PM EDT
  2026-10-24, coordinator request): Aux 10 (Map nodes) after MAP.287
  (#3130), after GEN.670 and MAP.280.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 10) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  GEN.670 done (2026-11-04 12:40 PM EST): GEN.670 is done (report
  /mnt/project-files/reports/gen670-body-rendering-research-2026-11-04.md,
  rows V1-V2); the vegetation colour by star peak absorption is the
  report's own inference (no source gives a plant colour for a star
  other than the Sun), so register it as a stand-in with tier and tweak
  level in GEN.725 when this item uses it. Still waits on MAP.280.
  Prerequisites: MAP.280.

- [ ] **MAP.283 Comet colour from the coma species**
   Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Sources 2 (as the lane reported, 12:15 PM EDT) (2026-10-31 1:00 PM
  EDT): not startable as written: the species behind the colours are not
  stored, only the names of the three largest components. A lock-free
  painter could only recolour the nucleus, which would be thrown away.
  It now waits on the new item that stores the coma class and dominant
  volatiles (the GEN item filed for this); Lane 12 owns the painter.
  Sources 2 does not take it now.
  Prerequisites: GEN.488, GEN.1227.

- [ ] **MAP.284 Night-side thermal glow on hot worlds, with no city lights until 9.2**
   Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Prerequisites: MAP.280.

- [ ] **MAP.285 Close-up tier: fragment-shader detail over about 500 px, shared with the sky view**
   Design draft
  design-drafts/body-rendering-from-composition-2026-10-24.md (section
  11), Boss's plan of 10:26 PM EDT 2026-10-23.
  Prerequisites: VIEW.14.

- [ ] **MAP.307 Stations and facilities become points of interest: interest reasons for the map mark and its menu filter**
  Boss, 7:37 PM EDT 2026-10-24 (message
  cmsg_01RuNTFUNB92A8cm5CbojQAiWkyk1uvowuCjYSiP92Pofq, relayed by the
  coordinator): "We'll add stations and facilities later, let's put that
  for 8.3." Do: add two interest reasons to the registry of the
  point-of-interest mark (MAP.305), a system holding a station and a
  system
  holding a facility, each listing the station or facility by name with
  a
  link in the mark's infobox, and each with its own row in the menu
  filter
  of MAP.306 (pull forward, shown or hidden). The stations and
  facilities
  data is what the facility tables and the placement form already store;
  the
  vessel and station icons of MAP.221 (9.3) stay a separate, later item.
  Done: a browser test on a fixture system with a facility finds the
  mark,
  the reason in its infobox and the menu row. Owner: none yet (pool,
  8.3).
  Prerequisites: none. Related: MAP.305, MAP.306, USR.30.

- [ ] **MAP.309 Star map filter for trade routes: draw the routes (all, or by polity, length or hop count) as paths on the Galaxy Map**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." A Trade routes layer in the Galaxy Map's menu next to the
  Territories overlay: draws the saved hop chains as lines through the
  systems they pass, coloured by owner polity and thick by volume, with
  a legend, a reduced-motion setting, and the same camera-relative
  buffers as courses (MAP.240); filters by polity, minimum length and
  hop count; hides the layer when the galaxy has no routes. Reuses the
  course drawing of NAV.5. Done: a browser test draws a sample galaxy's
  routes, the filters change what is drawn, and the legend lists the
  polities. Version 8.5, phase 4. Owner: unassigned (was Lane 12). Rules: draws through
  draw.py (GEN.774 streams); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and the next
  epoch; every number has a unit or scale (GEN.772) and a column_units
  entry; stand-ins get GEN.725 registry rows with tier and tweak labels;
  a new command follows the PERF.120 rules (one command does one thing);
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: POP.34. Related: NAV.5, NAV.36, MAP.240,
  MAP.307.
  Boss decision (6:20 PM EST on 2026-11-05): reserve a dashed grey style
  for a closed trade route now (9.2 closes routes whose owners are at
  war).

- [ ] **MAP.310 Routes away from a selected object: select a system, spaceport or world on the star map and show only the trade routes leaving it**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." In the information box of a selected object, a Trade routes
  button (shown when the object is a spaceport, a system with a
  spaceport, or a world with one) draws only the routes that start or
  pass through it, outward from it, lists them (destination, length,
  hops, travel time) and fits the view to them; selecting another object
  changes the set; Clear returns to the filter. Done: a browser test
  selects a system with a port and sees only its routes. Version 8.5,
  phase 4. Owner: unassigned (was Lane 12). Rules: draws through draw.py (GEN.774
  streams); a PR that changes drawn output carries `tests.golden_update
  --reason ... --affects population` and the next epoch; every number
  has a unit or scale (GEN.772) and a column_units entry; stand-ins get
  GEN.725 registry rows with tier and tweak labels; a new command
  follows the PERF.120 rules (one command does one thing); tests are
  `scripts/test.py changed --resume`; no fixed content from the Milky
  Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: MAP.309. Related: MAP.295, MAP.296.

- [ ] **MAP.312 Resource locations become points of interest: interest reasons for valuable asteroid belts and fields, icy bodies and giants, each with its own row in the map menu filter**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" Add interest reasons to the
  registry of the point-of-interest mark (MAP.305), the same way gas
  giants are one (hydrogen fuel and water ice): a system holding a belt
  or field rich in metals, in minerals, in water ice and volatiles, or
  in carbon, each listing the belt or field by name with its resource
  and score in the mark's infobox with a link, and each with its own row
  in the menu filter of MAP.306 (pull forward, shown or hidden), plus a
  minimum score setting; the gas giant reason now says what it offers
  (hydrogen fuel, water ice from its moons and rings). Read from
  body_resources through the (system, reason) side table of MAP.305, not
  by reading every belt. Done: a browser test on a fixture system with a
  metal-rich belt finds the mark, the reason with the resource in the
  infobox and the menu row. Version 8.3, phase 4. Owner: Aux 10 style.
  Rules: draws through draw.py; stand-ins get GEN.725 registry rows with
  tier and tweak level; every number has a unit or scale (GEN.772) and a
  column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Prerequisites: GEN.799. Related: MAP.305, MAP.306,
  MAP.307.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 10) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.

- [ ] **MAP.313 Galaxy Map resource richness layer: a heat map of the resource score by sector, by resource kind, with the richest sectors listed**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" A layer in the Galaxy Map
  menu (beside the territories and trade routes layers) that colours
  each sector by the summed resource score of the belts, fields, giants
  and icy bodies in it, by resource kind or overall, with a legend, a
  reduced-motion setting and a list of the richest sectors that flies to
  the one picked; read from a per-sector aggregate built by
  `resource-scan`, not from each body. Done: a browser test turns the
  layer on in a sample galaxy and the richest sector matches the
  aggregate. Version 9.0, phase 1. Owner: unassigned (was Lane 12). Rules: draws through
  draw.py; stand-ins get GEN.725 registry rows with tier and tweak
  level; every number has a unit or scale (GEN.772) and a column_units
  entry; a change to drawn output carries `tests.golden_update --reason
  ... --affects fill` and the next epoch; tests are `scripts/test.py
  changed --resume`; no fixed content from the Milky Way or the Solar
  System. Part of the resource locations tree: GEN.798, DB.106, GEN.799,
  MAP.312, UX.223, TEST.386, NAV.64, ADM.133, DOC.81, API.34, MAP.313;
  nothing in 8.1.
  Prerequisites: MAP.312, DB.106. Related: MAP.312, MAP.309, MAP.170.

- [ ] **MAP.374 Later: a brightness-versus-temperature chart (Hertzsprung-Russell style) linked to the Galaxy Map by selection**
  Boss, 5:36 PM EST on 2026-11-04, approved filing this as later with no
  lane (galaxy projection survey, report section 8). Do: a chart of
  stars by luminosity against temperature; selecting a point selects the
  star on the map and the reverse. Done: decided when it is scheduled.
  Not scheduled, no owner. The linked side strip for height (survey
  question 2) is held until Boss answers. Goal #3241. Filed by the TODO
  thread.
  Prerequisites: none.

- [ ] **MAP.388 Headline of 8.8: deep sky objects, shown on the maps and reachable by flight: clusters, satellites, nebula windows and every rare star and phenomenon**
  Boss (5:44 PM EST on 2026-11-05) approved 8.8 as 'Deep sky objects'
  and kept every rare-star item in it (nothing moves to later). This
  item is done when its items are: globular clusters as parents with
  names, pages and drawing (GEN.359, MAP.224, MAP.381, GEN.209),
  satellites and the names of the big features (MAP.207, MAP.232), the
  Magellanic Clouds' gas (GEN.367, GEN.1273), the halo gas and streams
  (GEN.239, GEN.248), the uncharted-star panel (GEN.296), the zoom
  windows (MAP.223, MAP.194) and the rare stars and phenomena (GEN.245,
  GEN.246, GEN.247, GEN.249, GEN.255, GEN.256, GEN.257). MAP.183 stays
  optional and is not needed. Headline: 8.8 (deep sky objects: the
  clusters, satellites, nebulae and rare stars of the sky, drawn on the
  maps and reachable by flight). A hand version bump needs Boss's word.
  Version 8.8. Filed by the TODO thread.
  Prerequisites: GEN.209, MAP.207, MAP.232,
  GEN.367, GEN.1273, GEN.239, GEN.248, GEN.296, GEN.245, GEN.246,
  GEN.247, GEN.249, GEN.255, GEN.256, GEN.257, MAP.223, MAP.194.

- [ ] **MAP.389 Borders on the maps: hard lines on the Sector and System Maps where two owners meet, a soft haze on the Galaxy Map, and a reserved hatch style for contested systems, drawn from the stored owners and cached by the territory epoch**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: draw the border of
  the stored system owners (system_owners) as hard lines on the Sector
  and System Maps and as haze on the Galaxy Map's Territories layer;
  reserve the hatched style for a contested system and the dashed grey
  style for a closed trade route (MAP.309), both unused until 9.2.
  Nothing is stored but the owner per system; the drawing is cached by
  the territory epoch. Done: the three maps show borders for a galaxy
  with two or more polities, the layer key explains the styles, and a
  test checks the border segments of a small case.
  Prerequisites: POP.28. Related: POP.24, MAP.309.

- [ ] **MAP.390 Past borders: the Territories layer gets a time control that shows the borders at any stored epoch, from the history rows the step writes**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: a time control on
  the Territories layer of the Galaxy, Sector and System Maps that draws
  the border of any stored epoch from the territory history (DB.104) and
  the journal; the present stays the default. Done: the control, the
  layer key, and a test that a stored epoch draws the owners it stored.
  Prerequisites: MAP.389, POP.48. Related: POP.24, DB.104.

- [ ] **MAP.391 The ship page shows the territories crossed: a read of the owners along a vessel's track (borders block nothing)**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: a read that lists the polity
  territories a vessel's course crosses and when (from vessel_position
  and the stored owners at that time), shown on the ship page; it only
  informs and never refuses a course. Done: the read, the ship page row,
  and tests for a course across two territories.
  Prerequisites: NAV.77, USR.29. Related: USR.10.

- [ ] **MAP.394 Map info panel: selecting an object on the Galaxy, Sector or System Map opens its Sensor view in the info panel**
  Sensor view (Boss, 6:46 PM EST on 2026-11-05, S1 to S4 all option 1;
  proposal
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md).
  Do: the info panel shows the Sensor view of the selected object from
  the registry, with the readout line; the maps keep their own symbols
  and the Sensor view does not become a third map mode. Version 8.2.
  Lock-free, no migration, no epoch. Owner: none yet. Filed by the TODO
  thread.
  Prerequisites: none.

- [ ] **MAP.395 Sensor pictures for the kinds with none: belt as a grain field, comet nucleus with coma and tail, rogue planet as a cold world with internal heat**
  Sensor view (Boss, 6:46 PM EST on 2026-11-05, S1 to S4 all option 1;
  proposal
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md).
  Do: add the three pictures to the registry from stored data (belt
  composition and count; comet composition, activity and distance to the
  nearest star; rogue planet heat flux); belts and comets show "no
  example yet" today. Version 8.2. Lock-free, no migration, no epoch.
  Owner: none yet. Filed by the TODO thread.
  Prerequisites: UX.275.

- [ ] **MAP.396 Sensor pictures for systems and for sectors, regions, galaxies and clusters: a top-down orrery plate and a star-field and gas patch from stored counts**
  Sensor view (Boss, 6:46 PM EST on 2026-11-05, S1 to S4 all option 1;
  proposal
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md).
  Do: the system plate reuses the System Map orbits (stars sized and
  coloured, planets on their orbits); the sector, region, galaxy and
  cluster picture is a star field and gas patch from stored counts,
  nebulae, type and size. Stored data only, no cached sky. Version 8.2.
  Lock-free, no migration, no epoch. Owner: none yet. Filed by the TODO
  thread.
  Prerequisites: UX.275.

- [ ] **MAP.437 (bug) An uncharted cell draws its hosted nebulae**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **MAP.439 (bug) The mini map strip is black**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **MAP.440 (bug) The 3D system view pans**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **MAP.441 (bug) The 3D system view stops watching for resizes**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

## NAV: Navigation and courses

  - [ ] **NAV.19 Saved courses in the account (after USR.7)**
    Done: the `course` kind of the saved-list store (USR.7's
    `user_saved`, no second table): courses saved per browser can be
    imported into the account once through the one import path, and the
    API lists and edits a user's own courses only.
  Decided (2026-10-10): Boss (19:12Z): save courses per browser until
  accounts exist (as the default taken).
  Scope after the review (2026-10-16 review): the Save course action
  only: the button on the NAV result and on the map, the name prompt,
  and filling the record's forms (direct line, route, later the adjusted
  path); its list, open, rename, delete and switch text moved to NAV.18.
    The account side for the `course` kind of the saved-list store: the
    course payload and its recheck on open (NAV.17, NAV.39) in the
    shared `user_saved` table of USR.7, with no second table and no
    second import path (2026-10-16
    review).
  Browser part merged (Lane 12, #5084) (5:58 AM EST on 2026-11-05): Save
  course button on the NAV page (asks for a name, keeps the course in
  this browser) and a Saved Courses panel (Direct and Route forms side
  by side, open, On the map, Rename, Delete); saving again says what
  changed since the first save. NAV.18 is done. This item stays open for
  NAV.19 (saved courses in the account, after USR.7).

- [ ] **NAV.57 The Intergalactic Frame in navigation-frames.md and `navigation.py`**
  A frame type and the rule for choosing it (stage 2 of GEN.9).
  Prerequisite: GEN.157.
  Design: [docs/design/galaxy/multiple-galaxies.md](design/galaxy/multiple-galaxies.md)

- [ ] **NAV.59 Headline of 8.5: courses that bend around gravity wells, with waypoints, editable and saved courses**
  Boss (2026-10-10 21:05Z) chose this as the seminal feature of 8.5 (the
  end of phase 2). Umbrella: it is done when a viewer plots a course
  through waypoints, sees it bend around the gravity wells and Hill
  spheres of the objects it passes (NAV.6 and its subitems), edits the
  waypoints (NAV.58), saves the course and opens it again on the map
  (NAV.4, NAV.23). The gravity map (GEN.198) is the same field drawn as
  a view and is related, not a prerequisite: NAV.6 does not wait for it.
  Headline: 8.5 (courses that bend around gravity wells).
  Prerequisites: NAV.4. Related: GEN.198,
  MAP.167.

- [ ] **NAV.63 Find the nearest trade route: by spaceport, and by where someone could put themselves in the path of a route**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." A query, an API and a map tool: from a system or a point,
  return (1) the nearest spaceport that has routes, and (2) the nearest
  place on any route's path where one could intercept it: the nearest
  system on a route's hop chain and the nearest point on a hop segment
  (point to segment distance in the galaxy frame, the fraction along the
  hop), with the route, the distance in light-years and the travel time
  to get there at a chosen speed; uses the cell-key index on the hop
  systems and a segment index so the query is fast on a large galaxy;
  the map tool marks the result and draws the route. Done: tests with
  known routes (a point beside a hop, a point beyond an end, a point
  near two routes), and a browser test of the tool. Version 8.5, phase
  4. Owner: unassigned (was Lane 12) with the navigation lane. Rules: draws through
  draw.py (GEN.774 streams); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and the next
  epoch; every number has a unit or scale (GEN.772) and a column_units
  entry; stand-ins get GEN.725 registry rows with tier and tweak labels;
  a new command follows the PERF.120 rules (one command does one thing);
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: POP.33, MAP.309. Related: NAV.61, NAV.5.

- [ ] **NAV.64 Find the nearest resource location from a position or along a course, by resource kind and minimum score**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" A query, an API and a map
  tool: from a system or a point, or along a saved course (NAV.4),
  return the nearest resource locations of a chosen kind and minimum
  score, with the distance in light-years, the travel time at a chosen
  speed and the detour a course takes to pass them; uses the cell-key
  index and the (system, reason) table so it is fast on a large galaxy.
  Done: tests with a known galaxy and a browser test of the tool.
  Version 8.5, phase 4. Owner: unassigned (was Lane 12) with the navigation lane. Rules:
  draws through draw.py; stand-ins get GEN.725 registry rows with tier
  and tweak level; every number has a unit or scale (GEN.772) and a
  column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Prerequisites: MAP.312, NAV.63. Related: NAV.63, NAV.4, NAV.5.

- [ ] **NAV.70 Schematic route map part 6 (optional): a distance-keeping layout (layout L2) for the neighbourhood, if the ribbon is judged too plain**
  Boss, 5:45 PM EST on 2026-11-04, answered the schematic route map
  questions
  (reports/nav-schematic-route-map-2026-11-04/nav-schematic-route-map-2026-11-04.md,
  section 9) with 1.1, 2.1, 3.2, 4.1: build the course diagram on the
  NAV page first (parts 1 to 3), then the neighbours and the
  click-through to the Galaxy Map; it sits on the NAV page below the
  existing map, linked to the Galaxy Map; neighbourhood links use the
  relative neighbourhood graph (no tuning number, about 1.5 links a
  system) plus always the route's own hops; the layout is a ribbon. Part
  6 of 8 in section 8. Lock-free (display, API or query work; no epoch,
  no golden). The page text must say a link is a neighbour relation, not
  a travel lane, until lanes exist. No stored neighbour link graph
  exists, only the 3 nearest per object, so neighbours of a stop come
  from the cell-key index (objects_within, nearest). Do: only if Boss
  finds the ribbon too plain once he has seen it: a layout that keeps
  distances close to true for the neighbourhood. Done: decided when he
  has seen parts 1 to 5. Not started until then. Goal #1679. Filed by
  the TODO thread.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 2): build it.
  Prerequisites: NAV.68.

- [ ] **NAV.71 Schematic route map part 7: many routes as lines through hubs (trade routes), with the octilinear look (layout L3)**
  Boss, 5:45 PM EST on 2026-11-04, answered the schematic route map
  questions
  (reports/nav-schematic-route-map-2026-11-04/nav-schematic-route-map-2026-11-04.md,
  section 9) with 1.1, 2.1, 3.2, 4.1: build the course diagram on the
  NAV page first (parts 1 to 3), then the neighbours and the
  click-through to the Galaxy Map; it sits on the NAV page below the
  existing map, linked to the Galaxy Map; neighbourhood links use the
  relative neighbourhood graph (no tuning number, about 1.5 links a
  system) plus always the route's own hops; the layout is a ribbon. Part
  7 of 8 in section 8. Lock-free (display, API or query work; no epoch,
  no golden). The page text must say a link is a neighbour relation, not
  a travel lane, until lanes exist. No stored neighbour link graph
  exists, only the 3 nearest per object, so neighbours of a stop come
  from the cell-key index (objects_within, nearest). Do: after the
  trade-route tree exists, draw many routes as lines through hubs in a
  metro-map look at 45 degrees. Blocked: a stored link table is part of
  POP.33's design (trade_routes, trade_route_hops), so none is proposed
  here. Done: decided when it is scheduled. Goal #1679. Filed by the
  TODO thread.
  Deferred to later versions (Boss, 11:08 AM EST on 2026-11-07, from the defer list): out of 8.1 and its phase, kept in the plan, nothing deleted.
  Prerequisites: POP.33, POP.34, DB.105.

- [ ] **NAV.77 vessel_position(vessel, t): the position of a vessel at any galaxy time from its stored course, departure time and speed, agreeing with the course planner's travel times to the second**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: a pure function that walks the saved
  course (both forms): along each system hop in the galaxy frame at the
  vessel's speed (warp or fold factor from the speed tables), then the
  in-system legs (NAV.27) to the target body's place at arrival; the
  track is the finished legs plus the part of the current leg up to t.
  Done: tests that the function agrees with the planner for direct,
  system-route, adjusted and waypoint courses, and that it is the same
  at any batching of time.
  Prerequisites: DB.111, NAV.4, GEN.105. Related: USR.29.

- [ ] **NAV.82 (bug) The course diagram's warnings and legend**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **NAV.83 (bug) The NAV page takes a phenomenon's printed id**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **NAV.84 (bug) The children tree omits node-parented planets and belts and planet-parented trojan regions**
  db/children.py. Bug hunt find 33.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

## GEN: Generation and physics

  - [ ] **GEN.42 A block-first draw for the backfill (umbrella)**
    One pass over a region (a sector block, or a tier's shell) uses the
    star density calculation (`galaxyDensity.population_densities`) to
    eliminate some of its sectors, chosen so that the region's chance of
    getting each bright star is still what the density says; the
    backfill then draws only in the sectors left. Done: the pass runs
    before the backfill, the backfill visits fewer sectors, and the same
    seed still gives the same stars wherever it lands (see GEN.39).
    Research (2026-10-09, sampling-backfill-and-resume.md): re-scope
    from "a pass that drops sectors" to an exact block-first draw for
    large volumes: a Poisson candidate count from the ring-and-layer
    density bound, then thinning, with the per-cell path kept for dense
    blocks (chosen per block: candidate path when expected candidates
    are under about 5% of the block's cells). The literal drop-and-boost
    form is rejected (dispersion 1.136 against 1.0, multiplicity
    chi-square 743,000 on 14 degrees of freedom). Done-test: the
    stratified multiplicity chi-square (half-decade strata of lambda,
    3,000+ replicates) run on the real `backfill_cells`, an assertion
    that every cell's rate is at most its block bound, and the order,
    partition and sub-region identity test. GEN.43's floor test becomes
    the lowest-lambda strata of this test (no cell's probability is
    altered, and `MIN_RELATIVE_DENSITY` keeps every cell above zero), so
    GEN.43 is folded in here. Answer to the GEN.41 question: no-go for
    the literal form; revisit when a run touches 10^5 or more cells. Ask
    PERF.31 to measure the SQL part at scale (2 ms per sector warm,
    about 0.8 ms of it SQL, plus a `sector_stats` row per visited
    sector). Include one block-first backfill in TEST.77's golden
    galaxy; the bound uses the `detmath` helpers.
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: GEN.308, GEN.309, TEST.182. After the
    research re-scope it holds a sampling algorithm with a statistical
    test harness, the per-block choice between two draw paths wired into
    the backfill, and an addition to another item's golden test.
  Owner: unassigned (was Lane 15) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Owner: unassigned (was Lane 15) (8.1 queue, Boss, 7:44 PM EDT 2026-10-22; the queue is
  in reports/8-1-core-queues-2026-10-22.md; this replaces any earlier
  owner line).
  Research (2026-10-09, Update): Lane 15 (6:51 AM EDT 2026-10-24, as the
  lane's clock reads): GEN.309 merged as #2934 (generator epoch 75) as
  the path part only: the backfill in the thin outer regions draws one
  count for a whole block of cells, about 20 times faster there (3.9 ms
  to 0.19 ms per sector). Its line 'visits fewer sectors' is NOT met:
  the backfill still records every sector. Weeding sectors out by
  density is this item.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 2): keep working on it. Do: weed out sectors by star density before the backfill so it visits and records fewer sectors, without over-filtering (bright stars in odd places stay), measured against the 20 times speedup already in; report the sector counts before and after.
  Prerequisites: TEST.182.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy fill).

- [ ] **GEN.105 Orbital updates**
  Boss (2026-10-03 and 2026-10-07) asked for an orbital update that
  moves only what has visibly moved, counts what changed, and lets
  nearby masses bend paths, with "reasonable limitations for when the
  math breaks down at the edge cases". `updateOrbits.py` is today's
  positional update. Time step, Boss (2026-10-07 17:11Z): "No 1 year
  per orbital update or turn, rather, once set up and configured we
  follow orbital paths in real time.  The update script should have an
  option to update for more time in 1 go if specified.  Default is 1
  day = 1 day." So each run advances the galaxy by the real time since
  its last update (one day of real time is one day of orbit), and an
  option advances it by a stated extra span in one go. Done when its
  subitems are.
  Boss statement (2026-10-18, 5:24 PM EDT): "And let's also double-check that the orbital motion updates:
  1. Checks for whatever records require an update. 2. New records
  without a next update field will always get an update, where the next
  update field will be set. 3. Calculate any required position changes
  first. 4. Change the motion vector of each object to account for
  gravitational effects, given the point mass, calculated gradient of
  the sector and area surrounding the sector, using the algorithm of:
  the largest hill radius present in the galaxy becomes the search
  radius for gravitational objects. So that we can calculate the vector
  field and the gravitational gradient at the exact location of the
  object to update its motion vector. Based on speed the system will
  then set an entry in the database for that object for when it next
  needs a position or motion update. According to the floor, it is
  already approved". The
  read-only check is [docs/design/orbits/orbital-update-check-2026-10-18.md](design/orbits/orbital-update-check-2026-10-18.md).
  The four steps are the order of one run: find the due records (a
  record with no next-update value is always due), advance each due
  object's position, change its motion vector from the influence set
  and the galactic gradient, then set its next-update value from its
  speed.
  Decided (Boss, card taps of 2026-10-18, 5:30 to 5:33 PM EDT, as the coordinator reported them (the cards are in the project chat; the tap results are not readable by this thread)). F1 search
  radius: the largest Hill radius of any object in the galaxy, one
  stored number, Sgr A* left out of that maximum (it is in the smooth
  potential); the nearest 64 are summed exactly and the rest as one
  point mass per sector; GEN.370 first so the radius uses the galaxy's
  own enclosed mass. F2: step 4 runs for every object through the one
  core function (amends card S13: a bound planet or moon works in its
  host's frame with the host's pull taken out; the tide screens stay as
  validity checks). F3 order: each object moves and then gets its vector in turn, not two phases (Boss's "position changes first" is read as position before vector within each object), in the chunk order set below (tier, then mass band), each chunk reading the state at its start, so the row order inside a chunk does not matter (reworded 2026-10-21, 7:45 AM EDT, to match the sweep answers on this item). F4 next due: the speed from the new vector,
  capped at the time for the influence set to change. F5 new records:
  always visited, the position advances only from the record's own
  epoch, then the next-update value is set. The last card, "Is the
  orbital motion update (your four steps) approved to build as
  written?", was answered "Approved as the cards say": the orbital
  motion update with F1 to F5 is APPROVED to build. That answers
  his unclear last sentence ("According to the floor, it is already
  approved"), whose meaning stays unknown. Where this note and older
  text on GEN.109, GEN.139, GEN.290, GEN.340, GEN.341, GEN.342 or
  orbital-updates.md differ, this note wins; those items are reworded
  as their lanes pick them up. Owner lane: Lane 13, after its 8.1 queue,
  in the order GEN.370, GEN.341, GEN.342.
  Decided (Boss, 2026-10-18; his words 5:38 PM EDT, card tap "Tier first,
  then mass" as the coordinator reported it, 5:41 PM EDT): the order of
  the due objects is a stable sort on (tier, mass heaviest first, ties
  by id). Boss: "Overall this should support our most massive to least
  massive. Even within the galactic span high-mass objects are moved
  before low-mass objects. Objects in the galactic frame of reference
  ... such as a rogue planet, an interstellar comet, or a single primary
  star, should all be moved before anything inside a system." Tier is
  the number of hops from the galactic frame, derived from the parent
  link and not stored; the names are labels only: tier 0 (his
  "primary") is every top-level object (rogues, interstellar comets,
  single stars, each system's primary), tier 1 ("secondary") is planets
  and companion stars, tier 2 ("tertiary") is moons, tier 3 ("quinary")
  is small moon satellites; a rogue planet's moon is tier 1. Rows run in
  ordered chunks (tier, then mass band), each seeing the state at its
  start. A planet heavier than a companion star stays in its tier and is
  ordered by mass there (the "bizarre quirk" he accepts); a capture in
  the middle of a run takes effect in the next run's order. Open
  measurement: the sort cost on millions of due rows is not measured yet.
  Headline: 8.3 (the orbital update system).
  Prerequisites: GEN.290, GEN.291.
  Design: [docs/design/orbits/orbital-updates.md](design/orbits/orbital-updates.md)
  Research (2026-10-09, orbital-solvers-and-integrators.md): the Full
  Algorithm's one-year macro step and "nightly" language are superseded
  by real time: perturbation integration is per due object over its
  whole interval with an adaptive integrator (`DOP853`; IAS15-class for
  encounters), not Velocity Verlet in day steps. REBOUND is not a
  dependency (GPL-3.0-only against CC0). The text "`updateOrbits.py` is
  today's positional update" is stale: the code is `planetgen orbits`
  (`cli/orbits.py`) with `db/store.py` `advance_*` and
  `physics/kepler.py`. Replace the collision-detection routine with the
  closest-approach form in collisions-and-mergers.md section 5.2: fix
  `new_radius` for giants (`giant_radius_km(M_new)`), state the
  pair-window rule and window cap (5.3), compute differences from
  sector-relative values, say that R_eff with focusing is a capture
  cross-section, and that the 2.44 Roche factor applies to fluid bodies
  only (rocky 1.26). Cross-link collisions-and-mergers.md.

  - [ ] **GEN.115 The galaxy's own gravity: a smooth disk, bulge and halo potential**
    Boss (2026-10-07 17:11Z) approved scaling the potential with the
    galaxy's shape.
    Boss (2026-10-07 12:25Z): "We'll have to add a galactic gravitational
    gradient but we need to make sure that it's consistent with actual
    science." His research ("Computational Astrodynamics.md") gives the
    model: a Hernquist bulge, a Miyamoto-Nagai disk and an NFW halo (a
    flattened log halo as a setting), with the nearby point masses as
    perturbations on top and Plummer softening of 1 pc. Done: every
    galactic step adds the potential, its masses and scales are settings
    with the document's values at the default galaxy shape (lengths scale
    with the disk scale length otherwise), and tests check the rotation
    curve (229.3 km/s at 8.128 kpc, 213 to 231 km/s from 4 to 20 kpc),
    the vertical pull near the disk and a star staying at its radius over
    many runs.
    Research (2026-10-09, galactic-potential.md): (a) replace
    `calculate_galactic_orbit` and its two constants
    (`GALACTIC_ROTATION_FLAT_VELOCITY_KMS`,
    `GALACTIC_ROTATION_CORE_RADIUS_PC`) with the potential's circular
    speed in the same change, and reseed or migrate the stored galactic
    velocities (stars, systems, phenomena, stand-alone facilities); the
    old curve gives 206 km/s at the Sun and would leave every star
    eccentric in the new potential. (b) Lengths follow the shape, masses
    scale by s^p (default p = 1), with b_d from the shape's scale height
    and c_b from its bulge radius; correct the shipped values to a disk
    scale length of 2,600 pc, bulge 1,580 pc and radius about 15.3 kpc
    (not 2,800 / 200 / 15 kpc). (c) The flattened log halo as written
    (v0 = 175, R_c = 2.5) fails the item's own tests (243.8 km/s at
    8.128 kpc): NFW is the default and the only halo the 229.3 test
    covers; the log halo needs v0 about 177 km/s, R_c about 5.1 kpc and
    its own tests, or is dropped. Plummer softening of 1 pc is for the
    central black hole only. (d) Test tolerances: 229.3 +- 0.1 at 8.128
    kpc; the 213 to 231 band on a 2 kpc grid (continuous extremes 213.47
    and 230.76); Lz conserved to 1e-10; energy drift below 1e-3 over 1
    Gyr at the recommended step; a circular star keeps its radius to 1
    pc over 5 Gyr with dt <= 1 Myr; Kz(1.1 kpc) about 75 Msun/pc2 and
    local density about 0.10 Msun/pc3 at 5%; finite acceleration at (0,
    0, 0). (e) Integration is kick-drift-kick with a per-star step (eta
    0.05 of the pericentre crossing time, dt_max 5 Myr, block steps, a
    step cap with a flag); seeding uses Jeans asymmetric drift and a
    dispersion table from the potential; these could become sub-items. A
    facility has no dispersion and uses the same circular speed
    (integrated in the potential once it has a vertical offset). Decided
    (Boss, 2026-10-10 18:44Z, defaults approved; defaults taken):
    constant 229.3 km/s whatever
    the galaxy's size; Sun distance 8.128 kpc as the test radius and 8.2
    kpc for placing the Sun in the density model (change
    `GALACTIC_CENTER_DISTANCE_LY` from 25,800 ly); NFW only for now.
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: GEN.338, GEN.339, GEN.340. Four deliverables
    with different readers and timing.
    NO FIXED CONTENT (2026-10-16, 8:43 PM EDT): the "constant 229.3 km/s
    whatever the galaxy's size" default above is superseded for the
    number by Boss's ruling (4:11 and 4:14 PM EDT); the circular speed
    follows from the masses derived from the generated galaxy, and 229.3
    is a reference value for a plausibility test. GEN.338 carries the
    rewrite.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the 8.2
  kpc "placement" of the Sun and the change of
  `GALACTIC_CENTER_DISTANCE_LY` are struck by GEN.144 (Boss, 2026-10-16,
  9:43 PM EDT): the galaxy stores no home or Sun position and no value
  places the Sun in the density model; 8.128 kpc stays only as the Milky
  Way test reference.
  Decided (Boss, contradiction sweep card, tapped 7:22 AM EDT 2026-10-21
  and "Derive from the galaxy", as the coordinator reported it): the
  potential's masses and scale lengths are derived from the generated
  galaxy; 2,600 pc and 1,580 pc (and 229.3 km/s) stay test references
  only, never defaults (GEN.338 carries the rewrite).
    Prerequisites: GEN.339.
    Design: [docs/design/orbits/orbital-updates.md](design/orbits/orbital-updates.md)

  - [ ] **GEN.109 N-body influence from every object inside the largest nearby Hill sphere plus the galactic gradient, with a Hill-radius warning**
    Boss (2026-10-03 05:38Z): "Add robust vector geometry updates for
    orbital path influenced by the nearest 10 gravitational bodies that
    are as large or larger than the object in question so that object
    effect each other's orbital path.  Again, we only change
    trajectories when the movement is updated.  Should fire off a
    warning if any object is foudn to be within the hill radius of
    another object." Following "Orbital Update Full Algorithm.md":
    Velocity Verlet over the top influencers from per-sector point-mass
    tables, swept-sphere collision checks, then Hill-sphere crossings
    handled per system. "Computational Astrodynamics.md" adds the
    routines: flybys deflect analytically, and a pair inside a mutual
    Hill sphere is sub-stepped by a 4th-order integrator with the Roche
    limit and contact checked each sub-step. Boss (2026-10-07 17:11Z)
    approved keeping the ring, layer and slot sectors with forces summed
    in galactic coordinates, "but verify the algorithm will work with
    our sector geometry." Rings hold different slot counts, so a
    sector's neighbours across a ring or layer don't line up one to one.
    Done: trajectories change only at updates; warnings go to the debug
    and activity logs; neighbours are found by distance from the
    sector's bounds, not by index; and a test confirms that the
    influencer search finds the same nearest bodies as a brute-force
    search for sectors at the core, at mid radius, at the rim, at the
    top and bottom layers and across the slot-0 seam.
    Boss (2026-10-09 09:01Z, relayed): drop "nearest 10". The influence
    radius is the maximum Hill sphere of the largest nearby object; the
    point masses of every object inside it, plus the galactic
    gravitational gradient, give each visited object's new vector. This
    replaces the nearest-10 rule above (the Hill-radius warning, the
    update-only trajectory changes and the sector-geometry check stand).
    The influencer search test therefore compares the objects found
    inside that radius against a brute-force search.
    Research (2026-10-09, orbital-solvers-and-integrators.md): replace
    the title and the "nearest 10" wording with Boss's 2026-10-09 rule
    (the item's last paragraph); the "top 10" in "Orbital Update Full
    Algorithm.md" and the old orbital-updates.md text is outdated. Add:
    per-sector `max_mass_kg` and `max_mass_id` columns; a Jacobi
    constant `k(R)` per ring; cover lists for objects with a Hill radius
    above 1.5 sector edges (without them 30% of "target inside a heavy
    object's sphere" cases are missed); a search radius widened by the
    cell reach (about 4 pc; 21.6% of neighbours are missed otherwise); a
    `max_exact_members` cap (default 64, to agree with
    collisions-and-mergers.md; the rest as one monopole per sector);
    `geometry.enumerate_sectors_within_radius` in place of the
    `ResolveNeighborSectors` stencil. Plummer softening (1 pc) on the
    central black hole only; ordinary point masses unsoftened (or 1e-3
    to 1e-2 pc); delete the `a_min` filter (it removes every star at
    day-scale steps). Warnings use the gravitational criterion of
    collisions-and-mergers.md section 3.3 (bound or capture candidate,
    deflection of at least 1 degree, or same system), not a plain Hill
    entry (about 200 a day on a full-size galaxy; plain entries go to
    debug); hierarchy members are Kepler-tree nodes exempt from mutual
    warnings and captures, one point mass per system at its barycentre,
    and a flyby inside the outermost orbit's Hill zone is flagged
    "disrupts hierarchy". Collision candidates are a separate mass-blind
    distance query. Extend the test per
    orbital-solvers-and-integrators.md section 6.4 (grid against brute
    force and `cKDTree`, the exact pairwise Hill criterion, a negative
    control without the margin, a cap test, a seed-reproducibility
    test); a lone rogue has an empty set, a rogue within 1 pc of a star
    sees that star. Decided (Boss, 2026-10-10 18:44Z, defaults approved;
    defaults taken): full Hill
    spheres with cover lists rather than clipping to the sector stencil;
    a star cluster counts as its members; no warnings for unbound flybys
    or hierarchical members.
    Boss (2026-10-15, 11:06 PM EDT): the influence set also includes the
    planets and moons of the system by their point masses, so planets and
    moons can be captured or ejected (GEN.289 to GEN.291).
    Note from Lane 11 (2026-10-16, 12:24 AM EDT, GEN.265 merged, #1766):
    the influence rule reads scatter_systems.point_masses_solar
    (db/scatter_systems.py), and member offsets come from
    physics/system_tree.py (stored node phases); the nightly update
    itself writes no member or node row.
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: GEN.341, GEN.342, GEN.343, GEN.344. It holds
    four deliverables that other items need at different points: a
    search (GEN.110, GEN.198, GEN.290 read the set), the acceleration
    and update, the perturbed pass that nobody else builds
    (capture-and-ejection-design.md section 3, work items 2 and 4:
    GEN.290 only decides when to switch a system into it and GEN.291
    only reads its result), and the warnings (GEN.111).
    Scope after the review (2026-10-16 review): the influence set, the
    kernel that feeds the stepper, the perturbed pass and the warnings;
    no integrator of its own for stars (the stepper is child c of
    GEN.115).
    Precision note (GEN.372 audit, Boss card 2026-10-16, 7:36 to 7:38 PM EDT):
    the long force sums here use compensated summation (Neumaier or fsum,
    or mpmath for the long integrations from the galactic centre); the audit
    decided they wait for this item, not before.
  Reworded to match GEN.105 (contradiction sweep, 2026-10-21, 7:45 AM
  EDT; GEN.105's Decided notes win where this item's older text
  differs): the influence radius is the single largest Hill radius of
  any object in the galaxy (one stored number, Sgr A* left out of that
  maximum, GEN.370 first), the nearest 64 are summed exactly and the
  rest as one point mass per sector (the older wording about "nearby"
  and per-ring cover lists is superseded), every due object goes through
  the one core function, sectors are shells, bands and wedges (not
  rings, layers and slots), and the visit order is tier, then mass, in
  chunks that each read the state at their start.
    Prerequisites: GEN.343, GEN.344.
    Design: [docs/design/orbits/orbital-updates.md](design/orbits/orbital-updates.md)

  - [ ] **GEN.110 Rogue planet collisions: asteroid fields, merged giants and new stars**
    Boss (2026-10-03 05:38Z): "If rogue planets ever hit and at least
    one is terrestrial both are destroyed and they turn into an asteroid
    field.  If two rogue gas giant collide we assume they become a
    bigger gas giant losing only a small % of their mass, then we have
    to find out if they would have sufficient mass for nuclear fusion to
    occur and then add a star to the map if that's yes.  If a star does
    get added to the map that gets reported to admin as well and the
    star should get no planets and instead should be a planetary nebula.
    Anything like that" Done as he says, with momentum kept (the
    collision doc's inelastic merger) and every event in the admin
    report.
    Research (2026-10-09, collisions-and-mergers.md): keep Boss's
    wording as the intent and re-scope to the outcome table in the
    design doc section 5.1. A terrestrial body hitting a giant, brown
    dwarf or star is absorbed (no field); hit-and-run and partial
    erosion leave both bodies alive; the fusion check (0.075 Msun, 78.6
    Mjup, a setting) applies to any substellar pair, since two giants
    alone cannot reach it; drop "planetary nebula" (a merger product is
    not one): Option A, no nebula and the star flagged "merger remnant"
    (default), or Option B, a short-lived dark ejecta shell, or reserved
    class X "Merger remnant nebula" text. Such collisions are about
    1e-11 per object per 10 Gyr, so the handler matters for dense
    nebulae and hand-made scenarios. Event-made fields need `mass_kg`,
    `formed_at`, `origin_event_id` and a velocity (add a nullable
    `mass_kg` to `asteroid_fields`); the radius grows from about 1e4 km
    at 1 to 3 km/s, may fall below the 0.001 ly minimum (store the real
    value, display "<63 AU") and is class U (collisional family). Let
    the star generator accept 0.075 to 0.08 Msun (the IMF floor
    `IMF_BREAKS_SOL[0]` is 0.08) or clamp merger stars to 0.08. Decided
    (Boss, 2026-10-10 18:44Z, defaults approved; defaults taken): the
    physical table, with an
    `ALWAYS_DESTROY_TERRESTRIAL` setting for the literal rule (about a
    quarter of Earth-Earth hits at galactic speeds destroy both);
    hit-and-run keeps both bodies, eroded; the fusion check covers brown
    dwarf and star involvement.
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: GEN.345, GEN.346. A 600-line design (outcome
    table, giant merger, fusion check, merger-remnant star, event-made
    fields) behind one item.
    Detection comes from the pair closest-approach library; this item
    keeps the outcome rules (child a) and applying them (child b)
    (2026-10-16 review).
  Prerequisites keep the umbrellas; each umbrella closes with its
  children (2026-10-16 review).
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 3, "Chunk start
  state": every object in one chunk (tier, then mass band) reads the
  state at the chunk start, and a chunk sees the results of the earlier
  chunks, so the row order inside a chunk does not matter; this replaces
  the earlier "later objects see a mix of old and new positions"
  sentence (F3).
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 4, "Every object
  touched": the orbital update writes a motion vector and a next-update
  value for every object step 4 touches; positions stay derived lazily
  from the parent chain. Where GEN.197 says the update writes nothing
  but the top barycentre's point, this wins.
  Decided (Boss, contradiction sweep card, tapped 7:29 AM EDT 2026-10-21
  and "One function of metallicity", as the coordinator reported it):
  the hydrogen-burning limit is one function of metallicity
  (`hydrogen_burning_limit_sol(z)`, 0.074 solar masses at solar Z) that
  feeds this item's fusion check and the brown dwarf split; the 0.075
  Msun (78.6 Mjup) setting above is that function's solar value and 80
  Jupiter masses stays a sampling range only.
  Decided (Boss, contradiction sweep card, tapped 7:30 AM EDT 2026-10-21
  and "Chunk-start rule only", as the coordinator reported it): the
  chunk-start rule (tier, then mass band, each chunk reading the state
  at its start) is the only update-order rule; the earlier "later
  objects see a mix of old and new positions" wording is removed from
  the design note docs/design/orbits/orbital-update-check-2026-10-18.md.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): the decision of Boss,
  2026-10-17, 4:19 PM EDT, filed earlier under GEN.110, belongs here:
  every command does one and only one thing and the order lives only in
  the wrapper's step list (PERF.118, PERF.120); the nightly orbital
  update of this item follows that and replaces `cli.orbits`, which
  advanced planets, moons, stars and binaries in one command. OPS.16's
  nightly run is a step list of that wrapper.
    Update (2026-10-09): physics/closest_approach.py and
    collision_outcome.py are imported only by tests today; the collision
    products here use their result. Finding TEST.306 (Bug Hunt, 12:40 AM
    EDT 2026-10-24 as the lane reported),
    reports/test-306-test-only-modules-2026-10-24.md.
    Prerequisites: GEN.346.
    Design: [docs/design/orbits/orbital-updates.md](design/orbits/orbital-updates.md)
  Folded in (2026-11-07, Boss approved the TODO plan): GEN.139 Orbit-update thresholds: per-object epoch, path-length rule and what the 0.01 mpc applies to (GEN.106 built).
  Mutual-effects scope (Boss, 2:58 PM EST on 2026-11-08, 'everything in a system effects everything else in the system'; docs/design/generation/system-interactions.md): orbital updates move every body under the gravity of every other body of the system (stars, planets, moons, belts), by 3D position; GEN.343 is the perturbed pass.

- [ ] **GEN.111 Email the admin when two objects are inside each other's Hill radius**
  Boss (2026-10-03 05:38Z): "If email is configured and that happens,
  call the API to send an email to admin the exact ID and location
  information for where the objects are located." Done: with SMTP
  configured, each Hill-radius warning from GEN.109 emails the admin the
  two IDs and their positions.
  Research (2026-10-09, orbital-solvers-and-integrators.md):
  event-based, entry only, bound-or-deflecting pairs, no hierarchical
  members, a cooldown and a digest, as in
  orbital-solvers-and-integrators.md section 8; stdlib `smtplib` through
  an RQ job after USR.3. Do not mail on bare Hill-sphere entries; mail
  on collisions, star creation, brown dwarf creation and the
  gravitational-criterion warnings.
  Needs the Hill-warning child of GEN.109 (child d), not the whole
  umbrella (2026-10-16 review).
  Prerequisites: GEN.344.
  Design: [docs/design/orbits/orbital-updates.md](design/orbits/orbital-updates.md)

- [ ] **GEN.157 The `neighbor_galaxies` table drawn from the seed (the real Local Group list is a test reference only, no shipped content)**
  One Alembic revision, no change to existing tables, and the data file
  checked against [R2972] (VizieR J/AJ/144/4) and NED. Hold
  absolute magnitude and distance, never a hand-keyed apparent magnitude
  (the draft's recalled values were off by 0.7 to 1.9 mag). The layout
  already has Mpc and Gpc units, so a galaxy's centre fits the 76-bit position ID (the position part of the 96-bit object ID); add type code 13 `galaxy` in `names/object_id.py` only if
  the neighbours use it as their `uid`.
  Scope after the review (2026-10-16 review): the `neighbor_galaxies`
  table and data file for M31 and its group, the other Local Group
  members and the galaxies beyond (M81, M82, NGC 253, Centaurus A, M83,
  IC 342, Maffei 1, Virgo as one object); the nine Milky Way satellites
  are in `galaxy_components` (GEN.237).
  Decided (Boss, contradiction sweep card, tapped 7:30 AM EDT 2026-10-21
  and "Drawn from the seed", as the coordinator reported it): neighbour
  galaxies (the Local Group) are drawn from the seed by default; the
  real Local Group table is a test reference only and ships as no
  content.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): the 76-bit figure is
  the position part of the 96-bit object ID, not a separate ID; the
  object ID is 96 bits.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1): rewrite as the seed-drawn neighbour table; the list of about 25 real galaxies lives only in a test file, never as shipped data. The data-file wording above is replaced.
  Prerequisites: none.
  Design: [docs/design/galaxy/multiple-galaxies.md](design/galaxy/multiple-galaxies.md)

- [ ] **GEN.198 The gravity field evaluator: pull, potential and tidal gradient at any point from the point masses and the galaxy potential**
  Boss (2026-10-10 20:57Z): the orbits come from point-mass vectors, so
  the same masses give a gravitational field. Done: one function
  returns, for any point and time, the acceleration vector, the
  potential and the tidal tensor (its largest eigenvalue and the size of
  the gradient) from the point masses in and around a sector (the
  influence set of GEN.109) plus the galaxy's smooth potential
  (GEN.115), with Plummer softening; near sources are summed exactly and
  distant ones as per-region aggregates (PERF.72 sets the split). It is
  a pure function of the stored vectors, so the same galaxy gives the
  same field, and course planning (NAV.6) does not use it: it plans
  around keep-out spheres.
  Note (2026-10-10): Boss (22:14Z) asked that the size of each gradient
  measure be built from the preset minimum movement values of the
  orbital update system (THRESHOLDS_M in physics/position.py: galactic
  0.01 mpc, about 2 AU; system 0.01 AU; planetary 100,000 km). The
  gradient step of the evaluator is the threshold of the scale being
  drawn (galactic for a sector, system for the System Map, planetary for
  a moon neighbourhood), read from the same constants, not a copy. See
  the new section in docs/design/orbits/gravity-map.md.
  Prerequisites: GEN.342. Related: GEN.105, NAV.6, PERF.72,
  MAP.167.
  Scope after the review (2026-10-16 review): the tidal tensor and its
  eigenvalue, the galaxy potential term (GEN.115, GEN.285), the near and
  far split with per-region aggregates and the gradient step from
  THRESHOLDS_M; pull and potential at a point come from the field kernel
  (PERF.88). Course planning (NAV.6) reuses nothing from it: NAV.6,
  NAV.25 and NAV.26 plan around keep-out spheres.
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): TEST.131 folded in. Its tests are part of this item and
  land in the same PR (Test Suite Rebuild decision, 2026-10-14): the
  evaluator matches Newton for two bodies to 1e-9 relative; the
  Sun-Earth L1 and L2 points land near 1.5 million km with a saddle in
  the tidal gradient; it stays finite inside a softened source; the
  galaxy potential's rotation curve matches the published one (a
  plausibility target only); the near and far split agrees with the
  exact sum to a stated tolerance on a random sector; the same seed
  gives the same field twice.

- [ ] **GEN.199 Per-zone gravity grid for a sector: stored in a cache and rebuilt when the orbits update**
  Done: for a sector, the field (GEN.198) is sampled at the centre of
  each zone (16 per edge by default, a setting), giving the pull, the
  potential and the tidal strength per zone, with Lagrange and saddle
  points flagged. The grid is derived data held in a cache like the
  Galaxy Map tiles (not in the galaxy tables, so no galaxy migration),
  is built on the work queue, is thrown away when the orbital update
  (GEN.105) moves its sources, and a sector with no neighbours generated
  yet is marked uncharted-edge. A test builds a small sector and checks
  the grid against the evaluator zone by zone.
  Note (2026-10-10): Boss (22:14Z) asked that the size of each gradient
  measure be built from the preset minimum movement values of the
  orbital update system (THRESHOLDS_M in physics/position.py: galactic
  0.01 mpc, about 2 AU; system 0.01 AU; planetary 100,000 km). A zone
  edge is a whole number of those steps (the default sector zone of 0.25
  pc is 25,000 galactic steps) and never finer than one step; a cached
  zone is thrown away only when a source passes its own threshold, the
  same event that sets its next update due time (GEN.106). PERF.72 sets
  the multiples.
  Prerequisites: GEN.198. Related: GEN.105, PERF.72, MAP.167.

- [ ] **GEN.209 Globular clusters are parent objects for their stars and are named when their sector is filled**
  GitHub issue [#1204](https://github.com/dwhagar/planetGen/issues/1204)
  (Boss, 2026-10-10 23:34Z): "Globular clusters will be a parent object
  for the stars within, the stars within the cluster. Clusters will get
  their own unique name when the sector is filled, not before." Done: a
  cluster is a stored object that its stars point to as their parent, it
  has no name until its first sector is filled and then takes one unique
  name, and the cluster pages and the Galaxy Map use the parent link.
  Owner: Foundations lane 2, with the globular cluster group (GEN.159 to
  GEN.164).
  Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
  chunks and shared work): this item is now the umbrella and is done
  when its subitems are: DB.61, GEN.359, MAP.224. GEN.209 needs a schema
  change that its text does not name: `galaxy_components.name` is NOT
  NULL and unique today (db/schema.sql, v97) while the cluster must have
  no name until its first sector is filled, and no column links a star
  to its cluster (the only parent column is `parent_component_id`
  between components).
  Scope after the review (2026-10-16 review): the migration for unnamed
  clusters and the star-to-cluster parent link (child a, Lane 11), the
  sector fill linking cluster stars and naming the cluster at its first
  fill (child b), and the cluster pages and the Galaxy Map using the
  link (child c).
  Data we hold (2026-10-29 8:55 PM EDT): [R1827] (2010 edition), 157
  globular clusters and about 50 columns, is held in
  /mnt/project-files/data/harris/mwgc.dat and read by nothing (Sources 1
  is building its setup entry); galaxy tables from Courteau, Comeron,
  Pizzella and Munoz are in the VizieR folder. Catalog sections 1 and 3.
  Related: GEN.160, GEN.164.

- [ ] **GEN.212 Galactic move in the orbital update as NumPy batches (3 to 4 times on the whole update)**
  Math Research (2026-10-14;
  docs/design/architecture/math-and-library-efficiency.md).
  `db/store.advance_galactic_positions` spends 25.7 us a row in Python;
  a NumPy batch takes 3.8 us and refiles the same addresses on 100,000
  of 100,000 rows. The whole update gains 3 to 4 times because the SQL
  per row costs about as much. Also use the vector
  `solve_eccentric_anomalies` wherever updates are batched (the scalar
  `brentq` is 20.9 us against 1.36 us; production code does not call the
  vector one yet). Done: both folded into the GEN.105 chain with
  identical results. Owner: the Orbital Updates builders, with GEN.105.
  Narrowed (2026-10-16 review): batching the SQL write path
  (executemany, bulk updates) and calling the vector
  `solve_eccentric_anomalies` for batched comets; the NumPy move of the
  stars is the stepper (child c of GEN.115). Moved after that child so
  the loop is rewritten once.
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): GEN.141 folded in. Also swap `solve_eccentric_anomalies`
  for Mikkola or Markley with `brentq` as the fallback (20 to 30 times
  faster for comets; low priority); when planets gain eccentricity
  (MAP.70 and MAP.62 are built), reuse the same non-iterative solver in
  `body_positions.py` and `orbitpositions.js` so the parity test stays
  simple (GEN.374 fixes the JavaScript solver's tolerance first).
  Built code waiting for its caller (audit research, relayed 8:03 PM EDT
  2026-10-22 as the lane's clock reads): `physics/body_positions.py` is built and
  tested but no production Python imports it yet; this item is one of its planned callers. Boss (8:04 PM
  EDT): code built for a pending feature stays.
  Prerequisites: GEN.340. Related: GEN.105, PERF.88.
  Design: [docs/design/architecture/math-and-library-efficiency.md](design/architecture/math-and-library-efficiency.md)

- [ ] **GEN.239 High-velocity clouds and the Magellanic Stream as placed gas clouds (later)**
  Step 10 of the whole-sphere train. High-velocity clouds are the one
  gas item in the halo worth rows: a few hundred, placed like the
  molecular cloud field (`nebula_field`) at 2 to 15 kpc, and the
  Magellanic Stream at about 55 kpc and beyond. The discrete cloud count
  is not known from the searches done; get it before building. Done: the
  clouds exist as placed gas objects and the Stream is a chain of them.
  Later, after the components. Owner: Core (2026-10-15).
  Prerequisites: none. Related: GEN.202, GEN.241.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **GEN.246 Luminous blue variables and hypergiants (later)**
  Design note 5.12. States of the massive-star model like Wolf-Rayet (a
  short window before it, with an ejecta nebula); rare, tens in the
  Galaxy. Done: a very massive star passes through the state before it
  becomes a Wolf-Rayet star or explodes, at the real count, with an
  ejecta nebula. Later: not part of the whole-sphere train and nothing
  in it waits on this; plan after it. Owner: Core, later (2026-10-15).
  Owner: unassigned (was Lane 13) (Boss, 2026-10-16 12:16 AM EDT, goal issue #1677;
  replaces any earlier owner named above). Lane 11 still owns every
  migration revision: ask it before adding a table or column.
  Scatter note (Lane 13, 2026-10-16,
  docs/design/systems/later-phenomena-scatter-rules.md (section 8)): states of
  stars the passes place; the ejecta nebula is hosted at fill; no
  scatter work.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 13
  held it before; this replaces any earlier owner line).
  Data we hold (2026-10-29 8:55 PM EDT): comet_population.json and
  comet_admission.json are in the repo; the Exoplanet Archive and JWST
  selection fits are in the harness JSONs. Catalog section 4.
  Prerequisites: none. Related: GEN.241.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **GEN.248 Tidal streams as placed components of the halo (later)**
  Design note 5.12. Streams (Sagittarius and the thin ones) as an
  elongated density term in the component table; each is too small to
  alter a cell on its own. Done: a cell on a stream expects the extra
  stars and the component table lists the stream. Later: not part of the
  whole-sphere train and nothing in it waits on this; plan after it.
  Owner: Core, later (2026-10-15).
  Prerequisites: none. Related: GEN.239.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **GEN.249 Be stars, carbon stars and Mira variables as star attributes (later)**
  Design note 5.12. State or attribute on an ordinary star (decretion
  disks, carbon stars, Mira variables); no new kind, no new rows. Done:
  each attribute appears on the star at its rate and the star page says
  so. Later: not part of the whole-sphere train and nothing in it waits
  on this; plan after it. Owner: Core, later (2026-10-15).
  Multi-star catalogue (Boss 2026-10-15 6:08 PM EDT): GEN.270 builds Be
  stars (about 20% of B stars) with their `be` flag and decretion disk;
  this item keeps carbon stars and Mira variables. Decide when GEN.270
  lands whether the Be part is closed here.
  Scope after the review (2026-10-16 review): carbon stars and Mira
  variables as star attributes, reusing the `flags` column of the
  multi-star migration; the Be part is GEN.270's. Needs GEN.270 so the
  attribute pattern is built once.
  Prerequisites: GEN.270.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **GEN.255 Drawn jets: Herbig-Haro flows, microquasar jets and pulsar jets along their spin axes**
  Split from GEN.114 (catalogue section 8 item 7). GEN.104 gave every
  rotating object a spin axis; draw the jets of protostars in class Q
  cores (up to 1.5e5 in the Galaxy), microquasars and pulsars along it,
  on the object pages and the maps. Done: each of the three kinds shows
  a jet along its spin axis at its own rate. Later. Owner: Core then
  Interface, later (2026-10-15).
  Owner: unassigned (was Lane 13) (Boss, 2026-10-16 12:16 AM EDT, goal issue #1677;
  replaces any earlier owner named above). Lane 11 still owns every
  migration revision: ask it before adding a table or column.
  Scatter note (Lane 13, 2026-10-16,
  docs/design/systems/later-phenomena-scatter-rules.md (section 8)): derived at
  render; microquasar jets read the stored accreting member.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 13
  held it before; this replaces any earlier owner line).
  Prerequisites: none. Related: GEN.104, GEN.247.
  Design: [docs/design/systems/phenomena-catalogue-and-fill.md](design/systems/phenomena-catalogue-and-fill.md)

- [ ] **GEN.256 A radiation hazard score derived from distance to hot stars, Wolf-Rayet stars, remnants and magnetars**
  Split from GEN.114 (catalogue section 8 item 7). A derived value, not
  an object: the dose at a point from the O and B stars, Wolf-Rayet
  stars, remnants and active magnetars near it (a giant flare of 1e46
  erg delivers 8.4e7 erg/cm2 at 1 pc), feeding the habitability
  radiation term; a flag within 10 pc of an active magnetar. Done: a
  system page shows its score and the terms behind it. Later. Owner:
  Core, later (2026-10-15).
  Owner: unassigned (was Lane 13) (Boss, 2026-10-16 12:16 AM EDT, goal issue #1677;
  replaces any earlier owner named above). Lane 11 still owns every
  migration revision: ask it before adding a table or column.
  Scatter note (Lane 13, 2026-10-16,
  docs/design/systems/later-phenomena-scatter-rules.md (section 8)): reads
  scatter rows through the stage C region query; it needs the magnetar
  rows (GEN.278) to see the 10 pc flag before the fill.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 13
  held it before; this replaces any earlier owner line).
  Update (2026-10-09): Habitability lane F (2026-10-23, GEN.413 merged
  as #2761): the ozone code carries a helio_multiplier (the star-wind
  scaling of the ozone destruction) that has no source; this item
  decides its law, or a labelled stand-in stays.
  Prerequisites: none. Related: GEN.113, GEN.436, GEN.444.
  Design: [docs/design/systems/phenomena-catalogue-and-fill.md](design/systems/phenomena-catalogue-and-fill.md)

- [ ] **GEN.257 A Fermi-bubble overlay on the Galaxy Map**
  Split from GEN.114 (catalogue section 8 item 7). The two lobes of
  about 50 degrees and 8 kpc above and below the nucleus, drawn as an
  overlay on the Galaxy Map, no objects. Done: the overlay can be shown
  and hidden and sits where the data puts it. Later. Owner: Interface,
  later (2026-10-15).
  Owner: unassigned (was Lane 13) (Boss, 2026-10-16 12:16 AM EDT, goal issue #1677;
  replaces any earlier owner named above). Lane 11 still owns every
  migration revision: ask it before adding a table or column.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 13
  held it before; this replaces any earlier owner line).
  Prerequisites: none. Related: GEN.113.
  Design: [docs/design/systems/phenomena-catalogue-and-fill.md](design/systems/phenomena-catalogue-and-fill.md)

- [ ] **GEN.290 An encounter search that cannot miss a pass at large steps (100 years per second)**
  Finding (orbital-encounters research, 2026-10-15, kind: gap in
  GEN.109): GEN.109 describes forces from nearby bodies but no search
  for close passes that stays safe when one step covers many years. A
  pass at speed v and distance b needs a slice well under b / v (a
  star-on-star pass at 40 km/s and 1,000 AU takes about 120 years), so a
  century in one step steps straight over it. Done: a design for
  stepping each object in slices short enough that a pass is never
  missed, or an analytic closest-approach test between the paths of
  nearby bodies over the whole step (a body with a mass at or above the
  host's, such as a black hole or a neutron star, first), so that a
  system is switched to the sub-stepped integrator only while a
  perturber is inside its Hill sphere or its planets' orbits and every
  other system keeps the cheap clockwork; the cost estimate on the
  benchmark galaxy; and a test with a seeded black hole passing a seeded
  system at a large step. Source: Boss's question of 2026-10-15 at 10:53
  PM EDT (if the orbital motion ran 100 years of movement in 1 second,
  what would the program account for when a black hole or neutron star
  got close to a planetary system, and would planets be ejected?) and
  its answer, /mnt/project-files/research/orbital-encounters/answer.md.
  Boss asked on 2026-10-15 (11:06 PM EDT) for these gaps to be filled;
  they join the Phase 2 and 3 workflow and no lane builds them yet.
  Placement: Phase 2, after GEN.109 and GEN.289. Passing bodies (black
  holes, neutron stars, any body at or above the host's mass) are
  searched first; GEN.109's Hill-sphere influence radius decides who
  joins a system's set. Boss's design (2026-10-15, 11:06 PM EDT): at
  each step in which orbital changes are calculated, a planet or moon is
  moved by the summed gravitational influence of point masses (the
  vector of the gravitational gradient of the space it occupies), the
  other planets and moons of its system counted by their point masses
  too, plus passing objects such as black holes and neutron stars, so
  planets can be captured or ejected; the orbital path comes out right
  and agrees with the pass-through-the-sphere logic (the sector-crossing
  guard of GEN.223 and GEN.265).
  Prerequisites: GEN.343. Related: GEN.105,
  GEN.109,
  GEN.110,
  GEN.115,
  GEN.223.
  Scope after the review (2026-10-16 review): deciding per system when
  to switch to the perturbed pass (passing bodies of host mass or more
  first, the system-radius filter from the first child of GEN.109), the
  cost estimate on the benchmark galaxy and the seeded black-hole test;
  the closest-approach maths comes from the library.
  Reworded to match GEN.105 (contradiction sweep, 2026-10-21, 7:45 AM
  EDT; GEN.105's Decided notes win where this item's older text
  differs): the encounter search runs inside the same visit order (tier,
  then mass band, chunk-start state) and uses the one global search
  radius (largest Hill radius, GEN.370 first) to decide who joins a
  system's set; a bound planet or moon works in its host's frame with
  the host's pull taken out (F2).

- [ ] **GEN.291 A bound planet becomes a rogue planet when an encounter unbinds it: the unbind and capture test and the event log**
  Finding (orbital-encounters research, 2026-10-15, kind: missing
  behaviour): nothing in the update decides whether a planet stays
  bound; rogue planets come only from generation, never from the update.
  The design table in docs/design/orbits/orbital-updates.md (an object flung
  out is kept and flagged, never deleted) is marked to come. Done: after
  every encounter the planets' specific energy and eccentricity relative
  to their star are recomputed (state_vectors.elements_from_state
  handles hyperbolas); a planet at or above zero energy, or past the
  system's Hill radius, is flagged unbound and becomes a rogue planet
  row (kept, never deleted), a captured body gets an orbit around its
  new host, and every ejection, capture, collision and warning goes to
  the admin activity log with the event time. Collisions use GEN.110.
  Tests: a black hole passing a seeded system ejects the outer planets
  first, and the totals before and after match the rule. Source: Boss's
  question of 2026-10-15 at 10:53 PM EDT (if the orbital motion ran 100
  years of movement in 1 second, what would the program account for when
  a black hole or neutron star got close to a planetary system, and
  would planets be ejected?) and its answer,
  /mnt/project-files/research/orbital-encounters/answer.md. Boss asked
  on 2026-10-15 (11:06 PM EDT) for these gaps to be filled; they join
  the Phase 2 and 3 workflow and no lane builds them yet. Placement:
  Phase 2, last step of the orbital thread, after GEN.289, GEN.290 and
  GEN.110, and before GEN.105 is done (its parent). Boss's design
  (2026-10-15, 11:06 PM EDT): at each step in which orbital changes are
  calculated, a planet or moon is moved by the summed gravitational
  influence of point masses (the vector of the gravitational gradient of
  the space it occupies), the other planets and moons of its system
  counted by their point masses too, plus passing objects such as black
  holes and neutron stars, so planets can be captured or ejected; the
  orbital path comes out right and agrees with the
  pass-through-the-sphere logic (the sector-crossing guard of GEN.223
  and GEN.265).
  Prerequisites: GEN.290, GEN.343, GEN.346. Related:
  GEN.105,
  GEN.109, GEN.110,
  GEN.115, GEN.223, GEN.289, GEN.290.
  The unbind and capture test and the rogue-planet conversion; its
  "event log" half is calls to `record_event` (ejection, capture)
  (2026-10-16 review).
  Unified orbited-body design (GEN.550, design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md,
  coordinator 2026-10-17, 11:29 PM EDT as relayed): gets simpler: with
  one body model a planet that leaves its star changes its parent and
  keeps its row, ID and moons; there is no second `rogue-planet` table
  row to create (the design is approved, Boss's cards of 11:28 to 11:31 PM EDT).

- [ ] **GEN.292 Run the orbital update for a stated span in one go from the command line (elapsed years)**
  Finding (orbital-encounters research, 2026-10-15, kind: gap in
  GEN.105): GEN.105 records Boss's wish (2026-10-07) for an option that
  advances the galaxy by a stated extra span in one go, with the default
  one day of real time for one day of orbit. orbit_clock(conn,
  elapsed_years=...) in db/store.py already steps by a chosen number of
  years, but only tests call it, so the command line (planetgen.cli)
  still only runs to wall-clock time. Done: a documented option on the
  orbital update command (for example --advance-years or --advance-days)
  that runs one update over that span, shows the span in the progress
  and the activity log, refuses a span over the one billion year
  interval cap unless told otherwise, and says in the output which
  behaviours do not hold at that span until GEN.290 lands (clockwork
  phases stay correct at any span; nothing perturbs). Test: a
  one-century step equals the same century run as many short steps for
  the clockwork objects. Source: Boss's question of 2026-10-15 at 10:53
  PM EDT (if the orbital motion ran 100 years of movement in 1 second,
  what would the program account for when a black hole or neutron star
  got close to a planetary system, and would planets be ejected?) and
  its answer, /mnt/project-files/research/orbital-encounters/answer.md.
  Boss asked on 2026-10-15 (11:06 PM EDT) for these gaps to be filled;
  they join the Phase 2 and 3 workflow and no lane builds them yet.
  Placement: Phase 3, with the gravity map thread, once the integrator
  exists (the option is how the behaviour of GEN.289 to GEN.291 is
  exercised at 100 years per second). Boss's design (2026-10-15, 11:06
  PM EDT): at each step in which orbital changes are calculated, a
  planet or moon is moved by the summed gravitational influence of point
  masses (the vector of the gravitational gradient of the space it
  occupies), the other planets and moons of its system counted by their
  point masses too, plus passing objects such as black holes and neutron
  stars, so planets can be captured or ejected; the orbital path comes
  out right and agrees with the pass-through-the-sphere logic (the
  sector-crossing guard of GEN.223 and GEN.265).
  Prerequisite: GEN.291. Related: GEN.105, GEN.223, GEN.290.

- [ ] **GEN.293 Long-step rules for hypervelocity stars that leave the sector grid and for parabolic comets**
  Finding (orbital-encounters research, 2026-10-15, kind: undefined
  behaviour at long steps): hypervelocity stars fly in a straight line
  with no galactic pull (db/store.py, galaxy/straight_line.py), so a
  long enough step puts one outside every sector; what index.sector_at
  does for a position that has left the galaxy was not traced. A
  parabolic comet's anomaly grows without wrapping
  (advance_comet_orbits), so a long step puts it very far from its star
  and nothing ends the pass or marks the comet gone. Done: the rule for
  each case written and tested: a star past the outer limit of the
  sector grid is kept and flagged (never deleted) and found by the
  intergalactic frame (GEN.223, GEN.238) instead of failing a sector
  lookup, and a parabolic comet beyond a stated distance from its host
  is marked as having left the system and stops being advanced. Tests at
  a step of 100 years and of 1,000,000 years. Source: Boss's question of
  2026-10-15 at 10:53 PM EDT (if the orbital motion ran 100 years of
  movement in 1 second, what would the program account for when a black
  hole or neutron star got close to a planetary system, and would
  planets be ejected?) and its answer,
  /mnt/project-files/research/orbital-encounters/answer.md. Boss asked
  on 2026-10-15 (11:06 PM EDT) for these gaps to be filled; they join
  the Phase 2 and 3 workflow and no lane builds them yet. Placement:
  Phase 3, with GEN.292, after GEN.290 (the long-step rules sit on the
  encounter search). Boss's design (2026-10-15, 11:06 PM EDT): at each
  step in which orbital changes are calculated, a planet or moon is
  moved by the summed gravitational influence of point masses (the
  vector of the gravitational gradient of the space it occupies), the
  other planets and moons of its system counted by their point masses
  too, plus passing objects such as black holes and neutron stars, so
  planets can be captured or ejected; the orbital path comes out right
  and agrees with the pass-through-the-sphere logic (the sector-crossing
  guard of GEN.223 and GEN.265).
  Prerequisite: GEN.290. Related: GEN.105, GEN.223, GEN.232, GEN.238.

- [ ] **GEN.295 Nebulae as point groups whose shape follows the orbital update (design and research)**
  Boss asked (2026-10-16, 1:01 AM EDT, project chat): "should nebulae be
  a group of points that then as orbits update the nebula changes
  shape?" Answer given to him: yes in principle, it follows from GEN.294
  (every object one SpatialPosition3D with point mass and movement
  vector). Design and research only, nothing built, no lane. Today a
  nebula is one point (centre, one scalar galactic_orbital_speed_kms,
  epoch_unix, radius_ly as a bounding sphere) plus a shape fixed when it
  was made: 4 to 8 metaballs in nebula_shape_balls (centre and radius,
  no mass, no velocity) and the ellipsoid, warp, noise and isovalue
  columns (GEN.75, galaxy/nebula_shape.py); it moves rigidly and never
  changes shape. Done: a design note
  (docs/design/nebulae-as-point-groups.md, with its
  docs/design/README.md row) that answers: (1) the points: each a
  SpatialPosition3D with mass and vector (cloud parcels), how many per
  nebula by class (the 4 to 8 balls today, or tens for fidelity), and
  the storage cost per count (seven doubles and a key is about 80 bytes
  a point, so 8 points over the 163,000 field clouds of classes M and N
  is about 100 MB [C], to be checked against
  nebula-density-vs-reality.md); whether the small P and Q clouds stay
  single points; (2) how the shape and bounds are derived at each
  update: the metaball field summed from the points' masses and radii,
  the isovalue, the bounding radius_ly and the containment tests
  (inside_nebula_id, the stars placed inside by GEN.241, the map's soft
  sprites MAP.176/MAP.178) recomputed, and when a stored shape is
  rebuilt rather than carried; (3) what point-mass gravity cannot
  capture and what stands in for it: gas pressure and turbulence,
  magnetic fields, radiation pressure and photoionisation, shocks, star
  formation consuming the gas, stellar feedback, and the expansion of
  supernova remnants and planetary nebulae (analytic radius against age
  rather than gravity); (4) the timescale: a giant molecular cloud of 30
  pc crossing at about 3 km/s takes about 10 Myr [C], galactic shear
  (Oort A about 15 km/s/kpc) shapes a cloud over a few tens of Myr [C],
  so shape change is invisible at one day a step and shows only on long
  steps (GEN.292) such as 1 Myr, about three hours at 100 years a
  second; (5) a recommendation, including whether the points orbit under
  GEN.109's influence rule or only the galaxy's potential (GEN.115) and
  a cap per nebula so the nightly cost stays bounded (PERF.103's row ceiling counts every point). Source:
  Boss's question and the coordinator's answer. Phase 3, after GEN.294,
  GEN.109 and GEN.292.
  Prerequisites: GEN.292. Related: GEN.75, GEN.115,
  GEN.241, GEN.289, GEN.293, MAP.176, MAP.178.

- [ ] **GEN.296 The uncharted-star information panel shows the star's metallicity [Fe/H], which is already stored on bright_stars**
  Finding from Lane 12 (2026-10-16, 4:58 AM EDT, GEN.158 merged as
  #1789): the sector map's star information panel now shows "Metallicity
  [Fe/H]", but the panel for an uncharted star (a bright star not yet
  built into a system) does not, although the value is stored on
  bright_stars (migration 0095). Done: the uncharted-star panel (and the
  uncharted phenomenon page of MAP.211 where a star is shown) shows the
  same Metallicity [Fe/H] line with the same format as the built-star
  panel, with a test. Owner: unassigned (small, fits Lane 12 beside
  GEN.159).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 12
  held it before; this replaces any earlier owner line).
  Prerequisites: none. Related: GEN.158, MAP.211.

- [ ] **GEN.301 Headline of 8.1: the new generate scatters, accurate galactic generation and scattering including the halo**
  Boss (2026-10-16, 1:07 PM EDT): "I also want the new generate scatters
  as a headline of 8.1 as well as infinite zoom. Accurate galactic
  generation and scattering including the halo." Umbrella and the second
  headline of 8.1 (the first is the fly-through Galaxy Map, MAP.146).
  Done when the three scatters fill the whole sphere out to the 262 kpc
  reach from one rule set and a per-sector profile (GEN.240), with the
  satellites, clusters and wanderers placed as components (GEN.237,
  GEN.238, GEN.244), every nebula built with real stars (GEN.241 to
  GEN.243), a realistic galactic core with real density and a per-cell
  cap (GEN.280 to GEN.285), the halo luminosity floor tier (GEN.283) and
  its sliders (UX.116), the stellar evolution fixes that keep the bright
  giants honest (GEN.286, GEN.287, GEN.259), and the audits that show
  every kind of object is represented at its expected frequency
  (TEST.159, TEST.160).
  Headline: 8.1 (the new generate scatters: accurate galactic generation
  and scattering, including the halo).
  Owner: unassigned (was Lane 15, a retired lane; the 8.1 queue of 2026-10-22 is in reports/8-1-core-queues-2026-10-22.md).
  Prerequisites: SEC.33, TEST.261.
  GEN.639, GEN.445, DOC.75, TEST.300.
  Decided (Boss, 2026-10-17, 10:02 AM EDT, card "Add a lane to shorten
  the 8.1 headline chain?", tapped "Split Lane 13"; relayed by the
  coordinator): a new generation lane takes Lane 13's stellar tables and
  small items so the nebula and cluster line (GEN.320, 321, 243, 241,
  244, 282) and the stellar line run at once. Boss did not choose a test
  lane or the other lane-less chains; they stay as they are. The split
  list is /mnt/project-files/reports/core3-split-list-2026-10-17.md;
  items move only after Lane 13 confirms which it has not started, and
  their owner lines change then.
  Lanes (Boss, 2026-10-17, relayed in words by the coordinator): 10:06
  AM EDT, "Keep bug hunt strictly for bugs, Cores 1-5 each should have a
  distinct lane to 8.1 starting at foundations moving forward. Don't
  cancel any existing task." 10:11 AM EDT, card "Start a separate
  little-things lane?", tapped "Lane 15 first": no separate little-things
  lane, Lane 15 takes the small, dependency-free foundation items first.
  10:17 AM EDT, card "Hold Lane 14's 8.4 items until its 8.1 chain is
  built?", tapped "Hold 8.4" (lifted 2026-10-21, see GEN.555). 10:20 AM EDT, card "Who does the GEN.406
  galaxy research?", tapped "New research thread". This replaces the
  "second generation lane" of the 10:02 AM EDT choice. Every open 8.1
  item now carries its lane in an Owner note; the full order is
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md.
  DB.72 (the band_index overflow, #2060, migration 0108, merged by Bug
  Hunt at 1:56 PM EDT as the lane reported) is done: band_index is INT
  in bright_stars, sector_stats and phenomenon_scatter. The schema
  sweeps passed (59, 120 and 342 tests) but `scripts/test.py changed`
  was not run on that branch, and Boss's 65,536-shell job
  (job-20261017-162736-67d4) has not been rerun: the full job has to be
  rerun to confirm no other overflow before the scatter is called safe
  at that depth.
  Note (Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first"): this headline stays
  as written, the halo and intergalactic generation always on, because
  8.1 gets it working first; 8.5 makes it a switch that defaults to off
  (GEN.537 design, GEN.538, MAP.248, UX.137, TEST.226, goal #2095). The
  whole-sphere audits of 8.1 (TEST.159, TEST.160, TEST.185) will run
  with the switch on once it exists.
  Boss (12:04 AM EDT, 2026-10-18, card 'Pull into 8.1', as the
  coordinator relayed): GEN.572, the exact AU per light-year and
  light-year per parsec, joins the 8.1 changes before the one rescatter
  (it changes a nebula's stored radius).
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the core
  range is GEN.280 to GEN.284: GEN.285 no longer gates the 8.1 headline
  (Boss's card, 2026-10-16, 8:41 PM EDT, see GEN.285) and stays in 8.3.
  Design: [docs/design/galaxy/intergalactic-and-halo-contents.md](design/galaxy/intergalactic-and-halo-contents.md)

- [ ] **GEN.302 A region object: a sphere, box, shell, band, wedge or set of sectors, and the systems and phenomena inside it**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. One library type for "an area
  the admin chose": its shape and parameters, a stable text form for
  plans and the density table, a membership test, and the list of stored
  objects and unbuilt scatter cells inside it, read through the cell key
  (GEN.276). Done: the type with tests for every shape, containment edge
  cases and the cover of a region by cell key runs.
  Scope after the review (2026-10-16 review): only the new shapes
  (sphere, box, set), the union and the stable text form, and the object
  and scatter membership by cell key; shell, band, wedge and ball come
  from `planetgen/galaxy/span.py` (`Span`) and
  `planetgen/galaxy/region.py` (`Region`).
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: none. Related: ADM.57, NAV.60.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **GEN.339 Generated and stored galactic velocities follow the potential: the old curve is replaced, dispersions are seeded, stored velocities are reseeded**
  Split from GEN.115 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). Replace
  `galactic_orbit.calculate_galactic_orbit` and its two constants
  (GALACTIC_ROTATION_FLAT_VELOCITY_KMS,
  GALACTIC_ROTATION_CORE_RADIUS_PC) with child a's circular speed; seed
  each object as v_c(R) along the tangent plus a peculiar part (Jeans
  asymmetric drift and the dispersion table of galactic-potential.md
  section 8; runaways keep `runaway_speed_kms`; a stand-alone facility
  takes v_c(R) with no dispersion); reseed or migrate the stored
  velocity vectors of stars, systems, phenomena and facilities. Why: the
  old curve gives 206 km/s at the Sun and would leave every star
  eccentric in the new potential. Done: a new galaxy's stars at 8.128
  kpc average 229.3 km/s with the stated dispersions, an old galaxy run
  through the reseed step gives the same distribution, and the old
  function and constants are gone.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the Done
  test target of 229.3 km/s at 8.128 kpc is superseded by GEN.338's
  rewrite (2026-10-16, 8:43 PM EDT): the speed follows from the
  potential derived from the generated galaxy, and 229.3 is only a
  plausibility reference for a Milky Way shaped galaxy. Per-position
  calculations replace every Sun-radius use (GEN.378, Boss, 9:43 PM
  EDT).
  Prerequisites: GEN.338. Related: GEN.115.
  Lane 13 (11:48 PM EST 2026-11-17): galaxy/sky.py seeds the stand-in velocity of an unbuilt scatter star from its uid (view only, nothing stored); key it on the scatter seed when this is built.

- [ ] **GEN.343 The perturbed pass for a system: host, siblings, moons and outside perturbers integrated through an encounter**
  Split from GEN.109 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). capture-and-ejection-design.md
  section 3, Tier 2: an adaptive integrator (DOP853 or IAS15-class,
  REBOUND is not a dependency) through an encounter, in the host's frame
  with the host tide subtracted, moons with their planet, positions
  relative to the host, energy-based error control, the Roche limit and
  contact checked every sub-step. No item builds this today. Done: tests
  against a direct three-body integration, energy conserved to a stated
  tolerance in an isolated system, a head-on analytic flyby, far passes
  against the tidal approximation, and one 100-year step against a
  hundred one-year steps; a system with no perturber still takes the
  cheap clockwork.
  Prerequisites: GEN.342. Related: GEN.109.

- [ ] **GEN.344 Hill-radius warnings by the gravitational criterion, to the debug and activity logs**
  Split from GEN.109 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). A warning is raised only for a
  bound or capture candidate, a deflection of at least 1 degree, or the
  same system (collisions-and-mergers.md section 3.3), not for a plain
  Hill entry (about 200 a day on a full-size galaxy; plain entries go to
  debug). Hierarchy members are exempt from mutual warnings and
  captures, a flyby inside the outermost orbit's Hill zone is flagged
  'disrupts hierarchy', and an unbound flyby warns nothing. Done: a
  warning reaches the debug and activity logs with both ids and
  positions, a seeded pair inside each other's Hill sphere warns once
  and a hierarchy pair never does.
  Prerequisites: GEN.342. Related: GEN.109.

- [ ] **GEN.346 Applying a collision to the galaxy: new asteroid field, merged giant, merger-remnant star, retired bodies, events**
  Split from GEN.110 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The update step that finds
  colliding rogues with the closest-approach library (differences taken
  from sector-relative values, the 5.3 pair windows and window cap,
  pairs that include a body already consumed in the run dropped, nothing
  deleted mid-loop) and applies child a's outcome: it creates the field
  (mass_kg, formed_at, origin_event_id and a velocity, columns from
  GEN.294:m, not a second migration), the merged giant or the star
  (reported to the admin), retires the destroyed bodies under the
  object-ID rules of GEN.197, and writes each event through GEN.197's
  `record_event`. Done: two seeded rogues on a collision course go
  through the
  update to a field, a merged giant and a star, each in the event
  record.
  Unified orbited-body design (GEN.550, design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md,
  coordinator 2026-10-17, 11:29 PM EDT as relayed): gets simpler in the
  same way as GEN.291: an unbinding changes the parent link only
  (storage item DB.73).
  Prerequisites: GEN.197.
  Related: GEN.110.

- [ ] **GEN.347 The last-collisions admin view and the test that runs the whole collision path**
  Split from GEN.143 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The admin report of design
  section 7 and a 'last collisions' admin view over child a's table; the
  cross-links from nebula-and-asteroid-field-classes.md and
  interstellar-object-rates.md to collisions-and-mergers.md; a test that
  seeds two rogues on a collision course and runs the whole update
  through the field, giant-merger and star branches. Done: the view
  lists the three outcomes of the test and the test passes.
  Prerequisites: GEN.346. Related: GEN.347.
  Also covers (duplicate) (2026-11-07, Boss approved the TODO plan): GEN.143 The orbital-event admin report, the last-collisions view and a test that runs the whole collision path.

- [ ] **GEN.349 API output and stored-column readers take Quantity; the grep test fails on a hand-written conversion factor; the old helpers are removed**
  Split from GEN.300 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The last call sites (the API
  output and the readers of stored columns), the removal of every helper
  the sweep made unused, and a test that greps src for a hand conversion
  factor outside the ladder table so a new one fails the suite. Done:
  the grep test passes and no compatibility layer is left.
  Rescoped (relayed 10:45 AM EDT 2026-10-22): the sweep builds on
  GEN.569's Quantity, through GEN.348 and UX.128.
  Lane 13 withdrew its boundary proposal for this item and GEN.571 (relayed
  7:57 PM EDT 2026-10-22 as the lane's clock reads); the earlier
  scoping stands. Lane 13's survey is in
  /mnt/project-files/handoffs/gen349-survey-core3-2026-10-22.md. Owner:
  none for now, returned to the pool (Boss, 7:44 PM EDT 2026-10-22: work
  outside 8.1 is paused until 8.1 is complete).
  Prerequisites: UX.128. Related: GEN.349.
  Folded in (2026-11-07, Boss approved the TODO plan): GEN.300 Every quantity in the code moves onto the Quantity class, and hand conversions are removed.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.358 GEN.94's rules and the four exotic-environment additions reach planet formation**
  Split from GEN.95 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Apply the rule table inside
  `apply_cloud`: the photoevaporation cut radius scales with host mass
  (200/50/10 AU is the solar-mass calibration); planetary nebulae H to L
  flag a circumbinary young disc only for a close-binary central star
  and never planets; an engulfed giant of over 5 Jupiter masses sets the
  'swallowed giant' flag; surviving planets near the engulfment radius
  get an eccentricity draw up to about 0.3; orbits expand by a (M_star +
  M_planet) = constant under adiabatic mass loss (impulsive loss by
  vis-viva, unbound above half the mass lost, engulfment overrides).
  Done: a test for each rule and the worked example (1 AU round 1 Msun
  dropping to 0.6 Msun moves to 1.67 AU).
  Research (2026-10-09, Lane 14 report 2026-10-28): GEN.357 merged
  (#3367): a system placed in a seeded field cloud (classes M, N, P, Q)
  now carries the cloud, the radiation tier and an Al-26 enrichment
  factor in memory only (cloud_effects: no column, nothing reads it
  after a save; this item or the habitability index decides whether to
  store it). Stored nebulae and remnants (classes C to L, R to W) still
  reach a system through the containment pass after the save (GEN.99
  hands them to StarSystem.apply_cloud). Host stars sit at the cloud
  centre (stand-in tuning.CLOUD_HOST_MIN_DISTANCE_PC); Wolf-Rayet hosts
  of class X add nothing yet.
  Research (2026-10-09, Lane 14 report 2026-10-28): Stand-ins from
  GEN.357 to enter in the stand-in registry
  (docs/design/stand-in-values.md, tweak levels to be set by the owner):
  CLOUD_FUV_FRACTION_BY_TEFF_K, CLOUD_G0_TIER_EDGES,
  CLOUD_HOST_MIN_DISTANCE_PC (every host at the cloud centre),
  CLOUD_CLASS_RADIATION_TIER, CLOUD_ENRICHMENT_* (design-note rule
  table); HABING_FLUX_ERG_CM2_S is sourced; the O9V luminosity uses the
  MIST zero-age row (3.1e4 Lsun) instead of the design table (1e5).
  Prerequisites: GEN.357. Related: GEN.95.
  Folded in (2026-11-07, Boss approved the TODO plan): GEN.93 Nebula conditions in planet generation. Its Done line: generation knows a system's surrounding cloud while it runs (today `surrounding_cloud` is set only when a system is loaded) and applies GEN.94's rules to planet formation and surface conditions.

- [ ] **GEN.360 Asteroid fields and belts render from their uid: one seeded generator in a shared asteroidfield.js for dust, rocks and heroes**
  Split from GEN.112 (2026-10-16, Boss (2026-10-16, 3:00 PM EDT):
  "recommendations are otherwise approved" (the decision cards). The
  plan in docs/design/systems/nebula-and-asteroid-field-classes.md, section
  "Asteroid fields and belts as rendered object systems", is approved;
  this is step 1 of its PR order). Today `systemview3d.js` seeds the
  belt from the database id, which changes when the database is rebuilt,
  and draws 700 points. Done: the render seed is `unit_seed(galaxy_seed,
  "asteroid-render", render_version/uid_hex)` computed on the server and
  passed in the view data; one `asteroidfield.js` generates dust, rocks
  and heroes from it (truncated power-law sizes, belt and field
  distributions, exaggerated sizes with a stated factor) and replaces
  `BELT_PARTICLES = 700`; the same uid gives the same bodies after a
  database rebuild. Tests: the first 1,000 sizes and positions hash the
  same for the same seed and differ for another uid; the sizes match the
  truncated Pareto (KS test); no rock overlaps; Kirkwood gaps stay
  empty.
  Prerequisites: none. Related: GEN.112, GEN.110.
  Design: [docs/design/systems/nebula-and-asteroid-field-classes.md](design/systems/nebula-and-asteroid-field-classes.md)

- [ ] **GEN.362 Rocks are instanced meshes in chunks with three levels of detail, within a frame budget**
  Split from GEN.112 (2026-10-16, Boss (2026-10-16, 3:00 PM EDT):
  "recommendations are otherwise approved" (the decision cards). The
  plan in docs/design/systems/nebula-and-asteroid-field-classes.md, section
  "Asteroid fields and belts as rendered object systems", is approved;
  this is step 3 of its PR order). Done: rocks are per-chunk
  `InstancedMesh` objects (a 4x4x4 grid, so whole chunks cull) from 4 to
  6 noise-displaced variants at 80, 180 and 320 triangles, chosen by
  chunk distance; the dust, rock and hero layers appear and fade with
  the camera distance rules of the plan (sprite beyond 8 radii, dust
  inside 3, rocks inside 1, heroes inside 0.2); colours come from the
  composition family. A browser test measures 5,000 instances against a
  frame budget and reports the figure.
  Prerequisites: GEN.361. Related: GEN.112.
  Design: [docs/design/systems/nebula-and-asteroid-field-classes.md](design/systems/nebula-and-asteroid-field-classes.md)

- [ ] **GEN.363 Belt bodies move on the GPU: the vertex shader solves Kepler from per-instance elements**
  Split from GEN.112 (2026-10-16, Boss (2026-10-16, 3:00 PM EDT):
  "recommendations are otherwise approved" (the decision cards). The
  plan in docs/design/systems/nebula-and-asteroid-field-classes.md, section
  "Asteroid fields and belts as rendered object systems", is approved;
  this is step 4 of its PR order). A belt is still one object for
  positional updates; only its drawing moves bodies. Done: the vertex
  shader solves Kepler from per-instance elements (a, e, i, Omega,
  omega, M0) and a time uniform, mean motion sqrt(mu/a^3); nothing is
  stored per body; the view's `update(years)` drives it; field bodies
  are static or spin rigidly and slowly from the seed; picking still
  selects the whole belt or field. A test compares the shader positions
  with the Python solver for a few bodies.
  Prerequisites: GEN.362. Related: GEN.112, GEN.105.
  Design: [docs/design/systems/nebula-and-asteroid-field-classes.md](design/systems/nebula-and-asteroid-field-classes.md)

- [ ] **GEN.380 The galaxy type draw: stellar mass from a Schechter function, then the family from the mass-dependent fractions, then the halo mass**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. A pure function of the galaxy seed,
  `draw_galaxy_type(seed)`, returns the family, the stellar mass and the
  halo mass. It calls GEN.400's `draw_mass_chain` for the stellar mass
  (the double Schechter function) and the halo mass (the stellar-to-halo
  relation with its scatter), with no second draw of either, and adds
  the family from the mass-dependent morphology fractions (with the
  survey fits docs/design/galaxy/galaxy-types.md names) and the other families'
  mass ranges; GEN.400's first-family range is the default the family
  limits widen. The mass limits are settings whose defaults
  docs/design/galaxy/galaxy-types.md states, so that the galaxy's visible
  extent fits the 262 kpc reach. It draws through
  `unit_seed(galaxy_seed, ...)` and the one random wrapper
  (planetgen/util/draw.py). Done: the same seed gives the same draw; a
  histogram over 10,000 seeds matches the stated fractions within
  sampling error; every draw is inside the mass limits; no family or
  mass appears as a default. No fixed content (Boss, 4:11 and 4:14 PM
  EDT): no named galaxy, preset or hand-set value; reference galaxies
  only check the result. Mass limits: the first family's range is 3e9 to
  2e11 solar stellar mass (Boss, 2026-10-16, 9:40 PM EDT, reported by
  Lane 11); docs/design/galaxy/galaxy-types.md states the other families'
  ranges.
  Prerequisites: none. Related: GEN.368, GEN.369, GEN.381, GEN.608,
  GEN.606. The Scale dial's Auto window (GEN.603) and this Schechter
  draw both set the stellar mass, and the galaxy types design (GEN.378,
  #2368) does not say how they combine per family: this item decides it
  with the dials lane, so that the visible extent fits the reach.
  Decided (Boss, 8:11 PM EDT 2026-10-21 as the Blocker 2 lane reported,
  galaxy types design questions Q2 and Q3 in docs/design/galaxy/galaxy-types.md
  section 12): the top mass limit is 2e11 solar masses for every family
  (the Scale dial still cuts it to 1.55e11).
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.381 A Sérsic spheroid as a density component: index, effective radius, axis ratios and orientation, with a mass**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The spheroid component of GEN.379's list: a
  deprojected Sérsic profile (the Prugniel and Simien approximation,
  checked in GEN.378) with an index n, an effective radius, a triaxial
  axis ratio pair and an orientation, normalised to a stated mass. A
  bulge is a spheroid with its own n and radius; today's COBE bar-bulge
  stays as the bar form. The array form serves the sector gate. Done:
  the deprojected density integrates to the stated mass within 1e-4; the
  projected profile follows the Sérsic law within 1 percent over 0.1 to
  10 effective radii for n from 0.5 to 8; the axis ratios and the
  orientation are tested on a rotated grid; the density is finite at the
  origin (a floor, no divide by zero); the same inputs give the same
  density. No fixed content (Boss, 4:11 and 4:14 PM EDT): no named
  galaxy, preset or hand-set value; reference galaxies only check the
  result.
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Prerequisites: none. Related: GEN.383, GEN.385, GEN.384.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.382 The spiral family: scale length and height, bulge-to-total, bar, arm count and pitch angle from mass and Hubble stage**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The spiral family's laws, the general form of
  GEN.401's shape draw (GEN.401 is the same law for the first family;
  this item adds the Hubble stage and the family argument on top of it,
  with no second set of laws): disk scale length from the mass-size
  relation, scale height from thickness against length, the thick-disk
  share, bulge-to-total and Sérsic index from the Hubble stage (early to
  late, drawn with the mass), a bar by the fraction at this mass and gas
  content (barred or unbarred is a draw inside the family) with its
  length from the disk scale length, arm count and pitch angle from the
  shear and the mass, and the arm amplitude by stage; the halo comes
  from GEN.380's halo mass. Done: `draw_spiral(rng, mass, halo)` returns
  the shape parameters, each law named in the code with its source;
  bulge-to-total falls from early to late stages over many seeds; the
  barred fraction matches the stated fraction within sampling error;
  pitch angle moves with shear in the stated direction; every parameter
  stays inside its stated range; the real Milky Way's measured numbers
  are tested only as values the draw can produce, never as defaults. No
  fixed content (Boss, 4:11 and 4:14 PM EDT): no named galaxy, preset or
  hand-set value; reference galaxies only check the result.
  Prerequisites: GEN.380. Related: GEN.134, GEN.369, GEN.603,
  GEN.604, GEN.611. Design merged (GEN.378, #2368): this item replaces
  the Kelvin Table 1 stage stand-in in shape_draw.py with the
  single-Schechter fractions of docs/design/galaxy/galaxy-types.md section 5.
  Section 6.3 records a probable misprint in [R4048: Table 1] (the
  early-type b is printed 3.47e-5 and should be about 3.47e-6); it is
  not used. How the Auto window of the shape dials (GEN.603) combines
  with the family's mass range is decided in GEN.380.
  Decided (Boss, 8:19 PM EDT 2026-10-21 as the Blocker 2 lane reported,
  galaxy types design Q1 in docs/design/galaxy/galaxy-types.md, merged #2377):
  the S0 versus Sa split is 0.55 lenticular, constant in mass. The
  family draw uses 0.55 for the lenticular share of the S0 to Sa class;
  requests R3 and R7 of the S0 to Sa report stay open.
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.383 The elliptical family: Sérsic index and size from mass, intrinsic axis ratios, no disk, arms or bar, an old population**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. One spheroid component (GEN.381) and no disk,
  arms or bar: the Sérsic index rises with mass, the effective radius
  follows the early-type mass-size relation, the intrinsic axis ratios
  follow the observed ellipticity distribution (flatter fast rotators at
  low mass, triaxial at high mass), and the stars are old with almost no
  gas. The stellar halo is the Sérsic outer part, so the separate halo
  power law of GEN.234 takes a low amplitude. Done:
  `draw_elliptical(rng, mass, halo)` returns the shape parameters with
  every law named; mass-size and index-mass slopes over many seeds match
  the stated relations; the axis ratios cover the stated range; the
  density has no arm, bar or disk term (all amplitudes 0); same seed
  same galaxy. No fixed content (Boss, 4:11 and 4:14 PM EDT): no named
  galaxy, preset or hand-set value; reference galaxies only check the
  result.
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Prerequisites: GEN.380, GEN.381. Related: GEN.385, GEN.386.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.384 The lenticular family: a smooth disk and a large bulge, no arms, old stars and almost no gas**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. A disk without arms (the disk draw of GEN.382)
  and a spheroid (GEN.381) with a bulge-to-total above the spirals', old
  stars, almost no gas, an optional weak bar by the lenticular bar
  fraction, and the early-type size relation for the disk. Done:
  `draw_lenticular(rng, mass, halo)` returns the shape parameters with
  every law named; the arm amplitude is 0; bulge-to-total over many
  seeds sits above the spiral draw's and inside the stated range; no
  young population; same seed same galaxy. No fixed content (Boss, 4:11
  and 4:14 PM EDT): no named galaxy, preset or hand-set value; reference
  galaxies only check the result. Decided (Boss, 8:19 PM EDT 2026-10-21
  as the Blocker 2 lane reported, galaxy types design Q1 in
  docs/design/galaxy/galaxy-types.md, merged #2377): the S0 versus Sa split is
  0.55 lenticular, constant in mass. Requests R3 and R7 of the S0 to Sa
  research report stay open.
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Prerequisites: GEN.382, GEN.383. Related: GEN.386.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.385 The irregular and dwarf families: a clumpy exponential or Sérsic body with young stars, and an old dwarf spheroid**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. Two bodies from one draw of the lower mass
  range: a dwarf irregular (an exponential or Sérsic n near 1 body,
  clumps drawn as a young-star mass share, no arms, no defined bulge, a
  high gas fraction; a barred irregular is a draw inside the family, not
  a preset) and a dwarf spheroid or elliptical (a Plummer or low-n
  Sérsic body, old and metal-poor). The size-mass and metallicity-mass
  laws are the satellite laws of GEN.369, called here for a main galaxy
  of low mass instead of derived again. Done: `draw_irregular` and
  `draw_dwarf_spheroid` return the shape parameters with every law
  named; the family's size and [Fe/H] follow the satellite laws over
  many seeds; the clumps hold the stated young share; no arm, bar or
  thick-disk term; same seed same galaxy. No fixed content (Boss, 4:11
  and 4:14 PM EDT): no named galaxy, preset or hand-set value; reference
  galaxies only check the result.
  Related: GEN.619 (a variable sector edge for galaxies under 28 pc
  scale length); not a blocker.
  Decided (Boss, 8:11 PM EDT 2026-10-21 as the Blocker 2 lane reported,
  galaxy types design questions Q2 and Q3 in docs/design/galaxy/galaxy-types.md
  section 12): the dwarf spheroid share steps, 30 percent under 1e7
  solar masses and none from 1e7 to 1e9.
  Q2 is recorded as merged in docs/design/galaxy/galaxy-types.md (#2377).
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Prerequisites: GEN.380, GEN.381. Related: GEN.382, GEN.386.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.386 Population mix, star-formation history and gas fraction by family: the young share that the nebula and profile rules read**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. Each family sets the shares or age ranges of
  the young, intermediate and old populations
  (`tuning.STELLAR_POPULATION_AGE_RANGES_GY`), the star-formation rate
  and so the young share that GEN.319's profile fields read, the gas
  fraction and the [Fe/H] gradient from the mass-metallicity relation.
  GEN.134's radial star-formation profile is the spiral family's; the
  other families scale from it. Nebula and H II rates follow the young
  share, so an elliptical makes almost none. Done: an elliptical's young
  share stays under the stated bound everywhere; a late-type spiral's is
  above an early-type's; the lenticular and dwarf spheroid are old; the
  spiral family still gives GEN.134's profile; every number is a
  calculated or drawn law with its source named. No fixed content (Boss,
  4:11 and 4:14 PM EDT): no named galaxy, preset or hand-set value;
  reference galaxies only check the result.
  Prerequisites: GEN.382, GEN.383, GEN.385, GEN.405. Related:
  GEN.385, GEN.320.
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): it is the family scaling of GEN.405's metallicity law and
  GEN.406's age ranges, with those as prerequisites; it keeps only the
  per-family shares, the gas fraction and the young-share bounds. Lane 14
  owns GEN.405.
  Fills (2026-10-17, gap-filling plan, docs/design/research/gap-filling-plan.md):
  the values this item cannot source from a read paper are filled by the
  plan's section 5 (derived D, bracket B, theory prior T, or labelled
  placeholder P) and registered in one stand-in registry (plan section
  6: fill id, kind, evidence label, source state, form, assumptions,
  validity range, knobs, target id, falsifier test, replaced-by research
  item, sources, licence, epoch). A lead such as Gemini may only widen a
  bracket, and on a contradiction the verified source wins. A stand-in
  replaced later changes stored output and rides the pending epoch.
  Galaxy gaps for this item: GR6 oldest thick disc and first-disc epoch
  (class B search, prior over the GR10 epoch), GX2, GX3 (group X5; Boss
  items 1 and 2 of plan section 8).
  Decided (Boss, 2026-10-17, between 11:19 AM and 11:23 AM EDT, card
  answers relayed in words by the coordinator;
  docs/design/research/gap-filling-plan.md section 8): GR6 thick-disc start in
  other galaxies: the halo formation epoch plus a 0 to 1 Gyr delay, a
  labelled placeholder (kind P), replaced when S0 histories are found.
  Papers list (2026-10-17, filed by the TODO thread;
  docs/design/research/papers-to-fetch.md; Boss asked at 11:24 AM EDT for the
  papers he can download himself, the coordinator posted the list at
  11:32 AM EDT as it reported): [R1863], Bensby
  2014 [R0349, R3531] and b ([R3532],
  1904.01260) are readable by a thread, so the thick-disc start (GR6)
  moves from class B to class A; the labelled placeholder stays until
  they are read.
  Gemini batch 1 check (2026-10-17, finished 11:49 AM EDT as the lane
  clock reported; docs/design/research/gemini-batch1-check.md): thick-disc ages
  (R6, partly): [R3532] has 12 to 13 Gyr for FCC 153 and FCC 177,
  FCC 170 peaking near 14 Gyr and stopping about 11 Gyr (three Fornax S0
  galaxies); [R3928] has mean thick-disc ages mostly below 8 Gyr,
  about 4 Gyr on average, in eight star-forming discs of 4e9 to 6e10;
  [R0860] predicts the youngest thick-disc stars at 4 to 6 Gyr
  below 1e10 and about 10 Gyr at Milky Way mass. Gemini's start
  independent of host mass is contradicted. The oldest thick-disc age
  against host mass for low-mass star-forming discs stays open (needs
  Sattler's star formation history table).
  Boss's papers (uploaded 12:10 to 12:13 PM EDT on 2026-10-17, read by
  the paper-filing thread; report docs/design/research/boss-papers-2026-10-17.md,
  summary in the gap plan section 4.10; V read, R recomputed, D
  digitized, FIG read off a plot): GR6 for the Milky Way: [R1863]:
  the thick disc forms from about 13 to about 8 Gyr ago (4 to 5 Gyr
  long, age scale uncertain by 1 to 1.5 Gyr); the inner thin disc starts
  about 8 Gyr ago and the outer thin disc 9 to 10 Gyr ago, so 'thin-disc
  start' is two numbers; Aumer and Binney's disc age is 12.6 Gyr. Pinna
  2019a covers one galaxy (FCC 170): star formation peaks at the 14 Gyr
  edge of its age grid (resolution about 3 Gyr), thick-disc history has
  a second bump near 10 Gyr and stops about 11 Gyr. The plan's FCC 153,
  FCC 177 and '2 to 4 Gyr first phase' statements need [R0349, R3532] (not uploaded) and stay unverified.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): GEN.406 is
  retired (2026-10-17, about 10:42 AM EDT): the age ranges are in
  docs/design/galaxy/galaxy-laws-research.md, and GEN.406 is not a
  prerequisite.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.387 Globular clusters, the nuclear cluster and the central black hole follow the family's spheroid and halo**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The cluster count follows the family's specific
  frequency (more clusters per unit stellar mass in ellipticals) as a
  factor over GEN.403's halo-mass law, not a second count law, while
  GEN.297's calibrated laws still give each cluster's mass, size and
  place; the nuclear cluster scales with the spheroid mass (GEN.280's
  pair); the central black hole's mass comes from the spheroid mass by
  GEN.402's M-bulge relation with its scatter as a seeded draw (the
  family's spheroid mass and occupation fraction are its inputs), and a
  family without a spheroid draws no hole or a
  small one by the occupation fraction; the sphere-of-influence
  dispersion follows the spheroid's dispersion. The hole stays exactly
  on the origin (Boss, 7:27 PM EDT). Done: cluster count per stellar
  mass is higher for the elliptical family than the spiral on average
  over many seeds; the black hole mass tracks the spheroid mass with the
  stated scatter; a dwarf irregular's hole is absent or small by the
  stated fraction; same seed same galaxy. No fixed content (Boss, 4:11
  and 4:14 PM EDT): no named galaxy, preset or hand-set value; reference
  galaxies only check the result.
  Prerequisites: GEN.382, GEN.383, GEN.297. Related:
  GEN.384,
  GEN.280.
  Data we hold (2026-10-29 8:55 PM EDT): VizieR galaxy tables (Courteau
  and Comeron c18, [R3540], digitised occupation, size and cluster
  figures) and the Harris file are held under
  reports/vizier-courteau-comeron-2026-10-17-files and data/harris; the
  galaxy-laws research is in docs/design/galaxy/galaxy-laws-research.md.
  Catalog section 3.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.389 Galaxy creation draws the family from the seed and stores it, with the family in the log, the API and the version check**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. `plan` and `generate` call the type draw
  (GEN.380) from the galaxy seed and then the family's draw (GEN.382 to
  GEN.384), write the family key and the component values into the shape
  row (DB.66), and log the draw (stellar mass, halo mass, family and the
  main shape numbers). A pinned family (`--shape`, GEN.608, and UX.134) fixes
  only the family; every size and count is still drawn. The galaxy
  version check and the fingerprint include the family; `GET
  /api/galaxy/shape` carries `family` and the component list; the
  satellites, clusters and sector scatters read the stored shape
  unchanged. Done: an end-to-end test builds one small galaxy per family
  and shows its density, population split and halo are those of its
  family; the same seed gives the same galaxy; the full gate passes. One
  galaxy per database; a second galaxy with its own family stays the
  later note. No fixed content (Boss, 4:11 and 4:14 PM EDT): no named
  galaxy, preset or hand-set value; reference galaxies only check the
  result.
  Prerequisites: GEN.384, GEN.386, GEN.387, GEN.385, GEN.382, GEN.383. Related: API.28, GEN.369, GEN.297, GEN.301.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)
  Folded in (2026-11-07, Boss approved the TODO plan): DOC.59 Docs: the galaxy types note moves to built and the density, potential, schema, API and Generate page notes say the shape holds a family and components.

- [ ] **GEN.390 Headline of 9.4: generate a galaxy of any known type, with spiral, lenticular, elliptical, irregular and dwarf families from one set of rules**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. The headline: the seed draws the galaxy's type
  and every number of its shape from published scaling relations; the
  pages and maps show the family; the tests hold it to the published
  ranges. Done when every need has merged and Boss has said the version
  is ready; the version number is stamped by the release process and
  never by hand, and no `.major.md` note is written without Boss's word.
  No fixed content (Boss, 4:11 and 4:14 PM EDT): no named galaxy, preset
  or hand-set value; reference galaxies only check the result.
  Prerequisites: UX.134, MAP.242, TEST.204, GEN.389. Related: GEN.301,
  GEN.9.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **GEN.391 Superbubbles shape the stars: the design of the bubble field as a density modulation, with its bounds and touch points checked**
  Boss (2026-10-16, 9:27 PM EDT): instead of drawing the bubbles, store
  the regions and let them adjust the star density function for the
  space they occupy, so a sector builds following the bubbles without
  drawing them. This is the design step. Done:
  docs/design/galaxy/superbubble-density.md, which starts as the plan filed
  with this item, becomes the checked design: the factor each population
  takes inside and on the shell of a bubble (young and intermediate
  only, no change to old stars, clusters or satellites unless Boss
  decides otherwise) with every strength, shell thickness and radius law
  taken from the papers and checked against them, and a research request
  to Boss for any that cannot be found; the smooth form m_p(d) in depth
  d = |x - c| / R, overlaps multiplying; the certified maximum that
  `band_majorants` and the bright-star pass multiply into their bounds
  (a boost raises the bound, a suppression needs nothing); the cell mean
  that gives a sector's expected count and the rejection step that
  places stars inside the cell; the thinning the phenomena pass applies
  per position; the bubble-free density read that breaks the recursion
  between the bubbles' own placement (`nebula_field.gas_factor` reads
  the young density) and the modulation, and the import order that keeps
  `density.py` free of a module-level import of `superbubble_field`; the
  single call site (`galaxy/density_modulation.py`) that GEN.379's
  component list keeps; the seed handle on the shape that carries it
  like `ComponentField`, which also fixes `run_galaxy.py:152` and `:688`
  not passing the galaxy seed; how the profile, the sector page and the
  region query show the effect; no double count with GEN.244's OB
  associations and GEN.298's remnants; and the fate of the drawn layer
  (MAP.235 and MAP.236). Nothing in the chain is built before Boss reads
  the table of effects. No fixed content (Boss, 4:11 and 4:14 PM EDT):
  the bubbles stay derived from the seed; every strength is a calculated
  or drawn law with its source named. Owner: unassigned (was Lane 13) proposed (it edits
  object_first.py, density.py and profile.py for the scatters now); Core
  4 informed (GEN.134 edits density.py).
  Prerequisites: none. Related: GEN.254, GEN.298, GEN.244, GEN.282,
  GEN.379, DB.38, ADM.94, MAP.235, MAP.236.
  Decided (Boss, 2026-10-16, 9:38 and 9:39 PM EDT): a bubble changes the
  young and intermediate star density only (old stars, halo, bulge,
  clusters and satellites unchanged); the drawn layer stays as an
  optional overlay, off by default; the chain stays in 8.1. The checked
  design sets the strengths, not these choices.
  Owner: unassigned (was Lane 11) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Design: [docs/design/galaxy/superbubble-density.md](design/galaxy/superbubble-density.md)

- [ ] **GEN.405 Metallicity and rates by position from the galaxy's own model: the mass-metallicity relation and the local rates replace the fixed gradient and the quoted-at-the-Sun values**
  GEN.368's table (Boss approved it 2026-10-16, 10:11 PM EDT: size
  source [R4048], approximation for the halo mass, no home
  position, every derived law draws its natural scatter from the seed,
  the first family covers 3e9 to 2e11 solar stellar mass; paper check
  /mnt/project-files/reports/gen368-paper-check-2026-10-17.md; table
  docs/design/galaxy/intergalactic-and-halo-contents.md section 5.13 once Core
  1's docs PR merges; draft
  /mnt/project-files/reports/gen368-laws-table-2026-10-17.md). Rows 13
  and 14. The central metallicity and the gradient come from the stellar
  mass by the mass-metallicity relation (the numbers are an open
  research request in the table: [R1499] and the star-forming main
  sequence have no numbers read yet), the halo metallicity from the same
  relation less an offset; each rate (supernova, gamma-ray burst, active
  nucleus, the phenomenon densities of `tuning.py:3007-3055`, the nebula
  and superbubble field values, the two local stellar densities 0.0985
  and 0.14 per cubic parsec) is a per-star or per-mass rate times the
  local density of the right population from the density model,
  normalised to the stellar mass, with the star-formation history from
  the main sequence; `MILKY_WAY_STELLAR_LUMINOSITY_W` becomes the
  galaxy's own luminosity from a mass-to-light ratio. Done: the
  metallicity zero point comes from the central metallicity and the
  per-object rates quoted at the Sun become local rates (both moved here
  from GEN.404); no value quoted at the Sun and no Sun radius remains
  anywhere (a grep test, the reference radius excepted, closing
  GEN.404's); the rates at a position follow the local
  density; the research requests are answered in the doc before the
  numbers are built, or the item stays blocked on them. No fixed content
  (Boss, 4:11 and 4:14 PM EDT): no Milky Way preset or option; the real
  values are only plausibility targets (GEN.366). Each law is written
  with its source named in the code and the doc; the scatter is a
  log-normal drawn through `unit_seed(galaxy_seed, ...)` and the one
  random wrapper. No compatibility shim: the old constant goes in the
  same change. A change that alters the generator output follows the
  epoch rule.
  Owner (coordinator, 2026-10-16, 10:16 PM EDT): unassigned (was Lane 03) proposed (it
  owns the metallicity and star-density work in GEN.103 and GEN.134); it
  starts after GEN.368 and GEN.400 merge, so Lane 14's current queue does
  not change.
  Owner: unassigned (was Lane 14) (8.1 queue, Boss, 7:44 PM EDT 2026-10-22; the queue is
  in reports/8-1-core-queues-2026-10-22.md; this replaces any earlier
  owner line).
  Prerequisites: none. Related: GEN.319, GEN.320, GEN.134,
  GEN.254.
  Body composition research lane finding F6 (2026-10-17):
  `METALLICITY_DISC_FALL_DEX_PER_KPC = 0.06` (tuning.py, marked
  recalled) is 0.01 above the 0.053 dex/kpc computed from [R1856: Table 1] (R > 6 kpc); the position-dependent metallicity of this item
  derives the gradient from the galaxy's laws, and the comment and
  constant go with it.
  Research landed (GEN.406 retired, 2026-10-17, about 10:42 AM EDT;
  docs/design/galaxy/galaxy-laws-research.md, sections Q2 and Q4): the halo
  metallicity law and its offset ([R1816]: about -0.6 dex against
  the relation at the halo mass, about -0.9 dex against the host's own
  centre, derived there; [R1168] give a physical
  alternative) and the ages of the components for the rates by
  population. Conflicts 9 (halo age: the code's 10 to 13 Gyr against
  [R1815]'s younger massive haloes) and 10 (the metallicity
  baseline) need a default. GEN.406 no longer blocks this item.
  Fills (2026-10-17, gap-filling plan, docs/design/research/gap-filling-plan.md):
  the values this item cannot source from a read paper are filled by the
  plan's section 5 (derived D, bracket B, theory prior T, or labelled
  placeholder P) and registered in one stand-in registry (plan section
  6: fill id, kind, evidence label, source state, form, assumptions,
  validity range, knobs, target id, falsifier test, replaced-by research
  item, sources, licence, epoch). A lead such as Gemini may only widen a
  bracket, and on a contradiction the verified source wins. A stand-in
  replaced later changes stored output and rides the pending epoch.
  Galaxy gaps for this item: the thick-to-thin bound GR3 (plan 4.4) and
  the star abundance regression BC2 (plan 4.7, [R0535]
  whole-catalogue fit; the builder applies the quality cut).
  Folded in (2026-11-07, Boss approved the TODO plan): GEN.1290 Gas and star metallicity depend on the galaxy's stellar mass (the mass-metallicity relation), so small galaxies are metal-poor and dustier-poor.
  Folded in (2026-11-07, Boss approved the TODO plan): GEN.1291 The gas metallicity gradient scales with the galaxy: 0.088 dex per disk scale length in place of 0.034 dex per kpc (row NBC1).

- [ ] **GEN.421 Headline of 9.0: what every body and atmosphere is made of, and the atmosphere colour that follows from it**
  Boss (2026-10-16, 11:25 PM EDT): "We just found our seminal feature
  for 9.0 folks, everything else gets bumped, this is the 9.0 feature."
  Boss (11:58 PM EDT): atmosphere composition and the composition of
  planets, moons, stars and everything is the joint headline of 9.0,
  together with the atmosphere colour; atmospheric radiation and surface
  radiation follow from what is in the air and the ground. This item is
  done when its items are: the research, designs and data tables of 8.1
  (GEN.431 to GEN.440), the generation and storage of 8.4 phases 1 to 4
  (GEN.409 to GEN.415 where they are not in 8.1, GEN.441, GEN.442, DB.67
  to DB.70, TEST.209, TEST.210, DOC.63, DOC.65), the colour model
  (GEN.416 to GEN.419), the radiation (GEN.443 to GEN.445) and what
  shows it (GEN.420, GEN.446, MAP.244, DOC.64), proved by TEST.211,
  TEST.212 and DOC.66.
  Headline: 9.0 (composition and atmosphere colour: what every body,
  star and atmosphere is made of, from real science, and the colour of
  the air and the radiation that follow). A major version needs Boss's
  word.
  Prerequisites: GEN.446, TEST.210,
  TEST.211, TEST.212, DOC.66. Related: GEN.416,
  GEN.417, GEN.418, GEN.419, DOC.63.

- [ ] **GEN.473 Replace the asteroid taxon shares and the zone kernel, measured in the Solar System belt, by a derived or general distribution**
  Decided (Boss, 2026-10-17, as the coordinator relayed his card taps):
  (1) 1:43 AM EDT, "Weights, Dirichlet where unsure": the mixture
  proportions of a drawn possibility use the table weights directly
  where a sourced kernel exists, and a Dirichlet draw around those
  weights, with the concentration taken from the known spread, where
  only a range is known. (2) 1:43 AM EDT, "Stand-in only": measured
  Solar System shapes (the asteroid taxon shares and the zone kernel,
  the Earth rock-type library) enter a table only as flagged temporary
  stand-ins, each with its own research item that replaces it with a
  derived or general distribution. The stand-in is the taxon share table
  and the zone-weight kernel in a / a_snow of part D
  (docs/design/composition/body-composition-parts/D-small-bodies-moons.md; DeMeo and
  Carry Table 6), which GEN.442 and GEN.457 carry as rows flagged
  `stand-in` in the possibility tables (GEN.472) until this item lands.
  Research: find where the shares of the taxa (silicate, carbonaceous,
  metal-rich, primitive) come from in a general model, for example the
  condensation sequence of the disk and the radial mixing of material,
  or composition distributions measured outside the Solar System (the
  pollution of white dwarf atmospheres by rocky debris is one candidate
  source, not read), and replace the table with a function of the
  formation distance, the snow line (GEN.458), the star's abundances
  (GEN.440) and the system's age, with every number sourced. Every
  candidate source is opened and its numbers read before use; nothing is
  taken from memory. Done: a note names the derived or general
  distribution with its sources, the stand-in rows are replaced or the
  reason one stays is written down, and the test of the possibility
  tables (TEST.214) no longer lists the rows as stand-ins. Owner:
  unowned (research; Boss or a read-only research lane).
  Prerequisites: none. Related: GEN.442, GEN.457, GEN.472, GEN.458,
  GEN.440, TEST.214, GEN.477.
  Body composition research lane, section 14.4 of
  docs/design/composition/body-composition-research.md (2026-10-17, 1:45 AM EDT as
  the lane reported; replacement research R1 to R5 for Boss's ruling of
  1:43 AM EDT, Stand-in only), filed by the TODO thread. R1 in the
  lane's words: the replacement research is planetesimal composition as
  a function of formation temperature (the condensation sequence of
  parts C and D), then dynamical mixing by giant-planet migration and
  scattering ([R3681, R4603] type models, none
  read yet); fit a general kernel P(taxon | a / a_snow, giant-planet
  history) and test that it returns the measured zone mix as one
  realisation, not as the input. Output: a drawable, derived kernel with
  a stated uncertainty. Size: large. Depends on the formation-branch and
  ice-species sources (the tables T9 and T10 of section 14.2) and the
  per-system snow line (GEN.458). Boss has asteroid belt composition
  text to fold in (the coordinator asked him to paste it; 1:45 AM EDT).
  Finding F11 of the Body composition research lane (section 14.5 of
  docs/design/composition/body-composition-research.md, tables E1 to E4; 2026-10-17,
  1:47 AM EDT as the lane reported, read from the code at the commit it
  names), filed by the TODO thread. E3 (the field families) is part of
  this replacement for fields: the eight family frequencies carry no
  source and are `stand-in` rows until a field's composition comes from
  the system whose bodies it was stripped from, or from a derived
  population. The current belt and field draw is the stand-in meanwhile
  and is replaced in the first step by GEN.477.
  Boss (2026-10-17, 1:47 AM EDT, typed in the body composition thread):
  "basically anything an asteroid field or belt can be made of, a planet
  or moon can be made of too that was my main point there". So there is
  one shared materials and components table for every object kind
  (asteroid, belt, field, comet, moon, planet, dwarf planet), each row
  gated by class; there are no separate component lists per kind. The
  derived taxon and component kernel therefore draws from the shared
  materials table of GEN.427.
  Open-gaps report (docs/design/research/open-gaps-closest-laws-2026-10-17.md,
  filed 2026-10-17 about 1:16 PM EDT; summary in the gap plan section
  4.11): BC14 belt composition: one belt only (taxon mix against
  distance, DC13 Table 6), no extrasolar ensemble: rule M, the widest.
  Zoning boundary at the star's snow line, width 0.3 in log AU
  (placeholder).
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 8, "Flagged
  stand-ins only": a measured Solar System shape may enter a generator
  table only as a row flagged `stand-in` that names an existing
  replacement item; unflagged Solar System sourced rows and the
  calibration targets (Earth, Mars, Moon, Galilean moons, Sirius B) are
  never a table source. TEST.215's assertion exempts rows flagged
  `stand-in` with a replacement item and fails on any other Solar System
  sourced row. GEN.520 D6 (the Solar System population as the
  within-system comet shape) is kept as a flagged stand-in with the
  replacement item GEN.595.
  Rescoped (2026-10-29 8:30 PM EDT): Boss, 8:16 PM EDT 2026-10-29 (full
  build in 8.1): this is no longer a research-only item waiting for Boss
  or a read-only lane. Take the best published value, secondary sources
  accepted, build it into the generator, and register any stand-in with
  tier and tweak level (GEN.725). Owner: Sources 1 (new lane, proposed
  by TODO). Nothing fixed from the Solar System or the Milky Way
  (standing rule).
  Data we hold (2026-10-29 8:55 PM EDT): Second-hand citation files
  ([R1464] buffers, JPL 19-5 rate lines, Leiden photo rates, Vainio
  2017 SEP bands) and the gap plan scripts are held; [R2726, R4658] and UNSCEAR 2008 extracts are in
  design-drafts/gen465-second-pass; the stand-in registry
  (stand-in-values.md, 316 rows) lists every constant with its source.
  Catalog sections 3 and 4.
  Owner (Sources 2) (2026-10-29 9:57 PM EDT): Sources 2 (new lane,
  thread cmsg_01RuNTFUNB92A8cm5CbojQAiN6CXyAjqAz7nJVv4N9Nzf9), split
  from Sources 1 at its request. This replaces any earlier owner line.
  Lock-free step first; the wiring step rides train 6. Brief:
  /mnt/project-files/handoffs/sources-2-brief-2026-10-29.md.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 04) (composition).

- [ ] **GEN.475 Meteorite groups become outputs and not inputs: regions of composition space reachable from the drawn bulk, with the measured groups kept as calibration**
  Body composition research lane, section 14.4 of
  docs/design/composition/body-composition-research.md (2026-10-17, 1:45 AM EDT as
  the lane reported; replacement research R1 to R5 for Boss's ruling of
  1:43 AM EDT, Stand-in only), filed by the TODO thread. R3: the
  stand-in is the meteorite-group library (CI, CM, CO and CV, H, L, LL,
  enstatite, iron and the achondrites, with grain densities, porosities
  and chemistry; table T14 of section 14.2, part D 2.2), which the taxon
  rows of GEN.457 use as the analogue map. Research: express the groups
  as regions of composition space (oxidation state, metal fraction,
  water, refractory ratio) reachable from the drawn bulk, so a new
  system's asteroids are generated from its own chemistry, and keep the
  measured groups as calibration; the output is a composition-space map
  and a nearest-group label. Size: large. Done: a note with the map and
  its sources, the stand-in rows replaced or the reason one stays, and
  TEST.214 listing no meteorite-group stand-in. Owner: unowned
  (research; Boss or a read-only research lane).
  Prerequisites: GEN.473, GEN.474. Related: GEN.457, GEN.442,
  GEN.472, TEST.214, GEN.473, GEN.474.
  Rescoped (2026-10-29 8:30 PM EDT): Boss, 8:16 PM EDT 2026-10-29 (full
  build in 8.1): this is no longer a research-only item waiting for Boss
  or a read-only lane. Take the best published value, secondary sources
  accepted, build it into the generator, and register any stand-in with
  tier and tweak level (GEN.725). Owner: Sources 1 (new lane, proposed
  by TODO). Nothing fixed from the Solar System or the Milky Way
  (standing rule).
  Data we hold (2026-10-29 8:55 PM EDT): Second-hand citation files
  ([R1464] buffers, JPL 19-5 rate lines, Leiden photo rates, Vainio
  2017 SEP bands) and the gap plan scripts are held; [R2726, R4658] and UNSCEAR 2008 extracts are in
  design-drafts/gen465-second-pass; the stand-in registry
  (stand-in-values.md, 316 rows) lists every constant with its source.
  Catalog sections 3 and 4.
  Owner (Sources 2) (2026-10-29 9:57 PM EDT): Sources 2 (new lane,
  thread cmsg_01RuNTFUNB92A8cm5CbojQAiN6CXyAjqAz7nJVv4N9Nzf9), split
  from Sources 1 at its request. This replaces any earlier owner line.
  Lock-free step first; the wiring step rides train 6. Brief:
  /mnt/project-files/handoffs/sources-2-brief-2026-10-29.md.
  Part 1 merged (2026-10-29 10:51 PM EDT): Sources 2 merged part 1
  (#3859): chondrite groups as a composition-space map with a
  nearest-group label, registry MG1 and MG2 (section 6.44),
  wiring-register lines name the GEN.475 wiring, which also replaces the
  taxon_kernel TK6 splits. No output change. The wiring stays open here.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 04) (composition).
  TODO, 2026-11-29: slice 1 merged in Train 67 (PR 7579, Lane 04, stand-ins DO1 to DO3 in section 6.342). Slices 2 (dry and igneous grains through rock_assemblage) and 3 (hydrated bodies from the disk's water and carbon, read through GEN.1911's one disk temperature law) remain; the taxon letter becomes an output label.
  TODO, 2026-11-30: slice 2 done (Train 69); slices 3a (7623, Train 70), 3b (7625) and 3c-i (7626, Train 71) in trains; 3c-ii scoped next.
  TODO, 2026-12-02: slices 3b and 3c-i done in Train 71 (PR 7693); 3c-ii is PR 7659 (Train 72).
  TODO, 2026-12-04: slices 3c-ii and 3c-iii-a done in Train 72 (PR 7711); 3c-iii-b collapsed (no water in the dry zone; gap reported).

- [ ] **GEN.483 Source the cosmic-shoreline constants and the pressure caps by retention regime (AR4)**
  Atmosphere research lane, update of about 2:00 AM EDT as the lane
  reported (findings 11 to 20 and section 3b of
  docs/design/composition/atmosphere-composition.md; parts 08A, 08B and 09), filed
  by the TODO thread. AR4 (the lane's R4, renamed here because the body
  lane's R1 to R5 are GEN.473 to GEN.476 and TEST.215) of section 4 of
  docs/design/composition/atmosphere-composition-parts/09-weighted-composition-tables.md,
  rows d6 of the weighted atmosphere tables: Cosmic-shoreline constants
  and pressure caps by regime: [R4862]
  (fetch from export.arxiv.org), [R3037] and the
  XUV histories ([R2183], part 04). The project's K window and r
  thresholds are fitted to 13 Solar System bodies and the cited paper is
  only a snippet, so table d is derived from a calibration and the
  constants are a flagged `stand-in` until this lands. Until it lands
  those rows are `DESIGN` rows: the generator draws a seeded value
  inside the bracket the row gives and the loader lists them as `open`
  (GEN.472); nothing is fixed. Every source is opened and read before a
  number is taken from it. Done: a note gives the sourced weights or the
  derivation with citations, the rows change from DESIGN to SOURCED or
  DERIVED, and TEST.214 lists fewer `open` rows. Owner: unowned
  (research; Boss or a read-only research lane).
  Tunable gaps investigation (3:36 AM EDT as the coordinator reported;
  docs/design/composition/tunable-gaps.md): the K window fitted to 13 Solar System
  bodies is contradicted by two verified exoplanet papers and by 55 Cnc
  e and TOI-561 b (K 12 to 190 times higher); Meni-Gallardo and Palle
  have slope 5.77, intercept -4.35 [R3037], not 'keep slope
  4'; [R0364] gives log10 f0 = 2.62 (+0.45/-0.31), p = 5.9,
  q = 1.17, width 0.247 dex [R0364]; Zahnle and Catling draw
  the line by eye and give no K; 'TRAPPIST-1 b and c under 0.1 bar' is
  in no paper read (at or above 1 bar disfavoured). Builder GEN.511.
  Owner (2026-10-09): Boss 1:45 AM EDT 2026-10-25: idle or blocked lanes
  take one-off 8.1 items. Owner: Aux 17 (Citations) takes it while
  GEN.819 waits on 4c; then GEN.484 and GEN.488 if still idle. Needs
  nothing from 4c.
  Rescoped (2026-10-29 8:30 PM EDT): Boss, 8:16 PM EDT 2026-10-29 (full
  build in 8.1): this is no longer a research-only item waiting for Boss
  or a read-only lane. Take the best published value, secondary sources
  accepted, build it into the generator, and register any stand-in with
  tier and tweak level (GEN.725). Owner: Sources 1 (new lane, proposed
  by TODO). Nothing fixed from the Solar System or the Milky Way
  (standing rule).
  Data we hold (2026-10-29 8:55 PM EDT): Second-hand citation files
  ([R1464] buffers, JPL 19-5 rate lines, Leiden photo rates, Vainio
  2017 SEP bands) and the gap plan scripts are held; [R2726, R4658] and UNSCEAR 2008 extracts are in
  design-drafts/gen465-second-pass; the stand-in registry
  (stand-in-values.md, 316 rows) lists every constant with its source.
  Catalog sections 3 and 4.
  Prerequisites: none. Related: GEN.478, GEN.472, TEST.214.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 02) (air).

- [ ] **GEN.519 Tuned draw builder B11: aerosol amplitude**
  Tunable gaps investigation (a read-only thread, finished 3:36 AM EDT
  as the coordinator reported; docs/design/composition/tunable-gaps.md), filed by
  the TODO thread. Builder group B11 of section 4 (one worker). Rows:
  h4, n6, n7. Shared data and fit: Fu 2017 (N=34), [R1300] (N=62),
  [R0516] (N=15), UHJ TiO/VO list. Needs: decision D5. Decision D5
  (default): Kzz and haze yield are nuisance parameters with the Brande
  scatter as prior; drop the LU[1e7, 1e11] Kzz draw in favour of a Teq
  threshold. Finding: Ti-bearing gas is kept only at Teq 2641 K and
  absent at 2210 to 2350 K; VO is kept at 2210 K. Do: replace the seeded
  bracket of each DESIGN row of GEN.478 in these rows by a seeded draw
  whose knobs are tuned through the harness to the published statistics
  of section 3 of the report (knob, statistic, target with N,
  uncertainty, source and label), inside the validity range of the data
  and flagged outside it; rows of class P become formulas of their
  inputs and rows of class S or X are not tuned. Solar System values are
  test points only (NO FIXED CONTENT). Done: every tuned row has a
  target-table entry the loader checks, the simulate-and-compare test
  passes within the stated sigma, no value rests on a Solar System body
  alone, and the part 09 row carries its state (Decided 3:02 AM EDT
  rule). A retune changes the table version and is a generator epoch
  bump. Owner: unassigned (was Lane 14) (proposed, with the composition chain).
  Decided (Boss, 2026-10-17, between 11:19 AM and 11:23 AM EDT, card
  answers relayed in words by the coordinator;
  docs/design/research/gap-filling-plan.md section 8): AT.n7 haze yield: ships as
  a labelled placeholder, log-uniform.
  Decided (Boss, contradiction sweep card, tapped 7:26 AM EDT 2026-10-21
  and "Teq threshold, Kzz nuisance", as the coordinator reported it):
  quench and Kzz follow GEN.454: quench level from a Teq threshold, Kzz
  a nuisance parameter under the Brande prior; the D5 row draws no
  seeded quench range.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Update (2026-10-09): Lane M (2026-10-23, PR 2756): the h4 titanium
  step is built; n6 (the crossover equilibrium temperature) needs the
  chemistry module GEN.518 and n7 (the haze yield) needs a haze
  amplitude model, so the item stays open for those two.
  Research (2026-10-09, Update): Update 12:23 AM EDT 2026-10-24 (as lane
  M reported): lane M finished and retired. Row n6 (crossover Teq) needs
  a cloud model (GEN.414 aerosol storage, DB.68) and row n7 (haze yield)
  needs a haze amplitude model. Owner: the Source and tune atmosphere
  draws lane (handoff reports/lane-m-handoff-2026-10-24.md).
  Prerequisites: GEN.506. Related: GEN.503, GEN.478, GEN.472.
  Design: [docs/design/composition/tunable-gaps.md](design/composition/tunable-gaps.md)
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 02) (air).


- [ ] **GEN.538 The plan configuration is the single source of the plan's boundaries, scatter reach and valid sector addresses: scatter and sector generation read it and never decide them**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." What exists (read from main,
  2026-10-17): the plan's boundaries are `GalaxyBounds`
  (galaxy/skeleton.py): the reach (`reach_shell_index`, set by `plan
  --reach-shells`, stored in `galaxy_shape` with the outline in
  `galaxy_shell`), whose `contains` says which sector addresses are
  valid and is today the only refusal a generation path has (GEN.235),
  and the outline, whose `qualifies` is where the paths that pick cells
  nobody named stay; how far a scatter goes is not in the plan but the
  program constant `tuning.SCATTER_COVERS_REACH = True`, read in
  generation/run_plan.py (the bright-star and phenomena scatters);
  satellite galaxies are placed unconditionally by
  `satellites.place_satellites` inside the plan build (run_plan.py,
  `generation/satellites.py`). Done: the design of the plan
  configuration item (GEN.537) is built: the stored configuration
  (extending `galaxy_shape` and `GalaxyBounds`) holds the boundaries of
  the sector plan (reach and outline), how far each scatter can go, the
  two switches, and which sector addresses are valid; the scatter
  commands (PERF.121) and sector generation (the sector, shell, band,
  wedge, course, neighbourhood and random-start paths, `span.py`,
  `ensure_sector_generated`) read them from it and no generation code
  decides a boundary, a reach or an address by its own constant (a grep
  test finds `SCATTER_COVERS_REACH`, the `min(high, reach)` clamps and
  the like gone); the migration sets the stored values for an existing
  galaxy from what it holds; the interior is the same stars for the same
  seed whatever the configuration. Owner: unassigned (was Lane 11) or Lane 13 (proposed,
  whichever holds the plan and scatter code after 8.1).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 11
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.537, GEN.301. Related: GEN.537, GEN.301,
  GEN.235, PERF.121. Added (Boss, 2026-10-17, 4:49 PM EDT: "the galaxy
  setting will also tell the scatter functions if they can scatter the
  halo and / or the satellite galaxies, either / or"): the stored galaxy
  setting (halo on or off, satellite galaxies on or off) is read by
  every scatter command, and each scatter kind checks only the switch
  that concerns it: the halo scatter kinds read the halo switch, the
  satellite and satellite-component scatter kinds read the satellite
  switch, the kinds that concern neither (the disc, bulge and core
  scatters) read neither; either switch can be on without the other.
  Done also: a test per scatter kind that it reads only its own switch.
  Decided (Boss, 2026-10-17, card tapped 4:56 PM EDT, "Migrate in 8.5",
  relayed by the coordinator): a galaxy created in 8.1 keeps its halo
  and satellite content, and the 8.5 migration sets that galaxy's halo
  and satellite galaxy switches to on if it holds that content (each
  switch on its own); only a galaxy created after 8.5 defaults both off.
  No change to 8.1.
  Overlap (TODO thread, 2026-10-21): the Edge dial GEN.605 (8.1) sets
  where the galaxy ends in the user's terms (L, pc, kpc or Mpc) and
  reads the reach the plan stores today; this item (8.5) moves the reach
  into the plan configuration and repoints the Edge dial, so the Edge
  dial never duplicates it and never waits on it. `plan --max-shell` is
  retired by GEN.602; `--reach-shells` stays the addressing detail here.
  The Halo dial GEN.606 sets how big the halo is; GEN.539's switch
  decides whether it is generated at all.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  the configuration is a new one-row `plan_configuration` table
  (decision 8), not an extension of `galaxy_shape`: it holds the two
  switches, the halo reach, the satellite reach and the ceiling, and
  joins `PLAN_TABLES`; `SCATTER_COVERS_REACH` and the `min(high, reach)`
  clamps go; an address beyond the switches is refused with the reason,
  which supersedes GEN.235's generate-anywhere-in-reach rule and
  `outside_ok` (decision 2); the scatter gets one region parameter
  (interior, halo, satellites) with completion stored per kind and
  region, which replaces the "each kind reads only its switch" wording
  above (decision 5) and is this item's work after PERF.121 merges, not
  a change to the PERF.121 gate in flight (the PERF.121 follow-up);
  beyond the outline, everything that is not a satellite galaxy follows
  the halo switch (decision 4). Done also: a test per kind and region
  that a switch turned on later makes only its missing regions; `plan`
  refuses, naming the halo command, when its outline would pass a stored
  halo reach.
  Pending detail (Boss, 2026-10-21, 9:26 PM EDT, a sub-option to the
  switch decision, "admin should have the ability to switch off halo's
  to a made galaxy but it would be destructive and actually remove them
  from the database and make all halo cells invalid addresses"): the
  destructive halo removal on a made galaxy deletes the halo rows and
  the per-kind-per-region completion records for the halo region and
  updates `plan_configuration` (halo off, halo reach cleared); the
  specifics wait for the design thread's report.

- [ ] **GEN.539 The halo command: its own command that switches the halo on or off in the plan configuration (default off) and sets how far the halo reaches**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." Done: one command, doing only
  this, switches the halo on or off in the plan configuration and sets
  its parameters (how far out the halo scatter and the valid sector
  addresses beyond the outline reach, up to the 262 kpc reach); it does
  not touch the satellite galaxies, never scatters anything itself, and
  writes only the plan configuration; with the halo on, the scatter and
  sector generation commands read the wider boundary from the
  configuration (GEN.538) and the wrapper lists the halo scatter
  commands; with it off they are never selected; default off for a new
  galaxy; the interior is unchanged either way (a test); the Generate
  page and the API run it as a step (UX.137). Owner: unassigned (was Lane 11) or Lane 13
  (proposed).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 11
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.538. Related: GEN.537, GEN.538, GEN.540,
  PERF.120.
  Boss, 2026-10-17, 4:49 PM EDT: the halo scatter kinds read this switch
  from the stored galaxy setting, and no other scatter kind does.
  Distinct from the Halo dial GEN.606 (Boss, 6:45 PM EDT 2026-10-21):
  this is the on/off switch of the halo scatter; the dial sets the dark
  halo mass and the stellar halo share.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  the halo reach defaults to the 262 kpc ceiling and the command takes a
  smaller reach in L, pc, kpc or Mpc like the Edge dial, showing the
  expected rows and time first (decision 3); no virial-radius default;
  everything beyond the outline that is not a satellite galaxy follows
  this switch (decision 4); it refuses to switch halo on for a galaxy
  below the halo threshold (`dials.HALO_MIN_HALO_MASS_SOLAR`, GEN.606)
  and says why; the commands that run are one scatter per kind for the
  halo region (decision 5).
  Pending detail (Boss, 2026-10-21, 9:26 PM EDT, a sub-option to the
  switch decision, "admin should have the ability to switch off halo's
  to a made galaxy but it would be destructive and actually remove them
  from the database and make all halo cells invalid addresses"): the
  halo command (or a flag on it) gains the destructive switch-off for a
  made galaxy, with a confirmation and a count of what it will remove;
  the specifics wait for the design thread's report.

- [ ] **GEN.540 The satellite galaxies command: its own command that switches the satellite galaxies on or off in the plan configuration (default off), separate from the halo**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." Done: one command, doing only
  this, switches the satellite galaxies on or off in the plan
  configuration and sets their parameters (how many and how far, from
  the satellite draw of the plan); halo does not mean satellite
  galaxies, so it does not touch the halo and the halo does not touch
  it; it never places or scatters anything itself and writes only the
  plan configuration; with the satellite galaxies on, the valid sector
  addresses include their volumes (which may lie beyond the outline) and
  the wrapper lists the satellite placement and the component scatters;
  with them off the plan places none (`satellites.place_satellites` is
  only called when the configuration says so, and nothing else decides),
  and the satellite commands are never selected; default off for a new
  galaxy; a test per switch state and for each combination of the two
  switches. Owner: unassigned (was Lane 11) or Lane 13 (proposed).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 11
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.538. Related: GEN.537, GEN.538, GEN.539,
  PERF.120, GEN.371.
  Boss, 2026-10-17, 4:49 PM EDT: the satellite scatter kinds read this
  switch from the stored galaxy setting, and no other scatter kind does.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  the switch is on or off only: count, places and sizes always come from
  the seed's draw (GEN.369), the same seed gives the same satellites
  when turned on later, and there is no distance cap or count dial for
  now (decision 6); this replaces "sets their parameters (how many and
  how far)" above; satellite galaxies and their own stars, clusters and
  phenomena follow this switch (decision 4); the command refuses a
  galaxy whose draw gives no satellites, saying why.

- [ ] **GEN.550 Umbrella (placeholder): one recursive generation process for anything that can have something else orbiting it, from a planet with moons up to a group of star-like objects that each have a system**
  Boss's request (2026-10-17, 11:19 PM EDT, project chat, and an
  addendum typed in the design thread at 11:21 PM EDT, both as the
  coordinator relayed): "I want to unify generation of stars and
  star-like objects (former stars, including stellar black holes and
  neutron stars as well as brown dwarfs, etc). Then use the same
  generation chain we use for sector fill that we do with stars. We then
  use sector fill for unbound comets, rogue planets (which should have
  the chance to get moons)." and "basically I want to unify the process
  of anything that can have something else orbiting it. Planets have
  moons at the lowest level, highest level a 7-star-like-object group
  with each having star systems. Then star system creation is
  recursive." Filed by the TODO thread as a placeholder only: no
  breakdown, version or lane is decided. The read-only design thread
  'Unify star-like objects (2026-10-17)' maps the current code and
  proposes the chain and the item breakdown; its findings go into this
  item and its children when they arrive. Overlaps to settle in that
  design (built, so context only): GEN.447 to GEN.449 (binaries, gas
  law), GEN.463 and GEN.467 (neutron star radius, main-sequence
  lifetime), GEN.469 (disk star-formation history), GEN.252 (brown
  dwarfs as stars, #2164), GEN.541 (black hole perturber check, #2164)
  and the earlier phenomenon scatter below the stellar mass cut. Open
  items that touch the same ground: GEN.301 (the 8.1 headline, the
  scatters; whether this waits on it or reshapes it is for the design),
  GEN.377 (scatter limits by place for the neutron star and black hole
  scatter), GEN.129 (multi-star systems of up to twelve stars: DECIDED, Boss
  tapped 'Keep 12' at 12:44 AM EDT on 2026-10-18 as the coordinator
  relayed: the standing cap of 12 stays and his 'a group of up to 7
  star-like objects' is read as a typical group, not a limit), GEN.130 (compact-remnant systems at fill), GEN.142
  (peculiar velocity for rogue planets), GEN.264 and GEN.315 (the fill
  builds a system from its stored members), GEN.332 (circumbinary
  planets and rogue planet pairs), GEN.291 (a bound planet becomes a
  rogue planet), GEN.457 and GEN.466 (moon origin and composition),
  GEN.442 (comets). The design must hold to NO FIXED CONTENT, GEN.56
  (draw.py is the one random wrapper) and the standing rule that the
  database schema is not a constraint. Changes stored values, so it
  bumps the generator epoch (OPS.56 rule) and decides its place in the
  one full rescatter. Version: proposed 8.4 (new worlds) as a holding
  place, not decided; it can move once the design lands. Done: the
  design note is approved item by item on cards and this umbrella is
  replaced by its children. Owner: unassigned (was Lane 14 for the chain, Lane 13 for the pair builder and Lane 11 for storage, all closed; Boss's card D7, 2026-10-17); the design thread's work is done.
  Owner: unassigned (returned to the pool, Boss, 7:44 PM EDT 2026-10-22; work outside 8.1 waits for 8.1).
  Prerequisites: none. Related: GEN.301, GEN.377, GEN.129, GEN.130,
  GEN.142, GEN.264, GEN.315, GEN.332, GEN.291, GEN.457, GEN.466,
  GEN.442.
  Design thread findings (relayed by the coordinator, 2026-10-17, 11:29
  PM EDT as the coordinator reported): draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md.
  Children filed at 11:30 PM EDT: U1 GEN.551 (approval and
  cards D1 to D8), U2 GEN.552, U3 is GEN.315 as filed (Lane 13, 8.1; keep
  its interface host-neutral: a function that takes a tree and returns
  bodies), U4 GEN.553, U5 GEN.554, U6 GEN.555, U7 GEN.556, U8 GEN.557,
  U9 GEN.558, U10 GEN.559, U11 DB.73, U12 UX.138, U13 TEST.239, U14
  PERF.136, U15 GEN.560. Draft order: U1, then U15 and U3 in parallel
  with U2; then U4, U6, U11; then U5; then U7 and U8 together; then U9,
  U10; then U12 to U14. Everything except GEN.315 is 8.4 and changes
  stored values (epoch bump); GEN.301 gets no new prerequisite. Kept and
  become rows or builders: GEN.331, GEN.332, GEN.327, GEN.273, GEN.269
  to GEN.271, GEN.129; GEN.142 is superseded by GEN.557; GEN.291 and
  GEN.346 get simpler (a planet that leaves its star changes its parent
  and keeps its row, ID and moons); GEN.250 and GEN.251 are extended
  (the `system_model` column is replaced, stage C absorbed). Verified
  facts from the design thread's read of main at bc97f75: `StarSystem`
  still builds 2 stars with the `_companion` roll at fill;
  `multistar.draw_member_tree` is scatter-only; `orbit_nodes` and
  `stars.parent_node_id` are never written; a rogue's `has_moons` is a
  boolean (20%) with no moon object; the default mass cut in code is 14
  Msun while parts of `phenomenon-scatter-mass-cut.md` still print 20
  and 8. The group cap stays 12 unless Boss says otherwise (the design
  reads his 7 as the largest group the generator makes). Version holding
  place: 8.4; card D6 decides.
  Decided (Boss, eight cards D1 to D8, taps 11:28 to 11:31 PM EDT,
  2026-10-17, as the coordinator relayed; each the draft's
  recommendation): D1 a shared parent link, the kind tables stay; D2
  derive the NS and BH counts from the mass function and verified
  explosion maps, his densities become test targets; D3 rogue moons from
  both origins; D4 rogue composition from a notional formation host; D5
  comets as rows above a size cut with a computed count; D6 a new part
  of 8.4 for the chain; D7 Lane 14 for the chain, Lane 13 for the pair
  builder, Lane 11 for storage; D8 rogue-with-moons on by default after a
  PERF measurement. The design note is
  docs/design/architecture/unified-star-like-objects.md (plan). GEN.551 is done by
  these answers. GEN.560 (research) moves to 8.1 phase 1 with no
  behaviour change, at Boss's ask for foundations (11:33 PM EDT).
  Back-scatter of the 8.4 items against 8.1 is in progress at Boss's ask
  (11:33 PM EDT).
  Back-scatter result (Boss's back-scatter cards, taps 11:38 to 11:40 PM
  EDT, 2026-10-17, as the coordinator relayed): GEN.552 (host registry)
  moves to 8.1 phase 3 ahead of GEN.317 and GEN.130; new 8.1 items
  GEN.562 (one relation function, no behaviour change) and GEN.563
  (black hole density only, needs GEN.560, a prerequisite of GEN.301);
  one 8.4 revision carries DB.73 and DB.67 to DB.71 (order agreed by
  Cores 1 and 4); nothing else of the chain moves. Lane 11 is asked to
  confirm that a refill, not a rescatter, is enough for every fill-level
  8.4 item (answer pending).
  Refill answer (Lane 11's read-only code audit of main at 5c49fc42
  (11:50 PM EDT as the lane reported; a helper read it, Lane 11 did not
  re-verify each line, no code was run)): a refill, not a rescatter, is
  enough for every fill-level 8.4 item (stars, systems, planets, moons,
  belts, comets, rogue planets, free brown dwarfs), and no scatter row
  depends on fill draws; but the existing regenerate path leaves five gaps (phenomena built flags, sector-less uncharted systems, population rerun, body UIDs shifting when counts change, and the generator epoch never compared at runtime), filed as GEN.564.
  Migration without a wipe: yes (details on DB.73).
  Mass object class (design docs/design/architecture/mass-object-class.md, decided:
  Boss's cards, as the coordinator relayed with the wake times
  converted: E2 tapped 'Representability floor' at 11:46 PM EDT; E1
  typed 'ok, I approve in the hybrid approach you outlined, let it to
  TODO and ship to into the plan' in the unified star-like objects
  thread at 11:48 PM EDT; E3 tapped 'Inside host chain' at 11:48 PM EDT;
  E4 tapped 'Plan only' at 11:49 PM EDT; the object-ID card 'IDs stay
  stable' at 11:49 PM EDT (2026-10-17)): the hybrid of three family
  classes with state and parent as data, one core table plus three
  profile tables, a 10 m representability floor, built inside the host
  chain, ships and stations planned for 9.3 and not built. Items: U4a
  GEN.565 (core and family classes; a prerequisite of GEN.556 and
  GEN.557), U11a DB.74 (generic insert and load, kind registry, core
  table), U13a TEST.240 (round-trip and registry tests), U15a GEN.566
  (size-frequency research), and the stable object IDs DB.75 (a
  prerequisite of GEN.564).
  Units (Boss, 11:51 PM EDT, 2026-10-17; his six cards 11:56 to 11:57 PM
  EDT, as the coordinator relayed): the plan gains the unit registry and
  Quantity class (docs/design/architecture/unified-unit-quantity.md): UN1 GEN.568,
  UN2 GEN.569, UN3 GEN.570, UN4 DB.76, UN5 GEN.571, UN5x GEN.572, UN6
  UX.139, UN7 UX.140, UN8 GEN.573, UN9 GEN.574, UN10 DB.77, UN11 DOC.70,
  UN12 GEN.575. Owners are proposed in each item (Lane 11 for the column
  registry and precision table, Lane 14 for the field table, position
  class, describe and display, Lane 12 for the browser table, Lane 15 for
  the registry, Quantity, sweeps and docs). None blocks 8.1 or GEN.301;
  GEN.572 changes a nebula's stored radius and so needs an epoch and a
  rescatter.
  Boss (12:04 AM EDT, 2026-10-18, card 'Pull into 8.1', as the
  coordinator relayed): GEN.572 (the exact unit factors, no
  dependencies) is built in 8.1 before the one wiped rescatter and is a
  prerequisite of GEN.301.
  System design (Boss, 12:03 AM EDT, 2026-10-18; his nine cards S1 to
  S9, 12:10 to 12:15 AM EDT, as the coordinator relayed;
  docs/design/architecture/unified-system-barycentre.md): one System rule with the
  barycentre as the origin. Filed: SY1 as text edits to GEN.552, GEN.315
  and GEN.264 (8.1, no new item), SY2 TEST.241, SY3 GEN.576, SY4 DB.78,
  SY5 GEN.577, SY6 GEN.578, SY7 MAP.253, SY8 GEN.579, SY9 GEN.580, SY10
  TEST.242, SY11 DOC.71. Moons are no longer the lowest level (card S6);
  the group cap of 12 is unchanged. Only TEST.241 (a test) is new in
  8.1; the stored-value changes ride the 8.4 revision with DB.73.
  System design extended (Boss's cards S10 to S18, 12:30 to 12:32 AM
  EDT, 2026-10-18, as the coordinator relayed;
  docs/design/architecture/unified-system-barycentre.md): SY12 to SY17 filed as SY12
  GEN.581, SY13 GEN.582, SY14 GEN.583, SY15 TEST.244, SY17 GEN.584 (SY6
  expanded as GEN.578; SY16 is the 8.3 note on GEN.197). The 8.1 effect
  is conventions only: GEN.315, GEN.264, GEN.316, GEN.552, GEN.555,
  GEN.556 and TEST.241 changed in text, no new 8.1 item.
  Unit relations decided (Boss's cards R1 to R4 on the unit relations
  (docs/design/architecture/unified-unit-quantity.md section 11), tapped 12:41 to
  12:43 AM EDT on 2026-10-18 (as the coordinator relayed with the wake
  times converted), every one the recommended option: R1 dimensions in
  the registry plus named relations with a dimension test, plain floats
  in the kernels, no operator arithmetic on Quantity in the kernels; R2
  relations declared as data (name, input kinds, output kind, formula)
  with the fast float kernel and the Quantity wrapper generated from the
  one declaration; R3 SI inside the kernels, the other unit systems (AU,
  year, solar mass) generated from the registry where a kernel wants
  them, so 4 pi squared comes from G's dimension and is no longer typed;
  R4 the relations replace the hand-written laws with the UN5 sweep,
  file group by file group, and only where the golden set is
  bit-identical): filed as GEN.585 (dimensions and unit systems),
  GEN.586 (relations module), GEN.587 (replace the hand-written sites)
  and GEN.588 (optional operator arithmetic, unscheduled).
  Group cap decided (Boss's card 'Keep 12', 12:44 AM EDT on 2026-10-18,
  as the coordinator relayed): the existing multi-star cap of 12 stays
  everywhere in this plan (the tree builder, the host chain, GEN.552,
  GEN.576); 'a group of up to 7 star-like objects' in his first message
  is read as a typical group, not a limit.
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 2, "Epoch bump
  plus refill": fill-level 8.4 items (stars, systems, planets, moons,
  belts, comets, rogue planets, free brown dwarfs) take the epoch bump
  and the GEN.564 refill, not a rescatter; the one wiped rescatter stays
  in 8.1, and only scatter-level changes (nebula radius, remnants above
  the mass cut) need a rescatter. Where this item says it "joins the one
  rescatter of 8.4", this wins.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): (1) the refill audit
  leaves five gaps, not four: the four listed plus the generator epoch
  never being compared at runtime (gap (E) of GEN.564). (2) The default
  mass cut is 14 solar masses, as in the code; the design note
  docs/design/systems/phenomenon-scatter-mass-cut.md is to be corrected to 14
  with that source wherever it still prints 20 or 8.
  Research (2026-10-09, Update): Update 3:38 AM EDT 2026-10-24: stays
  open as the umbrella until its children (GEN.553 to GEN.559 and
  GEN.565) are finished; the TODO thread retires it then, as its Done
  line says.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.555 The pair builder for any masses: planet pairs, brown dwarf pairs and a planet with its moons share one stability test**
  Part of GEN.550 (Boss's request, 2026-10-17, 11:19 and 11:21 PM EDT as
  the coordinator relayed). Design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md (the design thread 'Unify star-like objects (2026-10-17)'; now docs/design/architecture/unified-star-like-objects.md, approved by Boss's eight cards on the design draft, taps 11:28 to 11:31 PM EDT, 2026-10-17, as the coordinator relayed (each the draft's recommended option)). Owners are Boss's card D7. U6 of the draft. `multistar._Builder`
  already draws periods, eccentricities and orientations from a law per
  pair kind and checks stability (60 tries per pair, with the
  Mardling-Aarseth, Eggleton-Kiseleva and Kozai screens). Make it
  host-neutral: a pair kind for planet with planet (double planets,
  GEN.332's rogue planet pairs) and for brown dwarf with brown dwarf or
  a planetary-mass companion (GEN.331), laws from sources a lane
  verifies; a planet with a moon is the same hierarchical pair at an
  extreme mass ratio, so the Hill-fraction test
  (`MOON_PROGRADE_STABLE_HILL_FRACTION`, 0.4895) is shared with the node
  builder. The tree builder's output format does not change, so the
  decision that companions of stars and star-like objects are made at
  scatter time and planets, moons and belts at sector fill (Boss,
  2026-10-15, 5:51 PM EDT) stands. Done: planet and brown dwarf pairs
  come out of the builder with sourced laws and the one stability test,
  and the existing trees are unchanged for the same seeds. Owner: unassigned (was Lane 13, closed; Boss's card D7, 2026-10-17; 8.4 phase 1). Standing rules for the whole chain: NO FIXED CONTENT
  (nothing copied from the Solar System or the Milky Way), the database
  schema is not a constraint, no backward-compatibility shims, every
  draw through the one wrapper `util/draw.py` (GEN.56), every recalled
  source verified by a lane before use under the standing source rules,
  and any change to a drawn value bumps the generator epoch (OPS.56
  rule).
  Owner: unassigned (returned to the pool, Boss, 7:44 PM EDT 2026-10-22; work outside 8.1 waits for 8.1).
  Prerequisites: GEN.315, GEN.331, GEN.332, GEN.581. Related: GEN.550,
  GEN.331, GEN.332, GEN.129, GEN.327.
  Amended (Boss's cards S10 to S18, 12:30 to 12:32 AM EDT, 2026-10-18,
  as the coordinator relayed; docs/design/architecture/unified-system-barycentre.md):
  the primary-first step (GEN.581) is the first action of its
  validation. Done also requires: a pair re-primaried gives identical
  absolute positions.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.556 `populate(host)`: planets, belts, comets and moons come from the class tables by one recursive routine, and the system pass is absorbed**
  Part of GEN.550 (Boss's request, 2026-10-17, 11:19 and 11:21 PM EDT as
  the coordinator relayed). Design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md (the design thread 'Unify star-like objects (2026-10-17)'; now docs/design/architecture/unified-star-like-objects.md, approved by Boss's eight cards on the design draft, taps 11:28 to 11:31 PM EDT, 2026-10-17, as the coordinator relayed (each the draft's recommended option)). Owners are Boss's card D7. U7 of the draft. One routine for any
  host: draw its companion nodes when its table has them and depth
  allows, draw the orbiters of every satellite row that passes the gate
  inside the zone rule (engulfment and Roche limit to the Holman-Wiegert
  limit for a binary or the Hill sphere in the galaxy for a single star;
  for a planet, the Roche limit to 0.4895 of the Hill radius, prograde),
  and call itself for each orbiter that has a table. Every orbiter is
  built from `Stream(f"{host_seed}:orbit:{slot}")`, so building a system
  from stored members (GEN.264 and GEN.315: the stars of a built system
  equal the stored members) is the same call from a different starting
  point, and a fill in any order gives the same system. It replaces the
  host logic of `StarSystem._generate_planets`, `generate_moons` and the
  stage C system pass (`SYSTEM_PASS_ODDS`). The fill keeps its stage
  letters and one random stream per stage (GEN.251), so no other stage's
  draw moves. A star system is then the recursion: group, member,
  planet, moon. Done: a system rebuilt from its stored members and seeds
  equals the stored one at every depth, and the old system pass is gone
  with no shim. Owner: unassigned (was Lane 14, closed; Boss's card D7, 2026-10-17; 8.4 phase 2). Standing rules for the whole chain: NO FIXED CONTENT (nothing
  copied from the Solar System or the Milky Way), the database schema is
  not a constraint, no backward-compatibility shims, every draw through
  the one wrapper `util/draw.py` (GEN.56), every recalled source
  verified by a lane before use under the standing source rules, and any
  change to a drawn value bumps the generator epoch (OPS.56 rule).
  Owner: unassigned (returned to the pool, Boss, 7:44 PM EDT 2026-10-22; work outside 8.1 waits for 8.1).
  Prerequisites: GEN.315, GEN.555, GEN.565, GEN.581, GEN.1651, GEN.1656. Related:
  GEN.550,
  GEN.264,
  GEN.315, GEN.346.
  System design (Boss's card S6, 12:10 to 12:13 AM EDT, 2026-10-18, as
  the coordinator relayed): the recursion of `populate(host)` ends by
  the hosting gate (GEN.579), not by a depth of three; moons may have
  satellites once the gate allows it.
  Amended (Boss's cards S10 to S18, 12:30 to 12:32 AM EDT, 2026-10-18,
  as the coordinator relayed; docs/design/architecture/unified-system-barycentre.md):
  the primary-first step (GEN.581) is the first action of its
  validation. Done also requires: a pair re-primaried gives identical
  absolute positions.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.559 Unbound comets: a size law and a cut, composition from the comet table, derived activity and velocity**
  Part of GEN.550 (Boss's request, 2026-10-17, 11:19 and 11:21 PM EDT as
  the coordinator relayed). Design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md (the design thread 'Unify star-like objects (2026-10-17)'; now docs/design/architecture/unified-star-like-objects.md, approved by Boss's eight cards on the design draft, taps 11:28 to 11:31 PM EDT, 2026-10-17, as the coordinator relayed (each the draft's recommended option)). Owners are Boss's card D7. U10 of the draft, card D5 (Decided: rows above a size cut, the rest a computed count).
  An interstellar comet today is a descriptive row: a diameter, a speed
  and three components from a list of ten, activity a 50% coin, at a
  design rate of 0.007 per pc^3 against a real 1e12 per pc^3 (range 1e11
  to 1e14), so most cannot be rows. Use the device of the remnant mass
  cut: a lowest size, rows above it drawn at fill from the cell's
  stream, the count below it stays a computed figure on the sector page
  (`interstellar_debris_count` exists). The size-frequency law and the
  cut are a research item (candidates: [R2159], already
  cited in `tuning.py`); the 0.007 rate is a labelled placeholder until then. A
  comet is a small body with a parent or none: origin 'ejected from a
  system' (most) or 'formed in isolation' (weight 0 until a source says
  otherwise); mass and size from the law; composition from the comet
  table (GEN.495, GEN.442; the two interstellar objects bracket the
  offset, GEN.520); activity derived from composition, size and distance
  to the nearest star; velocity from the population plus ejection speed.
  Done: the coin and the fixed list are gone, comets above the cut are
  rows, the count below is shown. Owner: unassigned (was Lane 14, closed; Boss's card D7, 2026-10-17; 8.4 phase 2). Standing rules for the whole chain: NO
  FIXED CONTENT (nothing copied from the Solar System or the Milky Way),
  the database schema is not a constraint, no backward-compatibility
  shims, every draw through the one wrapper `util/draw.py` (GEN.56),
  every recalled source verified by a lane before use under the standing
  source rules, and any change to a drawn value bumps the generator
  epoch (OPS.56 rule).
  Owner: unassigned (returned to the pool, Boss, 7:44 PM EDT 2026-10-22; work outside 8.1 waits for 8.1).
  Research (2026-10-09, Update): Blocked on the size-frequency law and
  cut, filed as research item GEN.713. Lane K reported 7:50 AM
  EDT 2026-10-24, as the lane reported.
  Research (2026-10-09, 10-24 GEN.713): GEN.713 research is done (Lane
  K, reports/gen713-comet-size-law-2026-10-24.md, about 2:30 PM EDT
  2026-10-24 as the lane reported). Findings: (1) the design text's real
  rate of 1e12 per pc^3 disagrees with the sources by about three orders
  of magnitude: Do et al. 2018 and [R2159] give 0.1 to
  0.2 per au^3 for objects of about 100 m, which is about 1e15 per pc^3;
  the 1e12 has no source, so a verified source wins. (2) The size index
  is not measured: -2.5 (collisional cascade), -3 (broad), -3.8
  (free-floating planets), and steeper than -3 is needed so mass does
  not diverge; draw the cumulative index over 2.5 to 3.8 per galaxy as a
  labelled stand-in (widest range rule). (3) Keep the remnant-mass-cut
  device: choose a lowest size by how many rows a sector may hold (with
  index 3 there are 8.8e14 per pc^3 above 100 m and about 1 above 10^4
  km). (4) Bound long-period comets (Oort cloud, [R0440]:
  cumulative index about 3.6 above 1 km, nearly flat from 100 m to 1 km)
  are a different population from the unbound ones this item covers. (5)
  Dryness: the cometary fraction must be below 2.4e-4 per au^3, so dry
  objects like Oumuamua need a rocky share above 0.9988 if the comet
  density is the limit. Not read: the body of [R0440] and the Fig. 19
  caption limits.
  Data we hold (2026-10-29 8:55 PM EDT): comet_population.json and
  comet_admission.json are in the repo; the Exoplanet Archive and JWST
  selection fits are in the harness JSONs. Catalog section 4.
  Prerequisites: GEN.557. Related: GEN.550, GEN.520.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in. GEN.559 (unbound comets) moved by the TODO thread's default under the same plan.

- [ ] **GEN.565 The mass object core and its three family classes: StellarObject, PlanetaryObject and SmallBody, with state and parent as data, replace the nine kind classes**
  Part of the unified orbited-body chain (GEN.550; design note
  docs/design/architecture/mass-object-class.md, decided: Boss's cards, as the
  coordinator relayed with the wake times converted: E2 tapped
  'Representability floor' at 11:46 PM EDT; E1 typed 'ok, I approve in
  the hybrid approach you outlined, let it to TODO and ship to into the
  plan' in the unified star-like objects thread at 11:48 PM EDT; E3
  tapped 'Inside host chain' at 11:48 PM EDT; E4 tapped 'Plan only' at
  11:49 PM EDT; the object-ID card 'IDs stay stable' at 11:49 PM EDT
  (2026-10-17)). Owners follow Boss's card D7 (Lane 14 chain and classes,
  Lane 11 storage). U4a of the design. Do: a `MassObject` core holding
  what every body has (identity and ID, name, mass, radius, state vector
  relative to its parent with `parent_type` and `parent_id`, age, spin,
  galactic motion, sector and place, timestamps, serialization from one
  field table), and three family classes under it where behaviour lives:
  `StellarObject` (`Star`, `CompactRemnant`, `BlackHole`, `NeutronStar`
  and the brown dwarf fold into it as states: protostar,
  pre-main-sequence, main sequence, giant, white dwarf, neutron star,
  black hole, brown dwarf; the `_skip_property_init` workaround goes),
  `PlanetaryObject` (`Planet` with its `is_moon`, `RoguePlanet`: a moon
  is a planetary object whose parent is a planet, a rogue planet one
  with no parent), `SmallBody` (`Comet`, `InterstellarComet`, belt and
  field members). Rule: subclass only where behaviour differs and the
  object never changes kind; anything that can change or is a matter of
  degree is state or parent data. Groups (the nodes of a multi-star
  tree) are not bodies and stay `OrbitNode`. The floor (E2): the class
  can represent any body of 10 m diameter (5 m radius) or more across
  about 34 orders of magnitude of mass (1.05e6 kg for a 10 m rock to the
  2.0e40 kg black hole), with every position relative to the parent,
  never galaxy-absolute (10 m at 262 kpc is a relative precision of
  1e-21, beyond a double); rows are generated from each population's own
  cut (a planet or moon always, a comet above its size cut, belt members
  on demand: the k-th largest member of a belt is a pure function of the
  belt's seed and k, nothing stored). E4: the core is planned to take
  ships and stations (`facilities` has no mass or size column) in 9.3,
  and nothing is built for them now. E3: built inside the host chain,
  not as a separate refactor; it removes the 17 copies of five rules
  (the white dwarf initial-final relation in four places, the NS/BH mass
  in five, three age rules, two Schwarzschild formulas, two Burrows
  luminosities) with GEN.553, and the serializers and constructor
  boilerplate of the nine classes (about 300 to 360 and 170 to 350
  lines; whole net saving about 800 to 1,800 of about 9,000 lines
  touched, the design thread's own estimate and not measured by running
  anything). Risk to watch: the orbital update steps planets and moons
  as state vectors, stars and wanderers by galactic-orbit phase, comets
  by their own Kepler state, and the nightly batch order is the easiest
  place to break reproducibility; one state vector for all is a real
  saving that was not measured. Done: the nine classes are gone with no
  shim, every kind loads and stores through the core and its profile,
  and the golden output is unchanged by the refactor itself (it bumps no
  epoch unless folded into GEN.553's changes). Owner: unassigned (was Lane 14) (Boss's
  card D7, 11:28 to 11:31 PM EDT as relayed), built with GEN.553 and
  GEN.557; 8.4 phase 1.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Prerequisites: none. Related: GEN.550, GEN.553, GEN.557, GEN.556,
  GEN.552. Units (Boss's cards Q1 to Q6, 11:56 to 11:57 PM EDT, as the
  coordinator relayed): its field table gets a declared kind and native
  unit per field in GEN.570, after the registry GEN.568 and the Quantity
  class GEN.569; this item does not wait on them (it is a prerequisite
  of GEN.570), but building the registry first avoids declaring the
  table twice. The unit-suffixed attributes are swept in GEN.575.
  Decided (Boss's cards S10 to S18, 12:30 to 12:32 AM EDT, 2026-10-18,
  as the coordinator relayed; docs/design/architecture/unified-system-barycentre.md,
  cards S16 and S17): the core's point is the kinematic record of
  GEN.584 (position, velocity, spin axis and rate in rad/s, mass with
  mu, epoch and next-due), with identity, radius and age beside it; this
  item declares the fields. In progress (Lane 14, reported 1:31 PM EDT
  2026-10-18 on the lane's clock, starting in the draft order of GEN.550
  with card E3): sliced plan, each slice its own gate and PR, golden
  output unchanged until the value-changing slice: (1) GEN.565a the
  MassObject core (identity, mass, radius, parent-relative state, age,
  spin, galactic motion) with table-driven to_dict and from_dict, Star
  becoming the StellarObject family with CompactRemnant, BlackHole and
  NeutronStar as states so the `_skip_property_init` workaround and the
  duplicated constructor tails go; (2) GEN.565b PlanetaryObject (Planet,
  moon, RoguePlanet) and SmallBody (Comet, InterstellarComet) on the
  same core; (3) GEN.553 the five-step body draw (origin table, birth
  with the IMF below 0.08 solar masses and the population's age and
  [Fe/H], present state, a composition hook for GEN.439 and GEN.440,
  motion with the remnant kick), value-changing and taking a new epoch;
  the free brown dwarf leaves `rogue_planets` there, which needs Core
  1's DB.73 and DB.74 table shape agreed first; (4) GEN.554 after
  GEN.553, with the explosion-map sources verified before use. GEN.555
  is Lane 13's; GEN.568 and GEN.569 are Lane 14's too (GEN.569 assigned by
  the coordinator, 8:16 AM EDT 2026-10-22). Lane 14 also holds GEN.585,
  GEN.586 and the family-class slices GEN.565d (StellarObject) and
  GEN.565e (SmallBody) (the coordinator, relayed 11:21 AM EDT 2026-10-22
  as the lane's clock reads); GEN.565d and GEN.565e waited on Core
  1's DB.74 shape.
  Merged in part (Lane 14, GEN.565d StellarObject and GEN.565e SmallBody,
  #2542 with GEN.585 and GEN.586, reported 7:17 PM EDT 2026-10-22 on the
  lane's clock; no epoch, bit-identical): the stellar and small-body
  families are on the core. This item stays open.
  Merged in part (Lane 14, GEN.565a, #2274, release 8.0.1839, reported
  4:33 PM EDT 2026-10-18 on the lane's clock; no epoch, no stored value,
  field name or draw changes): `generation/mass_object.py`
  (`MassObject`) holds the four galactic-motion fields and the draw that
  sets them and one `to_dict`/`from_dict` pair driven by each family's
  `SERIALIZABLE_FIELDS`, with `_encode` and `_decode` hooks; `Star`,
  `Planet`, `Comet`, `RoguePlanet`, `InterstellarComet` and
  `AsteroidField` use it, `BlackHole`, `NeutronStar` and
  `BinaryStarProxy` inherit it through `Star`, and `CompactRemnant`'s
  copy of `Star`'s save and load is gone. This item stays open for
  GEN.565b (the planetary and small-body families on the same core) and
  the removal of the nine classes. Finding fixed in the same PR: on main
  `test_age_law.py::test_the_scatter_and_both_backfills_draw_with_the_galaxys_laws`
  (GEN.546's test) had timed out at 900 s on every run since GEN.404
  (#2270) made a toy galaxy hold the Milky Way's stellar mass in a 40 pc
  disk and GEN.404's gate did not include that test; the test now reads
  in relative units (30 s for the whole file). Owned by Lane 14, so no
  TEST item. Standing design rule (Boss, 2026-10-18, 5:20 PM EDT, typed
  in the project chat, relayed by the coordinator;
  docs/design/architecture/mass-object-class.md): "For all objects are objects with
  mass in the system. I want to make sure that galactic motion is not
  the only thing that they handle because the trajectory of all motion,
  including planetary and lunar, should both be built into the object
  mass functions (since they're all the same rules)". The mass object
  core carries the trajectory of every kind of motion with one set of
  rules: galactic motion, a planet's and a moon's orbit about its
  parent, a comet's Kepler state and a star's orbit about a barycentre.
  GEN.565a (#2274) covers only the galactic-motion fields and the save
  and load, so GEN.565b and the kinematic record of GEN.584 must bring
  the planetary and lunar trajectory into the same core functions; Core
  4 was told to check GEN.565b against this rule. Re-scope (Lane 14,
  reported 5:25 PM EDT 2026-10-18 on the lane's clock, after Boss's
  standing rule above): GEN.565b changes from 'the planetary and
  small-body families' to 'motion in the core'. One state vector
  relative to the parent (position, velocity, epoch and parent mass) and
  one `advance(seconds)` on `kepler.universal_step` for every body,
  whatever its parent (a star, a planet or the galaxy);
  `HoldsOrbitPosition` folds into `MassObject`. The family classes
  follow after that slice. No output change in this slice. GEN.584,
  DB.73 and DB.74 (Lane 11) should store this same state vector.
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 5, "Keep the full
  S16 record": the stored point record is the full S16 kinematic record
  (position, velocity, spin axis and rate, member mass with mu, epoch
  and next-due); Lane 14's narrower state vector of 5:25 PM EDT
  2026-10-18 (position, velocity, epoch, parent mass) is overruled. The
  standing rule that all motion runs through the one set of mass object
  functions stands.
  Merged in part: GEN.565b (Lane 14, #2300, reported about 7:05 AM EDT
  2026-10-21 on the lane's clock): the full stored kinematic record in
  the mass object core (mass and mu, position and velocity relative to
  the parent, spin axis and rate, epoch, next-due) with the `advance`
  step; no generator epoch. Next: GEN.565c, the planetary and small-body
  families on the core.
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 14, "A stellar
  state": a free-floating brown dwarf is a StellarObject state, not a
  PlanetaryObject; the brown dwarf row is removed from the
  PlanetaryObject text. Lane report (Lane 14, 7:36 AM EDT 2026-10-21 as
  the lane reported, filed by the TODO thread): 565c (the planetary,
  small-body and stellar families folding CompactRemnant, BlackHole,
  NeutronStar and BinaryStarProxy, and the S16 record declared with spin
  axis and rate in rad/s and next-due) waits on Lane 11's storage shape
  (DB.74); position, velocity, mass, mu and epoch already sit on
  `SpatialPosition3D`.
  Merged in part: GEN.565c (Lane 14, #2308, about 10:42 AM EDT 2026-10-21
  as the lane reported; no epoch, no stored change; gate 12,938 passed
  in 87 minutes): `KinematicRecord` (position_au, velocity_kms,
  spin_axis, spin_rate_rad_s, mass_kg, mu_m3_s2, epoch_unix,
  next_due_unix) and `MassObject.kinematic_record()`; `speed_kms()`,
  `axial_tilt_from_state()` and `spin_rate_rad_s` equal today's stored
  speed, axial tilt and rotation period (tested);
  `spin.orbit_normal_from_state`; docs/design/architecture/mass-object-class.md
  section 12. Still open: the family classes, which wait on Lane 11's
  DB.74 shape.
  Moved into 8.1 phase 5 (the radiation chain for habitability) by Boss,
  5:42 PM EDT 2026-10-23: 'All of it, the entire GEN.445, we're still in
  testing mode, not production, so do what you have to do to get the job
  done as best as you can, new epochs, DB versions, API versions, etc'.
  This overrides the 8.1-only pause for it and any earlier owner line,
  and allows new generator epochs, database versions and API versions.
  Owner: Blocker 5 lane (build lane for the top blockers, 2026-10-24), moved from lane E at 10:05 PM EDT 2026-10-23: lane E had only read it, had not started it, and handed it over; it has no open prerequisites and 22 items wait behind it. Warning from lane E: lane I's #2751 edits generation/planet.py SERIALIZABLE_FIELDS and planets.py, so the Planet slice rebases on it.
  Slice f (2026-10-09): Slice f merged as #2778 (about 10:40 PM EDT
  2026-10-23 as the lane reported, a34e275, no epoch, no stored change):
  generation/planetary_object.py, the PlanetaryObject family class;
  Planet (planet or moon) and RoguePlanet subclass it, with shared
  is_giant and parent_kind. GEN.565 stays open for the remnant classes
  folding into states and the DB.74 table revision (stored names
  body_type and planet_type, mass and mass_kg). Report:
  reports/blocker-5-status-2026-10-24.md.
  Research (2026-10-09, 10-24 blocker scan): Owner assigned 2:08 PM EDT
  2026-10-24 (Boss asked for every blocker to have an owner): Lane I,
  after PR 4 (remnant states and the DB.74 table revision; the Blocker 5
  lane retired after slice f, #2778).
  Research (2026-10-09, 10-24 reorg): Lane reorganisation (Boss 2:11 PM
  EDT 2026-10-24, reports/lane-reorg-2026-10-24.md): top blocker 3, 26
  wait; Blocker I after PR 4.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.
- [ ] **GEN.570 Field declaration: every unit-valued field of the mass object classes declares its kind and native unit, and the one field table serves the serializer**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-unit-quantity.md, decided: Boss's six cards on the
  unit design, taps 11:56 to 11:57 PM EDT, 2026-10-17, as the
  coordinator relayed, each the recommended option: Q1 other units
  worked out on first read and kept after, Q2 a plain float in the
  field's declared unit with a Quantity at the edges, Q3 each column's
  stored unit declared for precision (not forced to SI), Q4 unit
  suffixes stay in names with a test that the suffix equals the
  declaration, Q5 rolled out inside the host chain items with
  bit-identical sweeps, Q6 the two rounded factors become exact in the
  first sweep as one epoch-changing change). Boss's wish (11:51 PM EDT):
  one unit code that stores any kind of unit the project uses and
  answers in every other form, as the point in space does for position.
  Proposed owner, not assigned by a card: Lane 14. Waits on GEN.568,
  GEN.569 and GEN.565 (the mass object core, which Lane 14 builds after
  Lane 13's GEN.315 and GEN.264). Do: a `Field(kind, native)` declaration
  for `mass`, `radius`, `age`, `spin`, the parent-relative state vector
  and galactic motion on the core and every profile field (luminosity,
  temperature, surface gravity, pressure, diameter); the instance holds
  a plain float in the native unit (Q2) and `obj.quantity(name)` builds
  the Quantity; the table-driven serializer of GEN.565 reads name, kind,
  native unit and column from it. Includes the sector-fill benchmark
  check. Done: the sector fill time stays inside its PERF budget, the
  serialized rows are bit-identical, and a test fails when a unit-valued
  field has no declaration.
  Progress on hold (Lane 14, relayed 7:50 PM EDT 2026-10-22 as the lane's
  clock reads): the planet and moon slice is built and pushed on branch
  claude/gen570-planet-slice-wip, stacked on the gate-13 commits (the
  stellar, small-body and free-planet classes), which merge when gate 13
  passes. The slice moves l_rad from rad to ratio in the column registry
  and adds a dose-rate kind to the unit registry. GEN.575 is not started.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT 2026-10-22:
  work outside 8.1 is paused until 8.1 is complete; Lane 14 held it before).
  Progress (Lane 14, slices 1 and 2 merged as #2615, about 2:20 AM EDT
  2026-10-23 as the lane reported; the lane's clock runs ahead; the item
  stays open): the stellar classes, the small bodies and the free planet
  declare the unit of every persisted field; no generator output change
  and no epoch. The planet and moon slice stays on branch
  claude/gen570-planet-slice-wip in the pool. It adds a dose_rate unit,
  so whoever takes it must regenerate html/static/unitregistry.js with
  `python scripts/build_unit_registry.py`.
  Prerequisites: GEN.565, GEN.1651, GEN.1658. Related: GEN.550, GEN.565,
  DB.74.
  Order (the coordinator, 8:16 AM EDT 2026-10-22): Lane 14 owns GEN.568
  and GEN.569, and this item follows GEN.569.
  Design: [docs/design/architecture/unified-unit-quantity.md](design/architecture/unified-unit-quantity.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.
  Boss, 12-20 (sweep card): the golden galaxy is renewed once at 8.1 (Boss, 11-14), so a sweep here need not be bit-identical on the golden set; each change moves it only as its own note says (sweep card 11). The older "bit-identical on the golden set" wording above is superseded.

- [ ] **GEN.571 Replace the ad-hoc unit conversions with the registry, by file group; the golden renews once at 8.1**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-unit-quantity.md, decided: Boss's six cards on the
  unit design, taps 11:56 to 11:57 PM EDT, 2026-10-17, as the
  coordinator relayed, each the recommended option: Q1 other units
  worked out on first read and kept after, Q2 a plain float in the
  field's declared unit with a Quantity at the edges, Q3 each column's
  stored unit declared for precision (not forced to SI), Q4 unit
  suffixes stay in names with a test that the suffix equals the
  declaration, Q5 rolled out inside the host chain items with
  bit-identical sweeps, Q6 the two rounded factors become exact in the
  first sweep as one epoch-changing change). Boss's wish (11:51 PM EDT):
  one unit code that stores any kind of unit the project uses and
  answers in every other form, as the point in space does for position.
  Proposed owner, not assigned by a card: Lane 15 (small sweeps). Do: the
  re-declared factors outside `constants.py` (`_AU_PER_LY` and
  `AU_PER_LY`, `LY_PER_PC`, `KM_PER_PC`, `_LY_TO_AU_FALLBACK`,
  `MPC_PER_PC`, `BAR_TO_PA`, `ERG_PER_J`, `MINUTES_PER_YEAR`,
  `_KM_PER_S_TO_AU_PER_S`), the 96 bare `* 1000` and `/ 1000.0` sites
  beside a unit name, the 16 `physics/units.py` calls and the describe
  constant `_KM_M`. Sweep one file group at a time, and only when no
  lane has an open PR on it (the TODO thread sequences the groups by
  file group, 517 lines in 70 files plus 385 in tests); every sweep is
  bit-identical on the golden set. Last step, after the final sweep
  merges: remove the duplicate constant names in `constants.py`
  (`AU_TO_M`, `LY_TO_M`, `KM_TO_M_FACTOR`, the second spelling of c, and
  the copy of c in `position.py`) and `physics/units.py`, with no shim
  left. The two rounded factors are not changed here: GEN.572 does that
  as its own epoch-changing change. Done: no unit factor is declared
  outside the registry (a test greps for it).
  Boss (12:04 AM EDT, 2026-10-18, as the coordinator relayed): the exact
  AU per light-year and light-year per parsec moved to GEN.572 in 8.1;
  this sweep keeps every other factor bit-identical and runs after
  GEN.572 where they touch the same files (`hii.py`,
  `asteroid_field.py`, `phenomena_plausibility.py`).
  Relations (Boss's cards R1 to R4 on the unit relations
  (docs/design/architecture/unified-unit-quantity.md section 11), tapped 12:41 to
  12:43 AM EDT on 2026-10-18 (as the coordinator relayed with the wake
  times converted), every one the recommended option: R1 dimensions in
  the registry plus named relations with a dimension test, plain floats
  in the kernels, no operator arithmetic on Quantity in the kernels; R2
  relations declared as data (name, input kinds, output kind, formula)
  with the fast float kernel and the Quantity wrapper generated from the
  one declaration; R3 SI inside the kernels, the other unit systems (AU,
  year, solar mass) generated from the registry where a kernel wants
  them, so 4 pi squared comes from G's dimension and is no longer typed;
  R4 the relations replace the hand-written laws with the UN5 sweep,
  file group by file group, and only where the golden set is
  bit-identical): the hand-written law sites (Schwarzschild, surface
  gravity, density, luminosity, Kepler, escape speed, the typed G and
  the bare 1000 juggle) are replaced by GEN.587 in the same file groups,
  so a file group is swept for factors and laws in one pass where no
  lane has it open; each sweep stays bit-identical on the golden set.
  Research (2026-10-09, Update): Update 3:38 AM EDT 2026-10-24 (as lane
  J reported): first file group merged in #2893 (12 physics files:
  activity, orbits, kepler, stability and similar convert AU, km,
  light-years, parsecs, years and seconds through the unit registry;
  every number bit-for-bit the same, no epoch). The item stays open; the
  lane takes further groups, and GEN.587's later groups, which need an
  epoch. Owner: the unit registry lane (taken from the pool, checked unstarted
  elsewhere).
  Research (2026-10-09, Update): Unit registry lane (6:10 AM EDT
  2026-10-24, as the lane reported): second file group merged as #2924:
  23 more files in generation, galaxy and population (binary, multistar,
  galactic_orbit, ejecta_field and similar) convert AU, km, light-years,
  parsecs, days and years through the unit registry; every number is
  bit-for-bit the same. Item stays open for the remaining groups.
  Progress (2026-10-09): Update 4:57 PM EDT 2026-10-24: group 5 merged
  (#3085, Lane Units, as the lane reported): the population model, the
  tuning table and the body-look pressure convert mpc, Myr and Pa
  through the unit registry, same numbers, no epoch. It is the last
  no-change group; the item stays open until the lane confirms every
  group is in.
  Prerequisites: none. Related: GEN.550, GEN.565, DB.74.
  Design: [docs/design/architecture/unified-unit-quantity.md](design/architecture/unified-unit-quantity.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.
  Boss, 12-20 (sweep card): the golden galaxy is renewed once at 8.1 (Boss, 11-14), so a sweep here need not be bit-identical on the golden set; each change moves it only as its own note says (sweep card 11). The older "bit-identical on the golden set" wording above is superseded.

- [ ] **GEN.575 Sweep the mass object classes: the 35 unit-suffixed attributes and every quantity held under two units get one declared native unit**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-unit-quantity.md, decided: Boss's six cards on the
  unit design, taps 11:56 to 11:57 PM EDT, 2026-10-17, as the
  coordinator relayed, each the recommended option: Q1 other units
  worked out on first read and kept after, Q2 a plain float in the
  field's declared unit with a Quantity at the edges, Q3 each column's
  stored unit declared for precision (not forced to SI), Q4 unit
  suffixes stay in names with a test that the suffix equals the
  declaration, Q5 rolled out inside the host chain items with
  bit-identical sweeps, Q6 the two rounded factors become exact in the
  first sweep as one epoch-changing change). Boss's wish (11:51 PM EDT):
  one unit code that stores any kind of unit the project uses and
  answers in every other form, as the point in space does for position.
  Proposed owner, not assigned by a card: Lane 14, inside GEN.565's
  sweep. Waits on GEN.565 and GEN.570. Do: the 35 of 127 attributes in
  the 8 class files that carry a unit only in their name, and the same
  quantity under several units (mass as `mass_kg`, `mass_solar`,
  `initial_mass_sol`, `primary_mass_kg`, `primary_mass_solar`; angles
  `_deg` and `_rad`; time `_years`, `_gy`, `_hours`, `_ms`; length
  `_km`, `_au`, `_ly`), unified by the hybrid core: one declared native
  unit and the other form derived. Done: no class holds one quantity
  under two units and the suffix test of DB.76 passes.
  Prerequisites: GEN.565, GEN.570. Related: GEN.550, GEN.565, DB.74.
  Design: [docs/design/architecture/unified-unit-quantity.md](design/architecture/unified-unit-quantity.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.
  Boss, 12-20 (sweep card): the golden galaxy is renewed once at 8.1 (Boss, 11-14), so a sweep here need not be bit-identical on the golden set; each change moves it only as its own note says (sweep card 11). The older "bit-identical on the golden set" wording above is superseded.

- [ ] **GEN.576 system(host): the one function that groups bodies by their parent link and returns the barycentre sums, the central object's offset and the valid-system check**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY3 of the note (sections 4.1 to 4.3 and 4.6). Proposed owner,
  not assigned by a card: Lane 14, with the mass object core (GEN.565).
  Do: `system(host)` groups the rows that share a parent link and
  returns the cached `SystemSummary` (total mass, the sum of
  mass-weighted relative positions, member count) and, on read, the
  central object's offset `-sum(M_i rel_i) / M_total` and every member's
  position, derived and cached, marked stale up the parent chain when a
  member is added, removed or changes parent (the state is then
  re-expressed about the new parent so no position jumps) or its mass
  changes; it generalises `physics/system_tree.member_offsets_au` to a
  central child plus n members (n = 1 is today's binary formula, bit for
  bit); `valid_system(host)` checks every member is at most the
  mass-ratio limit of the central object or is a binary node. Sums are
  formed from relative numbers only (a double at 8 kpc has a spacing of
  32,768 m). Done: the invariants of TEST.242 pass.
  Prerequisites: GEN.565, GEN.315. Related: GEN.550, GEN.552, GEN.315,
  GEN.565.
  Amended by Boss's cards S10 to S18, 12:30 to 12:32 AM EDT, 2026-10-18,
  as the coordinator relayed; docs/design/architecture/unified-system-barycentre.md:
  the central object is the heaviest member by the total mass of each
  branch (a sub-system counts as the sum of its parts; a tie under 1e-9
  relative keeps the draw order); the same sum gives the central
  object's velocity `-sum(M_i v_rel_i) / M_total` and a body's velocity
  in any ancestor's frame is the sum of the hops, leaf first, each hop
  advanced from its own epoch (analytic two-body orbit with mu = G
  (M_central + M_member); the outer system's tide is a stability gate,
  not a force). The step that makes the heaviest primary is GEN.581.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Folded in (2026-11-07, Boss approved the TODO plan): TEST.242 Tests: invariants for any system at any time: zero mass-weighted offset sum, add and remove returns exactly, a parent change keeps every absolute position, one member equals the binary formula bit for bit. Its Done line: all pass at several depths.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.577 Stored planet and moon states become the state of the barycentre of the body and its own members**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY5 of the note (card S1). Proposed owner, not assigned by a
  card: Lane 14. Do: a re-expression of existing rows so a planet's
  stored state is the orbit of the barycentre of the planet and its
  moons about the central object, the same rule at every level as the
  scatter tree already stores; values change in the last digits, so it
  is one epoch with DB.78. Consumers that need the true separation
  (insolation, Hill sphere, tidal locking) keep reading the stored
  relative vector, so they do not change. Done: moon and planet
  positions agree with the old ones to the precision of the sum and the
  golden digest changes with the epoch entry.
  Prerequisites: GEN.576. Related: GEN.550, GEN.552, GEN.315, GEN.565.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.578 The point class gets the local frame and the barycentre system frame, and the system anchor is no longer the nearest star**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY6 of the note (section 4.3, card S7). Proposed owner, not
  assigned by a card: Lane 14 (with the position-class sweep of GEN.573).
  Do: in `physics/position.py`, the system frame becomes the offset from
  the barycentre of the top-level system of the body (was the nearest
  star) and a new local frame is the offset from the immediate parent's
  barycentre, both derived by walking the parent chain with the same
  lazy forms as the sector and galactic frames; nothing else in the
  class changes. Done: the point class's tests pass and a body's
  absolute position equals the top barycentre plus the sum of the
  offsets down its chain.
  Prerequisites: GEN.576. Related: GEN.550, GEN.552,
  GEN.315, GEN.565.
  Scope expanded (Boss's cards S10 to S18, 12:30 to 12:32 AM EDT,
  2026-10-18, as the coordinator relayed;
  docs/design/architecture/unified-system-barycentre.md, item SY6 expanded in section
  12.1 and 13.5): the point holds a live parent link to its parent's
  point and no copied anchors (`_sector_center`, `_star_center`,
  `_star_velocity` and the three `carry_anchors`, `carry_star_center`
  and `carry_sector_center` entry points go: 3 call sites, 37 `.spatial`
  uses in 5 files); each system point caches the central object's
  offset, versioned (any change to a member bumps the version and
  everything derived is recomputed on first read);
  `point.coordinates(frame, form)` where the frame is `galactic`,
  `sector`, `top`, `local` or any other point (found through the lowest
  common ancestor), `point.velocity(frame)`, `point.set(frame, form,
  values, unit)` and `point.reparent(new_parent)` (GEN.583); hops are
  summed leaf first so a moon in its planet's frame never touches the
  large galactic numbers; all frames are non-rotating and share the
  galactic axes; spin axis and rate are held and read in those axes
  (intrinsic, so a frame change is the identity). About +200 and -150
  lines for the class plus about +80 for spin and velocity; the largest
  single change in the note. The record the point holds is GEN.584.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.581 primary_first(members): before a system is validated the heaviest branch becomes the primary and the others are recalculated, one function for the tree, the fill, moons and free pairs**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  S10 to S18 on the primary-first rule, the point-in-space frames and
  motion and spin, tapped between 12:30 and 12:32 AM EDT on 2026-10-18
  (as the coordinator relayed with the wake times converted), every one
  the recommended option: S10 the original values are the origin values
  (birth mass, age, [Fe/H], composition, formation distance) plus the
  orbit-geometry draws, and the present state is recomputed about the
  new primary; S11 the heaviest is found by the total mass of each
  branch (a sub-system counts as the sum of its parts), ties under 1e-9
  relative keep the draw order; S12 when the heaviest changes in
  simulated time the step runs once at the event (merger, capture,
  ejection), state-preserving, so no body jumps; S13 trajectories are an
  analytic two-body orbit per frame with mu including the member's own
  mass, and the outer system's tide is a stability gate (Hill fraction,
  triple and Kozai screens); S14 a frame request names any of the named
  frames or any other point, found through the lowest common ancestor;
  S15 a point has a live parent link with a versioned cache and the
  copied anchors and the three `carry_*` calls go; S16 the point holds a
  kinematic record (position, velocity, spin axis and rate, mass with
  mu, epoch and next-due) with identity, radius and age beside it in the
  core; S17 spin is a unit axis plus an angular rate in rad/s; S18
  speed, axial tilt, galactic orbital period and phase, rotation period
  and a* become derived and their columns are dropped in the 8.4
  revision with DB.73). Boss's refinements of 12:23, 12:24 and 12:25 AM
  EDT, 2026-10-18 (project chat, as the coordinator relayed): any two
  objects that orbit each other follow one rule; before a system is
  validated the heaviest object becomes the primary and the others are
  recalculated from their original values; the barycentre is always the
  origin; coordinates are relative at every level, so a moon follows its
  planet and the planet follows the star; the point-in-space object
  updates the relative coordinates, knows its centre's position in wider
  space and gives converted coordinates for any frame on demand; and it
  also stores the vector of motion, the spin and the other attributes of
  the object with a mass classification. Item SY12 of the note (sections
  10.2 to 10.6). Proposed owner, not assigned by a card: Lane 13 for the
  function and the pair builder (GEN.555) with Lane 14 for `populate`
  (GEN.556). Do: one function `primary_first(members)` in the host
  chain: collect the members with their original values, rank them by
  total branch mass (a sub-system counts as the sum of its parts; a tie
  under 1e-9 relative keeps the draw order, so the step is stable and
  idempotent and does not depend on the order members are listed), nest
  by distance (members inside the demoted body's stable zone stay with
  it as a sub-system, members outside the pair's orbit orbit the pair's
  barycentre, members in the unstable gap are moved or dropped by the
  existing outermost-first rule), recompute everything that depends on
  the primary from the original values, then validate. Two bodies:
  re-primarying a pair is a relabel plus a sign (the relative position
  is negated, the phase moves by 180 degrees, the elements and the
  barycentre are unchanged) and every absolute position is identical.
  The four copies of the swap retire to it: `multistar._Builder.place`
  (line 620), `generation/system.py:299-308`,
  `generation/wide_binary.py:119-121` and `generation/binary.py`
  (GEN.316 already retires the two-star classes). GEN.555 and GEN.556
  need it. Done: a pair re-primaried gives identical absolute positions,
  the step from the originals is idempotent and independent of listing
  order, and no second copy of the swap is left.
  Prerequisites: GEN.315. Related: GEN.550, GEN.565, GEN.576, GEN.578.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.582 Origin and present-state split: fields marked origin or state in the Field table, the draw record held until validation finishes, and the zone and class re-run from the seed**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  S10 to S18 on the primary-first rule, the point-in-space frames and
  motion and spin, tapped between 12:30 and 12:32 AM EDT on 2026-10-18
  (as the coordinator relayed with the wake times converted), every one
  the recommended option: S10 the original values are the origin values
  (birth mass, age, [Fe/H], composition, formation distance) plus the
  orbit-geometry draws, and the present state is recomputed about the
  new primary; S11 the heaviest is found by the total mass of each
  branch (a sub-system counts as the sum of its parts), ties under 1e-9
  relative keep the draw order; S12 when the heaviest changes in
  simulated time the step runs once at the event (merger, capture,
  ejection), state-preserving, so no body jumps; S13 trajectories are an
  analytic two-body orbit per frame with mu including the member's own
  mass, and the outer system's tide is a stability gate (Hill fraction,
  triple and Kozai screens); S14 a frame request names any of the named
  frames or any other point, found through the lowest common ancestor;
  S15 a point has a live parent link with a versioned cache and the
  copied anchors and the three `carry_*` calls go; S16 the point holds a
  kinematic record (position, velocity, spin axis and rate, mass with
  mu, epoch and next-due) with identity, radius and age beside it in the
  core; S17 spin is a unit axis plus an angular rate in rad/s; S18
  speed, axial tilt, galactic orbital period and phase, rotation period
  and a* become derived and their columns are dropped in the 8.4
  revision with DB.73). Boss's refinements of 12:23, 12:24 and 12:25 AM
  EDT, 2026-10-18 (project chat, as the coordinator relayed): any two
  objects that orbit each other follow one rule; before a system is
  validated the heaviest object becomes the primary and the others are
  recalculated from their original values; the barycentre is always the
  origin; coordinates are relative at every level, so a moon follows its
  planet and the planet follows the star; the point-in-space object
  updates the relative coordinates, knows its centre's position in wider
  space and gives converted coordinates for any frame on demand; and it
  also stores the vector of motion, the spin and the other attributes of
  the object with a mass classification. Item SY13 of the note (section
  10.3, card S10). Proposed owner, not assigned by a card: Lane 14. Do:
  mark every `Planet`, `Moon` and `Star` field in the `Field` table of
  GEN.565 as origin (birth mass, age, [Fe/H], composition drawn first,
  formation distance, orbit-geometry draws: semi-major axis,
  eccentricity, inclination, node, argument of periapsis, phase at the
  epoch) or present state (present mass and radius, class, zone,
  temperature, tidal locking, spin, atmosphere retention, period, speed,
  state vector, Hill radius, stability limits, insolation); hold the
  draw record in memory until `validate_system` finishes (the stored
  result stays the state vector, GEN.289, so no new column is needed;
  the scatter tree already keeps full elements per node);
  `reconcile_zone_and_class` re-runs from the seed instead of
  regenerating. Done: a body re-primaried keeps its origin values
  exactly and its present state equals a fresh computation about the new
  primary.
  Prerequisites: none. Related: GEN.550, GEN.576,
  GEN.578.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Boss approved, 9:19 PM EST on 2026-11-11 (unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): stays in 8.1 as a light version: mark the Star, Planet and Moon fields as origin (drawn once at birth) or present state (recomputed), and a test that a remake recomputes every present field; built with GEN.1611, GEN.1596, GEN.1606, GEN.1605, GEN.1591 and GEN.1546 (the bug sweep's birth-against-present findings). The full Field-table version waits for GEN.565 in 8.2. Owner: unassigned (was Lane 21), with Lane 05 for the star side.
  Prerequisite GEN.565, GEN.570 lifted (TODO, 2026-11-12): moved to 8.2 under Boss's 9:19 PM EST plan; this item does not wait for it.
  Light version built (PR 6169, Lane 21, 2026-11-12: generation/body_state_fields.py classifies Star, Planet and Moon fields as birth or present, with a remake test). What is left is the full Field-table version with GEN.565 in 8.2.

- [ ] **GEN.583 reparent: the state-preserving change of a body's parent, shared by re-primary at an event, an ejection, a capture and a merger**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  S10 to S18 on the primary-first rule, the point-in-space frames and
  motion and spin, tapped between 12:30 and 12:32 AM EDT on 2026-10-18
  (as the coordinator relayed with the wake times converted), every one
  the recommended option: S10 the original values are the origin values
  (birth mass, age, [Fe/H], composition, formation distance) plus the
  orbit-geometry draws, and the present state is recomputed about the
  new primary; S11 the heaviest is found by the total mass of each
  branch (a sub-system counts as the sum of its parts), ties under 1e-9
  relative keep the draw order; S12 when the heaviest changes in
  simulated time the step runs once at the event (merger, capture,
  ejection), state-preserving, so no body jumps; S13 trajectories are an
  analytic two-body orbit per frame with mu including the member's own
  mass, and the outer system's tide is a stability gate (Hill fraction,
  triple and Kozai screens); S14 a frame request names any of the named
  frames or any other point, found through the lowest common ancestor;
  S15 a point has a live parent link with a versioned cache and the
  copied anchors and the three `carry_*` calls go; S16 the point holds a
  kinematic record (position, velocity, spin axis and rate, mass with
  mu, epoch and next-due) with identity, radius and age beside it in the
  core; S17 spin is a unit axis plus an angular rate in rad/s; S18
  speed, axial tilt, galactic orbital period and phase, rotation period
  and a* become derived and their columns are dropped in the 8.4
  revision with DB.73). Boss's refinements of 12:23, 12:24 and 12:25 AM
  EDT, 2026-10-18 (project chat, as the coordinator relayed): any two
  objects that orbit each other follow one rule; before a system is
  validated the heaviest object becomes the primary and the others are
  recalculated from their original values; the barycentre is always the
  origin; coordinates are relative at every level, so a moon follows its
  planet and the planet follows the star; the point-in-space object
  updates the relative coordinates, knows its centre's position in wider
  space and gives converted coordinates for any frame on demand; and it
  also stores the vector of motion, the spin and the other attributes of
  the object with a mass classification. Item SY14 of the note (sections
  10.4 and 11.2, card S12). Proposed owner, not assigned by a card: Core
  4. Depends on the point class (GEN.578). Do:
  `point.reparent(new_parent)` keeps the absolute position and velocity
  and re-expresses the relative state about the new parent; the step of
  the primary-first rule at a simulated event (merger, capture,
  ejection; it runs once at the event and not at every update step,
  because masses are constant between events), and the operation GEN.291
  needs for a bound planet that becomes free; if the central object is
  ejected the remaining members re-rank and the heaviest remaining
  becomes central without any body moving. Done: absolute position and
  velocity, total linear momentum and the orbital angular momentum about
  the barycentre are unchanged by `reparent`.
  Prerequisites: none. Related: GEN.550, GEN.565, GEN.576.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Folded in (2026-11-07, Boss approved the TODO plan): TEST.244 Tests: re-primary and reparent invariants, frame round trips, momentum conservation, a moon's velocity as the sum of its hops, a locked body's rate follows a primary change. Its Done line: all pass at several depths.
  Boss approved, 9:19 PM EST on 2026-11-11 (unified-chain cross-check): stays in 8.1 as the state-preserving reparent used by GEN.1597 (a moved planet keeps its birth spin and state). Owner: unassigned (was Lane 23).
  Prerequisite GEN.578 lifted (TODO, 2026-11-12): moved to 8.2 under Boss's 9:19 PM EST plan; this item does not wait for it.

- [ ] **GEN.584 The core's kinematic record: velocity, spin axis and rate, mass and epoch in the point, and the derived columns dropped**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  S10 to S18 on the primary-first rule, the point-in-space frames and
  motion and spin, tapped between 12:30 and 12:32 AM EDT on 2026-10-18
  (as the coordinator relayed with the wake times converted), every one
  the recommended option: S10 the original values are the origin values
  (birth mass, age, [Fe/H], composition, formation distance) plus the
  orbit-geometry draws, and the present state is recomputed about the
  new primary; S11 the heaviest is found by the total mass of each
  branch (a sub-system counts as the sum of its parts), ties under 1e-9
  relative keep the draw order; S12 when the heaviest changes in
  simulated time the step runs once at the event (merger, capture,
  ejection), state-preserving, so no body jumps; S13 trajectories are an
  analytic two-body orbit per frame with mu including the member's own
  mass, and the outer system's tide is a stability gate (Hill fraction,
  triple and Kozai screens); S14 a frame request names any of the named
  frames or any other point, found through the lowest common ancestor;
  S15 a point has a live parent link with a versioned cache and the
  copied anchors and the three `carry_*` calls go; S16 the point holds a
  kinematic record (position, velocity, spin axis and rate, mass with
  mu, epoch and next-due) with identity, radius and age beside it in the
  core; S17 spin is a unit axis plus an angular rate in rad/s; S18
  speed, axial tilt, galactic orbital period and phase, rotation period
  and a* become derived and their columns are dropped in the 8.4
  revision with DB.73). Boss's refinements of 12:23, 12:24 and 12:25 AM
  EDT, 2026-10-18 (project chat, as the coordinator relayed): any two
  objects that orbit each other follow one rule; before a system is
  validated the heaviest object becomes the primary and the others are
  recalculated from their original values; the barycentre is always the
  origin; coordinates are relative at every level, so a moon follows its
  planet and the planet follows the star; the point-in-space object
  updates the relative coordinates, knows its centre's position in wider
  space and gives converted coordinates for any frame on demand; and it
  also stores the vector of motion, the spin and the other attributes of
  the object with a mass classification. Item SY17 of the note (section
  13.3, cards S16 to S18). Proposed owner, not assigned by a card: Core
  4 with Lane 11 for the storage. Depends on the point class (GEN.578),
  GEN.565 and DB.73. Do: GEN.565 declares the fields of the kinematic
  record, all relative to the parent link in the shared non-rotating
  (galactic) axes: position, velocity, spin unit axis and spin rate in
  rad/s (zero when not rotating; replacing `rotation_period_hours`,
  `spin_period_ms` and the dimensionless `spin` a*), mass with `mu`,
  epoch and next-due; identity, radius and age sit in the core beside
  it. The 15 velocity triples, 8 spin triples, 6 rotation periods,
  `spin_period_ms`, `spin` and the 16 galactic orbit columns collapse to
  one set of core columns, and `orbital_speed_kms` (4 tables),
  `axial_tilt_deg` (8) and the galactic orbit columns (16) are dropped
  as derived in the DB.73 revision with the wobble columns of DB.78
  (about 50 declarations): speed is the length of the velocity, tilt is
  the angle between the spin axis and the orbit normal
  (`spin.obliquity_between`), rotation period is 2 pi over the rate,
  galactic period and phase come from `galactic_orbit.py` on the top
  point, a black hole's a* from the angular momentum, and a tidally
  locked body's rate is its orbital mean motion. `spin.set_spin` and
  `spin_values` move onto the point. A neutron star's magnetic field is
  profile data, not core. A moment of inertia and oblateness are not
  modelled and the profiles leave room. Done: no consumer reads a
  dropped column and every derived value equals the old stored one to
  the precision of the computation.
  Prerequisites: GEN.578, GEN.565. Related: GEN.550, GEN.565,
  GEN.576, GEN.578.
  Relations: the derived columns (speed, axial tilt, galactic orbital
  period and phase, rotation period, a*) are computed through the
  declared kernels of GEN.586 (`obliquity`, `breakup_rate`,
  `galactic_orbit`, `rotation_period <-> angular_rate`), per Boss's
  cards R1 to R4 (12:41 to 12:43 AM EDT, 2026-10-18, as the coordinator
  relayed). The kernels are SI floats; GEN.586 is not a hard
  prerequisite, write the same formulas once if it is not yet merged and
  let GEN.587 move them.
  Standing design rule (Boss, 5:20 PM EDT 2026-10-18; see GEN.565 and
  docs/design/architecture/mass-object-class.md): the trajectory of all motion,
  planetary and lunar as well as galactic, is built into the one set of
  mass object functions, since they are all the same rules. The
  kinematic record is the state those functions advance for every kind
  of object.
  Lane 14's re-scope of GEN.565b (5:25 PM EDT 2026-10-18 on the lane's
  clock): the core's one state vector relative to the parent is
  position, velocity, epoch and parent mass, advanced by one
  `advance(seconds)` on `kepler.universal_step` for every body (parent =
  star, planet or the galaxy). This item, DB.73 and DB.74 store that
  same state vector.
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 5, "Keep the full
  S16 record": the stored point record is the full S16 kinematic record
  (position, velocity, spin axis and rate, member mass with mu, epoch
  and next-due); Lane 14's narrower state vector of 5:25 PM EDT
  2026-10-18 (position, velocity, epoch, parent mass) is overruled. The
  standing rule that all motion runs through the one set of mass object
  functions stands.
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 5 stands (Lane 14's
  detail, 6:16 PM EDT 2026-10-18 on the lane's clock, after Boss's fork
  5 "Keep the full S16 record"): the core stores for every mass object
  mass_kg and mu_m3_s2, position and velocity relative to the parent,
  spin_axis (unit) and spin_rate_rad_s, epoch_unix and next_update_due,
  with identity, radius and age beside it; spin is not in a profile
  table. Derived, and their columns dropped in the DB.73 revision:
  speed, axial tilt, rotation period, a*, ms period, galactic orbital
  speed, period and phase, and min_update_interval_years.
  Lane 14 (10:42 AM EDT 2026-10-21 as the lane reported): the S16 record
  is declared (GEN.565c, #2308), but spin still lives on the body;
  moving it onto the point is this item, after GEN.578.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **GEN.587 Replace the hand-written relation sites with the relations module, by file group; the golden renews once at 8.1**
  Part of the unified orbited-body plan (GEN.550;
  docs/design/architecture/unified-unit-quantity.md section 11, UN15). Decided:
  Boss's cards R1 to R4 on the unit relations
  (docs/design/architecture/unified-unit-quantity.md section 11), tapped 12:41 to
  12:43 AM EDT on 2026-10-18 (as the coordinator relayed with the wake
  times converted), every one the recommended option: R1 dimensions in
  the registry plus named relations with a dimension test, plain floats
  in the kernels, no operator arithmetic on Quantity in the kernels; R2
  relations declared as data (name, input kinds, output kind, formula)
  with the fast float kernel and the Quantity wrapper generated from the
  one declaration; R3 SI inside the kernels, the other unit systems (AU,
  year, solar mass) generated from the registry where a kernel wants
  them, so 4 pi squared comes from G's dimension and is no longer typed;
  R4 the relations replace the hand-written laws with the UN5 sweep,
  file group by file group, and only where the golden set is
  bit-identical. Proposed owner, not assigned by a card: Lane 15, in file
  groups with GEN.571 and in files no lane has open. Do: replace the
  roughly 50 sites that write one of the six laws by hand with the
  kernels of GEN.586, per the table in section 11.2 of the note:
  Schwarzschild radius (7 lines in 6 files), surface gravity (5 in 4),
  density and sphere volume (11 in 6), luminosity, radius and
  temperature (9 in 8), Kepler's third law and mean motion (13 in 8
  files, in three unit systems that become one law with three views),
  escape and break-up speed (3 in 3), G (45 lines in 26 files), and the
  `radius_km * 1000.0` juggle (24 lines) and the 15 divisions by Earth's
  gravity outside `constants.py`. A relation replaces a site only where
  the golden set is unchanged; a site whose last digit differs because
  the operation order changed goes with an epoch-changing change and the
  one wiped rescatter if it touches scatter output, and is listed in the
  PR. About 60 to 120 lines removed. Done: no file outside the relations
  module writes these laws, a test greps for the typed 4 pi squared and
  the bare 1000 beside a radius, the three Kepler unit systems are one
  law, and every sweep is bit-identical on the golden set or carries its
  epoch.
  Group 1 (2026-10-09): Group 1 (10 sites) merged in #2801 (lane J,
  about 10:55 PM EDT 2026-10-23 as the lane reported); further file
  groups stay open.
  Part merged (2026-10-09): Part merged as #3352 (Aux 14, as the lane
  reported 5:01 AM EDT 2026-10-25): the Kepler recovery, radius valley,
  mass-radius and JWST tuning modules read the Sun's radius from the one
  shared constant (bit-identical, no epoch, no golden change). Keep
  open: the remaining sites (solar mass 1.989e30 copies,
  physics/units.py helpers, light-year conversions) change the last
  digit and need an epoch; that pass takes a place in the
  generation-merge lock, ideally in one PR and one epoch together with
  GEN.836 (moon and rogue rings) so the two share a golden run.
  Prerequisites: none. Related: GEN.550, GEN.565, GEN.568, GEN.569.
  Design: [docs/design/architecture/unified-unit-quantity.md](design/architecture/unified-unit-quantity.md)
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.
  Physics review, 2026-12-01: the orbital period is in Gaussian years against Julian constants, so a locked spin sits 1.889e-5 off the mean motion (a tiny spurious spin tide). Fix: the kepler constant AU3_PER_YR2_PER_SOLAR_MASS in Julian years (39.4769).
  Boss, 12-20 (sweep card): the golden galaxy is renewed once at 8.1 (Boss, 11-14), so a sweep here need not be bit-identical on the golden set; each change moves it only as its own note says (sweep card 11). The older "bit-identical on the golden set" wording above is superseded.

- [ ] **GEN.588 Optional: operator arithmetic on Quantity for the edges (mass divided by volume gives a density), unscheduled**
  Part of the unified orbited-body plan (GEN.550;
  docs/design/architecture/unified-unit-quantity.md section 11, UN16). OPTIONAL and
  unscheduled: Boss chose option 1 on card R1 (12:41 AM EDT on
  2026-10-18, as the coordinator relayed), which keeps operator
  arithmetic out of the kernels; this item exists only so the second
  option stays on the list, and nothing waits on it. If it is ever
  built: `mass / volume` gives a Quantity whose kind is found by
  dimension (density if it matches a listed kind, else an anonymous
  derived unit) and adding mismatched dimensions raises, for describe,
  the API, one-off values and tests only (about 150 lines). The kernels
  stay plain floats because a Quantity round trip costs 22 to 37
  microseconds against 0.17 to 0.5 for a float operation (note section
  4.4). Proposed owner: Lane 15. Done: the operators exist on Quantity,
  the kernels do not use them (a test greps the physics kernels), and a
  mismatch raises.
  Prerequisites: none. Related: GEN.550, GEN.568, GEN.569.
  Design: [docs/design/architecture/unified-unit-quantity.md](design/architecture/unified-unit-quantity.md)

- [ ] **GEN.594 Each AD dataset (AD1 to AD8) ships its best possible fallback, used only when a run is told explicitly to disregard missing files**
  Filed at the coordinator's request after GEN.590 merged (#2282,
  release 8.0.1838; Blocker 1 reported 3:34 PM EDT 2026-10-18 as the
  lane reported). The shared download catalogue (GEN.548) treats every
  dataset as required, and bulk generation refuses to start while any
  catalogue file is missing. DECIDED (Boss, 2026-10-21, 5:54 PM EDT, as
  the coordinator relayed, revising his 'Require the data' answer of
  9:38 AM EDT 2026-10-18): "have the best possible fallback if the files
  are not there, but the generate process must be explicitly said to
  disregard missing files". So no card is needed for any AD dataset: a
  run with a missing file refuses by default and names the file, its URL
  and the setup command; a run told explicitly to disregard missing
  files (the option of GEN.599) uses the dataset's best possible
  fallback and prints it in the run header; there is never a silent
  fallback. The datasets: AD1 (giant visible absorption, GEN.422), AD2
  (dust and haze spectra, GEN.423), AD3 (infrared opacity, GEN.413,
  GEN.414), AD4 (Rayleigh, GEN.422), AD5 (particle spectra, GEN.436,
  GEN.444), AD6 (hot-giant line lists, GEN.485, GEN.499), AD7 (acid
  vapour pressure, GEN.471, GEN.491) and AD8 (photochemistry rates,
  GEN.496, GEN.501). Do: each AD item names the best possible fallback
  of its dataset (the labelled stand-in of the gap registry, section
  6.6, chosen as the closest honest value and labelled recalled,
  derived, bracket, theory or placeholder) and registers it with the
  catalogue entry so GEN.599's header can print it. Done: every AD item
  says what its fallback is, with a test that pins the refusal and the
  explicit-option path offline with the GEN.548 fixtures, and the gap
  plan section 6 registry says which values are still stand-ins. Owner:
  each AD item's builder; GEN.599 builds the option. Not a request for
  Boss's data: Boss has provided all the AD1 data he can (3:07 PM EDT
  2026-10-18).
  Lane L finding (2026-10-09): Lane L, 11:32 PM EDT 2026-10-23 (as the
  lane reported): the AD datasets are not catalogued yet, so each AD
  builder registers its fallback when its dataset is catalogued (gap
  plan section 5, AD1 to AD8). The unit-registry sweep lane holds this
  item.
  Research (2026-10-09, Update): Update 3:43 AM EDT 2026-10-24 (as the
  unit registry lane reported): GEN.599 already built the
  refuse-or-disregard mechanism (the catalogue's fallback and
  Located.use_stand_in), but the catalogue holds only SC1 to SC3 and
  AD9, so AD1 to AD8 have nothing to attach a fallback to yet. Decided
  by TODO from this item's own text (each AD builder registers its
  fallback when its dataset is catalogued): the lane does NOT build the
  datasets. The builders are the consuming items: AD1 and AD4 GEN.422,
  AD2 GEN.423, AD3 GEN.413 and GEN.414, AD5 GEN.436 and GEN.444, AD6
  GEN.485 and GEN.499, AD7 GEN.471 and GEN.491, AD8 GEN.496 and GEN.501.
  GEN.594 stays open and the lane takes one dataset's fallback at a time
  as each lands in the catalogue, checking that nobody has started it.
  Data we hold (2026-10-29 8:55 PM EDT): AD1 methane and ammonia tables
  are held in /mnt/project-files/data/ad1-methane ([R2265]
  k-tables at 100, 198, 296 K, PDS gbat_0001, NMSU
  planetary datasets) and read by nothing; the licence entry is Boss's.
  Catalog sections 1 and 3.
  Prerequisites: none. Related: GEN.548, GEN.590, GEN.422, GEN.600, DOC.72.

- [ ] **GEN.619 A variable sector edge for small galaxies: 4, 2 or 1 pc chosen by the thin disc scale length, with the one-star outline rule as a density threshold**
  Boss (2026-10-21, 8:08 PM EDT, on the card "Yes, file it as a later
  item", relayed by the galaxy size research thread; report
  /mnt/project-files/reports/density-limits-2026-10-21.md, section 7).
  Today every sector edge is 4 pc (a decision of 2026-10-08), so a
  galaxy under about 28 pc scale length has fewer than 7 cells across
  its scale length and the centre-point density is wrong there (plus 50
  to 184 percent systems at 7.1 pc, report section 2.1). Do: a galaxy
  gets an edge of 4, 2 or 1 pc chosen by its scale length, whole
  parsecs, so that about 7 cells span the scale length; the one-star
  outline rule becomes a density threshold so the planned region keeps
  its size when the edge shrinks; the chosen edge is stored in
  galaxy_shape (edge_pc is already a column). The 4 pc constant is named
  in about 15 non-test files (the map, the tiles, the API and the sector
  page), and the object-ID reach in parsecs scales with the edge, so
  each use reads the galaxy's edge. This reopens the 2026-10-08 decision
  to keep 4 pc, for small galaxies only. This replaces the
  cell-averaging item (GEN.616, dropped) as the fix for tiny galaxies,
  and is not built before the shape dials ship: until then the lever
  table's scale length floor is 28 pc (Boss, 8:08 PM EDT). Done: the
  lever table's scale length floor drops from 28 pc to the Segue half
  7.1 pc (or the value this item's report sets), and a galaxy under 28
  pc scale length is planned with the 2 or 1 pc edge and the overcount
  of report section 2.1 falls to within the sampling error; galaxies of
  28 pc and above are byte-identical to today's; the map, tiles, API and
  sector page read the stored edge (a test lists the constant's
  remaining uses and fails on a new one); the Object ID reach in parsecs
  is checked at each edge; a new generator epoch for the small galaxies
  only. Owner: none yet; the version is an estimate (9.4, next to the
  dwarf families, which are the galaxies it serves).
  Prerequisites: none. Related: GEN.385, GEN.616,
  GEN.617, GEN.613, GEN.280.

- [ ] **GEN.620 The region removal command: its own admin command that deletes the halo or the satellite galaxies from a made galaxy and makes their cells invalid addresses (region argument halo or satellites, needs the switch already off)**
  Boss, 2026-10-21, 9:26 PM EDT: "admin should have the ability to
  switch off halo's to a made galaxy but it would be destructive and
  actually remove them from the database and make all halo cells invalid
  addresses." Decided (Boss, 2026-10-21, 9:26 to 9:29 PM EDT, cards 9 to
  11, section "Sub-option to card 7" of
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  (9) A separate admin removal command that needs the switch already
  off; only the halo and satellite commands (GEN.539, GEN.540) write the
  plan configuration and only removal deletes; the admin page chains
  "switch off and remove" as one action. (10) It deletes all hand-made
  content in the region: the Review step lists the counts of generated
  rows, facilities and hand edits that will go and a typed database name
  confirms; saved references (bookmarks, saved courses) show as removed:
  outside the generated galaxy. (11) Satellites get the same: one
  command takes a region argument, halo or satellites, with the same
  Review, counts and typed confirmation; satellite removal also deletes
  the satellite component rows, and switching on later places them again
  from the seed. Done: the command deletes, in the region, the sectors
  with their star systems, bodies and facilities, standalone phenomena,
  nearest-system lists (refreshed around the edge), sector stats, bright
  stars, phenomenon scatter rows with their member trees, nebula field
  cells and the halo components (for satellites also the satellite
  component rows), in batches like the existing clear functions in
  `db/edits.py` and `db/store.py`; it leaves `plan_configuration`
  unchanged (the end state is the switch off with an empty region); it
  bumps the deletion epoch (`note_sector_deleted`, read by
  `sector_deletions`, part of the map cache keys) and clears the
  region's tile cache without rerunning `planetgen warm`; it clears the
  per-kind-per-region completion marks of the region (GEN.538) so
  switching on again regenerates it from the seed, with the same stars
  and object IDs and no hand-made content restored; it keeps the admin
  suite's safety (Review step with counts, typed database name, an offer
  of a backup first, an audit row, a queued job that waits while a
  generate or scatter job runs); a request for a removed address answers
  "outside the generated galaxy: the halo was removed" (the card 2
  refusal); a test that after removal no row remains in the region, the
  cells are refused, the interior is unchanged and switching on again
  regenerates the region.
  Prerequisites: GEN.538, GEN.539, GEN.540. Related: GEN.537, GEN.538,
  GEN.539, GEN.540, UX.137, MAP.248, TEST.226.

- [ ] **GEN.634 The plan outline takes a whole shell in by its highest band, so the candidate sector count is 3.5 billion where about 1.0 billion expect a system (interval outline)**
  Left over from GEN.627 (merged in #2638 with GEN.369, GEN.624 and
  GEN.403; relayed 6:31 AM EDT 2026-10-23 as the lane reported); filed
  by the TODO thread. Kind: cost and tidiness, not a wrong result. With
  GEN.369, GEN.403 and the outline by density reach in, the 2139DD58
  galaxy's candidates fell from 16.4 billion to 3.5 billion, and the
  plan prints about 1,008,663,079 of them expect at least one system
  (GEN.627's Done asked for the order of 1.0 billion, so it is partly
  met). The excess left is the outline's (shell, highest band)
  representation: a few young clusters at 1 kpc height lift the run of
  bands for the whole shell. Random starts already land in a sector that
  expects a system (a redraw), so nothing is wrong for a user. Do:
  replace the (shell, highest band) mark with an interval outline (a run
  of bands per shell), if Boss wants the plan's candidate count to equal
  the expecting count. Done: the candidate count is within a factor of
  two of the count that expects a system on 2139DD58 and on three other
  seeds, and the outline has a test per shape. Owner: none (pool). Not
  needed for 8.1: Boss may pull it forward.
  Prerequisites: none. Related: GEN.627, GEN.624, GEN.403, GEN.369.

- [ ] **GEN.669 Residuals of the generator laws after GEN.450 and GEN.270: the star-formation profile shares and the Algol rate against their observed windows**
  Finding of Lane 14 (10:20 PM EDT 2026-10-23 as the lane reported), left
  open on purpose. (1) GEN.450 (merged as #2776, epoch 64): the radial
  fall is -0.27 dex/kpc against -0.28 observed (a test target), but 91%
  of star formation sits inside the solar circle against 84% observed,
  and 0.4% lies beyond 13.5 kpc against 1%; the stand-ins are Schmidt
  index 2.1 and saturation 9 Msun/pc2. Retune the index and the
  saturation, or the gas-thinning law, until the shares fall inside the
  observed range, with the choice named. (2) GEN.270 (close-binary
  types, in its gate): tight_tail_weight is 6.0 and the Algol share
  comes out at 0.09% of a constant-star-formation disc against the 0.1%
  to 0.2% window (a lower limit; a higher weight would put over 1% of
  systems under one day). Decide the weight or add the missing physics,
  and record the residual in the generation-output line.
  Prerequisites: GEN.270.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy laws).

- [ ] **GEN.684 Albedo and greenhouse come from the composition; delete the two class ranges**
  Slice A merged in Train 27 (PR #6215, 11:13 AM EST 2026-11-14); the rest stays open.
  Step C9 of the condition-based classes build (design draft
  design-drafts/condition-based-classes-2026-10-23.md section 7, from
  Boss's 6:09 PM EDT 2026-10-23 decision that the class is assigned
  after generation from the finished body). Filed by the TODO thread at
  12:12 AM EDT 2026-10-24 because the steps had no item numbers. Part of
  GEN.647 and GEN.646. Do: the albedo and greenhouse multiplier come
  from the ground and air composition (GEN.412, GEN.462, GEN.414);
  delete the two class ranges. Done: no class range for albedo or
  greenhouse is left. Owner: Composition K and L.
  Research (2026-10-09): Released to the pool (Lane K / Aux 7, 5:34 PM
  EDT 2026-10-28 as the lane reported): not small enough for its lock
  turn. Today the Bond albedo is drawn from the class range before the
  surface exists (planets.py) while the surface mix needs the
  temperature that albedo makes, so it needs the class cut-over order
  (GEN.646) or a fixed-point loop; the greenhouse half needs the
  finished air from GEN.414/GEN.422. Merged helpers the next owner
  reads: body_colour.ground_albedo (in the GEN.462 PR) and
  ground_albedo.weather with draw_weathering. Owner: a fresh lane after
  GEN.646 merges.
  Data we hold (2026-10-29 8:55 PM EDT): ExoMol correlated-k tables
  (H2O, CO2, CH4) and HITRAN collision-induced absorption are downloaded
  at setup and read by nothing (ir_ktables.npz, ir_cia.npz); gases.json,
  nasa_glenn_species.json and saturation_pressure.json are in the repo.
  Catalog sections 1 and 2.
  Wiring sweep (Boss, 12:03 PM EDT: nothing built and left unused;
  report reports/wiring-sweep-2026-10-31.md) (2026-10-31 12:25 PM EDT):
  The ground albedo module is unread until this item wires it, and its
  owners Composition K and L are retired. Owner now: Aux 3 (proposed by
  the TODO thread; the lane says if it cannot take it).
  Prerequisites: GEN.462.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 02) (air).

- [ ] **GEN.688 Generation requests name conditions, not class letters: slots and the admin class change take conditions, +habitable_world steers on the PHI-6, the directive counts is_habitable**
  REDRAW REMOVAL (audit /mnt/project-files/reports/redraw-sites-audit-2026-11-08.md): also delete the class part of planet.request_missed (generation/system.py lines 1944-1980, REQUEST_MAX_PLANET_ATTEMPTS, CLASS_REQUEST_*), the class part of system.planets_regenerated (system.py lines 391-445, _forced_class_present) and of planets_regenerated_after_age (line 482), and the late_core and log-uniform mass steering that served them. Keep the habitable-world and belt parts only as a capped request retry (8 attempts, 60-draw budget) judged by habitable_request.meets, never by class. Keep every physical-fit redraw (moon.too_large, moon.disk_full, giant.heavy_mass, comet.*, snow_line.scatter, hill and belt spacing pushes). A violation is reported as unmet, not redrawn away.
  REWORKED again (Boss, 11:07 PM EST on 2026-11-07, class-last audit F3 and F4): fix it now, in train 18, owner Lane 14. Slots and the admin and web forms accept conditions (mass range, temperature range, pressure, hydrosphere, kind) as habitable_request.meets does; a letter is only sugar that expands to a conditions range read from planet_class_fit.json, and the finished body is judged, never looped on the letter. Delete the log-uniform mass step (tuning.CLASS_REQUEST_MASS_EARTH and the CLASS_REQUEST_FREE_ATTEMPTS path) and the slot distance snap by the life list (generation/system.py lines 1897-1918 and 1940-1941) once nothing needs them; keep late_core only if the free generator reaches it (then it is physics). Files: system.py lines 1223-1232, 1497-1504, 487, 578-582, 1890-1892, 1920-1960; tuning.py lines 224-236; planets.py line 422; planet.py lines 302-370; config.py lines 40-60 and 217-224; web/system_page.py lines 72-77; class_sample.py line 63; run_system.py lines 67-78. GEN.1333 (PR 5640) lands first. No epoch for default generation. Target: train 18.
  REWORKED: GEN.1397 finishes the part still open here: no request, bar or count names a class letter (the barred-world loop, the habitable count column and the directive counts read the life classes, not a letter list). Close with GEN.1397.
  Step C13 of the condition-based classes build (design draft
  design-drafts/condition-based-classes-2026-10-23.md section 7, from
  Boss's 6:09 PM EDT 2026-10-23 decision that the class is assigned
  after generation from the finished body). Filed by the TODO thread at
  12:12 AM EDT 2026-10-24 because the steps had no item numbers. Part of
  GEN.647 and GEN.646. Do: the request slots and the admin class change
  name conditions; +habitable_world steers on the PHI-6 (GEN.648
  ladder); the directive counts is_habitable. Done: no request names a
  class letter. The admin part waits on the 8.6 edit chain. Owner:
  Condition-based classes lane.
  Boss 5:49 PM EDT 10-30 (2026-10-30 5:50 PM EDT): Superseded in part:
  +habitable_world and +intelligent_life only tweak probabilities (see
  GEN.1130); the PHI-6 steering is not built.
  Prerequisites: GEN.684.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 03) (classes).
  TODO, 2026-12-09: slice 1 done in Train 73 (PR 7721, migration 0287).

- [ ] **GEN.774 Settlement draw streams: the named draw.py streams for nation count, dominance, city sizes, city names, city positions and the city to nation assignment, and their stand-in registry rows**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2."
  Register the draw streams (names, order, the unit of work each is
  keyed to, the planet uid as the key) in draw.py so no settlement code
  touches a random source directly, and add the GEN.725 registry rows
  for every stand-in constant the design names (nation count law,
  dominance spread, rank-size exponent, largest-city cap, assignment
  weighting) with their tier and tweak labels. Done: a test lists the
  streams and the registry rows and fails on a settlement draw outside
  draw.py; no output changes yet (no epoch). Version 8.2, phase 3.
  Owner: Draws lane (Aux 13) or Aux 8 for the registry rows. Rules for
  every item of this tree: draws go through draw.py (one named stream
  per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 8) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.16. Related: GEN.725, GEN.772.

- [ ] **GEN.798 Design: resource locations (what counts as a valuable resource, how a belt, field, giant or icy body is scored, the sources and the stand-in tiers)**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" Write
  docs/design/composition/resource-locations.md. It decides: (1) the
  resource kinds: iron and nickel, precious metals (gold, platinum
  group), other minerals and rare earths, silicates and building rock,
  water ice and other volatiles, carbon and organics, and fuel (hydrogen
  and helium from a giant); (2) what the stored data gives today
  (asteroid_belt_composition holds named components with a concentration
  word of high, moderate, small or trace; belt density dense, sparse or
  typical; GEN.477 and GEN.473 replace the four names with a composition
  drawn from the star, the distance and the belt mass) and the
  quantities the design needs on top: grade (mass fraction of each
  resource), a mass estimate in kg, and a recovery difficulty (depth,
  gravity well, distance from the star and from a port); (3) the
  resource score, 0 to 9 like the life scores, per kind and overall, and
  how a gas giant (hydrogen and helium fuel, its icy moons and rings),
  an icy moon, a comet swarm, a metallic asteroid (type M), a
  carbonaceous one (type C) and a silicate one (type S) score; (4) what
  is fixed until 9.2 and what the nightly update may change later
  (mining depletes). Sources: asteroid taxon composition literature and
  meteorite compositions, with GEN.725 tier labels for every invented
  number. Done: the design is in the docs with sources and stand-in
  list, and every later item of the tree cites it. Version 8.2, phase 3.
  Owner: a research thread with Aux 6 (bulk composition). Rules: draws
  through draw.py; stand-ins get GEN.725 registry rows with tier and
  tweak level; every number has a unit or scale (GEN.772) and a
  column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
    Widened (Boss, 5:20 PM EST on 2026-11-07, as the coordinator relayed, real-material
  gaps ruling 1: yes): the scope also covers rocky planet and moon crusts,
  with the ore-forming processes of GEN.1379 (the 8.1 design that
  names the deposit fields 8.1 stores) and the host minerals of GEN.1355
  to GEN.1357. Still 8.2 for the build.
  Prerequisites: GEN.477. Related: GEN.477, GEN.473, GEN.725, MAP.305, GEN.1380.

- [ ] **GEN.799 Resource scan: compute the grade, mass and score of every resource for belts, fields, giants and icy bodies from their stored composition, as its own command and galaxy stage**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" Implement the design: from
  the stored belt and field composition (GEN.477), the bulk composition
  of icy moons and comets (GEN.466, DB.70) and the giants' hydrogen and
  helium envelopes, compute the grade, mass_kg, difficulty and scores
  into body_resources. Its own registered command `resource-scan` and a
  stage after `population`, with rescan rules (a changed composition
  recomputes only that body). Derived from stored values, so it carries
  no draws unless the design adds a seeded noise term; where it does,
  `--affects fill` and the next epoch. Done: a sample galaxy has
  resource rows for belts, fields and giants, an M-type belt scores high
  on iron and metals, a C-type on carbon and water, and the same seed
  gives the same rows. Version 8.3, phase 4. Owner: Aux 3 style. Rules:
  draws through draw.py; stand-ins get GEN.725 registry rows with tier
  and tweak level; every number has a unit or scale (GEN.772) and a
  column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Prerequisites: DB.106, GEN.798. Related: GEN.477, PERF.125, PERF.120.

- [ ] **GEN.805 The surface dose and the habitability radiation component read the stored flare irradiation index and magnetopause (G2, step 2)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). physics/radiation.py uses only magnetic_moment_a_m2. Make the
  dose and the PHI-6 radiation component read the flare irradiation
  index and the magnetopause size. Done: a flare-active star's planet
  shows a higher dose than a quiet star's at the same distance. Version
  8.1, phase 1. Owner: Aux 2. Rules: no backward-compat shims; every
  number has a unit or scale (GEN.772); a changed generated value
  carries `tests.golden_update --reason ... --affects <stage>` and the
  next epoch; tests are `scripts/test.py changed --resume`.
  Owner (full build) (2026-10-29 8:30 PM EDT): Aux 4. This replaces any
  earlier owner line (pool, unowned, retired lane or 'after 8.1'). If it
  is already started elsewhere, the lane tells TODO before taking it.
  Lock-free parts first; the part that changes generated output rides a
  train.
  Data we hold (2026-10-29 8:55 PM EDT): 255 NOAA SWPC proton events
  above 10 MeV (1976 to 2017) and 47 Tylka and Dietrich events with SEP
  band parameters are held in the project files (no setup entry yet,
  Sources 1 is building it); the MPI-Mainz ozone cross sections are
  downloaded and used; proton_range.json and ozone_chappuis.json are in
  the repo. Catalog sections 1 to 4.
  Prerequisites: GEN.804. Related: GEN.800, GEN.445.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 02) (air and radiation).

- [ ] **GEN.864 Sentient life per life class: sentient species and civilizations draw from the life class scores of a world**
  Boss (2026-10-28, 7:41 PM EDT): the sentient life portion is left for
  9.5: sentient species and their civilizations are generated from the
  life class a world supports, with the share of worlds that have
  sentient life kept as it is (Boss, 7:38 PM EDT: no more intelligent
  worlds than now, but a mix of kinds). Carbon and water based only
  until Boss approves another chemistry.
  Research (2026-10-09): Boss, 9:13 PM EDT 2026-10-28: sentient should
  be the most rare kind of life, with most life stopping at animal life.
  Census and generation targets order the stages by prevalence: sentient
  is the rarest stage, animals the common ceiling.
  Data we hold (2026-10-29 8:55 PM EDT): life_classes.json,
  life_class_text.json, life_ledger.json, life_supply.json and
  age_needs.json are in the repo; the population analyses behind the
  life classes are in reports/life-chemistry-review-2026-10-28-files;
  the registry holds the life-class stand-in rows (LF*). Catalog
  sections 3 and 4.
  Prerequisites: GEN.863.

- [ ] **GEN.865 Headline of 9.5: sentient life draws from the life classes, so every sentient world is rated for the kind of life that built it**
  Boss (2026-10-28, 7:41 PM EDT): the life class system and sentient
  life. Done when every need has merged and Boss has said the version is
  ready; the version number is stamped by the release process and never
  by hand, and no `.major.md` note is written without Boss's word.
  Headline: 9.5 (life classes and sentient life).
  Prerequisites: GEN.864.

- [ ] **GEN.1006 Stars and bodies in one system never overlap by design: every member knows the others when any is rebuilt, then fit and adjust afterwards**
  Boss (2026-10-30, 10:51 AM EDT): merge the quick fix for the missing
  third star (GEN.1004, PR #4026, train 4) but build the deeper, more
  robust fix as its own item. For a multi-star system, all the star
  objects need to be aware of the rebuilding of the others, so that in
  theory any number of stars or objects in one system never overlap by
  design, and any fitting and adjusting happens afterwards. Do: the
  design thread researches the most scientifically robust way (build
  each member's final radius, mass and evolved state before its orbit is
  placed, so the orbit tree and the physical sizes come from one source
  of truth; or place by Hill and Roche stability limits computed from
  the built bodies; or a constraint pass over the whole tree) and writes
  the design note with its sources and its stand-in tiers (GEN.725);
  then the lane builds it in small parts. The quick fix of GEN.1004
  (multistar.built_tree_clears and the redraw loop) is replaced by it,
  no shim. Done: for every generated system of any star count, no star,
  planet, moon or belt overlaps another by construction, shown by a test
  over many seeds with forced triples, quadruples and deeper trees, and
  the redraw count of TEST.476 falls to a small stated rate. Owner: the
  GEN.1004 investigation thread for the design, then Star 2 or the first
  free lane for the build. The build changes output, so it rides a
  train.
  Investigation thread design (relayed 10:54 AM EDT as the coordinator
  reported) (2026-10-30 10:54 AM EDT): Report
  /mnt/project-files/reports/multistar-overlap-free-design-2026-10-30.md
  names three causes (the tree evolves companions at [Fe/H] 0: GEN.1007;
  a giant's radius drawn twice: GEN.1008; pairs drawn at the Roche edge)
  and the design: build every Star first from its own seed, mass, age
  and the system [Fe/H], place orbits last from the built radii, model
  interactions as replacement objects, count any dropped member. Order:
  GEN.1007, GEN.1008, then this item (invert the build order, steps 1 to
  3), with TEST.476 as the gate of each; each part changes output and
  needs an epoch (--affects fill) and golden on a train. Boss has also
  started a broader research thread (Research overlap-free multi-star
  system design) whose fuller design doc updates this item when it
  lands.
  Design thread (relayed 10:56 AM EDT as the lane reported) (2026-10-30
  10:58 AM EDT): Design is
  /mnt/project-files/design-drafts/overlap-free-systems-gen1006-2026-10-30.md:
  evolve each star once into a frozen record that the tree, build and
  planets all read, draw orbits by truncated sampling (no redraw loops),
  a general history rule, a clearance ledger for planets, moons and
  belts, and an independent verifier. It is built as GEN.1009 (P3) to
  GEN.1016 (P10), after TEST.476 (counters and baseline, lock-free,
  first) and TEST.477 (the verifier, lock-free). P9 (GEN.1015) deletes
  the GEN.1004 quick fix, no shim. TEST.476 gets two gate kinds:
  ceilings for the loops that remain, and an exact-zero invariant for
  overlap redraws. Stand-in rows of section 7 are registered by the
  parts that add them (GEN.725 tier and tweak level; literature
  recalled, not opened, so below Verified). Done: the overlap redraw
  count is zero and every remaining redraw kind has a registered
  ceiling. Owner: Star 2 or the first free lane.
  Revised design (relayed 11:14 AM EDT as the lane reported) (2026-10-30
  11:15 AM EDT): Revised design:
  /mnt/project-files/design-drafts/overlap-free-systems-gen1006-2026-10-30.md.
  New: P0 GEN.1017 (pass the primary's [Fe/H] into the tree, cuts
  first-draw redraws about 60 to 70 percent, first output-changing
  part); research part GEN.1018 (3+1 quadruple criterion, source
  verification); Holman and Wiegert coefficients in the repo verified
  against the paper (fit range mu 0.1 to 0.9, e to 0.8); the moon code
  lacks the Domingos eccentricity terms and the retrograde limit
  (carried in GEN.1014); the repo white-dwarf engulfment constants sit
  below [R3225] (GEN.725 row in GEN.1012). GEN.1007
  and GEN.1008 stay dropped, P0 replaces the first.
  Design note (2026-10-30 2:45 PM EDT): The overlap-free design is
  merged as docs/design/systems/overlap-free-systems.md (#4085, as the
  research thread reported 2:45 PM EDT): [R1138] coefficients and
  the [R4534] adiabatic mass loss are read and Verified, the mutual
  Hill separation of 10 is consistent with [R3323], Roche (Eggleton
  1983) and [R2868] Equation 90 match the repo (the
  MA01 q_out <= 5 range is GEN.1028). Registry rows GM5 (T1), GM9 to
  GM12 added. Only Jeans/Hadjidemetriou remain second-hand.
  Build plan (2026-10-30 2:48 PM EDT): Boss, 2:47 PM EDT 2026-10-30:
  build all of it. Owners: P0 GEN.1017 Lane 04; P1 TEST.476 Bug 2; P2
  TEST.477 done (#4071); P3 GEN.1009, P4 GEN.1010, P5 GEN.1011 Star 2;
  P6 GEN.1012 Lane 23; P7 GEN.1013 Aux 3; P8 GEN.1014 Lane 21 (with
  GEN.1023); P9 GEN.1015 Lane 04; P10 GEN.1016 Lane 13 (with GEN.1028); 3+1
  research GEN.1029 Sources 1. Trains: 8 = P0 + P3, 9 = P4 to P7, 10 =
  P8 + P9, 11 = P10; each lock part rides its train, the lock-free
  pieces merge freely first.
  Prerequisites: GEN.1017, GEN.1014, GEN.1015, GEN.1016.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (multi-star overlap).

- [ ] **GEN.1086 System map and pages for irregular moons (eccentric, inclined, retrograde orbits on the moon-orbit view, a body page per irregular) and the clearance ledger taking the irregular zone as occupied space**
  Captured asteroid moons (Boss, 4:27 PM EDT 2026-10-30: "Jupiter has so
  many moons because a lot of them are former asteroids from the belt,
  if gravitational bodies are near a belt, they should pick up
  asteroidal moons"; design
  docs/design/systems/captured-asteroid-moons.md, which keeps the capture to windows (gas era, instability, binary exchange) because continuous capture gives almost none by the numbers; decided by Boss, 4:34 PM EDT 2026-10-30: keep the windows rule, and use the belt storage rule with a 1e16 kg floor for irregular moons). Shares the individual-cut rule and the
  designation function with the belt evolution items (goal #4130).
  Stand-ins accepted when registered in GEN.725 with tier and tweak
  level; [R] numbers are read from the source by the lane that builds
  it. Lock work, train 7, part of the 8.2 object pages.
  web/maps/moonorbits.py, GEN.1014 clearance entry. Done: tests and map
  checks. Where we think it belongs (best guess, can move): Lane 12,
  train 7.
  Prerequisites: GEN.1084. Related: GEN.1014.
  Design: [docs/design/systems/captured-asteroid-moons.md](design/systems/captured-asteroid-moons.md)
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 07) (moons).

- [ ] **GEN.1105 Field members (individual bodies by the belt cut rule) with `<field ID>.<rank hex>` designations, status flags, and the sector and field pages**
  Interstellar asteroid fields from rogue-planet collisions and the
  other sources (Boss, 4:40 PM EDT 2026-10-30; design
  docs/design/systems/interstellar-asteroid-fields.md, goal #4130). Rate
  choice and two small questions (retire past 1 ly versus keep a record
  row; the remnant planet) are with Boss; the lane builds the modules
  with the rate as a labelled dial and registers every stand-in in
  GEN.725. Lock work, train 8 after the belt ledger items are merged
  (belt member storage and designation). API version bump. Done: tests,
  pages. Where we think it belongs (best guess, can move): Lane 12 with
  Aux 4, train 8.
  Owner changed (belt chain) (2026-10-31 4:52 PM EDT): Boss, 4:49 PM EDT
  2026-10-31: put the interstellar asteroid fields (GEN.1103 to
  GEN.1107) in the same chain and with the same owner as the belt chain
  (GEN.1068 to GEN.1073, GEN.1085, GEN.1092), because it is much of the
  same code. Owner is now Lane 22 for the whole chain; Lane 22 may hand the
  page and render parts (GEN.1070, GEN.1105, GEN.1106) to Lane 12 and
  says so. Train: after GEN.1068 b (train 8) and the member storage
  GEN.1070, so train 9 at the earliest; this replaces the train 8 and
  lane guesses above.
  Progress (train 15 merged 12:19 PM EST on 2026-11-07, PR 5542): parts 1 and 2 are on main. Left: the member ledger that wires planetgen.galaxy.object_uid.is_on_demand (the wiring register names this item) and the field render (GEN.361).
  Prerequisites: GEN.1103, GEN.1070.
  Design: [docs/design/systems/interstellar-asteroid-fields.md](design/systems/interstellar-asteroid-fields.md)
  Also covers (duplicate) (2026-11-07, Boss approved the TODO plan): GEN.1161 Asteroid field mass rule and a member ledger like the belts' (individual bodies above 1e19 kg stored, the rest drawn on demand).

- [ ] **GEN.1110 Average wind speeds by day and by night in each of the seven latitude bands: the day-to-night thermal wind from the pressure difference, zonal jets and trade winds from the equator-to-pole temperature difference and the Rossby number, faded out below about 1 kPa**
  Boss asked, 4:53 PM EDT 2026-10-30, whether wind speed by day and
  night across the bands can be estimated; the spins thread says yes as
  order-of-magnitude averages. Do: a pure function of band temperatures
  by day and night, air pressure and mass, spin and radius returning the
  mean wind in m/s for each band by day and by night (thermal wind of
  the day-night temperature difference, a geostrophic zonal jet scaled
  by the Rossby number, the locked-planet day-to-night flow), with the
  stand-ins registered in GEN.725 and the units shown. Needs the
  seven-band climate item (GEN.1108) because the temperature categories
  are four bands today, not seven. Planned, for Boss to confirm since he
  asked it as a question. Lock work when stored (columns, migration,
  API); the module is lock-free. Where we think it belongs (best guess,
  can move): Aux 7 (spin and tides) for the module, Aux 2 for the
  storage, after the seven-band item.
  Module merged (Aux 7, 5:21 PM EDT) (2026-10-30 5:22 PM EDT): The
  module physics/band_winds.py is merged (PR #4173; Earth mid-latitudes
  5 to 7 m/s, Mars a few, Venus under half a metre a second; stand-ins
  BW1 to BW6). This item stays open for the storage half: store the band
  winds (columns in db/column_units.py, migration, API) after the
  seven-band climate item GEN.1108. Owner of storage: Aux 2.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1): the band winds are stored and shown in 8.1.
  Prerequisites: GEN.1108. Related: GEN.1108.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 02) (climate).

- [ ] **GEN.1128 Region run command: a sphere of a given radius from a start point becomes whole sectors, cut into units of a block of sectors by the galaxy's own (shell, band) arcs, nearest bands first, with `--grow-shells K`, all writing the chart ledger**
  Region object store (Boss, 5:15 to 5:42 PM EDT 2026-10-30; study
  GEN.1118, design draft region-object-store-gen1118-2026-10-30.md, goal
  #4130). Defaults taken until Boss changes them: whole sectors are the
  unit of randomness and a region is rounded up to whole sectors (no
  partial sectors); work units are the galaxy's own (shell, band) arcs;
  a moved rogue keeps the ID of its birth position, with history; the
  top-up fills the shortfall only up to the Rogues level. Study sections
  4 and 9: one seed gives the same objects whatever the order regions
  are charted in, because every draw is keyed by the fixed tile and
  candidate index and never by the start point. Barrier: stages 0 to 2
  for all units, then the top-up units (stage 3), each unit reading the
  final stored state. A run stopped before the barrier resumes at stage
  3 only after stages 0 to 2 are complete for the whole set. Done: the
  command in the CLI, tests of the unit cut, resume and the barrier,
  cost reported (PERF items own seconds per sector). Lock-free (no
  schema change after GEN ledger item); the stage 3 call rides GEN.1120.
  Where we think it belongs (best guess, can move): Lane 15 and Lane 11,
  after GEN.1127.
  Prerequisites: none. Related: GEN.1118.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy runs).

- [ ] **GEN.1129 Fingerprint split: a sector's digest (GEN.58) becomes "made here" and "arrived here" so rogues landing from other sectors do not change the sector's own digest**
  Region object store (Boss, 5:15 to 5:42 PM EDT 2026-10-30; study
  GEN.1118, design draft region-object-store-gen1118-2026-10-30.md, goal
  #4130). Defaults taken until Boss changes them: whole sectors are the
  unit of randomness and a region is rounded up to whole sectors (no
  partial sectors); work units are the galaxy's own (shell, band) arcs;
  a moved rogue keeps the ID of its birth position, with history; the
  top-up fills the shortfall only up to the Rogues level. Study section
  8.1 point 5: the rogue count of a charted sector is not fixed at its
  charting time, it grows as donors elsewhere are charted. Do: digest
  the objects made by the sector's own systems separately from objects
  that arrived, keep the history digest separate (designation history,
  GEN.1121). Done: tests that charting another region changes only the
  "arrived" digest. Lock work (the fingerprint column and its readers;
  epoch if stored digests change); rides the rogue-rows train (train
  19). Where we think it belongs (best guess, can move): Lane 11
  (reproducible galaxies), with the GEN.1111 train.
  Prerequisites: none. Related: GEN.1118, GEN.1111, GEN.58.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy runs).

- [ ] **GEN.1151 Lagrange trojans T3: whole planets and moons (Class M and Class J allowed by the mass rule) at L4 and L5 from the disc formation model only; no forced rate, the observed 5 percent upper bound (WR10) is a plausibility test only; folds in the weird-worlds W7 row**
  Epoch lock, train 8 or 9. Report
  /mnt/project-files/reports/lagrange-trojans-2026-10-30.md (not in the
  repo). Boss approved building it 10-30 7:48 PM EDT. Rule: no forced
  rate, no L1/L2/L3 bodies, stability test (m2+m3)/M under 0.0385.
  Owner: Trojans lane. Needs the formation gate from the planet
  architecture oligarch chain (solids in the 1:1 zone of a growing
  planet), which does not model it yet. Brown dwarf and star secondaries
  are allowed when the secondary is under 4 percent of the primary.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1): build after the swarm trojans (GEN.1150), in that order.
  Prerequisites: GEN.1150.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 07) (moons and orbits).
  Progress (TODO, 2026-11-21): slice A (star and giant trojans, migration 0272) merged in PR 7307, Train 52, PR 7368, merged 11:05 AM EST 11-21. Later slices stay open.

- [ ] **GEN.1175 Porosity weakening of body strength from a sourced law instead of the placeholder exponential**
  The engine's porosity rule is 'none' (RN5, L3) and an 'exponential'
  rule (strength times exp(-b x porosity), b 4 to 7) is built and off,
  resting on recalled ceramics coefficients; Pohl and Britt
  2020 find no usable porosity trend in meteorites and with the
  exponential on Proteus (porous, ice-rich, 210 km, not round) comes out
  round. Find a rock-mechanics or ceramics source ([R1700] Ryugu
  boulders at 200 to 280 kPa are a whole-body data point), choose the
  law, and register it in GEN.725 with tier and tweak level. Owner Aux
  5. Source: reports/planetary-material-strength-2026-10-31.md section
  9. Additive to the roundness engine (physics/roundness.py, GEN.1158,
  merged); no generation output changes until GEN.1159 to GEN.1162 wire
  it, so lock-free until then.
  Sources 1 finding
  (reports/strength-followup-gen1180-gen1175-2026-10-31.md) (2026-10-30
  11:33 PM EDT): One fitted law found, strength times (1 - phi/0.5)^1.67
  from Alomari, Ng and [R2337], from a summary only, so the paper
  must be read; it sits inside the placeholder's b 4 to 7 band for
  porosity 0.1 to 0.4. It is a carbonate rock law: ice-rich bodies have
  no sourced porosity law. Boss uploads that matter: [R0083] (open
  access, mdpi.com/1996-1944/18/6/1211) and Yamashita, Kato and Arakawa
  2010 (Icarus 207:972). Keep open until the Alomari paper is read.
  Boss uploads read (Sources 1) (9:38 AM EDT 2026-10-31, as Sources 1
  reported): Alomari, Ng and [R2337] (Materials 18:1211, [R0083]) is CONFIRMED: UCS = 60.251 (1 - 0.02 n)^1.67 MPa
  with n in percent, which is (1 - phi/n*)^1.67 with n* = 0.5 assumed,
  not fitted; also E = 30.31 (1 - 0.02 n)^1.82 GPa. Data: 178 training
  and 75 test points, porosity 0.4 to 50 percent, carbonate rocks and
  gypsum, uniaxial, no ice. Relative strength at phi 0.1, 0.2, 0.3, 0.4
  is 0.69, 0.43, 0.22, 0.07, inside our exponential b 4 to 7 band (the
  paper lists exponentials with b 4.8 to 9.3). Register as T3 (right
  form, wrong material) at tweak L1. Report:
  reports/uploaded-ice-rock-papers-check-2026-10-31.md.
  Prerequisites: none. Related: GEN.1158, GEN.725.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 04) (composition).

- [ ] **GEN.1179 Optional: Hoek-Brown geological strength index as a body parameter for rock**
  A fractured versus intact rock dial (Hoek-Brown GSI) gives the 4 to 30
  MPa whole-body rock range from one number instead of a flat 16.5 MPa.
  Only worth building if the sampling item (strength drawn from its
  range) shows the fixed range is too coarse. Optional. Owner Lane 22.
  Source: reports/planetary-material-strength-2026-10-31.md section 9.
  Additive to the roundness engine (physics/roundness.py, GEN.1158,
  merged); no generation output changes until GEN.1159 to GEN.1162 wire
  it, so lock-free until then.
  Prerequisites: none. Related: GEN.1158, GEN.725.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 04) (composition).

- [ ] **GEN.1228 Hematite (the oxidised ground type) reflects the same in all three bands, so a rusty world renders dark grey instead of red; give it a sourced spectrum or finer bands (bug)**
    Finding from Aux 4's MAP.274 build (as the lane reported, 12:52 PM
  EDT 2026-10-31).
    The materials table's hematite_fine reflectance is flat across the
  three bands the land colour reads (0.092 at 450 nm, 0.086 at 550 nm,
  0.085 at 650 nm), so ground that is mostly oxidised iron renders dark
  grey, where real hematite dust is red because it reflects far more at
  650 nm than at 450 nm. Fix: a sourced hematite spectrum, or finer
  bands in the table (written in docs/design/interface/body-rendering.md
  section 4.1). Changes the colour of oxidised worlds on the map and
  body pages only; no stored generator value moves. Lock-free (the
  land colour, MAP.274, has merged).
  Prerequisites: none.

- [ ] **GEN.1292 The central molecular zone as a gas ring in the dust model: the ring of galaxy.core_gas (GEN.282) adds its extinction toward the galactic centre (later)**
  Boss (5:46 PM EST on 2026-11-05) approved the realistic-dust
  recommendations, option 1 on all five questions
  (reports/view20-realistic-dust-2026-11-05.md): dust built from the
  galaxy's own gas, nearly clear small galaxies are accepted,
  metallicity by galaxy mass, the gradient per scale length, and a
  smooth disk first with the central molecular zone as a later item. The
  first dust model is a smooth disk with a 40 pc floor, so the
  Sun-to-centre line (39 mag) is in range but depends on the floor. Do
  (later, after the potential replaces the floor): add the central
  molecular zone, the gas ring of galaxy.core_gas (GEN.282), to the dust
  model so the centre's extinction is a feature and not a floor, and
  check the Galactic Center column against 31 to 59 mag. Lock-free.
  Version: later. Owner: none yet. Filed by the TODO thread.
  Prerequisites: VIEW.46. Related: GEN.282, GEN.115.

- [ ] **GEN.1293 The orbital update runs registered steps: another domain (population, politics, trade) registers a step that receives the galaxy time step dt and a named draw stream, and the run calls them in a fixed order**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. This is the foundation
  the 9.2 political step, the 8.3 world population steps (POP.30,
  POP.31) and the later dynamic population (POP.35) share. Do: a small
  registry in the orbital update where a domain adds a step function,
  its order and the stream name; the run passes the same dt the movement
  uses (real time by default, longer when an admin states an extra span)
  and records each step's result in the activity log; a step that fails
  is logged and skipped, never leaving the run half done. Done: two test
  steps run in order on a 100-night run, the result does not change when
  the same total time is batched into different nights, and the admin's
  fast-forward moves them with the orbits.
  Prerequisites: GEN.105. Related: POP.24, POP.35, POP.30.

- [ ] **GEN.1840 The smallest ice mass scales with the star's mass**
  Lane 04, 11-23: the minimum ice mass of a body does not follow the star's mass. Moved to 8.2 (no observable test yet).
  Version 8.2. Owner (TODO, 2026-11-23): unassigned (was Lane 04, closed). Prerequisites: none.
  Filed by the TODO thread.

- [ ] **GEN.1849 Free brown dwarfs leave the rogue planet rows for a star-like table**
  Lane 05, 11-24: free brown dwarfs are stored as rogue_planets rows; give them their own star-like table (DB.73/DB.74 shape, migration).
  Version 8.2. Owner (TODO, 2026-11-24): unassigned (was Lane 05, closed). Related: UX.138, GEN.559.
  Filed by the TODO thread.
  Boss, 12-20 (sweep card): stays in 8.2 (sweep card 9).

- [ ] **GEN.1850 Bound bodies get peculiar velocities and non-circular galactic orbits**
  Lane 05 (GEN.554): galactic_orbit.py is circular only. Draw peculiar velocities and non-circular orbits for bound bodies from the disk's velocity dispersion.
  Version 8.2. Owner (TODO, 2026-11-24): none yet. Related: GEN.554.
  Filed by the TODO thread.

- [ ] **GEN.1871 Too few small planets at 256 to 500 days around FGK stars**
  0.14 +- 0.06 per star against [R2020]'s 0.52 +- 0.18; the cause is the seam where the inner planet chain stops near 400 days. Boss, 1:59 AM EST 11-29: study first. On a branch, measure a smooth outer chain to about 1 AU (feeding-zone continuity), with a census including giants and Class M, report before any PR. Study done (Lane 04, reports/gen1871-outer-chain-study-2026-11-29/): running the chain to 400 days lifts the 256 to 500 day bin to 0.28 but every bin from 16 days out rises 1.4 to 2 times, so no lock item now. The fix needs the inner chain's count law (INNER_INITIAL_COUNT_EXTRA) reworked together with the chain length.
  Version 8.1. Owner (TODO, 2026-11-29): unassigned (was Lane 04, closed), report first. Related: GEN.1870.
  Filed by the TODO thread.



- [ ] **GEN.1916 Life's light is the surface light through the air and clouds**
  The energy source per class (GEN.878) reads the star's spectrum at the top of the air. Use the light that reaches the ground or the water: the spectrum after the air's absorption and the cloud cover.
  Version 8.2. Owner (TODO, 2026-11-29): none yet. Related: GEN.878, GEN.1917.
  Filed by the TODO thread.

- [ ] **GEN.1917 Pigment bands follow a measured absorption curve**
  The pigment band of each class is a flat window. Replace it by a measured absorption curve of each pigment.
  Version 8.2. Owner (TODO, 2026-11-29): none yet. Related: GEN.878, GEN.1916.
  Filed by the TODO thread.

- [ ] **GEN.1922 Life's energy curve per metabolism and its energy by chemistry**
  Burn-down rows 6.18:LF18 and 6.19:LF34 to LF39 (moved from GEN.878, done): a curve per metabolism and energy by chemistry replace the one log scale and the placeholder supplies of the classes. Needs measured growth yields; no measured flux of these metabolisms on other worlds exists.
  Version 8.2. Owner (TODO, 2026-11-30): none yet. Related: GEN.878, GEN.1916.
  Filed by the TODO thread.

- [ ] **GEN.1927 Research: Sector-Lite, probed sectors that store what a full fill needs and make only the stars now**
  Design note docs/design/generation/sector-lite-probed-sectors.md (PR 7649). Boss, 2:37 PM EST 12-01: Charted is per sector (one chart ledger row per sector; charting one system is an admin tool and leaves the sector probed). Recommended order: measure, decouple the stage D stream (GEN.1930), store, jobs and API, map and pages.
  Version 8.2. Owner (TODO, 2026-12-01): unassigned (was the Sector-Lite research thread, closed). Related: GEN.1127, GEN.1128, GEN.1124, GEN.251, GEN.1929, GEN.1930.
  Filed by the TODO thread.
  Boss, 7:57 PM EST 12-01: a Probed sector shows stars and objects only (no planets until charted; the bare-planet tier is out); a stale probe after a star-changing update is probed again automatically; probe reach is an admin setting for now (player reach later). All Sector-Lite questions answered; recorded in sections 6.3, 9, 10 and 11 of the design note.

- [ ] **GEN.1928 (bug) The spin tide torque uses 3 where its source and the code's own Q give 3/2**
  spin_torques.GRAVITATIONAL_TORQUE_FACTOR is 3.0; [R2606] writes the torque with 3/2 and b_g = k2/Q, the standard Q that tidal_rheology computes. Spin and moon tides run 2 times too fast against the eccentricity tide (Earth and Moon as a check: 4.09 against an observed 2.0 to 2.3 ms per century). Fix: factor 3/2, stand-in TQ1 changed in place, census of locked planets and moon orbits before and after.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, tide PR (was physics review). Related: GEN.957.
  Filed by the TODO thread.

- [ ] **GEN.1930 Stars and planets draw from separate streams in stage D**
  Planets share the stage D stream with stars, so any change in planet draw counts redraws every later star and position in every sector; and stage 0 resident_share lets a later rogue arrival change a sector's system count (GEN.1927 note, F2 and F3). Design the split (per-system seed, D1 stars and D2 bodies) as one fill epoch; report first.
  Version 8.2. Owner (TODO, 2026-12-01): none yet. Related: GEN.1927, GEN.251, GEN.1124.
  Filed by the TODO thread.

- [ ] **GEN.1937 One melting-curve set**
  Boss, 4:07 PM EST 12-01: one melt set, [R2857] liquidus and MELT_RANGE_K solidus. Sourced solidus follows as GEN.1960.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, tide PR (was physics review).
  Filed by the TODO thread.
  Boss, 3:30 PM EST 12-09 (card): the sourced low end, which fits Mercury (tidal k2 1.48 against 0.13 measured). Pulled out of PR 7719; one tide PR with GEN.1928. GEN.1960 (a sourced solidus) is merged into this item (sweep, 2026-12-20): the sourced low end is the solidus.

- [ ] **GEN.1951 (bug) Sea relief and a water table are bounded by the body's size**
  ocean_fraction scaled relief as 1/g: water-rich small bodies got land and water columns deeper than the body. Merged from GEN.1952 (sweep, 2026-12-20; same third PR): aquifers.layer_km had no radius bound (9 class D bodies below their centre).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.

- [ ] **GEN.1953 (bug) Ground heat uses the half-space form**
  seasonal_swing.capacity_by_harmonic uses a lumped skin; the half-space Gamma sqrt(i w) is right.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.

- [ ] **GEN.1958 (bug) A lava-family body ends under the melting point**
  1 Earth mass at 0.05 AU of a G2V: lava, 1,117 K.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, PR 7751 (was Lane 04).
  Filed by the TODO thread.

- [ ] **GEN.1962 A main light gas drags heavier gases with it**
  Crossover-mass form of diffusion-limited escape; sourced law first.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.

- [ ] **GEN.1963 (bug) The temperature series aliases and rings the day**
  1,500 steps per orbit leave under one sample a day on most bodies, and the Fourier solve rings on airless nights; season and hour of day apart, non-ringing day solve. Own PR.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.

- [ ] **GEN.1964 How deep starlight reaches in a thick air over ground**
  Reuse starlight_aloft (GEN.1717); checks [R5390, R5391].
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.

- [ ] **GEN.1973 Seasons of an eccentric orbit**
  The temperature series and bands take every orbit as circular.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, third PR (was physics review).
  Filed by the TODO thread.
  TODO, 2026-12-15: needs a Boss card (option 1, recommended: the stored argument of periapsis as the season phase, no migration; 2: phase 0; 3: a new column with a migration).

- [ ] **GEN.1974 (bug) An ice giant's radius comes from giant_structure**
  The anchored line through Neptune and Saturn is Solar System content used as a law; they stay checks.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock (was Lane 04).
  Filed by the TODO thread.

- [ ] **GEN.1982 (bug) A giant's own heat comes from a sourced cooling law**
  A power law through Jupiter's and Neptune's measured heat is Solar System content used as a law.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock (was Lane 04).
  Filed by the TODO thread.

- [ ] **GEN.1993 A carbon-grain retention law for the dry zone (S, E, K, L)**
  Option C (TODO, 2026-12-03): the chondrite C/Si anchors are Solar System measurements, so checks only; the law waits for a disk model that carries the oxidation yield. Scope: reports/gen1995-gen1993-scope-2026-12-03/.
  Version 8.1. Owner (TODO, 2026-12-04): unassigned (was Lane 04, closed), report first, gap kept.
  Filed by the TODO thread.

- [ ] **GEN.1994 Ice cover limits the air-ocean CO2 exchange of a sealed world**
  From GEN.1990: the cold floor bodies are the sealed ocean's carbonate capacity (waterworld_carbon.ocean_pco2); real ice limits that exchange. Related: GEN.1916.
  Version 8.2. Owner (TODO, 2026-12-15): unassigned, report first (was Lane 02).
  Filed by the TODO thread.

- [ ] **GEN.2004 Near-equal cold classical pairs are built as a pair node**
  Boss, 12:19 PM EST 12-03. Stand-ins section 6.345.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, slice d open (was Lane 07, closed).
  Filed by the TODO thread.
  Boss, 3:16 PM EST 12-09 (card): yes, belt members too. Storage (Boss, 4:46 PM EST 12-04): two equal peers on a shared centre, a free pair node. Slice a rides Train 74 (PR 7722); slice b follows.
  TODO, 2026-12-15: slice a merged in Train 74 (PR 7722); slice b (PR 7754) and slice c (PR 7818, migration 0290) rode Train 75.
  Sweep, 2026-12-20: slices a, b and c are merged (release 8.0.5194). Open: slice d, the pairs of free planets that `small_body_pairs.draw_pair` waits for (wiring register); GEN.2002's fission pairs are out of range (rescoped to impact satellites, shipped), so this slice is the free-planet pairs only.
  Boss, 12-20 (sweep card): slice d stays in 8.1 (sweep card 12).

- [ ] **GEN.2008 (bug) The air is made on the lid the body ends with**
  The air and its history are made on a stagnant lid (planets.py:782), then the body draws a mobile one; one consistent order, no remake pass. Census and the Earth analog paired against main.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock (was Lane 02).
  Filed by the TODO thread.

- [ ] **GEN.2012 (bug) Henry's law in mixture_sinks uses the gas's molar mass, not the air's mean**
  SO2 and H2S are stored 1.4 to 15 times too low. First physics thread find.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2013 (bug) Volcanic water return is not set against the remaining escape potential**
  hydrosphere.draw_surface_water: runaway worlds keep 139 to 813 bar of steam. First physics thread find 5.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.
  Lane 02, 5:10 PM EST 12-09: the runaway limit asks the world's rotation and its star: a fast rotator is past it beyond about 1.1 times the one-dimensional limit of [R2447]; a slow or locked world of a Sun-like star beyond about 2.0; a locked world of an M dwarf beyond about 1.35. Two 3D climate model papers set these; Lane 02 registers them with its PR. One law for GEN.2013, 2014 and 2015; the census's 8 ocean worlds at 1.09 to 1.32 keep their oceans if locked or slow.

- [ ] **GEN.2014 (bug) The air history holds the whole bulk water at the surface**
  air_history._with_water_of_age uses the uncapped potential (seed 8095, 2,681 K youth); runaway worlds near the limit are kept temperate. First physics thread find 6.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2015 (bug) The W19 nightside collapse is asked at any pressure and drops the whole air**
  14 thick airs are stored airless. First physics thread find 7.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2016 (bug) evolved_oxidized scales the excess oxygen whole by the carbon ratio**
  The abiotic-oxygen family makes no O2 (8 of 9); a negative oxygen is dropped silently. First physics thread find 8.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2023 (bug) Carbon dioxide never condenses in the air column**
  radiative_convective.Column condenses water, else methane, nothing else, and greenhouse_table is fitted to it, so more CO2 always warms past the outer edge the generator cites ([R2447], orbits.KOPPARAPU_MAXIMUM_GREENHOUSE). 300 default systems on main 6546da4f8: 27 bodies past the outer edge stored at 273 K or more, 24 with a surface ocean (43 percent of the 56 ocean worlds, all with life). A wet world's Bond albedo is drawn whatever the air's depth, so a thick air's own scattering is missing too. Fix: CO2 as a condensable of the adiabat (as IR14 did for methane) and a refit, or a sourced bound from [R2447]. Removes false warm seas; Class M counts may fall. First physics thread find 9; files in its handover-2026-12-09/new-finds-2026-12-09/.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, with the table refit after TEST.867 (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2026 (bug) HCl and HF stay in the air over frozen seas, ice and brines**
  mixture_rocky.cap_halogens outgasses up to 0.1 Cl and F atoms per hydrogen atom (AM92); a liquid sea takes both (surface_air._shares, GEN.524 part 2), but over a frozen sea, ice or brine nothing does, though they end as salt. Default sample: all 53 acid airs at 1 percent or more were solved at 259 K or colder; seed 8097 holds 0.64 bar HCl and 0.19 bar HF over an ice-covered ocean with life. First physics thread find 11.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, air train (Train 76) (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2028 (bug) Four rules freeze wet worlds at 255 to 262 K**
  hydrosphere._generate_surface lids the whole sea under a 273.15 K mean, IceAlbedoLaw ices ((305-T)/65)^3 of it, the weathering rain runs to 254.7 K and biogenic_oxygen.OCEAN_SPAN_K starts at 258 K, so the carbon balance is met frozen, where the design says CO2 builds until the world thaws. 13 of the first 43 Sun-like candidates; seed 30034 (31 kPa O2, 6 Pa CO2) misses Class M only by the freeze. Published work says such worlds cycle or are true snowballs. Lane 02 scopes it with GEN.2023, report first; a Boss card if a real choice is left. First physics thread find 13.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, report first (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.
  TODO, 2026-12-10: ruled under physics wins, option 1: a world is frozen over at 90 percent ice (about 242 K).

- [ ] **GEN.2029 (bug) Ice in a vacuum is kept up to an unregistered 220 K**
  hydrosphere's VACUUM_ICE_MAX_K; ice in a vacuum lasts only under about 130 to 145 K (115 m a year at 220 K). 14 airless small bodies in 40 Sun-like systems hold ice at 145 to 205 K. Fix: Hertz-Knudsen loss at ice_retention.saturation_pressure_pa for ice at the surface; the regolith law stays for buried ice. First physics thread find 14.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock (was Lane 06).
  Filed by the TODO thread.

- [ ] **GEN.2031 (bug) Carbon burial compares the source after the rise with the sink at the old balance**
  The burial step reads the carbon source at the temperature after the rise and the weathering sink at the previous balance, unlike the CB3 rule; the fire limit takes the source minus the sink at the limit, and the buried carbon is counted both as column weight and as partial pressure, which leaves 0.005 to 0.1 Pa under the 0.5 Pa floor and drops the class (GEN.1736). One pass fixes all three. First physics thread find 15 (find-15-carbon-burial-balance-2026-12-09.md).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, Train 76 (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2032 (bug) The Cassini tilt of a moon is too large when its precession constant is near its node regression**
  After GEN.1981, moons whose precession constant is 1.2 to 3 times the node regression read Europa 0.32 degrees (measured about 0.1) and Callisto 0.87. The cause is the giant's J2 from the Darwin-Radau form; an n=1 polytrope gives 0.0155 against 0.0147 measured.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was Lane 07, closed), lock, PR 7758.
  Filed by the TODO thread.

- [ ] **GEN.2033 (bug) The greenhouse table strays from its model for argon, trace gases and airs of 3 bar or more**
  On the 83 mild wet worlds of the 102-system cut the table is a median 4.6 K off the model it stands for, 22 worlds 10 K or more; airs under 3 bar are good (median 2.3 K). Argon has no input (GEN.2027's argon seas read 301 and 297 K where the model gives 237 and 240 K), parts per billion of CO and N2O move it 12 to 21 K where the model gives 0 to 4 K, and 13 of 33 airs of 3 bar or more are 10 K or more off. First physics thread find 16. Fixed by the one refit from scratch of the air train.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, Train 76 (was Lane 02).
  Filed by the TODO thread.

- [ ] **GEN.2034 (bug) A world can lose all its carbon as methane before photolysis keeps it**
  When the quench draw turns all of a world's carbon into methane, the escape filter, which runs before _photolysed, lets the methane leave whole, though _photolysed keeps methane's carbon as CO2. Seed 30004 Oalnairos I ends as a 0.68 Earth-mass world with an HCl air and no carbon. First physics thread find 17.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, Train 76 (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2037 Mantle carbon from the soot line scales the outgassing constant (fringe F8)**
  Boss card, 10:40 PM EST 2026-12-09 (fringe top five): sweep the outgassing constant by the mantle carbon a world inherits from inside or outside the soot line (T7 L2). Report `reports/fringe-earthlike-formation-2026-12-10.md`; papers get [R] ids when built.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 05, closed), sweep after the physics trains. Plan order 6 (docs/plan/unified-plan-2026-12-19.md): measured by the paired lever harness (TEST.972) after PR 7868 merges;
  Filed by the TODO thread.

- [ ] **GEN.2039 The land-life weathering factor (fringe F1)**
  Boss card, 10:40 PM EST 2026-12-09: sweep the factor land life adds to weathering at 1, 3 and 10 and report its effect on Class M. Report `reports/fringe-earthlike-formation-2026-12-10.md`. The sweep result sets the size of the biotic weathering term that GEN.2094 builds (sweep, 2026-12-20).
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 05, closed), sweep after the physics trains. Plan order 6 (docs/plan/unified-plan-2026-12-19.md): measured by the paired lever harness (TEST.972) after PR 7868 merges;
  Filed by the TODO thread.
  Boss, 12-20 (sweep card): stays a separate sweep from GEN.2098 (sweep card 8).

- [ ] **GEN.2040 Early photosystem II shortens the steps from first life to oxygen (fringe F29)**
  Boss card, 10:40 PM EST 2026-12-09: sweep an earlier photosystem II (T3 L1). Report `reports/fringe-earthlike-formation-2026-12-10.md`.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 05, closed), sweep after the physics trains. Plan order 6 (docs/plan/unified-plan-2026-12-19.md): measured by the paired lever harness (TEST.972) after PR 7868 merges;
  Filed by the TODO thread.

- [ ] **GEN.2041 Pebble flux gives two modes of planet mass (fringe F14)**
  Boss card, 10:40 PM EST 2026-12-09: sweep a two-mode pebble-flux planet mass (T7 L1). Report `reports/fringe-earthlike-formation-2026-12-10.md`.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 05, closed), sweep after the physics trains. Plan order 6 (docs/plan/unified-plan-2026-12-19.md): measured by the paired lever harness (TEST.972) after PR 7868 merges;
  Filed by the TODO thread.

- [ ] **GEN.2043 (bug) The Abundant tier makes 30 Class M worlds per 1,000 Sun-like systems against 1 in 10**
  TEST.879's census (`reports/class-m-census-test879-2026-12-02/REPORT.md`): Sun-like Abundant 30 per 1,000 (21.1 to 42.5). Water is lost along the way: water cover 538 to 267, surface ocean 267 to 122. Measured after each physics train; closes through the physics fixes and then GEN.1706 last.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 05).
  Filed by the TODO thread.
  Boss, 12-20 (sweep card): the Abundant target stays 1 in 10 for Class M alone after the H, O, P, R merger (sweep card 6).

- [ ] **GEN.2044 (bug) The air column's humidity falls to zero aloft, so the runaway limits read a dry column**
  The column uses a Manabe-Wetherald humidity profile, while the runaway limits it is held to are worked for a saturated column; a Venus twin keeps a 407 K ocean where a saturated column gives 517 K. Ruled under physics wins: effective relative humidity 0.45 [R2605]. `test_surface_air_runaway_start` is red on Train 74 until this lands (Boss card, 7:21 AM EST 2026-12-10). Scope `reports/train76/lane02-gen2044-scope.md`.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, Train 76 (was Lane 02). Plan order 2 (docs/plan/unified-plan-2026-12-19.md): built in PR 7868 (open); merge with PR 7867 after TEST.970 measures it.
  Filed by the TODO thread.

- [ ] **GEN.2047 The column's stratosphere absorbs no sunlight**
  The clear-sky stratosphere sits at 150 K because it takes no shortwave heating, which forced stand-in IR27 (no CO2 condensation under 0.1 bar). Give it shortwave heating so IR27 goes. Scope `reports/train76/lane02-gen2047-scope.md` (2 to 4 days).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, after Train 76 (was Lane 02).
  Filed by the TODO thread.

- [ ] **GEN.2057 (bug) A phase quantity of no family is accepted as a request and never met**
  `planet_classes.quantity_entry` accepts `phase_<anything>`. Fix: refuse it by name. Bug hunt find, patch saved in /mnt/project-files/bug-hunt-2026-12-01/ (HANDOFF-2026-12-15.md row 9; branch list branches/SAVED.txt; the lane box is gone; neighbor run unfinished: the rest of test_web_generate, test_fuzz_system_generation, test_gen_builder_internals, test_trojan_planet, test_hand_formatted_units).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **GEN.2063 (bug) A giant's planet-size captured moon crashes the build for parents over about 500 Earth masses**
  `draw_exchange_moon` (ceiling a tenth of its parent) builds the moon as a terrestrial past `bulk_structure.SOLVER_MASS_EARTH` (50 Earth masses), which raises OutsideRange. The cap reuses SOLVER_MASS_EARTH. It changes output for those parents, so it rides Train 76 just ahead of GEN.1974 and GEN.1982. Own small PR 7847.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock, PR 7847, Train 76.
  Filed by the coordinator.

- [ ] **GEN.2064 (bug) A huge sector run's estimate runs out of memory**
  `planetgen sector --num-sectors` with a huge count and --estimate-only raises MemoryError (bug hunt find 89). The estimate is made from a sample. Patch saved in /mnt/project-files/bug-hunt-2026-12-01/ (HANDOFF-2026-12-15.md row 10; branch list branches/SAVED.txt; the lane box is gone); low, last of the bug hunt queue.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **GEN.2068 (bug) A body's spin passes what it can hold: a gas giant's day has no breakup check and the rocky cap is past a balanced body's limit**
  The day is drawn 8 to 20 h with no check against breakup (SP5): seed 30023 Alwulir Iuprani I stands at 1.37 of breakup and seed 30053 Ildubheris V at 0.91. Found by the first physics thread. Fix: a body's spin never passes what it can hold; measure the stored giants before and after. Merged from GEN.2069 (sweep, 2026-12-20; same law): the rocky cap is 0.85 of sqrt(GM/R^3) (SP4, TM9), but no balanced body holds past 0.58 with even density or 0.74 centrally condensed: 110 of 815 stored planets are past 0.58, 44 exactly at the cap, with days of 1.2 to 3.9 h; the three Class M worlds turn at 0.23, 0.47 and 0.57. Check the Class M and Earth analog counts.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned.
  Filed by the coordinator.

- [ ] **GEN.2070 (bug) test_binary_pair_age_and_mass raises CeilingReached from air_final for B3V and A0V binaries**
  Found by the GitHub full-suite run (12-16). Check first whether it is red on main as well as on the hosted runner; a real code red if so (the air solve past its ceiling for a hot close pair). Never raise the ceiling or the test's cap.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2071 Reduce Tidally Locked Worlds: a generation setting, on by default**
  Boss, 6:17 PM EST 12-16: too many planets come out tidally locked (see the closed thread Check too many tidally locked planets and GEN.2042). A setting in the generation settings section, default ON, with text that says plainly what it does: it artificially reduces how many worlds are tidally locked. Registered in GEN.725 as a stand-in with its tier and tweak level, since it is a tuning knob and not physics. Comes right after Train 75.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.
  Boss, 12-20 (sweep card): builds after GEN.2102 (card 2). Card 1 says GEN.2102 does not touch the locking law, Boss's check card (12-19, 11:19 PM EST): GEN.2102 builds F24 and F25, and this item follows it; F25 may change the locking law itself (Boss, 11:20 PM EST 12-19, see GEN.2102).

- [ ] **GEN.2072 (bug) The class digit is not in the help**
  Boss, 6:23 PM EST 12-16: add a Class codes: the digit table to `classes.html`, pointers from `class.html` and `class_type.html`, an optional ? link beside the code in `planet_summary.py` (about lines 21 to 26), and name the limiting domain for the digit 9.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2073 The life section says why a world has no animal, plant or sentient life**
  Boss, 6:35 PM EST 12-16: the detailed life section states why there is no animal, plant or sentient life, and whether life there is still evolving and has not arrived yet. Combine with UX.353 to UX.355 (the life section's page work).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2075 Rogue planets get a letter class like any other world**
  Boss, 5:29 PM EST 12-17: a rogue planet carries a class letter and digit the way a planet of a star does, from the same classing code (reuse it, no second table). Merged from GEN.2052 (sweep, 2026-12-20): `describe/stored_phenomena._rogue_kind` says Gas Giant only for planet_type g, but chain-built rogues store the GEN.1219 words (gas, transitional, super-puff, terrestrial), so the kind label is always Terrestrial; the class letter replaces that label (a facts row, not shown today).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2077 The first system of a run that makes more than one system is a large, bright star**
  Boss, 5:13 AM EST 12-18: in any run that generates more than one star system, the first system generated is a large, bright star. Touches generated output and the first-system order, so it is a lock item; it asks for a star class, not a fixed system (NO FIXED CONTENT).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned, lock. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2078 (bug) Relative humidity clamps at 99 percent on a hot ocean world**
  From the Algini Sratas II check (12-18): `habitability_world.saturation_kpa` uses the Magnus fit, valid to 60 C, so a 600 K ocean world stores 0.99 where the real value is about 0.77 (`surface_air.RELATIVE_HUMIDITY`). Use the real saturation curve (reuse the water vapor-pressure law the air code already holds). Found in Boss's Algini Sratas II paste.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2079 (bug) Ocean pH and water activity ignore temperature and air**
  `hydrosphere.OCEAN_CHEMISTRY` draws pH and activity from the class range, so a hot CO2 sea is not acidic (Algini Sratas II, 12-18). Draw them from the temperature and the dissolved air.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **GEN.2085 Measure the Life energy default and the oxygen sink**
  Boss, 12-19: would a higher Life energy default give more oxygen-making life, and which geological processes make the oxygen sink less of an issue. Measured, no code moved: Class M 15, 18, 18 at energy 0, +0.4, +1.0; sink x0.5 to x6 gives window counts 45, 49, 47, 45, 41, 31; source scaling rejected by the numbers. Boss then set the default to +0.7 (3:47 PM EST 12-19). Report `reports/oxygen-energy-sinks-2026-12-19/report.md`; built as PR 7869 (docs only).
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7869. Plan order 3 PR 7869 (docs only) (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2086 Oxygen sink research: an age and crust-maturity factor on the reductant flux R**
  The sink table of PR 7869 (sources R5421 to R5425). The one row with a mechanism, a source and room is a factor on R that falls as the crust matures (mafic to andesitic, 3.0 to 2.4 Ga) and stays high on stagnant-lid worlds. Candidate only: no gain measured in this sample, so not built. Revisit if the air stack moves the oxygen counts.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7869 holds the research. Plan order 3 PR 7869 (docs only) (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2085.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2087 (bug) Carbon dioxide on class 3 worlds ends near zero**
  Four of the seven temperate sea worlds that take class 3 in the 227-world sample hold 0.01 to 0.8 Pa of CO2 before life acts, and oxygenic life is not among the classes the world supports (the 0.5 Pa floor of GEN.1736). The air stack leaves 3 of the 4 as they were. The 1 kPa CO2 limit and the weathering law draw the abiotic CO2 to nothing on some worlds. Read the draw-down law for worlds that end near zero; the fix is a sourced law, never a floor.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 4 measured small fixes (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2088 The Class M meter reads the galaxy's Life energy default**
  The meter draws at energy 0 (42.5 per 1,000, 15 worlds); at the default it reads about 51 (18 worlds, INFERRED), and the default is now +0.7. Make `class_m_meter` read `tuning.LIFE_ENERGY_DEFAULT` so every later number is comparable. Rerun the baseline once after the change.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 4 measured small fixes (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2090 An oxygen-free route to complex cells (fiction F1, absurdity index 15)**
  Plan row H1. An oxygen-breathing life class on a world that never gets free oxygen reaches complex cells in 1 world in 4, starting at once and three times slower; the route draw reads the finer digits of the world's own producer wait, so no random stream moves. The complexity index (anaerobic yield 0.11) still limits how far it goes. Merged as PR 7866. Not measured: run TEST.971 before merging. GEN.2107 replaces the share with power per genome.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7866. Plan order 7 life gate (PR 7866) (docs/plan/unified-plan-2026-12-19.md). Prerequisites: TEST.971.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): stays on by default although TEST.971 has not been run (sweep card 3).

- [ ] **GEN.2091 No class is barred from animals or sentience by type (fiction F2, index 25)**
  Plan row H14. Class 5a loses its animal cap (the only class that had one); 1 world in 5 reaches a civilization at grade A2 with an index a tenth of the A3 line. Draws from the world's first age digits; the stored schedule is unchanged. The A3 floor of 6 kPa oxygen is untouched for the ordinary route. Merged as PR 7866; unmeasured. GEN.2109 replaces the draw with a per-class rate from energy and pace.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7866. Plan order 7 life gate (PR 7866) (docs/plan/unified-plan-2026-12-19.md). Prerequisites: TEST.971.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): stays on by default although TEST.971 has not been run (sweep card 3).

- [ ] **GEN.2092 Aerial habitat for hot wet worlds (fiction F3, index 42)**
  Plan row H10. A ground above 346 K under a wet thick air has a temperate liquid water cloud layer (adiabat level 273 to 346 K, at least 10 kPa, water saturated); the water classes read that layer's temperature and pressure and 8,760 lit hours instead of the hot ground (new module `aerial_habitat.py`). Merged as PR 7866. The least safe of the four: stability of aerial life is unshown and pinned tables of hot wet worlds may shift. GEN.2114 derives the layer rows from droplet residence time.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7866. Plan order 7 life gate (PR 7866) (docs/plan/unified-plan-2026-12-19.md). Prerequisites: TEST.971.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): stays on by default (sweep card 4).

- [ ] **GEN.2093 Pressure-aware upper temperature limit for water classes (fiction F4, index 45)**
  Plan row H11. The upper limit of the water classes rises 30 K per decade of habitat pressure over 20 MPa, at most 40 K (was a fixed 395 K). The cold edge (ice melting under pressure) is not done. Merged as PR 7866; unmeasured. GEN.2108 replaces it with the stability window.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, PR 7866. Plan order 7 life gate (PR 7866) (docs/plan/unified-plan-2026-12-19.md). Prerequisites: TEST.971.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): stays on by default (sweep card 4).

- [ ] **GEN.2094 A biosphere regulates its planet: emergent Gaia (fiction F5, index about 30)**
  Boss, 8:52 AM EST 12-19: strong regulation is a feature, built as emergent couplings and never as forced optimisation. Add a biotic enhancement term to the weathering law (the existing `continental_weathering` has none) and couple burial, albedo and greenhouse gases to the biosphere, so stability or failure is an output. A sign check on the burial feedback comes first, since fringe F1 already flipped a Class M world to V when CO2 fell under 0.5 Pa. Registers as stand-in F5. Acts on the 102 frozen seas through weathering and burial. Waits for the air stack, GEN.2098 and GEN.2099.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 8 Gaia (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028, GEN.2098, GEN.2099, GEN.2129, GEN.2130, GEN.2132.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2095 Dormancy: a dormant window beside the active window (fiction F6, index 3 to 30)**
  Boss, 8:53 AM EST 12-19: tardigrades, spores and the ISS and EXPOSE exposures. Add a dormancy limit per life type, set by damage accumulated with repair stopped (hydrolysis, depurination, cosmic-ray dose as the deep-time cap), so a world that leaves the active window but stays inside the dormant one keeps its life dormant and restarts on cue (the Alien egg is the test case, index 25). Needs a stored dormant state, so a schema change and a migration. Registers as stand-in F6. Verified for days to years, Marginal Unverified over geological time.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 9 dormancy (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2094, GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2096 Headline of the Earth-assumption removal: no Earth-fitted life rule is left**
  Closes the plan of docs/design/habitability/earth-assumption-removal-plan.md: every HIGH and MEDIUM row of its register is replaced, labelled or retired, the rebaseline is recorded, and sentience is kept as the rarest stage by check and not by cap.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 15 close and rebaseline (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2107, GEN.2108, GEN.2109, GEN.2110, GEN.2111, GEN.2112, GEN.2113, GEN.2114, GEN.2115, GEN.2116, GEN.2117, GEN.2118, GEN.2119, GEN.2120, GEN.2121, GEN.2122, GEN.2123, GEN.2126, TEST.974.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2097 Every planetary body gets an air history, with a 500 Pa decision tree and a quick physical-possibility gate**
  Boss, 9:16 AM EST 12-19: any planet can have an air, even a thin one, and once a body has lost its air it very likely stays airless. Replace the 11-16 rule that skipped the air history under 500 Pa (GEN.1745 slice 2) with one decision tree: a quick physical-possibility gate first (escape, size, heat; a body that cannot hold an air under any draw is airless at once and cheap), then the full history for every body above it; airless means 500 Pa or under. Touches the air_history files the air stack changes, so it starts after PR 7868 merges. Generation gets slower (Boss accepts more generation work): measure the stage time and report it in HMS.
  Starlight input (Boss, 6:48 PM EST 12-21, orbit-stage light, GEN.2172 to GEN.2176): take the starlight as `light_at(age)`, the star's luminosity ratio at that age times a stage factor that is 1 until orbit stages exist (GEN.2173), so GEN.2174 plugs in later without reworking this item.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, after PR 7868. Plan order 5 air history for every body (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2098 Weatherability is a per-planet draw (fringe F2)**
  Plan from the fringe report: tropical ophiolite and arc collisions make weatherability vary by planet. A spread in the weathering constant could knock worlds off the 255 to 262 K parking that traps the 102 frozen seas. Source: the F2 entries of reports/fringe-earthlike-formation-2026-12-10.md (read the full text before registering). A stand-in with its tier and tweak level.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): stays a separate sweep from GEN.2039 (sweep card 8).

- [ ] **GEN.2099 The weathering law follows land by a sourced exponent, not linearly**
  [R0009] says weathering is not linear in land area; the law today is linear (Lane 02, 12-10). Replace it with the sourced exponent and check the frozen-sea count. Same family as fringe F16, which is merged into this item (sweep, 2026-12-20: the weathering law's missing land fraction is the same change); do this one first. Related: GEN.2098 (a per-planet spread), GEN.2039 (the land-life factor) and GEN.2094 (the biotic term), which all act on the same weathering constant: measure and build them in this order with one before-and-after meter each.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2100 Water made in place and the Al-26 water budget (fringe F11, F12)**
  The 39 percent cut from 227 to 138 worlds comes from water cover outside 20 to 95 percent, the biggest measured Class M loss with no fix in progress. F11 makes water in place from nebular hydrogen and the magma ocean; F12 lets radioactive aluminium decide the water budget of a whole system. Speculative to confident; read the full texts for amounts before registering. Measure with the paired harness before any merge.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2102 Zone edges shift with planet mass; rotation that is not locked (fringe F24, F25)**
  The zone-edge moves of GEN.1807 gave +3 to +5 Class M per 400, the only lever that beat noise in the Class M lever run; F24 is the same family. F25 stops assuming the rotation of a close-in world is locked. Needs a Boss card for the locked-world law (it nearly closes Class M to locked worlds). Boss, 10:40 PM EST 12-19 (sweep card 1): the setting only, the locking law is kept, so F25 is not built. Conflict (sweep, 2026-12-20): Boss kept the tidal locking law (GEN.2038 card, 12-09) and then asked for a setting that reduces how many worlds are locked (GEN.2071, 12-16); F25 would change the same rotation rule, so build it only with the same card, and read the setting first.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2038.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).
  Boss, 12-20 (sweep card): GEN.2071 builds after this item (card 2). Cards 1 and 2 pull against each other (if F25 is not built, this item has little to change for GEN.2071 to follow): recorded as given, Boss answered the check card (11:17 PM EST 12-19): only the zone edges (F24), then changed his mind at 11:19 PM EST: keep F25. So GEN.2102 builds F24 and F25 (rotation that is not assumed locked); GEN.2071 follows after it. Boss then answered (12-19, 11:20 PM EST): F25 may change the locking law itself (card option "Yes, change the law"), which overrides the earlier "keep the law" answer for F25.

- [ ] **GEN.2103 Day length gates the oxygen a mat exports (fringe F30)**
  One mat study (hours of light per day set how much oxygen the mat sends out); matters mostly for slow rotators. Low gain (INFERRED). Last of the frozen-sea and water-cover group.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2040.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2104 Read the sources of the removal plan and label every stand-in with a source rung and an absurdity index**
  Phases 0 and 1 of the plan. Read the list in section 8 of docs/design/habitability/earth-assumption-removal-plan.md and fix or mark each recalled number; add two columns to the stand-in registry (source rung: Verified, Reality, Fiction; absurdity index 0 to 100) and fill them for every HIGH and MEDIUM row. A row may not ship without both.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 10 baseline and library (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2105 The stability library: molecules, activation energies, half-lives, solvent and pH behaviour**
  Phase 3, step 1. A data file with every row sourced and tiered; it must reproduce Earth's known limits (the 122 C record, DNA and peptide half-lives within range) before any class reads it. Data is fetched at setup, never in the repository.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 10 baseline and library (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2104.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2106 Shadow sweep: the chemistry solver's windows beside today's windows**
  Phase 3, step 2. Run the solver on stored worlds without storing anything (the project's shadow-sweep pattern for classes), compare its windows with the hand-typed ones and list which classes move. No class changes in this item.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 10 baseline and library (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105, TEST.973.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2107 Power per genome replaces the oxygen gate on complex cells (plan H1)**
  Replace BO7's hard gate (200 Pa of free oxygen) and GEN.2090's flat 1 in 4 share with an energy-per-genome ratio (Lane and Martin; a 2022 study: complex cells began without oxygen). Oxygen enters only through energy yield. Earth stays a test. Each merge alone, with a before and after meter.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2090, GEN.2105, TEST.973.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2108 Temperature windows from molecular stability (plan H11)**
  Replace the fixed 395 K, 346 K and 253 K limits and GEN.2093's pressure rule with the window where every essential molecule's half-life beats repair; pressure shifts both the solvent range and the rates. Must reproduce the 122 C record.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2093, GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2109 Sentience from energy and pace per class, with no cap (plan H14, N2)**
  Replace the A3 and 6 kPa oxygen floor and GEN.2091's flat 1 in 5 with a per-class rate from the brain-energy budget (a 2001 brain-energy review) and the pace of the class. Includes other body plans (index 25), arthropod and eusocial hive minds (20 to 35). Standing assumption: every life type could reach sentience; limits are rates, never caps; a civilization is never forced.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2091, GEN.2105, TEST.973.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2110 Complexity thresholds derived from energy per genome and cell area (plan H7)**
  Replace the fitted thresholds (LF58, T9 L3) with ones derived per class (Lane and Martin; the fruit-fly learning-cost paper cited in Blindsight).
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2107.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2111 The oxygenic step from a photon budget, not the chlorophyll classes (plan H2)**
  Replace the one hard step of mean 0.9 Gyr times class scale, shared by 1a, 1b and 1c, with a wait that scales with the photons needed (2 photons for 1.55 eV, 3 to 4 out to about 1,400 nm; read second-hand) and allow non-photosynthetic oxygen as physics. Touches M-dwarf worlds (1c) and the 17 worlds with no producers.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2112 The oxygen store from the planet's own reductants, not Earth's 0.714 Gyr (plan H3)**
  Replace BO3's store, BO11's plateau and BO12's second-rise ratio, all fitted to Earth, with a store from composition, hydrogen escape and the phosphorus limit; Earth becomes a test. Read GEN.2086 first.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2086, GEN.2111.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2113 Gated steps instead of lucky steps (plan H5)**
  Replace the five exponential means (LF49, T7 L3; 60 Gyr for civilization is a needed output) with a wait of 1 over (turnover x mutation supply x chance), one chance per step (Mills et al., arXiv 2408.10293). Uplift (index 80) is off by default, in the fiction setting.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2107, GEN.2111.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2114 Layer habitats from droplet residence time (plan H10)**
  Derive GEN.2092's aerial layer rows from how long a droplet stays aloft (cloud microbes on Earth; [R3989] acid-stable amino acids) instead of a fixed layer band. After the stability window exists.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 11 remove the HIGH rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2092, GEN.2108.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2115 No Boltzmann clamp: each class's own activation energy sets its pace (plan M6)**
  Replace the one clamp (0.30 eV, 0.25 to 2.5, reference 288 K; LF51, LF52) with the activation energy of the class's slowest step.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2116 An explicit chemosynthesis budget from Gibbs-energy flux (plan M8)**
  Replace the one share (1e-3 of Earth ocean production, LF57) with a budget per energy couple, the minimum quantum and an uncertainty band (Hoehler).
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2117 Life classes from chemistry triples: the class solver (plan M9)**
  Phase 5. Classes are the output of a solver over a solvent, a polymer set and an energy couple, each with an active and a dormant window; the 15 classes stay as named clusters. Design: section 7 of docs/design/habitability/earth-assumption-removal-plan.md. Water classes first, each step merges alone, Class M meter before and after.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2106, GEN.2107, GEN.2108, GEN.2115, GEN.2116.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2118 Abiogenesis rate from precursor availability (plan M4)**
  Replace the same 0.3 Gyr mean for every class with a rate from precursors (Hadean RNA-world timeline, index 12); tier unverifiable. Recent seeding (index 65) stays in the fiction setting.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2119 Nutrient limits on burial and biomass: phosphorus, nitrogen, iron (plan M15)**
  Liebig limits from the stored composition; could cut oxygen on some worlds, so measure.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 12 remove the MEDIUM rules (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2094.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2120 Unusual energy sources in the library: vent light, radiolysis (plan N3)**
  Extra energy couples (index 20; vent infrared organisms are recalled and must be verified). Astrophage (index 45) only in the fiction setting.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 13 new rows (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2105.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2121 Gravity, spin and shape change what a habitat can be (plan N4)**
  Centrifugal atmosphere cap and oblate planets (index 3 to 5; Mission of Gravity, Babylon 5 spin gravity). Acts on the fast rotators the spin cap item (GEN.2068, which holds GEN.2069) now bounds.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 13 new rows (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2068.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2122 Periodic habitability around variable and dimming stars (plan N5)**
  Tie the dimming-star note to dormancy (index 30). Hibernation through a periodic star is the Vinge case.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 13 new rows (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2095.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2123 Dependent and parasitic life, same-biosphere hosts only (plan N6)**
  A dependent-ecology row (parasitoids, eusocial hives; the filter of the Alien and Aliens films in section 3 of the removal plan). A parasitoid needs a co-evolved host from its own biosphere; hosts from another origin, fast growth and acid blood are excluded by default.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 13 new rows (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2095.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2124 (bug) Eight census draws die in generate_moons, and moons rose from 5,102 to 41,212 with 18,763 unclassed**
  Seeds 51023, 51545, 52066, 52297, 53187, 53296, 54007 and 54414 (0.16 percent of draws) raise inside the moon-orbit code, and the 12-18 census shows 8 moons per system with 18,763 unclassed. Find the raise, fix it at its cause (never a try/except around the draw), and decide with a Boss card whether 8 moons per system is wanted. It blocks a clean census.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 4 measured small fixes (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2125 (bug) The air stack warms worlds with sampled water by 7 K and puts 34 over 343 K**
  PR 7868's Earth-analog run: median +7 K with sampled water (Earth's own water is fine at 288.5 K), 34 worlds over 343 K (was 23), 273 failing the Class M mean (was 202). A cause in the water or humidity draw is likely (INFERRED); if it is overshoot, Class M piles into the hot end and the gain is smaller than the 114 Class M of the Earth analog (M, O and R before the classes H, O, P and R became part of M, GEN.2084). Find it before or just after PR 7868 merges.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 4 measured small fixes (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2126 A fiction setting: ideas with absurdity index 50 and over, off by default**
  Phase 7. The 8.2 pattern (per-material fictional-materials setting, ADM.144 to ADM.147) applied to life: strong Gaia as optimiser (60), seeding (65), acid blood (70), uplift (80), silicon rock-eater and methane animal (45 to 50). Setting off by default, with a visible "inspired by fiction" tag on every fiction-filled row. Nuclear life (90) and cosmic minds (94) never enter the generator.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 14 fiction setting and references (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2104.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **GEN.2127 Life cycles C0: measure and audit who feeds whom, before anything changes**
  Boss, 5:42 PM EST 12-21: does the generator model mutually beneficial life (oxygen makers, carbon dioxide makers feeding them)? Partly: one shared air and a poisoning drop (`generation/life._settle`), but the 35 reactions of `life_ledger.json` are read only by `tests/test_life_air.py`. Plan and findings: `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md` (section 5, slice C0). Build reports and a graph test only; no output changes. (1) Count worlds with two or more living classes and which pairs; the census does not store `life_living`, so store it or read it from the database. (2) Count how often `_settle` drops a class as poisoned and which class. (3) A read-only audit of the carbon, oxygen, nitrogen and sulfur flows the class rows imply. (4) The orphan report: reaction products no reaction eats (Cl-, Fe(OH)3, HCO3-, HS-, N2O, NH3, S, SO2) and inputs no reaction makes (H2, Fe2+, CO, C2H2, ClO4-, ClO2-, H2SO4, NH4+, NO2-). Reuse `life_ledger.json`, `life_supply.py`, `life_air.py`. Done: the four reports saved with real counts, a test that builds the species graph from the ledger, and stage times in HMS.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, now, beside whatever runs (docs/plan/unified-plan-2026-12-19.md, life cycles section). Prerequisites: none.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2128 Life cycles C1: close the ledger so every product has an eater and every input a maker**
  Slice C1 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. Data and tests only, no output change. An alias table for acid-base pairs of one species (NH3 with NH4+, HS- with H2S, HCO3- with CO2); the missing fermentation reactions (organic carbon to hydrogen, acetate and carbon dioxide) with their consumers (methanogens, acetotrophs, sulfate reducers); a registered abiotic supply in `life_supply.py` for every input nobody makes (ClO2- has none today); loss reactions or photolysis lifetimes for N2O and SO2. A test that every input has a producer or a named abiotic supply, and that open loops (iron, silicon, perchlorate) are named as open by design. The loader keeps refusing a reaction that does not balance an element or the charge. Stand-ins for new numbers go in GEN.725 with tier and tweak level.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, now (docs/plan/unified-plan-2026-12-19.md, life cycles section). Prerequisites: GEN.2127.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2129 Life cycles C2: gross and net carbon, the return flow of respiration and burial that depends on oxidant**
  Slice C2 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. Today only the net sink is computed (10 Tmol a year of burial against about 8,750 Tmol of production, so 99.9 percent is eaten and returned as a constant). Compute respiration of the production by the terminal acceptors the world has, in the order the free energy gives (oxygen, nitrate, Fe(III), sulfate, carbon dioxide; the repo's thermodynamic data), and make the buried share depend on exposure to oxidant, replacing the fixed Earth share and the fixed `anoxic_burial_share` (2 percent, a stand-in; bend that stand-in in place, no modifier on top). Carbon dioxide comes back from the eaten share. Changes output (carbon dioxide, oxygen, methane): one Class M meter before and after, an epoch with `--affects`, changed-file tests. Must not share a meter with the weathering changes, so it waits for GEN.2098, GEN.2099 and GEN.2039 and for the life gate. Earth is the test point, never a preset: a world with no Earth-like feature still balances.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, after the frozen-seas items and the life gate, before GEN.2094 (docs/plan/unified-plan-2026-12-19.md, life cycles section). Prerequisites: GEN.2128, GEN.2098, GEN.2099, GEN.2039, TEST.971.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2130 Life cycles C3: shared fuels, fermentation hydrogen and classes that start after their producer**
  Slice C3 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. (1) Classes on the same fuel share it by yield times affinity instead of counting the larger flux (`summed_methane_flux_mol_yr`, `anoxic_net_mol_yr`). (2) Fermentation hydrogen joins `h2_supply`. (3) Class 4a's energy follows the oxygen flux Class 1 makes, not a presence gate. (4) The start-after-producer rule that `_oxidant_at_start` and the oxygen-rise wait apply to oxygen becomes general: a class whose input is another class's output starts only after that class has begun and runs at the rate the product arrives (the ten reactions with the flux word `oxidant_supply` finally get code). A conservation check per body for carbon, nitrogen, sulfur and electrons fails the test when a flow does not close. Changes output (class shares, methane, hydrogen, which classes live): paired census, epoch, changed-file tests. Stand-in: fuel partition by yield (T6, L1).
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, after GEN.2129, before GEN.2094. Prerequisites: GEN.2129.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2131 Life cycles C4: nutrients limit production and burial (phosphorus, nitrogen, iron)**
  Slice C4 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. Phosphorus and nitrogen limit production and burial by Redfield stoichiometry (stand-in 106:16:1, T2); phosphorus recycling depends on ocean redox (the Alcott and COPSE feedback, second-hand sources, T3); a nitrogen-fixer guild beside the abiotic supply from lightning (the lightning-fixation study of the plan, section 3, T3). Reads `phosphorus_budget.py` (GEN.1367), which today does not reach `biogenic_oxygen.productivity`. Changes output (oxygen source, burial): paired census, epoch. Built after GEN.2094 because both act on burial and weathering and the climate coupling must be measured first (Boss widened it into 8.1 at 5:50 PM EST 12-21).
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, after GEN.2094. Prerequisites: GEN.2129, GEN.2094.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2132 Life cycles C5: loop signs, gain and the connectivity of each world's species graph**
  Slice C5 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. From the species graph and the history, report each loop's sign and gain, the graph's connectivity (the published measure of whether a biosphere regulates or fails) and whether the climate coupling stabilises or destabilises it. Bistability is allowed to show up and is reported, never forced (Boss, 12-19 rule for Gaia). This is the input the sign check of GEN.2094 asks for: GEN.2094 reads it instead of guessing. Reports and a stored per-world summary; no output change of its own.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, built with GEN.2094 (docs/plan/unified-plan-2026-12-19.md, life cycles section). Prerequisites: GEN.2129, GEN.2130.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2133 Life cycles C6: a trophic ladder from production and transfer efficiency**
  Slice C6 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. Grade of animals from production times the transfer efficiency per step (stand-in 0.10, range 0.05 to 0.2, T2) beside the existing complexity index. Low priority but in 8.1 (Boss, 5:50 PM EST 12-21). Output may change: a paired census and epoch if it does.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, last, with the final rebaseline. Prerequisites: GEN.2129.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2134 Headline of the life cycles: who feeds whom is computed, not assumed**
  Closes the plan of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`: the species graph comes from the reactions, one class's waste is another's food, the loops close or are named open, and the signs of the loops are an output. Not a lock by itself; it checks off when the slices below are done.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, closes the stack. Prerequisites: GEN.2127, GEN.2128, GEN.2129, GEN.2130, GEN.2131, GEN.2132, GEN.2133, UX.364, TEST.975.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

- [ ] **GEN.2135 Collision and crossing screen with rates: which bodies can reach which, how often and when**
  Merged item M4 (`reports/impact-orbit-merge-2026-12-21/merged-items.md`), with the flyby cross-section library of orbit item P5 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 3.1 and 4.4). One pure module (`collision_screen`), no draws and no stored value: (1) the orbit-crossing test by periapsis and apoapsis against every neighbour with the Hill extents the clearance ledger uses; (2) intrinsic and gravity-focused collision cross-sections and the rate from the number, size and orbits of the bodies; (3) the closest-approach sweep on a pair's Kepler segment (reuse `physics/closest_approach.py`: sweep, pair windows, curvature cap); (4) hard or soft and flyby or bound classification and the Li and Adams cross-section fit (stand-ins as printed, T1); (5) a cross-system node screen for a close wide pair (the node's pericentre against the sum of the two systems' reach, outer apoapsis plus Hill margins, re-run whenever elements change; generation's cross-star clearance GEN.1460 holds only at the stored epoch) and a predictability horizon, a pure function of the orbit regime and periods (regular hierarchical orbits to any horizon through the secular rates; chaotic or marginal orbits only to a few Lyapunov times, about 10 binary orbits in the Mudryk and Wu overlap example); (6) the close-approach classes by distance in Hill and Roche units (outside about 3 Hill radii nothing, inside a scattering encounter, inside the Roche limit disruption, inside the radii a collision); (7) a recheck of the field star-star collision arithmetic in the plan (about 6e-18 per star per year, T6) and the encounter screening radius from the Hill rule (GEN.109). Impactor choice at generation and the 8.3 orbital update use it unchanged. Reuse `irregular_population` intrinsic probability. Done: the module, tests on known pairs, stand-in rows registered in GEN.725 with tier and tweak level, wiring-register entry for built-ahead-of-reader.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2136 Apply a collision outcome to stored bodies, as one pure function (planet, belt, star and rogue branches)**
  Merged item M2 (`reports/impact-orbit-merge-2026-12-21/merged-items.md`), absorbing impact piece 8 (full outcome on the target), the moon and mantle-remnant outcomes of pieces 2 and 4, the star branch of orbit C4 and age fix F (merger-product age basis). `collision_outcome.resolve` has no caller today. Write `collision_apply`: it takes a `resolve` result and returns the new bodies and the event row, with no draws: mass, radius and density, core and magnetism, orbit shift and a freed impactor, existing moons and rings, air and ocean at giant size, spin and tilt, debris, molten restart time. Star branch (Boss decision, 6:37 PM EST 12-21): a stellar merger leaves a physics-led remnant, one rejuvenated star or a remnant chosen by mass (reuse `multistar.py` and `stored_trees.py` `effective_age_yr`, the existing `collision_outcome` default of momentum conserved), and each planet of both stars is re-resolved by its orbit as kept, ejected or swallowed. Merger products carry the right age basis, or the doc says they keep none (age fix F, `reports/body-ages-2026-12-21/body-ages-report.md` section 8). Done: function, tests on every branch, no stored value changes.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2137 A restricted three-body library: Jacobi constant, zero-velocity curve, L1 gate and rotating frame**
  Orbit item P3 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 4.6 and 6). A pure module shared by the diagram and the gravity layer: Jacobi constant, zero-velocity curve, the L1 gate (open when the planet's constant is below its L1 value), the rotating-frame transform. Tested against the five Lagrange points `static/systemgravity.js` already computes. Built ahead of its readers (GEN.2165, GEN.2166): wiring-register entry. No stored value changes.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2138 An orbit regime classifier for every planet and moon of a tree**
  Orbit item P1 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.2). `physics/orbit_regime.py`: a planet or moon to one of s_type, p_type, s_type_retrograde, co_orbital (tadpole, horseshoe), chaotic_band, marginal, hopper, free. It reads only the finished orbit, the tree and the existing limits (`orbits.holman_wiegert_*`, `trojans.stable`, `stability`, the Mardling and Aarseth margin), so nothing is rolled and no game rate appears; a retrograde planet exists only if a mechanism made the inclination (its share is an output of GEN.2153). Tests on Kepler-16b, alpha Centauri, nu Octantis and a trojan. Uses the calibrated edges of GEN.2139. Built ahead of its reader (GEN.2158).
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2139.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2139 Calibrate the retrograde stable edge and the chaotic band edge with an N-body sample**
  Orbit item P2 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 3.2 and 5). A sandbox N-body sample (REBOUND is fine as a calibration tool; production keeps its own integrator) of the retrograde S-type edge and of the lower edge `X_LOW` of the chaotic band; supplies the registered stand-in rows (retrograde edge factor about 1.5 to 2 times the prograde limit, T6; `X_LOW` 0.6 of the limit, T7). Folds in GEN.1437's chain items 1 and 2 rather than repeating them. Done: the sample and its numbers saved, stand-in rows registered with tier and tweak level.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2140 A wide-node history law: a seeded pericentre random walk over an age**
  Orbit item P4 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 3.1 and 4.3). `physics/wide_node_history.py`: for a node wider than about 1,000 AU (stand-in T2), the seeded pericentre random walk (the existing [R2166] diffusion law in `generation/place_terms.py`, relative dispersion 40 km/s, plus the galactic tide's secular term) over the system's age, returning the smallest pericentre reached and the time it was reached. Calibrated to the wide-binary planet-loss study of the orbit plan, section 3.1 (30 to 60 percent of Sun-like systems with a companion at 1,000 to 30,000 AU lose a planet in 10 Gyr, about a quarter have one driven into the star, about 20 percent are stripped) and the Jiang and Tremaine fit of the same walk. Pure and seeded by system seed and node id. Built ahead of its readers (GEN.2153, GEN.2161).
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, one PR each, no epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2141 One event record with a time: kinds, bodies, outcome numbers, one migration**
  Merged item M1 (`reports/impact-orbit-merge-2026-12-21/merged-items.md`), absorbing age fix C (event times), orbit C5 (kinds flyby, hop, secular_peak) and the stored future-collision time of an unstable pair. Extend `db/orbital_events.py` (done: writer, 96-bit ids; kinds collision, merger, split, ejection, capture, unbind, warning) with kinds impact, instability, flyby, hop and secular_peak, a time on the body-age clock, the bodies and the outcome numbers. The record that holds a predicted event (the fuse) carries its forecast basis, `integrated` to a horizon or `law` (a seeded law time), and the horizon time: the authority is a deterministic integration from the stored state and the stored time to the first event is its cache, replaced as the clock nears the horizon. The schema and loader come first, with no writers; the writers arrive with the items that make events (GEN.2143, GEN.2147, GEN.2151, GEN.2152, GEN.2153). Not checked yet: whether `orbital_events` can carry body-level formation-era events without a new table. One migration for this and GEN.2158 (migration numbers collide when lanes race: ask the coordinator for it). Done: schema, loader, unit-registry columns, fixture, tests.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 2 body clock and event record, one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: none.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2142 Body clock: a formation-relative age for every planet and moon (age fixes A and B)**
  Merged item M7 (`reports/impact-orbit-merge-2026-12-21/merged-items.md`) and age fixes A and B (`reports/body-ages-2026-12-21/body-ages-report.md` sections 7 and 8). Every body runs its clock from the star's birth today (`generation/planet.py:582`, `physics/star_age.of_body` returns `body.star.age`, about 80 direct `star.age` reads). Add a per-body formation delay (planets: the star's `disk_time_yr`, `physics/disk_truncation.py:62`, plus a rocky assembly time; moons: the planet's plus their own) and have `of_body` return star age minus it, or age since the body's last molten restart; route the direct reads through it. Store a birth age on moons: born with the planet, giant-impact moon (tens of Myr, molten start), captured moon (its window time); the tide and heat clock (`physics/moon_history.py:208, 273`) starts there and the number is kept in `body_history`. Start with young systems as the test (planets of a star under 100 Myr, about 10 to 60 percent younger than the star). Not checked: whether stored galaxies need regeneration, and how the air history's 10 kyr start interacts. Changes heat, decay, air history and surface age: paired census and epoch. It cannot share a thread with the Class M chain or air history work, so it waits until thread 12 is done.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 2 body clock and event record, one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2141.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2143 Time of late events: collisional debris belts, asteroid families and instabilities start from their event (age fix C)**
  Age fix C (`reports/body-ages-2026-12-21/body-ages-report.md` section 8) with the event record GEN.2141. Late events are drawn as chances or windows with no stored time (`physics/belt_origin.py:310-317`, asteroid families, instabilities), so their aftermath cannot be aged from the event. Store an event time on each and age the belt's grinding (`belt_ledger.belt_state`) from it; not traced yet: whether a collisional belt's grinding clock starts at the collision or at the star's birth. Captured irregular moons also store their capture time. Paired census and epoch with GEN.2142.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 2 body clock and event record, one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2141, GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2144 Cluster mates share an age; halo, bulge and globular populations form in short bursts (age fix D)**
  Age fix D (`reports/body-ages-2026-12-21/body-ages-report.md` sections 1 and 8). Cluster stars are drawn in a quarter-decade window around the component's age, each with its own age (`tuning.py:1329-1336`, `generation/open_clusters.py`), and bulge, halo, clusters and satellites draw uniformly in their window (`tuning.py:1339-1342`). Draw cluster stars at the component's age with a small spread and use short bursts for globular, halo and bulge populations. Not checked: whether stored galaxies need regeneration. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: any time after step 2 (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2145 Life starts from the body: when the surface and ocean settle, not at a flat 0.1 Gyr (age fix E)**
  Age fix E (`reports/body-ages-2026-12-21/body-ages-report.md` section 6). `physics/life_timeline.py` and `tuning.py:2623` start the wait for abiogenesis at `LIFE_START_AGE_GYR = 0.1` for every body. Start it when the body's own surface and ocean have settled (the air history already knows heat and the magma ocean), on the body clock of GEN.2142 and, after an impact, from the molten restart. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: any time after step 2 (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2146 Impacts no longer take the credit for the whole extinction curve (fix H)**
  Boss, 6:00 PM EST 12-21, fix H of the age thread. `impact_kill_share` credits impacts with the whole extinction curve: split the kills between impacts and flood basalt, and recheck the 10 km and 5 km impact rates. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: any time after step 2 (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2147 Giant impact, piece 1: one stored giant impact per rocky planet (mass ratio 0.02 to 0.5)**
  Boss, 6:12 PM EST 12-21 (card All four pieces), piece 1. `impact_spin.py` holds the chance today; store one giant impact per rocky planet, with the impactor's mass ratio (0.02 to 0.5), time and angle, as an M1 event row. Spin, tilt and moons read it instead of drawing their own. Theia is a test point, never a preset. Reuse `collision_outcome.resolve` through GEN.2136. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2136, GEN.2141, GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2148 Giant impact, piece 2: the moon comes from the event**
  Boss, 6:12 PM EST 12-21, piece 2. A giant-impact moon is built from the stored event: the disk fits need a read pass, the disk is mixed rock, the moon starts molten (restart on the body clock), and it pairs with the moon birth age of GEN.2142. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2147, GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2149 Giant impact, piece 3: the impactor's composition is mixed into the target**
  Boss, 6:12 PM EST 12-21, piece 3. The impactor is a generated object with its own composition; the target's composition after the event is the mass-weighted mix with the retained fraction, not an untouched copy. This is the base of the delivery items GEN.2154 to GEN.2156. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2147.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2150 Giant impact, piece 4: a dense mantle remnant (LLSVP hypothesis)**
  Boss, 6:12 PM EST 12-21, piece 4. A dense mantle remnant of the impactor, registered at the hypothesis tier (the Earth LLSVP idea), stored and read by interior structure. Needs pieces 1 and 3. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2147, GEN.2149.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2151 Impacts only from generated objects: the impactor comes from the small-body supply or a reservoir, rate from the supply**
  Boss, 6:18 PM EST 12-21 (card One linked rework, objects and fuses; it REPLACES the earlier fix G, an impact rate from each system's own small-body supply). An impact happens only when a generated actual object hits: an impactor chosen from the system's small-body supply, or made new from a reservoir (the comet cloud, an asteroid family), resolved by `collision_outcome.resolve`; the rate comes from the supply (the `irregular_population` law), not from `air_events.impact_rate_per_gyr`; the early flux follows the system's own disk and pairs with the body clock GEN.2142. Moon-moon impacts too. Uses the screen GEN.2135 and the event record GEN.2141; builds on GEN.2147. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2135, GEN.2136, GEN.2141, GEN.2147.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2152 Loss with a time: an unstable orbit is legal and stores when it collides, is thrown or driven in**
  Merged item M3 (`reports/impact-orbit-merge-2026-12-21/merged-items.md`), with the fuse half of Boss's 6:18 PM EST linked rework. Read the planet-spacing law in `generation/planet_architecture.py` first (only its docstring was read so far). Planet pairs whose orbits are unstable (`planet_architecture.py:223`, the Hill rejection in `generation/validation.py`) are no longer rejected outright: they are kept with a stored collision time and its forecast basis and horizon (integrated to the horizon for a regular orbit; past it, for a chaotic or marginal orbit, a seeded law time marked `law`), before or after the system's age, written as an M1 event; a pair whose time falls inside the age collides at that time (through GEN.2136), the rest are shown with a future collision time. One path through the existing loss machinery (`planet_architecture.Loss`, `ejection_events`, `rogue_kick`) shared with the wide-node trigger of GEN.2153. Moon-moon too. Assumed yes (Boss, 6:15 PM EST 12-21): unstable orbits that survive the age may be shown with a future collision time. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2135, GEN.2141, GEN.2142, GEN.2151.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2153 Wire the wide-node history into the generator: planets of a wide pair are thrown, driven in or stripped with a time**
  Orbit items P6 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 4.3 and 7). For each node wider than about 1,000 AU, run GEN.2140's walk; if the pericentre fell inside the stability limit of a star's planetary system (Holman and Wiegert with the new eccentricity, or the Kozai screen) the outermost planets go through the loss machinery of GEN.2152: thrown, driven into the star or left eccentric, each with a time-stamped event. Acts on every star of the pair (GEN.332 builds planets for each). Retrograde planets come only from a mechanism. The first number the census must report is the share of stored systems it touches. Calibration target in GEN.2140. A second locked census and epoch of its own, apart from GEN.2152 (it changes only wide-companion systems), before the final census (thread 14).
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3b generation, locked, wide-node history as its own paired census (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2140, GEN.2141, GEN.2152, GEN.2138.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2154 Impact delivery: an impact adds elements and life chemicals the planet did not have (oxygen, carbon, nitrogen, sulfur, phosphorus, organics)**
  Boss, 6:25 PM EST 12-21 (impact delivery, piece 5, with his message in the project thread that evening): there should be code so that an impact can change a planet's composition and add elements such as oxygen or carbon that it otherwise might not have, and even life chemicals. Delivery comes from the impactor's own composition (GEN.2149), replacing `impact_history` `VENEER_VOLATILES` and `surface_pressure.impact_inventory`: the target gains the retained share of the impactor's elements, volatiles and organics (amino acids, nucleobases and the like at a registered tier), including elements the target had none of. Stored on each impact event. Reuse the composition model and `life_supply.py`. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 4 delivery of elements and organics, after the giant impact and objects steps (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2149, GEN.2151, GEN.2157.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2155 Impact retention and loss: what survives the hit, including organics, and the oxidation shift**
  Boss, 6:25 PM EST 12-21, delivery piece 6. The share of the impactor's material kept against vaporised, stripped or lost to space as a function of impact speed, angle, size and the target's gravity and air; the survival of organics through the heating; the shift of the target's oxidation state from iron and oxygen delivered. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 4 delivery of elements and organics (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2154.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2156 Impact delivery feeds the air, the volatile budget, the life supply and abiogenesis**
  Boss, 6:25 PM EST 12-21, delivery piece 7. The delivered volatiles go into the air and volatile inputs of the air history, the delivered organics and phosphorus into `life_supply.py` and the abiogenesis inputs, each stored on the impact event so a page can say what an impact brought. Uses the closed ledger of GEN.2128. Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 4 delivery of elements and organics (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2155, GEN.2128.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2157 Apply the giant-impact outcome to the stored target: the body is made again after the hit (impact piece 8)**
  Boss, 6:26 PM EST 12-21, piece 8: full outcome on the target through `collision_outcome.resolve` and GEN.2136, applied at generation: new mass, radius and density, core and magnetism, orbit shift and a freed impactor, existing moons and rings, air and ocean at giant size, and the body re-made after the impact (`refinish_rocky`, clock from GEN.2142 and a molten restart). Census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked; giant impact and impacts from objects with the planet-spacing fuses share one paired census and epoch (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2136, GEN.2147, GEN.2142.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2158 Store and show the orbit regime, the hopper era and the chaotic zone (orbit items P7 and M5)**
  Merged item M5 and orbit item P7 (`reports/multistar-orbits-2026-12-21/plan.md`, sections 4.2, 4.7 and 6). `planets.orbit_regime` (enum, with `marginal` carrying a stored collision time from GEN.2152), page text, flavor gate, and the hopper era (a planet thrown out of one star of a close wide pair on its way out or into the other star; no steady two-star orbit is drawn). GEN.1437's chain items 3 to 5 (chaotic zone, era, flux swing over several stars) belong here or beside it. Shares the migration of GEN.2141. Census and epoch before the final census.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3b, with the wide-node history (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2138, GEN.2141, GEN.2152.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2168 Headline of the body clock and impacts: every body ages from its own formation and every impact is a generated event**
  Closes the plan of `reports/impact-orbit-merge-2026-12-21/merged-items.md`: bodies run on a formation-relative clock, late events and impacts are stored events with a time and an outcome, giant impacts and delivery of elements and organics change composition, and wide pairs have a history. Not a lock by itself.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: closes the stack (docs/plan/unified-plan-2026-12-19.md, orbits section). Prerequisites: GEN.2141, GEN.2142, GEN.2143, GEN.2144, GEN.2145, GEN.2146, GEN.2147, GEN.2148, GEN.2149, GEN.2150, GEN.2151, GEN.2152, GEN.2153, GEN.2154, GEN.2155, GEN.2156, GEN.2157, GEN.2158.
  Filed by the coordinator (Boss, 12-21, 5:49 PM to 6:37 PM EST: age fixes, impact rework and delivery approved for 8.1; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2159 Orbital update C1: the perturbed pass with analytic perturber tracks and the tiered span rule**
  Orbit item C1 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.1), extending GEN.343. The stars are bodies of the pass as well as the planets (Boss, "A and B", 6:46 PM EST 12-21: solve the stars' own orbits too): a stable hierarchy far from its limits stays on its Kepler nodes (tier 0), but a marginal triple or quadruple (inside the margin of `hierarchy_stability`, or a Kozai-flagged triple) is integrated as N bodies with the planets as test particles about them. Four tiers by span against timescale: clockwork (today's two-body steps, the default), secular rates, the perturbed pass (an integrator carrying only the planets and moons of the system, with the companion, node star or flyby star on its Kepler or hyperbola track, back-reaction only under about 100 times the planet's mass), and encounter resolution. Deterministic: random parts from a stream seeded by system seed, node id and epoch index. Stand-ins: tier-1 trigger 1 percent of the secular time (T5), integrator tolerance (T5). Version 8.3, after the 8.1 close and the GEN.105 core.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2135, GEN.2137.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2160 Orbital update C2: encounter finding and resolution stages in the orbit job**
  Orbit item C2 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.5), extending GEN.290, GEN.344, GEN.291 and GEN.346. Two stages after the galactic one in `cli/orbits.py`: Finding encounters (segments swept pairwise against the neighbour list by `closest_approach.chunks`, pending rows) and Perturbed systems (tiers 1 to 3 on flagged systems, under the memory and load gate and the fair-share scheduler, with real counts on the bar: systems screened, flagged, integrated, events written). Tier 3 integrates both systems' stars and planets through a pass between unrelated systems as one group, classified hard or soft by binding energy against the pass energy, so a pass can ionise a wide pair, harden a close one, exchange a star or leave both untouched; the same group integration covers the planets of the two stars of a close wide pair meeting each other (the cross-system node screen of GEN.2135 flags them). Row ceiling PERF.103 applies by table.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2159, GEN.2135, GEN.2136, GEN.2141.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2161 Orbital update C3a: tier-1 secular rates stored on the node rows (stored periapsis and node rates)**
  Orbit item C3a (`reports/multistar-orbits-2026-12-21/plan.md`, sections 4.5 and 11). Stored `arg_periapsis_rate` and `node_rate` for tree nodes (apsidal and nodal precession from the third body, relativity and tides: `star_pair_tides.py` holds the formulas), Kozai for flagged triples, and the tier-1 secular step for flagged bodies, advanced for every tree whose span is long enough. `advance_orbital_phases` keeps its mean-anomaly rule. The wide-node drift is GEN.2170.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2159, GEN.2141, GEN.2158.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2162 Orbital update C4: stellar collisions and mergers, and the fate of both stars' planets**
  Orbit item C4 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.4), extending GEN.346 to stars: node pericentre contact, flyby collisions, the merged tree. Decided (Boss, card 6:37 PM EST 12-21): a stellar merger leaves a physics-led remnant (one rejuvenated star or a remnant by mass), and each planet of both stars is re-resolved by its orbit as kept, ejected or swallowed. Uses the star branch of GEN.2136, so it is not blocked.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2159, GEN.2136, GEN.2152.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2163 Orbital update C5: event kinds flyby, hop and secular_peak written by the update, and the last-events admin view**
  Orbit item C5 (`reports/multistar-orbits-2026-12-21/plan.md`), extending GEN.347. The update writes the new event kinds of GEN.2141 with their times, and the admin view lists the last events.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2141, GEN.2160.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2164 Diagram D1: an orbit-model interface (kepler, node, trojan arc, path) with samples drawn and interpolated in the browser**
  Orbit item D1 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.6). Replace "a scene body is a Kepler ellipse" with an `orbit_model` on each scene body: `kepler`, `node`, `trojan_arc` (as now) and `path` (precomputed samples of time, position and velocity from the same integration as the update, drawn as a polyline and interpolated by cubic Hermite). `body_positions.py` and `orbitpositions.js` stay twins, checked by `tests/test_js_unit.py`; `web/maps/systemmap.py` dispatches on the model. Needs the path samples of the engine, so 8.3 (the plan allowed it with P7 or at the start of 8.3; filed 8.3 because the samples come from the update).
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 diagram. Prerequisites: GEN.2138, GEN.2159.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2165 Diagram D2: a pair-frame scene and a forbidden-region layer**
  Orbit item D2 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.6). A linear scene about a node, co-rotating with the pair, where horseshoes, tadpoles, loops and hops are readable (the honest picture of any figure-8 shape, labelled as a rotating-frame shape; a planet cannot fly the three-equal-mass figure-8), and the Jacobi zero-velocity curve and the L1 gate drawn in the gravity layer beside the Lagrange points. A separate linear scene, not a mode of the log radial one.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 diagram. Prerequisites: GEN.2137, GEN.2164.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2166 Diagram D3: a forecast overlay, a predicted star pass or planet collision with its time and distance beside past events**
  Orbit item D3 and merged item M6 (`reports/multistar-orbits-2026-12-21/plan.md`, section 4.6; `reports/impact-orbit-merge-2026-12-21/merged-items.md`). One overlay shows a predicted star pass (a dashed hyperbola with closest-approach time and distance) and a predicted planet collision from a stored fuse the same way, beside the records of past events and MAP.192's "what moved", plus regime labels in the marker's popup, event markers on the time control and a jump-to-next-event button that reads the forecast endpoint of GEN.2169. A collision shown there is a preview only and never changes the stored world (Boss, 6:45 PM EST 12-21). Durations in HMS.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 diagram. Prerequisites: GEN.2160, GEN.2138, GEN.2158, GEN.2169.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2167 Co-orbital planets: horseshoe and quasi-satellite beyond the whole-planet trojans (optional, last)**
  Orbit item P8 (`reports/multistar-orbits-2026-12-21/plan.md`). Optional and low value: horseshoe and quasi-satellite orbits for planets (not stars: a star pair has no stable L4 or L5), beyond the existing whole-planet trojans in `trojans.py`.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3, last. Prerequisites: GEN.2138.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2169 One forward run for the update and the time-forward view, with a forecast endpoint (engine item C6)**
  Section 10 of `reports/multistar-orbits-2026-12-21/plan.md` (addendum, Boss 6:45 PM EST 12-21: a planet that gets close to another star or planet in a multi-star system is handled in the real-time orbital update and when time is run forward in the system view; stable orbits can still have a fluke close approach; the systems that travel with each star of a close wide pair are checked against each other). One `forward_run(system, from, to)` (the perturbed pass, tier 2 of GEN.2159) serves both the monthly update and the view's time control (`orbitclock.js`, up to 100 years per second, which only calls `positionsAt` today). For a flagged system the view asks a forecast endpoint for path samples and event markers over a window, prefetches ahead of the clock and can jump to the next event; unflagged systems stay on the cheap Kepler path. The close-approach classes (distance in Hill and Roche units) end in `collision_outcome.resolve` applied by GEN.2136; an unbound body becomes a rogue row, kept and never deleted; capture by the other star only where a disk or a three-body energy loss allows it. Determinism: the authority is the integration from the stored state (the compiled stepper, fixed arithmetic), and the stored time to the first event is a cache of it to a horizon, a seeded law time marked `law` beyond it that the integration replaces as the clock nears the horizon. Boss asked whether the computer can solve ahead for star-star and star-planet collisions and answered "A and B" (solve the stars' own orbits too, and predict collisions ahead; his first question was cut off): yes for regular orbits to any horizon, for chaotic orbits only to a few Lyapunov times. Decided (Boss, card 6:45 PM EST 12-21, "Preview only"): a collision seen when running time forward in the system view does NOT change the stored world; the view is a preview and stored bodies change only when the real update clock passes the event. Boss said "sensor view"; read as the system view's time control, since the Sensor record is a per-object picture.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine, with GEN.2159. Prerequisites: GEN.2159, GEN.2141, GEN.2152, GEN.2136.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2170 Orbital update C3b: wide-node drift forward in time (galactic tide and passing stars)**
  Orbit item C3b (`reports/multistar-orbits-2026-12-21/plan.md`, section 11, point 3). The wide node's own drift, the galactic tide plus passing stars, advanced forward in time for nodes wider than about 1,000 AU from the law of GEN.2140, so a pair's pericentre can fall and trigger the close-approach path of GEN.2169. Uses the classification of GEN.2135.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 engine. Prerequisites: GEN.2159, GEN.2140, GEN.2141.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2171 Cluster dynamics: design only, many stars bound together as an N-body system (engine item C7)**
  Orbit item C7 (`reports/multistar-orbits-2026-12-21/plan.md`, section 11, point 5). Not part of the orbital update plan: the galactic stage treats a cluster's stars as separate points in the smooth potential and `cluster_stripping` and `cluster_unbinding` handle the loss at generation. Solving a cluster as an N-body system (thousands of bodies, an open cluster's birth phase) is a different cost class: write the design note first, no code. Recommended separate item after 8.3.
  Version later. Owner (TODO, 2026-12-21): unassigned. Plan order: after 8.3. Prerequisites: GEN.2159.
  Filed by the coordinator (Boss, 6:33 PM EST 12-21, card option 1: the multi-star engine and its diagram overlay are 8.3; the merged list is reports/impact-orbit-merge-2026-12-21/merged-items.md).

- [ ] **GEN.2172 Light series library: minimum, mean and maximum flux per star, time over or under thresholds, and the shadow record (L1)**
  Orbit item L1 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12; Boss, 6:48 PM EST 12-21: a planet that comes too close to another star can lose its life, melt its oceans or change its climate, and a moon in its planet's shadow gets no light). Pure and lock-free: `physics/light_series.py`, for a stage's elements or a sampled path from the forward run it returns the minimum, mean and maximum total flux, each star's share, the time above and below named thresholds (the runaway-greenhouse flux of `orbits.KOPPARAPU_*`, the freezing and life limits the habitability code already has) and the eclipse and shadow record by geometry (a moon's shadow share through the year, eclipse seasons where its orbit plane crosses the sun line, the longest dark span; this is the pure part of GEN.2176). Reuse `radiation_field` (GEN.1441), `eclipses` (GEN.1462) and `daylight` (`parent_shadow_share`, `shadow_share_at`, `longest_eclipse_hours`); `insolation.flux_variation` (GEN.148) becomes derived from the series. Tests: a lone star gives today's value, a companion at 50 AU reproduces `insolation.companion_swing`, a pass at 0.5 AU gives the closed-form flux. Built ahead of its readers: wiring-register entry.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 1 pure libraries, with GEN.2135 to GEN.2140. Prerequisites: none.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).

- [ ] **GEN.2173 Orbit stages stored on each body: from an age to an age, one set of elements, the regime and the event that began it (L2)**
  Orbit item L2 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12). A body's history becomes a list of stages written by the events of GEN.2141 and the fuses of GEN.2152 (an instability, a flyby, a hop, a secular peak, an impact that moved the orbit), each with the regime of GEN.2138. A body that never changes has one stage, so lone stars do not move. Locks stored output: paired census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked, after the event record and the fuses. Prerequisites: GEN.2141, GEN.2142, GEN.2152, GEN.2172.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).

- [ ] **GEN.2174 Climate and life response by orbit stage: air history, runaway loss, nightside collapse and the life age read the light series (L3)**
  Orbit item L3 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12, point 3). The air history and the life clock read light by age as luminosity times the stage's flux factor: an excursion shorter than the response time of the body's oceans and ice moves temperature by its time-mean, a longer one by its full value (stand-in with L3: ocean and ice response times, mixed-layer ocean years, deep ocean about 1,000 years, ice sheets tens of thousands, T6, tweak L3). Flux over the runaway threshold for longer than the loss time takes the oceans through `runaway_history.loss_kg`; flux under the freezing limit for longer than the ice response time starts the snowball path the air history already has; flux beyond the life limits for longer than the organism tolerance ends the life age through the age-ending rule of GEN.1746 (30 percent of species). A moon with a long shadow span goes through `nightside_collapse` as its dark spell. Paired census (hot-ocean, frozen and life-age counts for multi-star systems); the Class M meter must not share a thread with it.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3b generation, locked, after GEN.2173 and the air history thread. Prerequisites: GEN.2173, GEN.2097.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).

- [ ] **GEN.2175 Live light readout and stage markers in the time-forward view (L4)**
  Orbit item L4 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12, point 4). When the forward run (GEN.2169) passes another star near a planet, the series uses the sampled positions, so the flux at the closest point (a G star at 5 AU gives about 4 percent of the Sun's flux at 1 AU, at 0.5 AU 400 percent) and its duration are real numbers. The view shows them as a live readout and stage markers beside the markers of GEN.2166, preview only (Boss, 6:45 PM EST 12-21: nothing changes in the stored world until the real clock passes the event). Durations in HMS.
  Version 8.3. Owner (TODO, 2026-12-21): unassigned. Plan order: 8.3 diagram. Prerequisites: GEN.2169, GEN.2166, GEN.2172.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).

- [ ] **GEN.2176 A moon's shadow behind its planet as a stored annual curve with the longest dark span (L5)**
  Orbit item L5 (`reports/multistar-orbits-2026-12-21/plan.md`, section 12, point 5). The yearly shadow share (`daylight.parent_shadow_share`) becomes a stored annual curve, the shadow share by season and the longest dark span, generated from the moon's orbit and the planet's tilt; the climate reads the dark spell with thermal inertia (it matters for a moon with a thin air, which freezes out, not for one with a thick air). The pure part is in GEN.2172; this is the stored curve, which rides with GEN.2173. Paired census and epoch.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: step 3 generation, locked, with GEN.2173. Prerequisites: GEN.2172, GEN.2173.
  Filed by the coordinator (Boss, 6:48 PM EST 12-21: take light at each orbital stage into account; plan section 12 of reports/multistar-orbits-2026-12-21/plan.md).

## PERF: Speed, caching, bulk generation and parallel work

- [ ] **PERF.35 An interval or chunk ledger for untouched sectors once block-first backfill lands**
  Replace the one-`sector_stats`-row-per-visited-cell ledger of
  untouched sectors with an interval or chunk ledger once GEN.42's
  block-first draw lands; at 24 billion cells the ledger is 24 billion
  rows.
  Owner: unassigned (was Lane 15) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: GEN.309.
  Design: [docs/design/generation/sampling-backfill-and-resume.md](design/generation/sampling-backfill-and-resume.md)
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy fill).

- [ ] **PERF.134 The admin page shows the tile cache and can clear it: tiles per level, bytes, built and visited counts, the build queue, and clear and build-now actions**
  Boss, 2026-10-17, 4:31 PM EDT: "for 8.2 I want to add robust tile
  caching, so that we build out not only the initial galactic view but
  all the normal zoom levels for that view that we can compress and
  serve up to the client immediately on request. Basically I want to
  build out tiles for the first several zoom levels and then I want to
  build it so that system is proactive and when the user visits and zoom
  level it builds and caches all the surrounding tiles and the next zoom
  levels. Then it keeps them until the data changes." What exists (read
  from main, 2026-10-17): `web/lib/tilecache.py` keeps packed tiles on
  disk (`<cache dir>/<db>/<generation>/<tile>.bin`, the PGT1 format of
  `tilepack.py`), answers `/galaxy/tiles` by joining stored bytes, and
  keeps stage and window payloads the same way; freshness is the content
  stamp plus `GET /api/galaxy/changes` (the `modified_at` columns, so
  only the changed tiles are deleted, and a change that cannot be pinned
  to tiles starts a new generation); `prune` deletes the least recently
  written files above `tile_cache.max_mb`; the browser keeps its own
  copy in IndexedDB (MAP.158); `web/warmup.py` warms only the opening
  view's tiles and the galaxy stage; Apache compresses each response at
  send time; the admin health block shows where the cache lives and its
  size. Done: the admin page lists, per database, the tiles per zoom
  level (built ahead and built on a visit), the bytes in each stored
  form, the hit rate since the last restart, the waiting and running
  background builds, and the cache's age by generation; an admin can
  clear the whole cache, one level or one database, and start the build
  of the first levels now, each through the command of PERF.130 and with
  the confirmation the other admin actions use; the actions are in the
  admin log; a test per action. Owner: unassigned (was Lane 12) (proposed).
  Prerequisites: none. Related: PERF.134, PERF.130,
  PERF.133.
  Cut order (Boss, 2026-10-17, 6:48 PM EDT, MAP.250, Decided): the tiles
  stored here are built with halo and satellite-galaxy stars ranked
  below every other star, so a budget cut removes them first; landing
  that rule bumps the tile cache stamp and the cached tiles are rebuilt
  once. The galaxy map lag Boss reported at the same time is MAP.249; if
  its cause is the missing cache, this item is brought forward.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): "brought
  forward" is superseded by Boss's card on MAP.249 (2026-10-18, about
  8:54 AM EDT): the tile cache work follows MAP.249's payload cut (about
  2 MB a view).
  Merged with PERF.139 and PERF.133 (Lane 12, #2316, release 8.0.1853,
  reported 12:10 PM EDT 2026-10-21 as the lane reported; no epoch): the
  admin cache view shows used and budget per kind against
  `cache.max_mb`; PERF.139's own "admin page shows the budget" line
  moves here (Lane 12 did the key and the pruning, not the admin view).
  Owner: the admin redesign thread (Boss, 2026-10-21, 6:01 PM EDT;
  thread 'Admin pages redesign (2026-10-21)'). This replaces any earlier
  owner line on this item (it was Lane 12's, free; Lane 12 confirmed 6:02
  PM EDT as the lane reported).
  Sky cache (Lane 21, VIEW.31) (12:25 AM EST on 2026-11-05): The clear
  action must also call web/lib/skycache.clear() beside the node clear
  (VIEW.31 added the system sky disk cache; no admin tile-cache clear
  exists yet).
  Folded in (2026-11-07, Boss approved the TODO plan): PERF.129 Robust tile caching: the first zoom levels built ahead, tiles stored compressed, built proactively around every visit, kept until the data changes.

- [ ] **PERF.162 Member-tree drawing is 53 percent of a band unit, and speeding it changes values, so it needs a generator epoch and Boss's word**
  Found by the Performance lane in PERF.146 (relayed 7:31 PM EDT
  2026-10-22 as the lane's clock reads), measured at release 8.0.1930
  with 'planetgen benchmark --suite --size small' on a galaxy of 3.1M
  phenomena; filed by the TODO thread. Reproducer: that command, or the
  single step with --steps; fails on main, every run. Kind: cost that
  changes values. Measured: drawing the member trees is 53 percent of a
  band unit. Any speed-up changes the drawn values, so it needs a new
  generator epoch (the next free one, ask the TODO thread) and Boss's
  word before it starts. Do: put the question to Boss with the measured
  figures; if he agrees, change the draw and stamp the epoch. Done:
  Boss's answer is recorded on this item; if yes, the faster draw is
  merged with its epoch. Owner: Performance (proposed by the TODO
  thread, because the lane found it and PERF.146 lives there; the
  coordinator can move it).
  Decided (Boss, 12:27 PM EDT 2026-10-23 (cards, relayed by the
  coordinator)): not in 8.1, option 1. The member-tree draw stays as it
  is; the item moves to the version 'later' page, phase 3, and waits
  there with its measured figures (53 percent of a band unit) until Boss
  asks for it. Needs a generator epoch when built.
  Prerequisites: none. Related: PERF.146.

- [ ] **PERF.166 The mean-system-mass lookup bisects per age (0.2 ms each); a faster form changes the last bits and needs an epoch and Boss's word (bug)**
  Found by the Performance lane in PERF.163 (merged as #2576, relayed
  10:25 PM EDT 2026-10-22 as the lane reported); Boss's live observation
  of the 264 s plan stage, so a bug. PERF.163 raised the
  mean-system-mass cache from 512 to 65,536 ages (a plan asks for about
  22,000); `plan --mass 4e9` fell from about 2 minutes (8.0.1960) to
  about 30 s after PERF.146 and about 25 s now, and the plan log ends
  with a step table. The per-age bisection in the mean-system-mass
  lookup costs 0.2 ms per age and 22,000 ages are asked for; replacing
  it with a closed form or an interpolation table would change the last
  bits of the result, so it changes generated values and needs a
  generator epoch (numbered at merge) and Boss's word, and goes to a
  later version unless he says otherwise. Do: measure what the bisection
  costs now (the lane's table says it is small after the cache fix), and
  only if it is worth it, design the replacement with the error bound
  stated and the golden outputs re-baselined. Done: either the measured
  cost is on this item and Boss agrees to leave it, or the replacement
  is merged with its epoch. Owner: none for now (needs Boss's word;
  pool).
  Decided (Boss, 12:27 PM EDT 2026-10-23 (cards, relayed by the
  coordinator)): leave it, option 1. No epoch is spent; the item moves
  to the version 'later' page, phase 3, and is built only if a later
  measurement after PERF.165 shows the saving is worth an epoch.
  Prerequisites: none. Related: PERF.163, PERF.165.

- [ ] **PERF.197 Carry out the object timing decision: show the records with a test, or delete the recording, the tables, the migration and the fingerprint entry (G5, step 2)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). Do what PERF.196 decided: either a reader on the run page and
  `planetgen stats` with a test, or the recording, the two tables, a
  migration dropping them and the db/fingerprint.py entry gone (no
  shim). Done: as decided, tests green. Version 8.9, phase 2. Owner: Aux
  16. Rules: no backward-compat shims; every number has a unit or scale
  (GEN.772); a changed generated value carries `tests.golden_update
  --reason ... --affects <stage>` and the next epoch; tests are
  `scripts/test.py changed --resume`.
  PERF.196 decided by Sources 2 (report
  reports/perf196-object-timing-decision-2026-10-31.md) (2026-10-31 2:05
  PM EDT): SHOW the stats table, STOP the samples table. Recording costs
  1.9 microseconds an object, about 42 microseconds a system (0.004
  percent of the 1.1 s mean), so cost is no reason to stop. Correction
  to the audit: object_timing_stats is read (type_means, served as
  object_types in the admin generation-stats API) but the Stats page
  drops it; run_totals has no caller outside tests;
  object_timing_samples has no reader. Part (a), lock-free: a "Seconds
  per object" table by kind on the Stats page and the same for one run
  on the run page, with a test (this is what Boss asked for on 10-14).
  Part (b), lock work: delete the sample recording, its table, the
  column_units and fingerprint entries and add a migration dropping it;
  rides a train. Owner Sources 2.
  Part (a) merged as #4529 (Sources 2, as the lane reported) (2026-10-31
  2:15 PM EDT): the admin Stats page has a "Seconds per object" table
  (objects timed, mean, fastest, slowest, share of all object time per
  kind) over every saved run; the generation-stats API field
  object_types is now a list of rows; the run_totals register line is
  gone. No migration, output unchanged. The item stays open for part
  (b), the lock work (drop the sample recording, its table, column_units
  and fingerprint entries, migration), which Sources 2 is building.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.2 to 8.9 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): not a foundation of anything; it fits generating
  anywhere and takes load off 8.2.
  Prerequisites: none. Related: PERF.197.
  Also covers (duplicate) (2026-11-07, Boss approved the TODO plan): PERF.195 Generation timing records are shown or no longer recorded: object_timing_stats and object_timing_samples (G5). Its Done line: either a reader with a test, or the recording, the tables and the fingerprint entry gone.

- [ ] **PERF.204 An admin setting (off by default, never automatic) lets an admin's visit to an uncharted cell queue a one-sector generation run, and the page says queued (the later option 2 of PERF.149 rule 2)**
  Boss (1:19 PM EDT 2026-10-29), asked by Lane 15 what a visit to an
  uncharted sector should do: "Just 1 with the option for 2": do
  option 1 now (PERF.149: tests that a visit
  generates and queues nothing, and remove the dead in-request entry
  point), and keep option 2 open for later: an admin who opens an
  uncharted cell gets a one-sector run queued by itself and the page
  shows "queued" (today the admin gets a Generate button that starts a
  run). Do: when Boss asks for it, the admin visit queues a one-sector
  run through the wrapper, once per cell (no second queue entry while
  one is waiting), the page shows queued and then opens the sector when
  the run finishes; visitors who are not admins still queue nothing.
  Status (Lane 15, 2026-11-09, reports/perf136-rogue-cost-2026-11-09.md): rogues are already on by default (the Rogues dial Auto means Normal) and their moons have no switch. On a 12-system sector a system costs about 2.0 s to generate and save and a rogue about 0.27 s; Normal (60 rogues) adds 16.6 s, about 67 percent on top of the systems, Few adds 43 percent, Many 150 percent; moons are about 23 percent of the top-up at Normal. Not measured: the tile build, a large galaxy, storage. No default changed. Options for Boss: keep Normal, make Few the Auto default, leave it to --rogues.
  Boss decision (5:26 PM EST on 2026-11-09): option 2, Auto means Few; built as GEN.1506 (on main since Train 23, 2:19 PM EST on 2026-11-11).
  Version 8.9. Owner: none yet (Lane 15 is the natural owner); follows
  PERF.149.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.2 to 8.9 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): not a foundation of anything; it fits generating
  anywhere and takes load off 8.2.
  Decided (Boss, 10:55 AM EST on 2026-11-07, option 1 with a condition): after production starts, and it is an admin setting that is off by default and never automatic.
  Prerequisites: none. Related: PERF.149.

- [ ] **DB.42 Repair the galaxy from an archive: `repair-db --from-archive` uses the parity part of a backup when the live parity file is missing or damaged**
  Boss (2:00 PM EDT): "we also have to build a way to use that data so
  build that out and let's make this targetted for v9.0 so incorporate
  the chain for these (restore / repair using backups) with that due
  date. Settings page is v8.1". Target 8.9 (the backups and repair
  chain, umbrella ADM.91); the settings page and the settings backups
  stay in 8.1 (ADM.83 to ADM.85). All backup pieces are parts of one
  `.tar.bz2` archive (ADM.87); retention is `settings.backups_kept`
  (default 20, 1 to 200). The galaxy database itself is not in the
  archive (too large; it can be regenerated from the seed, DB.17, and
  repaired from parity, DB.9). `repair-db` of DB.9 reads the live parity
  file; with `--from-archive ARCHIVE` (or the choice on the repair page)
  it reads the archive's parity part instead when the live file is
  missing, damaged or newer than the damage. It applies the stale-record
  decision table against the live database, rebuilds every damaged
  sector it can, and lists the sectors it cannot repair (a stale record,
  more than m members of a group lost) for the seed regeneration of
  DB.17, with a report of what came from which source. Done: tests on a
  copy of a small galaxy: the live parity file deleted and the damage
  repaired from the archive, a group that lost too many members listed
  and handed to DB.17, and a stale archive recompute that does not
  damage a healthy sector.
  Prerequisites: DB.17. Related: DB.9, DB.17, ADM.91.

- [ ] **DB.57 The update records what it moved: a replace-each-run table of previous and new positions**
  Split from MAP.192 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). The advance step writes one row
  per object it moved (table, uid, previous and new position, epoch
  before and after) into a table that the next update replaces, bounded
  by the run's row ceiling (PERF.103). Lane 11 places the revision. Done:
  after an update the table lists exactly the objects counted as moved,
  a second update replaces it, and a test on a small galaxy checks both.
  Prerequisites: GEN.212. Related: MAP.216.

- [ ] **DB.74 One generic insert and load driven by the column list, one registry of kind tables, and the shared core table with three profile tables**
  Part of the unified orbited-body chain (GEN.550; design note
  docs/design/architecture/mass-object-class.md, decided: Boss's cards, as the
  coordinator relayed with the wake times converted: E2 tapped
  'Representability floor' at 11:46 PM EDT; E1 typed 'ok, I approve in
  the hybrid approach you outlined, let it to TODO and ship to into the
  plan' in the unified star-like objects thread at 11:48 PM EDT; E3
  tapped 'Inside host chain' at 11:48 PM EDT; E4 tapped 'Plan only' at
  11:49 PM EDT; the object-ID card 'IDs stay stable' at 11:49 PM EDT
  (2026-10-17)). Owners follow Boss's card D7 (Lane 14 chain and classes,
  Lane 11 storage). U11a of the design (card D1, option 2, and E1). Today
  ten insert functions of 558 lines (`store.py`: star 60, planet 37,
  moon 34, belt 58, comet 64, black hole 85, neutron star 65, rogue
  planet 41, interstellar comet 49, asteroid field 65) and the same list
  of kind tables written out 22 times in 9 files for `rogue_planets`
  alone (`store.py` seven times, `query.py`, `edits.py`,
  `fingerprint.py`, `point_columns.py`, `sector_paths.py`, `api/ids.py`,
  `cli/orbits.py`, `web/lib/slowpages.py`); the ten kind tables take 910
  lines of `schema.sql` with 518 column declarations, 274 of them in 49
  columns that three or more tables share. Do: one shared core table
  (the 49 shared columns once) plus three profile tables (stellar,
  planetary, small body) joined to it, one generic insert and load
  driven by the column list, one registry of kind tables replacing the
  per-site lists. The revision is the one 8.4 revision that DB.73 and
  DB.67 to DB.71 share. Done: every kind stores and loads through the
  generic path, the per-site lists are gone, `schema.sql`, `models.py`
  and the migration test are updated. Owner: unassigned (was Lane 11) (Boss's card D7),
  8.4 phase 1, with DB.73. Lane 11's plan (the coordinator, relayed
  11:23 AM EDT 2026-10-22 as the lane's clock reads): the slices that
  need no migration go first (the kind registry, the generic insert, the
  generic load), then one 8.4 revision last; DB.76 moves onto GEN.568's
  registry.
  Units (Boss's cards, 11:56 to 11:57 PM EDT, as the coordinator
  relayed): the column list it drives from is the column registry of
  DB.76 (Lane 11); the two share one list.
  Dependency note (TODO thread, 1:38 PM EDT 2026-10-18, real clock):
  this item lists GEN.565 as a prerequisite, and Lane 14 started GEN.565a
  (the MassObject core) at 1:31 PM EDT as the lane reported, so the core
  table's field names come from Lane 14's slice 1; Lane 11 is asked
  whether it has started DB.74 and its column list so both use the same
  names.
  Lane 11's answer (reported 1:40 PM EDT 2026-10-18, real clock): not
  started, no core-table column list; Lane 14 proposes the field names in
  GEN.565 slice 1 and Lane 11 fits DB.74 and DB.73 to them when they come
  up in its queue (after GEN.404, PERF.138, GEN.591, GEN.544, GEN.545
  and TEST.241).
  Lane 14's re-scope of GEN.565b (5:25 PM EDT 2026-10-18 on the lane's
  clock; Boss's standing rule of 5:20 PM EDT, see GEN.565): the core's
  one state vector relative to the parent is position, velocity, epoch
  and parent mass, advanced by one `advance(seconds)` for every body,
  galactic, planetary and lunar. Storage here should hold that same
  state vector (with GEN.584).
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 5, "Keep the full
  S16 record": the stored point record is the full S16 kinematic record
  (position, velocity, spin axis and rate, member mass with mu, epoch
  and next-due); Lane 14's narrower state vector of 5:25 PM EDT
  2026-10-18 (position, velocity, epoch, parent mass) is overruled. The
  standing rule that all motion runs through the one set of mass object
  functions stands.
  Decided (Boss, contradiction sweep cards, taps 6:08 to 6:10 PM EDT
  2026-10-18, as the coordinator reported them): fork 5 stands (Lane 14's
  detail, 6:16 PM EDT 2026-10-18 on the lane's clock, after Boss's fork
  5 "Keep the full S16 record"): the core stores for every mass object
  mass_kg and mu_m3_s2, position and velocity relative to the parent,
  spin_axis (unit) and spin_rate_rad_s, epoch_unix and next_update_due,
  with identity, radius and age beside it; spin is not in a profile
  table. Derived, and their columns dropped in the DB.73 revision:
  speed, axial tilt, rotation period, a*, ms period, galactic orbital
  speed, period and phase, and min_update_interval_years.
  Order (Lane 11, the coordinator, 8:16 AM EDT 2026-10-22): GEN.598 now,
  then DB.76, DB.73 and DB.74.
  Progress (Lane 11, #2534 merged 6:55 PM EDT 2026-10-22 as the lane
  reported, with DB.77): slices 1 to 3 are done: the kind registry
  `db/kind_tables.py` with named ORDERS, and one insert and one load
  driven by the Field lists in `db/object_rows.py`; a loaded star now
  keeps its stored `metallicity_fe_h` (the old loader dropped it).
  Docs: mass-object-class.md sections 13 to 15 and
  unified-unit-quantity.md section 6.1 (precision figures). Still open:
  the core and profile tables, which come in the single 8.4 revision
  and wait on DB.67 to DB.71 and Lane 14's generator work.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 11
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.565. Related: GEN.550, DB.73, DB.67, DB.70.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **DB.78 Central-object offsets replace the wobble: the reflex_offset columns, calculate_reflex_offset, the SQL mirror and the nine binary position columns go**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY4 of the note (section 4.1). Proposed owner, not assigned by a
  card: Lane 11 for the storage and Lane 14 for the physics. Do, in the
  8.4 revision shared with DB.73 and DB.67 to DB.71 (one revision, order
  agreed by Cores 1 and 4): remove `stars.reflex_offset_*` and
  `planets.reflex_offset_*` (6 columns),
  `orbits.calculate_reflex_offset`, the correlated SQL updates in
  `store.advance_orbital_phases`, and the nine
  `binary_{primary,secondary,mutual}_position_*_km` columns of
  `star_systems` plus the `orbit_nodes` copy that the parent links
  replace; their values become reads of `system(host)`. A read of a
  star's position gives the same number the wobble columns held, to the
  precision of the sum. Stored values change in low digits: bumps the
  generator epoch, one epoch with GEN.577. Done: no consumer reads a
  removed column and the maps show the same positions to the precision
  of the sum.
  Prerequisites: GEN.576. Related: GEN.550, GEN.552, GEN.315,
  GEN.565.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 15) (storage).
  Moved to 8.2 with the barycentre items it needs (GEN.576 to GEN.578), under Boss's 9:19 PM EST plan (TODO, 2026-11-12).

- [ ] **DB.103 Storage for nation-states and cities: tables, Object IDs, column units and the migration**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." New
  tables `nations` (id, uid, planet_id, species_id, polity_id nullable,
  name, government, land_share, population, dominance, is_dominant,
  color) and `cities` (id, uid, planet_id, nation_id, name, rank,
  population, is_capital, is_world_capital, latitude and longitude in
  degrees, elevation) with their Object ID kinds (96-bit uid, one new
  type code each), foreign keys with the delete rules of the existing
  population tables, a column_units entry for every numeric column, the
  Alembic revision (next free migration) with the old-schema fixture,
  and the read functions. Nothing is drawn yet. Done: the migration
  round-trips, test_db_column_round_trip and the unit registry tests
  pass for the new columns, and the tables are in docs/reference.
  Version 8.2, phase 3. Owner: Aux 12 style (database foundations).
  Rules for every item of this tree: draws go through draw.py (one named
  stream per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.16. Related: DB.101, DB.102, POP.9, GEN.568.

- [ ] **DB.104 Storage for a government's territory: homeworld system, growth state and a territory history, ready for 9.2 to make it dynamic**
  Boss, 9:30 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2 we
  need an option to specify how many space-fairing governments there
  are, and have it generated so we can have those territories dynamic in
  9.2 as well, and we need to be able to specify how many space-fairing
  governments there are, these would be governments who control multiple
  worlds and sectors within the map, the homeworld of said government
  must be within their territory. Build that out from 9.1 being
  finalized backwards to no earlier than 8.2." Built backwards: 9.2
  needs the governments' growth state and a history to extend (DB.104),
  which needs governments generated to a count (POP.26) with territories
  of several worlds and sectors around the homeworld (POP.27), which
  needs the option and its storage (POP.25), which needs the design
  (POP.16). All of it lands in 8.2, so 8.3 to 9.1 sit on a stable base
  and nothing in 8.1 changes. A space-faring government here is a polity
  of the existing population pass. Add to `polities` the columns 9.2
  will advance: homeworld_system_id (the system of the founding species'
  homeworld, not null, always inside the territory), reach_ly and the
  growth law's constants (base reach, growth rate in ly per square root
  of year, the cap), claim_strength, founded_age_years and
  territory_epoch; and a `polity_territory_history` table (polity_id,
  epoch, owned_systems, owned_sectors, reach_ly) whose first row is
  written when the territory is first drawn, so 9.2 appends instead of
  rebuilding. Column units for every numeric column, the Alembic
  revision (next free migration) with the old-schema fixture and the
  read functions. Nothing changes in the drawn territories. Done:
  migration round-trips, test_db_column_round_trip passes for the new
  columns, and the first history row exists for every polity after a
  population run. Version 8.2, phase 3. Owner: Aux 12 style. Rules:
  draws through draw.py (GEN.774 streams); a PR that changes drawn
  output carries `tests.golden_update --reason ... --affects population`
  and the next epoch; every number has a unit or scale (GEN.772) and a
  column_units entry; stand-ins get GEN.725 registry rows with tier and
  tweak labels; tests are `scripts/test.py changed --resume`; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.16, DB.103. Related: DB.101, POP.9, GEN.568.

- [ ] **DB.105 Storage for world population and the global trade route list: tables, Object IDs, column units and the migration**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." New columns on the species or a `world_population` table
  (planet_id, species_id, population, carrying_capacity, growth_rate,
  noise_seed, epoch of the state) and new tables `trade_routes` (id,
  uid, from_port_id, to_port_id, from_system_id, to_system_id,
  length_ly, hops, travel_time_years, volume, owner_polity_ids, state)
  and `trade_route_hops` (route_id, seq, system_id, hop_length_ly) with
  the foreign keys and delete rules of the existing facility tables, an
  index on the hop systems and a cell-key index for the nearest-route
  query, the Object ID kind for a route (96-bit uid), a column_units
  entry for every numeric column, the Alembic revision (next free
  migration) with the old-schema fixture and the read functions. The
  list is global: no account column. Nothing is drawn yet. Done: the
  migration round-trips and test_db_column_round_trip passes for the new
  columns. Version 8.2, phase 3. Owner: Aux 12 style. Rules: draws
  through draw.py (GEN.774 streams); a PR that changes drawn output
  carries `tests.golden_update --reason ... --affects population` and
  the next epoch; every number has a unit or scale (GEN.772) and a
  column_units entry; stand-ins get GEN.725 registry rows with tier and
  tweak labels; a new command follows the PERF.120 rules (one command
  does one thing); tests are `scripts/test.py changed --resume`; no
  fixed content from the Milky Way or the Solar System. Part of the
  trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.29, DB.103. Related: DB.101, POP.21.

- [ ] **DB.106 Storage for resource locations: grade, mass estimate and score per resource for belts, fields, giants and icy bodies, with column units and the migration**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" New table `body_resources`
  (body kind and id, resource kind, grade as a mass fraction, mass_kg,
  difficulty, score 0 to 9, epoch of the state) with the foreign keys
  and delete rules of the existing composition tables, an index by
  resource kind and score for the map and the filters, a per-body
  overall resource score column on asteroid_belts and the giant planet
  tables, the Object ID rules, a column_units entry for every numeric
  column, the Alembic revision (next free migration) with the old-schema
  fixture and the read functions. Nothing is computed yet. Done: the
  migration round-trips and test_db_column_round_trip passes. Version
  8.2, phase 3. Owner: Aux 12 style. Rules: draws through draw.py;
  stand-ins get GEN.725 registry rows with tier and tweak level; every
  number has a unit or scale (GEN.772) and a column_units entry; a
  change to drawn output carries `tests.golden_update --reason ...
  --affects fill` and the next epoch; tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Part of the resource locations tree: GEN.798, DB.106, GEN.799,
  MAP.312, UX.223, TEST.386, NAV.64, ADM.133, DOC.81, API.34, MAP.313;
  nothing in 8.1.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: GEN.798. Related: DB.70, DB.101.

- [ ] **DB.110 Storage for dynamic politics: the journal table (what, old value, new value, cause, step number), lock flags on polities, nations and cities, and a cohesion column on polities, with units**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: one migration
  adding the journal table, a lock flag on polities, nations and cities
  (so the admin editors of 8.6 can mark what the step must skip), and a
  cohesion column (0 to 1) beside DB.104's growth state and history
  columns, each numeric column in db/column_units.py. Done: the
  migration, the old-schema fixture, the number guard and the storage
  checksum list pass, and nothing writes the new columns yet.
  Prerequisites: DB.104. Related: POP.24, DB.104, ADM.131.

- [ ] **DB.111 Storage for vessels and stations: the vessel table (Object ID, owner, name, kind, speed table entry, state, anchor, course id, departure and arrival time, finished legs) and the owner and free-point columns on facilities if it lacks them**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: one migration for the vessel table
  and, only if the facilities table cannot carry a user owner or a free
  point, those columns, with Object IDs and units. Stations of POP.21
  and user stations are then the same kind of row, editable by the same
  8.6 tools. Done: the migration, the old-schema fixture, the number
  guard and the storage checksum list pass, and nothing writes vessel
  rows yet.
  Prerequisites: NAV.4. Related: USR.29, POP.21.

- [ ] **PERF.289 Generation slowed down: tests over their limits**
  Filed 3:25 AM EST 11-24: test_gen_resume band, fingerprint_tree, the orbital_motion fixture and the forced triple run over their limits. Step 1 merged (PR 7530: interior heat takes up an earlier run instead of restarting from formation). Further steps open; TEST.831 part 2, TEST.832 and TEST.822 c wait on it.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 13). Related: TEST.831, TEST.832, PERF.291, PERF.292.
  Filed by the TODO thread.

- [ ] **PERF.299 (bug) Sky pages of a new sector time out**
  The sky pages of systems -000000A-000 and -000000B-000 returned 504 QUERY_TIMEOUT at 7:49 and 7:51 AM EST 11-30 during Boss's stalled run. Find whether it was only the busy stage or a slow query on its own.
  Version 8.1. Owner (TODO, 2026-11-30): unassigned (was Lane 13). Related: OPS.324.
  Filed by the TODO thread.

- [ ] **PERF.301 (bug) The air history solve makes generation slow**
  Lossless memos in PR 7691 (8 percent). Anchors 12 to 6 on Boss's card.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, lock (was Lane 02).
  Filed by the TODO thread.
  TODO, 2026-12-03: the slow tests TEST.880, 891, 892, 912, 913, 914 and 917 wait on it; alone on main whole-system tests take 1,367 to 3,206 s against 900 s. Lane 02: the 12-anchor chain is 62 percent of a build's solves; the six-anchor card waits on Boss. The Abundant tier is about 8 times slower per system (TEST.879).
  Boss, 3:17 PM EST 12-09 (card): cut to 6 points. Lane 02, lock, after TEST.867. TEST.880, 882, 891, 892, 912 to 914, 917 and 937 wait on it.

- [ ] **DB.138 A system's stored location text**
  Report who reads it; derive on read if none needs it.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, report first (was Lane 15).
  Filed by the TODO thread.
  TODO, 2026-12-15: branch claude/lane15-db138 is pushed without a PR (head c7c370ed4). The migration takes 0292 with a v291 fixture (Train 75 holds 0290 and 0291); API version 16; merge main first (fingerprint.py and storage_checksum.py lines near location); test_slow_read_paths never finished.

- [ ] **PERF.302 (bug) breakpoints.Declaration.legal_cuts is rebuilt per read**
  Quadratic stage split. Bug hunt find 16.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **PERF.303 A full random system takes 20 to 554 s, 96 percent in the air solver**
  surface_air.solve to air_history.follow to gas_equilibrium._solve_fresh and detmath.matmul; bit-for-bit faster path.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was Lane 13), PR 7728.
  Filed by the TODO thread.
  TODO, 2026-12-09: part one merged on its own (PR 7728, output bit for bit the same); part two follows.

- [ ] **PERF.304 (bug) Seed 7 sector (2,0,0) with 4 systems takes 28 minutes on one core**
  With TEST.941.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **DB.140 (bug) countcache serves a too-old answer and ignores Redis after local memory**
  Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.141 (bug) stats.bright_star_counts overcounts after deletes**
  It places counts from the id span.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.146 (bug) check-db's 'and N more' counts fetched rows**
  Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.147 (bug) Renames keep no former designation**
  store.update_facility, the sector PATCH, a regenerated sector's kept row and the editor's moon letters rename with a plain UPDATE (GEN.1138 rule); an uncharted cell's code reads as charted. Bug hunt find 35, widened.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.149 (bug) The count cache serves an old count after the last change**
  Nothing bumps the page-cache tags when the background count lands, so Home and list totals stay stale up to 6 hours.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.150 (bug) A count started in a job process leaves a 10-minute claim**
  The job process ends with `os._exit` and its 600 s Redis claim blocks every count until it expires.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DB.151 Migration 0132 cannot be rerun after stopping mid-fill**
  Stopped between ADD COLUMN and the fill's commit, a rerun skips the fill and MODIFY NOT NULL fails.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt).
  Filed by the TODO thread.

## API: The JSON API
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 15) (storage).

- [ ] **API.3 Remote generate: generate on a local machine, upload through the API**
  Boss (2026-10-01 19:22Z): "using an API key add a remote-generate
  option where I can use generate.py with the right command lines to
  have my local system (much faster than the server-side) generate
  whatever I want and use the API to add it into the system once it's
  generated. Do not implement yet." Today `generate.py` writes straight
  to a MySQL/MariaDB database it can reach, and the API's write routes
  (`api/edits.py`, API.1's create-a-system route from PR #170) take one
  system or body at a time with an admin's API key. Done: `generate.py`
  gets a remote mode (for example `--remote URL --api-key KEY`) for the
  same commands and options as a local run (`sector`, `galaxy` modes,
  `plan`, the bright-star scatter and backfill, `population`); it asks
  the server for what it needs first (the galaxy's seed and skeleton,
  which sectors are already filled, the id and name state), generates
  on the local machine with all its workers, then uploads the results
  in batches to new API routes that check the key, validate each batch
  (ADM.5's validator), refuse sectors that were filled meanwhile, save
  them the same way a server-side run does (names, ids, bright-star
  levels, caches and tiles invalidated), and report what was added. A
  remote run appears in the job tree and job page (ADM.10, PR #294; ADM.12, PR #285) like
  a server-side one. Boss's answers (2026-10-01 19:28Z):
  - Generate and keep in memory: the local machine needs no database of
    its own.
  - The name indexes and id state are downloaded from the API once, for
    local use, so the run doesn't keep calling the API for them (the
    server reserves id blocks and claims the sectors for the run).
  - Uploads and downloads are compressed (gzip, bz2 or similar): some
    compression time is worth faster transfers.
  - Fully resumable: the local machine caches on disk every API call it
    means to send until the server confirms it; the server keeps a
    buffer of everything it receives, stages it, and writes to the
    database in a controlled way only complete units (a complete star
    system, a complete sector). This probably needs database changes
    so staged data can be stored and flagged incomplete until it is.
  - The local version must match the server's API version (API.4 and
    API.5).
  Boss's answers (2026-10-01 19:32Z):
  - Only an admin's API key can upload; user-level keys can read but
    never upload (API.6).
  - Upload limits are investigated and planned separately (API.7).
  - Reserved ids and claimed sectors stay reserved until the upload
    finishes or an admin clears it; nothing else may use them in the
    meantime. Admins see and clear incomplete uploads on their own page
    (ADM.13).
  - The server checks every upload and has the final say on what is
    written to the database (API.8).
  Order: API.4, API.5 and API.6 first (version and key scopes), then
  API.7's plan, then API.3's sub-items below with API.8 and ADM.13.
  Research (2026-10-09, api-design-standards.md): the upload unit is
  `StarSystem.to_dict()` objects in a versioned envelope, not table rows
  (rows named after `schema.sql` would force an API bump on nearly every
  migration). Measured 58.6 KB raw and 13.8 KB gzip per system.

  Prerequisites: API.30, ADM.95.
  - [ ] **API.10 Reservations: claimed sectors and id blocks per run**
    `id_blocks` exists (one next id per table, used by parallel
    generation) but nothing reserves sectors. Done: a run record
    holding its claimed sectors and id ranges until it finishes or an
    admin clears it (ADM.13); server-side runs and other uploads skip
    claimed sectors.
    Research (2026-10-09, api-design-standards.md): reservation on the
    existing `_allocate_id` hi/lo mechanism, with a new
    `upload_id_ranges` table and a "reserve more" call; sizes from the
    rows per system in design doc 6.1 plus 25%.
    When the claims exist, applying a change plan (ADM.60) refuses a
    sector an upload run has claimed, as server-side runs do.
    Needs the upload bookkeeping tables (first child of API.11), which
    it uses (`upload_runs`, `upload_claims`, `upload_id_ranges`)
    (2026-10-16 review). Added to Done: applying a change plan refuses a
    sector an upload run has claimed, with a test.

  - [ ] **API.11 Staging tables**
    Done: staging storage (a galaxy schema migration) for received
    batches, flagged incomplete until a whole unit (a system, a sector)
    has arrived and passed API.8's checks, then copied into the real
    tables in one transaction.
    Research (2026-10-09, api-design-standards.md): re-scope from
    "staging storage (a galaxy schema migration)" to upload bookkeeping
    tables in the control database plus a disk spool (`uploads.dir`),
    unless Boss specifically wants rows staged in the galaxy schema
    (about 30 content tables, 65 migrations). Decided (Boss, 2026-10-10
    18:44Z, defaults approved; default: spool plus bookkeeping). Verify
    and finalize of a sealed
    unit run as an RQ job (200 if done within the short wait, else 202
    with a job id; default yes).
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: DB.62, API.29. API.11 mixes a
    control-database migration with the spool and unit-state code, and
    it has an order defect: API.10 (the first item, no prerequisite)
    already needs `upload_runs`, `upload_claims` and `upload_id_ranges`
    (api-design-standards.md section 7.2 and 7.3), which API.11 creates
    after it.
    Scope after the review (2026-10-16 review): this item is the
    umbrella of the upload bookkeeping tables in the control database
    (child a, Lane 11) and the spool and unit-state code (child b).

  - [ ] **API.12 The download: seed, skeleton and name state**
    Done: a route that returns, compressed, what a local run needs
    (galaxy seed, skeleton, filled sectors, name registries, reserved
    id ranges), so `generate.py` needs no database.
    Prerequisite: API.5.
    Plan (2026-10-07): Downloads the naming key (GEN.70) instead of name
    registries.
    Superseded (2026-10-08): the star and sector name registries are
    still needed (those names stay word-salad, GEN.67); it downloads
    them and the naming key.
    Research (2026-10-09, api-design-standards.md): a paginated, gzip'd
    name-registry download (cursor, 50,000 per page). Whether the seed
    route is public is open (default: it requires an `upload` or
    `generate` key).

  - [ ] **API.13 Generation without a database**
    Today `generate.py` writes through `_db` as it goes. Done: a mode
    where the generators write to an in-memory or on-disk outbox in
    the upload format instead; a client-side cache so an interrupted
    run resumes and resends only what the server hasn't confirmed.
    Research (2026-10-09, api-design-standards.md): same unit as API.3:
    `StarSystem.to_dict()` objects in a versioned envelope.

  - [ ] **API.14 Upload routes, compressed, in batches**
    Done: upload routes for gzip batches, with their own body limit
    (separate from the 2 MB `MAX_CONTENT_LENGTH` of PR #293, from
    API.7's plan), answering what was received and verified.
    Research (2026-10-09, api-design-standards.md): Done gains "per-path
    body limits in every deployment example (nginx, Caddy, IIS, Apache,
    macOS)" and "`Content-Length` required, `Content-Encoding: gzip`
    only, decompressed through a bounded `zlib.decompressobj`".
    Sub-item: the decompression guard with tests (bomb, truncated
    stream, trailing garbage, wrong encoding) and an endpoint-aware
    `_reject_oversized_body`.
  Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
  chunks and shared work): this item is now the umbrella and is done
  when its subitems are: API.30, ADM.95. API.3 is marked 'Parent' and
  its prerequisites are API.10, 11, 12, 13, 14, 8 and ADM.13, but its
  own Done holds two deliverables none of those builds: the client
  driver (`generate.py --remote URL --api-key KEY` for the same commands
  as a local run, which checks the version, downloads, generates,
  uploads in batches, resumes and reports) and the remote run showing up
  in the job tree and job page like a server-side run.
  Scope after the review (2026-10-16 review): the umbrella of its seven
  subitems and two children: `generate.py --remote URL --api-key KEY`
  for the same commands as a local run (child a), and a remote run shown
  as a job in the job tree and on the job page with its progress and
  report (child b).
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 10, "Sector and
  galaxy first": the first version of the remote mode covers the
  `sector` and `galaxy` commands (API.30); `plan`, the bright-star
  scatter and backfill and `population` follow in later phases and
  refuse with a clear message until then. Where the Done text says "the
  same commands as a local run", it means in phases.

- [ ] **API.5 API version and compatibility checking**
  Boss (2026-10-01 19:28Z): "Another TODO item will be API version /
  compatibility checking so that we make sure the server knows how to
  take data from different client versions." Done: every API request
  carries the client's API version (a header); the server answers with
  its own version and the range it accepts (`/api/health`), refuses a
  client outside that range with a clear message saying which version
  to install, and, inside the range, reads older clients' payloads
  through converters so it knows how to take data from each supported
  version. `generate.py`'s remote mode (API.3) checks before it starts
  generating, not after. Built on API.4's compatibility data. Question
  (decided below): how many older versions the server keeps accepting.
  Research (2026-10-09, api-design-standards.md): answer "how many older
  versions": the current major, plus the previous major for one release
  cycle after a major bump, for upload payloads only (no read
  converters). Add `GET /api/version` (public, database-free, returns
  `api_version`, `min_client`, `max_client`, `release`, `version_key`,
  `galaxy_schema`) and the `PlanetGen-API-Version` header both ways;
  `generate.py --remote` checks before reading config. A refusal is `400
  api_version_unsupported` (or `410` past a sunset), not `426`; the
  check does not depend on `/api/health`. Add the version-key comparison
  (design doc 4.5). Decided (Boss, 2026-10-10 18:44Z, defaults approved;
  defaults taken): a remote
  client may differ in release within the accepted range, with a
  warning; a version-key mismatch (OS, architecture, Python) warns and
  does not refuse.
  Decided (2026-10-10): Boss (19:12Z): keep the current major plus the
  previous major for one release cycle (upload payloads only).
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the
  version header is `X-PlanetGen-API-Version` (the code's
  `API_VERSION_HEADER`, docs/reference/api.md, API.31 of 2026-10-17, 11:33 AM
  EDT), not `PlanetGen-API-Version`; and the server reports its version
  and accepted range at `GET /api/version` (2026-10-09 research), not
  only at `/api/health`, which may keep reporting `api_version`.

- [ ] **API.6 User-level API keys, owned by the account that created them, that can read but not upload**
  Boss (2026-10-01 19:32Z): "Only admin can upload, and Admin can
  create user-level API keys that can access but not upload." Today
  API keys (`admin_api_keys`) belong to admins and carry every admin
  right. Done: an admin can create, name, list and revoke user-level
  API keys; a user-level key can use the read routes (and anything
  later granted to users) but every write route, the remote upload
  routes of API.3 above all, answers 403 for it; an admin key keeps
  every right. Ties in with USR.1 and USR.2 (user accounts and roles)
  and PR #293 (TEST.44), which already answers 403 to
  any API key that makes keys, changes credentials or 2FA, or logs
  out. Decided (Boss, 2026-10-02 01:31Z): "all keys are attached to
  the account that created them". Every API key, admin or user-level,
  records the account that created it, and requests made with it act as
  that account. Today that is an admin account; once user accounts exist
  (USR.1, USR.2) a user's keys belong to that user, so this touches the
  user account work (USR): the key-to-account link for user accounts
  builds after USR.2. Logging every call is its own item, API.15,
  which doesn't wait for user accounts.
  Research (2026-10-09, settings-seo-and-accounts.md): effective rights
  are the intersection of the key's scope and the owner's current role,
  evaluated per request (open question for Boss, default: a user-level
  key made by an admin acts as the creating account with read-only
  scope).
  Prerequisites: USR.26.

- [ ] **API.8 Verify uploaded data before it is finalized**
  Boss (2026-10-01 19:32Z): "the API will have to have a reliable method
  of syncing and making sure uploaded data is verified good before it
  is finalized in the DB, the server has the final say in how items are
  added to the database." Done: the client and server agree, by batch
  and by unit (a star system, a sector), on what has been sent and
  received, with checksums, so nothing is lost or written twice; every
  staged unit is checked on the server before it is finalized
  (complete, well formed, inside its reserved sector and id block,
  names unique, and the physics checks of ADM.5's validator); the
  server finalizes a unit in one transaction or rejects it with the
  reasons, and may correct what it can (renaming a clashing name,
  re-running derived values) rather than trusting the client's copy.
  Question (decided below): which corrections the server makes on its
  own, and
  which reject the unit so the client regenerates it.
  Research (2026-10-09, api-design-standards.md): adopt the auto-correct
  versus reject rule (design doc 7.4) as the default answer: correct
  only a clashing name and pure derived columns; reject everything else;
  the server returns a rename map; a rejection does not release the
  claim.
  Decided (2026-10-10): Boss (19:16Z, Accept all): the server auto-fixes
  only a clashing name and purely derived columns, and rejects
  everything else so the client regenerates it.
  Narrowed (2026-10-16, Boss 1:33 PM EDT): the checks, the
  one-transaction finalize and the limited auto-fix are the unit
  finalizer ADM.82, built in 8.6 for change plans. This item is what
  remains: the batch and unit sync with checksums, the staged units, and
  calling the finalizer when a unit is sealed.
  Prerequisites: ADM.82.

- [ ] **API.18 Generate by recipe: JSON for sectors, systems, planets, moons and phenomena**
  Boss (2026-10-07 11:47Z): "API should contain a 'generate recipe'
  function, the API would accept JSON for configurations.  Basically you
  need to make an adaptable JSON system for the API to accept to
  generate exactly what the user wants with all possible items
  configurable and varied degrees of randomness.  There should even be
  an API JSON input to create a galaxy, sectors, planets, moons.  More
  than that, phenomena of all types should be creatable by recipe.
  Validation errors should return error objects in JSON from the API but
  also have details, log output for the command, why it failed, HTTP
  code should be 400 or 422 depending.  A 400 error would be for a
  gibberish request, something that the system cannot handle because it
  makes no sense.  A 422 error should be returned for validation
  failures." Done: a documented recipe schema where any field can be
  fixed, ranged or left random; recipes for a sector, a system, a
  planet, a moon and each phenomenon run as jobs; errors come back as
  JSON with details and log output, 400 or 422 as he says.
  Research (2026-10-09, api-design-standards.md): record the 400 versus
  422 split exactly (the envelope layer gives 400, the kind model and
  physics checks give 422), the RFC 9457 problem body keeping the old
  `error` and `errors` members, the size caps (256 KiB, depth 12, 500
  slots, 100 moons per planet, 5 queued jobs per key) and the `seed` and
  `seed_used` rule. Existing routes keep 400 (open question for Boss,
  default: only recipes and uploads move to 422). The
  `require_json_body` depth fix is a prerequisite.
  Narrowed (2026-10-16, Boss 1:33 PM EDT: build once what 8.6 and 8.9
  both need): the recipe schema, its validation and its runner are
  API.28, built in 8.6 with the regeneration specifications. This item
  is what remains: the route that accepts a recipe, the job it runs as,
  and the 400 and 422 JSON error bodies.
  Prerequisites: API.28.

- [ ] **API.19 Galaxy-scale recipes: build a whole galaxy, piece by piece, from JSON**
  Boss (2026-10-07 11:47Z): "The idea is that one could go so far as to
  create an approximation of the known galaxy if they were willing to
  build the JSON file for it and the server had enough data to store it.
  In reality, I want the framework and theoretical capability, but I
  know the system cannot really handle that.  I DO however want the
  ability to perhaps (one bit at a time) build a simulated Milky Way but
  that's like so far down the road it doesn't even matter." Done: a
  galaxy recipe (shape, settings, seed) creates a galaxy, and recipes
  can be applied region by region to build one up over time.
  Research (2026-10-09, api-design-standards.md): recipes stay one
  region per request.
  Needs the region object (GEN.302, built in 8.6): a recipe applied to a
  region uses the same shapes as the admin region tools.
  Prerequisites: API.18, GEN.302.

- [ ] **API.28 Recipe schema and runner: a recipe fixes, ranges or randomises any aspect, and a library turns it into objects**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Shared with 8.9 (generate
  anywhere; Boss, 1:33 PM EDT: build once what both need). A recipe
  (API.18) and a regeneration specification (ADM.70) are the same thing:
  for each aspect of an object, a fixed value, a range or "draw it".
  Build the schema once as data on top of the aspect catalogue (ADM.62)
  and the keep-or-regenerate marks (ADM.64): a recipe for a system,
  planet, moon or phenomenon with nested children, validation that
  separates nonsense (envelope errors) from rejected values (kind and
  physics checks), the size caps of the API design note, and a runner
  that draws the object from it with the object's own seed stream. No
  route, no job, no HTTP in this item. Done:
  `planetgen/generation/recipe.py` with the schema, the validator and
  the runner, a round trip from marks to a recipe and back, and tests
  for fixed, ranged and random fields.
  Prerequisites: ADM.62, ADM.64. Related: API.18, API.19, ADM.70,
  ADM.57.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.5 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **API.29 Upload spool and unit states: received batches on disk, units assembled at seal, finalize as a queue job**
  Split from API.11 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Add the `uploads.dir` spool (gzip
  batches named by run and seq, bounded by the staging cap), the unit
  state machine (open, sealed, verified, finalized or rejected) over
  `upload_units`, assembly of a unit's JSON at seal, deletion of a
  unit's batches after it finalizes with its manifest kept, the
  incomplete flag until a whole unit has arrived, and verify and
  finalize of a sealed unit as an RQ job (200 inside the short wait,
  else 202 with a job id). It calls the finalizer through API.8. Done:
  the spool and the state machine with tests for each transition, a
  restart that keeps staged units, and the spool cap.
  Prerequisites: none. Related: API.11.

- [ ] **API.30 generate.py --remote: the client driver for sector and galaxy runs**
  Split from API.3 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Add the remote mode to the CLI for
  the same options as a local run: check the API version first (API.5),
  download the state (API.12), generate with all workers into the outbox
  (API.13), upload the batches (API.14) with the backoff rules of
  api-design-standards.md section 6.7 (429 and 503 wait, 413 halves the
  batch, 409 on a claimed sector skips it), seal units, resume an
  interrupted run from the outbox and the server's list of held batches,
  poll for the result and print a report of what was added, skipped and
  renamed. First version: the `sector` and `galaxy` commands; the
  commands whose result is not a star system or a sector (`plan`, the
  bright-star scatter and backfill, `population`) refuse with a clear
  message until their upload units are defined (open question for Boss,
  default: sector and galaxy first). Done: a remote run against a test
  server fills the same sectors a local run does, survives a killed
  client and a restarted server, and a refused unit is reported.
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 10, "Sector and
  galaxy first": confirmed as the first version of the remote mode; the
  other commands refuse with a clear message until a later phase.
  Prerequisites: API.5, API.8. Related: API.3.

- [ ] **test_fuzz_web_routes fails on a machine that has a real database named planetgen_control: every galaxy route answers 500 for db=planetgen_control (bug)**
  Found by the Performance lane (relayed 4:15 AM EDT 2026-10-23 as the
  lane reported) in its gate for PERF.164 as a failure of
  test_get_routes_survive_hostile_query[GET /api/containers]; filed by
  the TODO thread under the first reading (a route that answers 500 to a
  hostile query), and corrected by Performance (relayed 6:13 AM EDT
  2026-10-23 as the lane reported): it is not an app bug. That lane's
  MySQL held a real database named planetgen_control (its plan and suite
  runs create it). The fuzz test sends db=planetgen_control on purpose
  (security #47), and under the test fixtures the configured control
  database has a different name, so the real planetgen_control resolves
  as an ordinary galaxy schema and every galaxy route answers 500 with
  (1146, "Table 'planetgen_control.galaxy_containers' doesn't exist").
  That was 39 failures in its PERF.165 gate: every GET route in
  test_fuzz_web_routes.py and test_api_bad_input_is_a_clean_4xx for
  /api/sectors?db=planetgen_control. With the database dropped the file
  passes in full (1992 passed with the other two files). Bug Hunt could
  not reproduce it because its machine has no planetgen_control. Kind:
  test depends on the machine (flaky by environment). Frequency: every
  run on a machine that has that database. Do: make the fixture make the
  real control name unresolvable as a galaxy (or have the test create
  and exclude it), so the test no longer depends on the machine lacking
  that name. Done: test_fuzz_web_routes.py and
  test_api_bad_input_is_a_clean_4xx pass on a machine that holds a
  database named planetgen_control. Owner: Bug Hunt (proposed by the
  TODO thread).
  Prerequisites: none. Related: DB.85, TEST.290.

- [ ] **API.34 API and remote uploads carry resource locations: the resource fields are in the API, and an uploaded galaxy is checked for them**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" The API returns
  body_resources for belts, fields, giants and icy bodies with units; a
  galaxy uploaded for remote generation (API.8 verification) is checked
  for the resource rows and scores against its stored compositions, and
  a missing or inconsistent resource row is reported or recomputed by
  `resource-scan` on the server. Done: tests for the API fields and for
  an uploaded galaxy with a wrong row. Version 8.9, phase 2. Owner: Aux
  12 style. Rules: draws through draw.py; stand-ins get GEN.725 registry
  rows with tier and tweak level; every number has a unit or scale
  (GEN.772) and a column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Prerequisites: GEN.799. Related: API.8, API.30, DOC.15.

- [ ] **API.36 Optional: a region_names search table and a "Go to" box, refilled when the naming key changes (regions chain, step 6)**
  Named galaxy regions (Boss, 1:04 AM EDT 2026-10-25): a region is a
  9-block cell (about 780 sectors) with at least one generated sector,
  named from the block path by a new codec kind region (Word Region; the
  27 Regions of one 81-block share the family word) and drawn as the
  bounding sphere of its generated sectors, never smaller than the 12 pc
  standard-fill sphere (about 109 sectors) about the cell's anchor; it
  exists, and shows on the galactic map, as soon as any sector in the
  cell is generated (anything above 0 percent), ranked by share charted
  (generated sectors over the sectors its outline can hold, a standard
  fill is about 14 percent); ungenerated space gets no region and no
  sector line may join two unrelated places. Boss, 1:13 AM EDT
  2026-10-25: the chain is in 8.1, regions are what the galactic-level
  map shows so a user can always drill down to inhabited space. Design:
  /mnt/project-files/design-drafts/region-names-from-id-prefix-2026-10-25.md
  section 0.2 (current design), then 0.1, sections 2.2 and 3. Names come
  from the gated phoneme codec only, never from Milky Way or Solar
  System lists. region_names(naming_key_hash, m, shell, band, wedge,
  name) for charted regions only, refilled by update.sh when the key
  changes, and the Go-to box on the map. Decided (Boss, 2:21 PM EST on
  2026-11-07): slated for 8.2, not 8.1 (the regions are still named and drawn on the map without it). Owner: Aux 12. Rules: no backward-compat shims; every
  number has a unit or scale (GEN.772); tests are scripts/test.py
  changed --resume.
  Prerequisites: API.35. Related: GEN.825, DB.107, GEN.826,
  API.35, MAP.314, MAP.315, UX.231.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.

- [ ] **API.41 Headline of 8.9: remote build: build a galaxy on a local machine, upload it and have the server verify it, with backups and repair as the second feature**
  Boss (5:44 PM EST on 2026-11-05) approved 8.9 (P3: 27 items, the sky
  research goes to 9.0 and its foundations to 8.2) with the headline
  'Remote build', and kept the backup chain in it (P4). This item is
  done when its items are: remote generation (API.3, API.17), recipes
  (API.18, API.19), resources in uploads (API.34) and the backups and
  repair chain (ADM.91). Headline: 8.9 (remote build: build a galaxy on
  a local machine, upload it through the API and have the server verify
  it). A hand version bump needs Boss's word. Version 8.9. Filed by the
  TODO thread.
  Prerequisites: API.3, API.17, API.18, API.19, API.34, ADM.91.

- [ ] **API.52 (bug) _resolved_ref's 400 example id**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **API.53 (bug) A facility PATCH with a null name answers 500**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **API.54 (bug) A name clash answers 409 for every unique-name table**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **API.55 (bug) Sector routes check unique names and collapse whitespace**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **API.56 (bug) The star change route chooses 409 or 400 by typed errors**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **API.60 (bug) The nearest dense-core refusal message is circular and drops smaller-rung rows**
  db/near.py. Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **API.61 (bug) The sky route keeps the lowest ids, not the brightest**
  `_charted_names` cuts the charted names by id: `wanted = list(dict.fromkeys(places.values()))[:MAX_CHARTED_NAMES]` (bug hunt find 91, probe `probe_charted_names_cut.py`). Not built.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **API.62 (bug) A polity's systems list sorts by name when order alone is given**
  `POLITY_SYSTEM_SORTS` should lead with distance and `_parse_sort` should always be called (bug hunt find 92, probe `probe_polity_systems_order.py`). Not built.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

## ADM: Admin tools

- [ ] **ADM.13 Incomplete uploads page**
  Boss (2026-10-01 19:32Z): "Admin will have to have a page where they
  can see incomplete uploads and clear them but reserved sectors by ID
  cannot be used if an upload isn't finished." Done: an admin-only page
  lists the remote uploads of API.3 that have not finished: who started
  them, when, the sectors and id blocks they reserved, how much is
  staged and verified (API.8), and when the client last sent anything.
  Clearing one, confirmed and written to the admin activity log, throws
  away its staged data and releases its sectors and id blocks; until
  then nothing else (a server-side run, another upload) may use them.
  Part of, or linked from, the job page (ADM.10, PR #294). Question
  (decided below): should
  an upload with no contact for a long time be flagged as stale on the
  page?
  Research (2026-10-09, api-design-standards.md): the stale flag
  defaults to 3 days without contact and only flags; the page reads
  `upload_runs`, `upload_units` and `upload_claims`.
  Decided (2026-10-10): Boss (19:16Z, Accept all): flag an upload that
  has been silent for 3 days; flag only, never auto-clear.

- [ ] **ADM.32 Add a star system to a sector: at the emptiest spot, at given coordinates, or at random outside every Hill sphere**
  Boss (2026-10-07 11:47Z): "Need a way to add a single star system to a
  sector, the computer will place in the area of lowest density if it
  can without crossing the hill sphere of another object, if the object
  cannot be placed then it will gracefully error out." And: "Add the
  ability to insert a sector or move a stand-alone sector into some
  location in a sector of admin's choosing.  They can specify
  coordinates (in 3 different ways) of the star system relative to the
  center of the sector or center of the galaxy (either needs to be an
  option).  The admin should also be able to select random placement
  within the sector so long as it is not in a hill sphere, the system
  will not move existing stars without admin approval. Admin can also
  choose to have the computer put the new star system in the least
  populated area, basically the spot that is farthest from everything
  that you can get within the sector." Done: from the sector page, an
  admin adds a new or existing stand-alone system by (1) the emptiest
  point (farthest from every object), (2) coordinates in Cartesian,
  cylindrical or spherical form relative to the sector centre or the
  galaxy centre (GEN.74), or (3) random; no placement may fall inside
  another object's Hill sphere, nothing existing moves without the admin
  confirming, and a placement that can't be made fails with a message
  and changes nothing.
  Moved to phase 3, Move and orbit, before ADM.71, and built on the
  shell and the plan engine: the action becomes the "add" plan operation
  that goes through approval; ADM.71 takes the placement functions from
  here and narrows to the move operation and the drag (2026-10-16
  review).
  Prerequisites: ADM.65, ADM.66, ADM.82.

- [ ] **ADM.36 Change an object's trajectory vector**
  Boss (2026-10-07 11:47Z): "Give the user the ability to change an
  object's trajectory vector." Done: an admin sets a body's velocity
  vector (in any frame the position object supports) from its detail
  screen; the change is validated (escape, collisions), logged, and used
  by the next orbital update.
  Research (2026-10-09, collisions-and-mergers.md): after an admin edits
  a velocity vector, recompute the osculating elements,
  `next_update_due` and Hill and cover-list membership at once (the next
  run could be far off); report if the new vector makes the orbit
  unbound. The validation step ("escape, collisions") computes the swept
  path against stored bodies and shows the predicted event; admin-aimed
  hits are the realistic way to see the collision code run.
  Moved to phase 3, Move and orbit, before ADM.72 (2026-10-16 review):
  it builds the orbit-edit operation once (state vector to elements in
  any frame the position object supports, the escape and swept-path
  collision validation, the recompute, the unbound report) as a plan
  operation; ADM.72 adds the element form and the moons following on the
  same operation.
  Prerequisites: ADM.65, ADM.66.

- [ ] **ADM.52 A star system editor: plan a system as a 2D diagram or from the command line**
  GitHub issue [#1228](https://github.com/dwhagar/planetGen/issues/1228)
  (Boss, 2026-10-13 02:27Z): "We need a star system editor that the user
  if admin can plan the system graphically or via the command line.
  Graphically will be the order of objects as a 2D diagram, nice and
  simple. Drag and drop radial distance from the star. Positions will be
  randomized." Done: an admin editor shows a system as a simple 2D
  diagram of its objects in order, lets the admin drag each object's
  radial distance, then saves the system with random positions on the
  orbits; the same plan can be written as a command line recipe. Owner:
  Foundations lane 2, after the fly-through map.
  Prerequisites: ADM.66, ADM.82, API.28. Related:
  ADM.32, ADM.35, ADM.36, API.18.
  Moved to phase 2, Approval and history, between ADM.66 and ADM.67
  (2026-10-16 review): the drag edit saves through a plan
  (set-orbit-distance operations with random positions, through
  `save_system_edits`, which ADM.82 wraps), and the command line writes
  the same plan as a recipe (API.28). If it grows past a day, split the
  command line recipe into its own item after the editor.

- [ ] **ADM.57 Headline of 8.6: edit everything, the admin can change anything and the world adjusts after the admin approves a generation plan**
  Boss (2026-10-16, 1:07 PM EDT): "I want the 'edit everything' to be a
  headline feature for 8.6, and by that I mean that the admin has
  complete control they can edit and change anything how they want. They
  can move stars in a sector, change orbits in a system, change
  densities for a sector or region, regenerate any star they want to any
  specification they want. The world will adjust to what the admin
  wants. That means if I want to change an A to an M planet the system
  will figure out how to rearrange the star system to make that happen
  but it will get approval for the new generation plan first. In regen
  screens the admin should also be able to select aspects they want to
  keep and what they want regenerated." Umbrella of 8.6, broken into
  items in the 8.6 version file (design:
  [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)); it is done
  when its items are.
  Boss (2026-10-16, 1:49 PM EDT): an admin approves their own plan at
  the time, so an admin confirms rather than requests; there is no
  second approver and the plan preview stays. The roles of 10.0 (USR.25)
  add requests from users and moderators on the same plans.
  Headline: 8.6 (edit everything: the admin can change anything and the
  world adjusts, after approving a plan).
  Prerequisites: ADM.32, ADM.57, ADM.36, ADM.52, MAP.218, MAP.120,
  POP.13, ADM.68, ADM.71, ADM.72, ADM.74, ADM.77, ADM.78, ADM.79,
  ADM.80, ADM.81, TEST.175, TEST.176, TEST.177, DOC.54.
  Folded in (2026-11-07, Boss approved the TODO plan): ADM.35 Full control from every screen: edit anything, regenerate with every input, backfill or erase what is in view. Its Done line: every object's detail screen can edit each stored field and regenerate it with a form holding every generation input (defaults filled in); the Galaxy Map can regenerate or erase whole sectors and blocks and re-run the bright-star backfill for the wedge or slab in view; erasing always asks first.

- [ ] **ADM.59 Change plan store: save, load and list plans, and mark them stale**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Read and write plans through
  the tables of DB.36: `save_plan`, `load_plan`, `list_plans` (by state,
  by object, by admin), and the stale marking when an object a proposed
  plan touches is edited by anything else. Done: the store with tests
  against MySQL, and a plan that survives a restart with its computed
  diff intact so the admin approves exactly what they were shown.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: ADM.58. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.60 Apply, undo and audit a plan: one job, one activity-log entry per operation**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Each unit is written through
  the unit finalizer (ADM.82). An approved plan is applied, under the
  approver's identity, as a visible queue job (the journal and the
  activity log name the requester and the approver) (the Generate page
  job log): operations run in order inside
  one transaction per sector, each writes its journal rows and an
  activity-log entry, and a failure rolls the whole plan back and leaves
  it proposed with the reason. An applied plan can be undone as long as
  nothing newer touched the same objects: undo is the inverse plan built
  from the stored before values. Apply refuses while the update guard is
  on (maintenance, a running update, or the orbital update). Done:
  apply, undo and audit with tests, including a failed apply that
  changes nothing and an undo that restores every stored row.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: ADM.59. Related: ADM.57, OPS.41, ADM.82.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.61 Edits survive repair and regeneration: replay the journal after a sector is rebuilt from its seed or from parity**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. A sector rebuilt from its seed
  (DB.17) or repaired from a parity file (DB.9) would lose every admin
  edit, and GEN.57 says a sector depends only on the seed, the version
  and its address. Keep that rule: the generated sector is the base and
  the edit journal is replayed over it, in order, so the rebuilt sector
  equals the edited one. A journal row that no longer applies (the base
  changed with a generator epoch) is listed for the admin, not dropped.
  Done: replay after both rebuild paths, a test that a sector with edits
  rebuilds to the same stored rows, and the list of rows that cannot
  replay.
  Prerequisites: ADM.60, DB.17. Related: DB.9, DB.17,
  GEN.57, GEN.59.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.62 Aspect catalogue for systems, stars, planets, moons and belts: every stored field and every generation input, with how they depend on each other**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. An aspect is one thing about
  an object that can be kept or regenerated: for a star its class, mass,
  luminosity, age, metallicity, name, position and companions; for a
  planet its class, mass, radius, orbit, rotation, atmosphere,
  composition, moons, name and facilities; for a system the set of
  bodies and their order. Write the catalogue as data in
  `planetgen/admin/aspects.py`: each aspect, the stored columns it
  covers, the generation input that draws it, whether it is derived from
  other aspects (a planet's radius follows its class and mass) and what
  depends on it. Done: the catalogue with a test that every stored
  column of every body table belongs to exactly one aspect.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.5 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: none. Related: ADM.57, ADM.35, ADM.6, ADM.7.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)
  Folded in (2026-11-07, Boss approved the TODO plan): ADM.63 Aspect catalogue for phenomena: black holes, neutron stars, nebulae, remnants, rogue planets, comets, asteroid fields and quasars. Its Done line: the catalogue extended, with the same every-column-belongs-to-one-aspect test.

- [ ] **ADM.64 Keep-or-regenerate resolution: from the admin's marks to the exact set of aspects redrawn**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Every aspect is marked keep,
  regenerate (the default draw), set to a value, or draw within a range.
  Resolve the marks into what the generator redraws: a regenerated
  aspect redraws its derived aspects unless they are kept (kept radius
  with a regenerated class is a conflict to report), a kept aspect is
  fed to the generator as a fixed input, and the draw uses the object's
  own seed stream so the same marks give the same result. Done:
  `resolve(marks)` returning the redraw set, the fixed inputs and any
  conflicts, with tests for every dependency edge in the catalogue;
  `regenerate_planet` in planetgen/admin/edits.py gains the fixed-input
  path.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.5 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: ADM.62. Related: ADM.57, ADM.35.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.65 Locks: keep marks that stay on an object or one of its aspects, shown on the pages and honoured by every plan**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. An admin can lock an object or
  one aspect of it (a star's class, a planet's orbit). Every plan treats
  a locked aspect as kept and refuses an operation that would change it
  unless the admin lifts the lock inside the plan; the system page and
  the maps mark locked objects. The plan engine takes a lock predicate
  and this item registers it, so every plan refuses an operation on a
  locked aspect. Done: lock and unlock from the object page, the
  registered predicate, the marks, and a test that the plan engine
  refuses a change to a locked aspect (the regeneration, rearrangement
  and density items each test their own).
  Prerequisites: ADM.62. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.66 Plan approval screen: every operation with its before and after, approve, reject one, or cancel**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. When a plan is proposed the
  admin sees it before anything changes: a summary, then each operation
  with the values before and after, the objects touched indirectly,
  warnings (a locked aspect, an unbound orbit), the number of rows and
  sectors it changes, and buttons to approve the whole plan, reject
  single operations (which re-validates the rest), or cancel. Done: the
  screen, per-operation reject with re-validation, approval stored with
  who and when, and a browser test. An admin confirms their own plan on
  this screen (no second approver, Boss 2026-10-16, 1:49 PM EDT); when a
  plan came from a request the same screen shows the requester, their
  note and the role that must approve, which is how 10.0 reuses it
  (USR.18).
  Prerequisites: ADM.60. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.67 Plan diagram: the system before and after as the 2D diagram, and the sector with moved stars marked**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Reuse the system diagram of
  ADM.52 to draw a plan: the system before and after side by side with
  changed, added and removed bodies marked, and the sector view with
  moved systems drawn from old to new position. Done: both views on the
  approval screen with a browser test.
  Prerequisites: ADM.52, ADM.66. Related: ADM.57, ADM.52.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.68 Plan history: every plan with who asked, approved, applied and undid it, and an undo button**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. An admin page lists plans by
  state, object, requester and approver, opens any plan as it was
  approved, and undoes
  an applied plan when nothing newer touched its objects (the undo
  itself is a plan that goes through approval). Done: the page, undo
  through approval, and a browser test.
  Prerequisites: ADM.66, ADM.60. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)
  Folded in (2026-11-07, Boss approved the TODO plan): USR.24 Audit view for roles and requests: who changed a role, who asked, who decided. Its Done line: the view with tests that each row names the requester and the approver.

- [ ] **ADM.69 Keep-or-regenerate matrix: the one screen component every regen screen uses**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. In every regen screen the
  admin picks what to keep and what to regenerate: a list of the
  object's aspects, each a keep, regenerate or set-to-value control,
  with presets (regenerate everything, keep everything except one
  aspect, keep only the name), locked aspects shown as kept and fixed,
  and the conflicts from the resolution step shown as they appear. Build
  it as one component for the object, system, sector and region screens.
  Done: the component, used by one screen to prove it, with a browser
  test.
  Prerequisites: ADM.64, ADM.65. Related: ADM.57, ADM.35.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.70 Specification form: "regenerate to this specification" built from the aspect catalogue and the system generator options**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The input half of a regen
  screen: the values the admin may set (star class and mass, age, planet
  count, a habitable world, a binary, the +/- options of the system
  command and the system file keys) generated from the catalogue so a
  new aspect appears in every form without code. Done: the form, a round
  trip to and from a recipe (API.28), and a browser test.
  Prerequisites: ADM.62, ADM.69. Related: ADM.57, ADM.35, API.28.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.71 Move a star system or phenomenon within its sector or to another sector, as a plan**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The admin moves a star system
  or a phenomenon by new coordinates (the three coordinate forms of
  ADM.32, relative to the sector or the galaxy centre), by dragging on
  the Sector Map, or to the emptiest spot: the plan checks Hill spheres
  and cover lists, changes the sector membership and the neighbours'
  cover lists, and never moves anything else unless the admin approves
  it. Done: the plan operation, the Sector Map drag, and tests for a
  move inside a sector, across a sector edge and a refused move.
  Scope after the review (2026-10-16 review): the move operation and the
  drag; the placement functions (emptiest point, the three coordinate
  forms, random outside every Hill sphere) come from ADM.32.
  Prerequisites: ADM.32, ADM.65. Related: ADM.57, ADM.32.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.72 Edit a body's orbit: distance, eccentricity, inclination and angles, with its moons following, as a plan**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The admin sets a planet's or
  belt's orbital elements (distance, eccentricity, inclination, node,
  argument, phase) from its page or the system diagram of ADM.52; moons
  follow their planet, the plan checks Hill spacing and stability and
  recomputes `next_update_due`, and the velocity-vector edit of ADM.36
  is the same operation in another form. Done: the plan operation, the
  page form, and tests for a planet with moons and for a refused
  crossing orbit.
  Prerequisites: ADM.36, ADM.52, ADM.65. Related:
  ADM.57,
  ADM.36, ADM.52.
  Scope after the review (2026-10-16 review): the element form and the
  moons following; the operation itself is ADM.36's.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.74 Adjust the world to a density change: a plan that adds or removes systems so a region matches its new density**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. A density change on a region
  that already holds systems proposes the plan that makes the stored
  world match it: the systems to add (from the bright-star and fill
  backfill, with their draws) or to remove (the fewest, never a locked,
  named or populated one without the admin's approval), with counts per
  sector. Done: the plan generator, the approval of it through the
  screen of ADM.66, and tests that a raised and a lowered density each
  reach the target within a stated tolerance.
  Prerequisites: ADM.65, MAP.218. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.75 Rearrange a system around a change to a planet, moon or belt: the plan that fewest changes make valid again**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The admin changes one body (a
  class A planet to class M, a mass, a distance) and the system works
  out how to rearrange itself: which other bodies move, resize,
  regenerate, appear or go, chosen to change as little as possible,
  honouring keep marks and locks, validated for spacing, Hill spheres,
  the habitable zone and moons. The result is a plan, never applied
  silently. Generalises `validation.stabilize_star_system`, which moves
  bodies and never removes them. Done: `rearrange(system, change,
  marks)` returning a plan, tests for the A to M case, a refused case
  that explains why, and a determinism test.
  Prerequisites: ADM.64, ADM.65. Related: ADM.57, ADM.6.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.76 Rearrange a system around a change to a star: class, mass, luminosity or companions**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The same planner for a star
  change: a new class or mass moves the habitable zone and the frost
  line, so bodies rescale or move with it; a companion added or removed
  in a multi-star system changes which orbits are stable. Extends
  `change_star` in planetgen/admin/edits.py from a single star to every
  kind of system. Done: the star cases of `rearrange`, tests for a
  single star, a binary and a three-star system, and a refused case that
  explains why.
  Prerequisites: ADM.75. Related: ADM.57, ADM.7.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.77 Regenerate a planet, moon or belt to a specification, with a keep set, rearranging the system if it must**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The regen screen of a body:
  the specification form and the matrix; the request becomes a plan (the
  body redrawn with the kept aspects fixed, plus whatever the rearranger
  changes) that goes through approval. Done: the screen for planets,
  moons and belts, the plan, and a browser test of the A to M example
  from the headline.
  Prerequisites: ADM.70, ADM.69, ADM.75, ADM.66. Related: ADM.57,
  ADM.35, ADM.8.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)
  Folded in (2026-11-07, Boss approved the TODO plan): ADM.78 Regenerate a star or a whole system to a specification, with a keep set. Its Done line: the screen, the plan through approval, and a browser test that a kept name, position and chosen planet survive.
  Folded in (2026-11-07, Boss approved the TODO plan): ADM.79 Regenerate a phenomenon to a specification, with a keep set. Its Done line: the screen for each kind and a browser test for two of them.

- [ ] **ADM.80 Regenerate a sector or a region keeping chosen aspects: locked objects, positions, names**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. From the Galaxy Map,
  regenerate a sector, block, slab, wedge or any region (MAP.212) with
  the matrix: keep the stars' positions and names and redraw their
  planets, keep named systems, redraw the rest. The plan counts what
  changes per sector and goes through approval; a long run applies as a
  job. Done: the action, the plan, tests that locked and kept aspects
  survive, and a browser test.
  Prerequisites: ADM.69, MAP.212, ADM.74, ADM.66, ADM.65. Related:
  ADM.57, ADM.35, MAP.120.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.81 Edit any stored field of any object as a plan: one generic editor driven by the aspect catalogue**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. The detail screen of every
  object kind offers each stored field as an edit through a plan, with
  the same approval, history and undo; the field list comes from the
  catalogue, so a new column appears without new screens. Done: the
  editor for every kind with a browser test for a star, a planet, a
  nebula and a black hole.
  Prerequisites: ADM.62, ADM.66, ADM.69. Related: ADM.57, ADM.35.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.82 Unit finalizer: validate a system or sector, write it in one transaction, correct only a clashing name and derived columns, or reject with reasons**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Shared with 8.9 (generate
  anywhere; Boss, 1:33 PM EDT: build once what both need). A change plan
  (ADM.60) and a remote upload (API.8) both end the same way: a unit (a
  star system or a sector) is checked and written whole or not at all.
  Build it once in `planetgen/admin/finalize.py`: the physics and shape
  checks of the existing validator (ADM.5,
  `planetgen/generation/validation.py`), the check that the unit stays
  inside its sector, the one-transaction write through `db/edits.py`,
  the auto-fix limited to a clashing name and purely derived columns
  (the rule Boss accepted for uploads, 2026-10-10), a rename map, and a
  rejection that lists every reason and changes nothing. Done: the
  library with tests for a valid unit, a name clash, a derived column
  fix and each kind of rejection, and `save_system_edits` goes through
  it.
  Plan (6:20 PM EST on 2026-11-05): moved from 8.6 to 8.4 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): foundations of the edit-everything headline are
  built early, in the lightest version before it, so 8.6 is not one
  lump.
  Prerequisites: none. Related: ADM.57, ADM.60, API.8.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **ADM.88 Control database backup part: a dump of the planetgen_control schema (admin logins, API keys, run records) in the backup archive**
  Boss (2026-10-16, 1:59 PM and 2:00 PM EDT): "let's add backups of the
  control DB and backups of the parity data for DB repair." and "All
  those should be bz2 tarballed together." Boss (2:00 PM EDT): "we also
  have to build a way to use that data so build that out and let's make
  this targetted for v9.0 so incorporate the chain for these (restore /
  repair using backups) with that due date. Settings page is v8.1".
  Target 8.9 (the backups and repair chain, umbrella ADM.91); the
  settings page and the settings backups stay in 8.1 (ADM.83 to ADM.85).
  All backup pieces are parts of one `.tar.bz2` archive (ADM.87);
  retention is `settings.backups_kept` (default 20, 1 to 200). The
  control database (`control_database`, default `planetgen_control`)
  holds the admin identities, API keys, naming key and run records;
  nothing backs it up. This item is the part that dumps it into the
  archive: `mysqldump --single-transaction` (the credentials go through
  a temporary 0600 option file, never the command line; no replication
  flags, which MySQL 8.4 and MariaDB 11.4 do not share), leaving out the
  sessions table, written to `control/`. The archive holds password
  hashes and key hashes, so only admins may download it, and from 8.2
  only the Owner (ADM.86). Done: the part registered with ADM.87, a
  missing `mysqldump` reported with the install step, a test that
  sessions are not in the archive, and a test that the dump loads into a
  scratch schema (the restore itself is ADM.89).
  Prerequisites: none. Related: ADM.43, ADM.85, USR.2.

- [ ] **ADM.89 Control database restore: load a backed-up planetgen_control into a scratch schema, check it, then replace the live schema, from the command and from the settings page**
  Boss (2:00 PM EDT): "we also have to build a way to use that data so
  build that out and let's make this targetted for v9.0 so incorporate
  the chain for these (restore / repair using backups) with that due
  date. Settings page is v8.1". Target 8.9 (the backups and repair
  chain, umbrella ADM.91); the settings page and the settings backups
  stay in 8.1 (ADM.83 to ADM.85). All backup pieces are parts of one
  `.tar.bz2` archive (ADM.87); retention is `settings.backups_kept`
  (default 20, 1 to 200). Using the control part of an archive: the
  restore loads the dump into a scratch schema, checks the tables, row
  counts and the schema version against the live code (an archive from a
  newer version is refused, an older one is migrated by the normal
  update), then replaces the control schema in one step, behind a
  confirmation page that names what will be lost (every change since the
  archive) and behind the update guard (OPS.41, OPS.53, OPS.54: refused
  while maintenance, an update or a run is active). It is logged, ends
  every session and makes the admin sign in again. `planetgen.cli.backup
  restore --part control ARCHIVE` and the "Restore" action of the backup
  list (ADM.85) use it, so the control part restores like the settings
  part. Done: the restore with tests for a good archive, a refused
  archive from a newer version, a refused restore while the guard is on,
  and a restore that fails in the scratch schema and leaves the live
  schema untouched.
  Prerequisites: ADM.88. Related: ADM.85, ADM.43,
  ADM.91.

- [ ] **ADM.90 Database health and repair page: run the check, see damaged and unprotected sectors, repair from the live parity or from an archive, restore parts, as a queue job**
  Boss (2:00 PM EDT): "we also have to build a way to use that data so
  build that out and let's make this targetted for v9.0 so incorporate
  the chain for these (restore / repair using backups) with that due
  date. Settings page is v8.1". Target 8.9 (the backups and repair
  chain, umbrella ADM.91); the settings page and the settings backups
  stay in 8.1 (ADM.83 to ADM.85). All backup pieces are parts of one
  `.tar.bz2` archive (ADM.87); retention is `settings.backups_kept`
  (default 20, 1 to 200). One admin page for everything in the chain:
  the DB.8 check result (damaged, unprotected and healthy sector counts,
  when it last ran), a "Run check" button that runs as a queue job, the
  list of damaged sectors with the source each repair would use (live
  parity, an archive chosen from the backup list, or the seed of DB.17),
  a "Repair" action that starts `repair-db` as a queue job with a
  progress bar and the report, and the restore actions of the backup
  list for the control and parity parts, all behind the update guard and
  a confirmation that names what will change. Done: the page and a
  browser test that runs a check on a damaged fixture galaxy, repairs it
  from an archive and shows a passing check.
  Prerequisites: DB.42, ADM.89. Related: ADM.85, DB.8, ADM.91.

- [ ] **ADM.91 Backups and repair, target 8.9: one bz2 archive of the settings, the control database and the parity data, and the ways to use it (restore the control database, restore parity, repair the galaxy, the repair page)**
  Boss (2026-10-16, 1:59 PM and 2:00 PM EDT): "let's add backups of the
  control DB and backups of the parity data for DB repair." and "All
  those should be bz2 tarballed together." Boss (2:00 PM EDT): "we also
  have to build a way to use that data so build that out and let's make
  this targetted for v9.0 so incorporate the chain for these (restore /
  repair using backups) with that due date. Settings page is v8.1".
  Target 8.9 (the backups and repair chain, umbrella ADM.91); the
  settings page and the settings backups stay in 8.1 (ADM.83 to ADM.85).
  All backup pieces are parts of one `.tar.bz2` archive (ADM.87);
  retention is `settings.backups_kept` (default 20, 1 to 200). Umbrella
  of the chain; it is done when its items are. The archive mechanism and
  the settings part are in 8.1 (ADM.87, with ADM.83 to ADM.85); the
  control database and parity parts, their restores, the repair from an
  archive, the repair page, the end-to-end test and the guide are in
  8.9 (moved from 9.0, Boss, 2026-10-16, 11:26 PM EDT).
  Prerequisites: ADM.88, ADM.89, DB.42, ADM.90, TEST.180,
  DOC.56, OPS.55. Related: ADM.43, ADM.87, DB.9.

- [ ] **ADM.94 Density override store and the fill read: set, undo and combine overrides for any region, and have later fills use them**
  Split from MAP.119 (2026-10-16, Boss 1:07 PM EDT: look at each item
  for smaller chunks and shared work). Write the library under
  planetgen/admin: `set_override(region, multiplier, admin, reason)`,
  `undo_override(id)` (append-only, the undo is a reverse row),
  `multiplier_for(sector)` combining overlapping regions in a stated
  order (narrowest wins), the range 0.1 to 10 on a log scale (a typed
  value beyond it with a warning), an activity-log entry for each
  change, and the read in the sector fill so a later fill multiplies its
  `--density` and records `density_multiplier_used` and `override_id`.
  Only unfilled sectors are affected; the function reports how many
  sectors in a region are filled and unaffected. A block or slab is a
  region object (GEN.302), so there is no separate block-or-slab path.
  Done: the library over `region_density_overrides` (DB.38), the fill
  read, and tests for set, undo, two overlapping regions in a stated
  order, a filled sector left alone and the logged entry.
  Prerequisites: GEN.302. Related: MAP.218.

- [ ] **ADM.95 A remote run is a job: it shows in the job tree and the job page with its progress and report**
  Split from API.3 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). An upload run appears in the job tree
  and on the job page (ADM.10, ADM.12) like a server-side run: who
  started it, its claimed sectors, units sealed, verified and finalized,
  rejected units with reasons, last contact, and the final report; the
  log follows the UX.102 standard. Done: a run created through the
  upload routes appears in the tree, the page updates as batches arrive,
  and a browser test checks the page for a running, a finished and a
  stalled run (the stalled one links to the incomplete uploads page,
  ADM.13).
  Prerequisites: API.8. Related: API.3.

- [ ] **ADM.130 Aspects for civilizations: species, nations, cities, ports and stations in the aspect catalogue, with keep marks and locks**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Extend
  the aspect catalogue (ADM.62, ADM.63) with the settlement objects so
  the keep-or-regenerate matrix (ADM.69) and the locks (ADM.65) cover
  them: species traits and tech, nations (name, government, land share,
  dominance, dominant flag), cities (name, population, position, nation,
  capital flag), ports and stations (type, owner, place), with the
  dependencies between them (a city's nation, a nation's capital) and
  the rule that a regeneration of a planet keeps locked nations and
  cities. Done: the catalogue lists every settlement field with its
  dependencies and a test checks each stored column is an aspect.
  Version 8.6, phase 1-2 of that version. Owner: the Edit everything
  lane. Rules for every item of this tree: draws go through draw.py (one
  named stream per draw, order fixed); a PR that changes drawn output
  carries `tests.golden_update --reason ... --affects population` and
  takes the next epoch; every number it adds has a unit or scale
  (GEN.772) and a column_units entry (new numeric columns in
  db/column_units.py); every stand-in value gets a GEN.725 registry row
  with its tier and tweak labels; tests are `scripts/test.py changed
  --resume` only; no fixed content from the Milky Way or the Solar
  System.
  Prerequisites: POP.22. Related: ADM.62, ADM.63, ADM.64, ADM.65, DB.104, POP.26.
  ADM.69, POP.13.
  Research (2026-10-09, Progress): Governments (polities) are aspects
  too: count, homeworld, reach, territory and capital (storage DB.104,
  generation POP.26).

- [ ] **ADM.131 Editable civilizations: edit a species, rename or split a nation, move a city, transfer a city between nations, set the dominant nation and place or remove a port, as approved plans**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." On the
  plan engine (ADM.58 to ADM.60) and the approval screen (ADM.66):
  editors for the species (POP.13 covers its page), nations (rename,
  change government, change land share, add or remove a nation, set
  dominance and the dominant flag), cities (rename, resize, move on the
  planet, transfer to another nation, set the capital) and ports and
  stations (add, remove, move, change owner). Every edit is a plan with
  before and after, undoable, and an edited object is marked admin-made
  and survives a rescan and a reseed. Done: each editor makes a plan,
  the plan applies and undoes, an edited city survives `settlements` run
  again, and an end-to-end test over the headline scenario (move a city
  to a rival nation). Version 8.6, phase 3. Owner: the Edit everything
  lane. Rules for every item of this tree: draws go through draw.py (one
  named stream per draw, order fixed); a PR that changes drawn output
  carries `tests.golden_update --reason ... --affects population` and
  takes the next epoch; every number it adds has a unit or scale
  (GEN.772) and a column_units entry (new numeric columns in
  db/column_units.py); every stand-in value gets a GEN.725 registry row
  with its tier and tweak labels; tests are `scripts/test.py changed
  --resume` only; no fixed content from the Milky Way or the Solar
  System.
  Prerequisites: ADM.130. Related: ADM.52, ADM.58, ADM.60, ADM.66,
  ADM.81, POP.13.

- [ ] **ADM.133 Admin edits of resource locations: change a belt, field or body's resource grades and scores as an aspect of the edit-everything plan, with a lock so regeneration keeps them**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" Add resource grade, mass and
  score of a belt, field, giant or icy body to the aspect catalogue
  (ADM.62) so an admin can change them in a plan, see the before and
  after on the approval screen, lock them, and have regeneration and the
  nightly scan keep an edited value; the Edit any field editor lists
  them. Done: an edit round-trips through plan, approval and lock in a
  test. Version 8.6, phase 4. Owner: pool with the edit-everything lane.
  Rules: draws through draw.py; stand-ins get GEN.725 registry rows with
  tier and tweak level; every number has a unit or scale (GEN.772) and a
  column_units entry; a change to drawn output carries
  `tests.golden_update --reason ... --affects fill` and the next epoch;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the resource locations
  tree: GEN.798, DB.106, GEN.799, MAP.312, UX.223, TEST.386, NAV.64,
  ADM.133, DOC.81, API.34, MAP.313; nothing in 8.1.
  Prerequisites: DB.106, GEN.799. Related: ADM.62, ADM.130, ADM.131.

- [ ] **ADM.156 (bug) _generation_since**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **ADM.157 (bug) "Around a sector" reads a printed hex id**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **ADM.159 (bug) Restoring the oldest backup of a full folder deletes it and answers 500**
  backup/core.py restore takes its safety archive before it reads the archive, and the safety take prunes the oldest, which is the one being restored; tarfile then raises FileNotFoundError, which the routes do not catch. Read the parts right after the check, spare the archive being restored, and test the oldest of a full folder, keep 1, and a vanished archive.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **ADM.160 (bug) The backup download reads the whole archive into memory and may be cached**
  Stream it with `send_file` and `Cache-Control: no-store` (the archive holds secrets).
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **ADM.162 (bug) planetgen config dies at import on a refused config.json**
  `db.store` builds `MySQLConfig()` at import, so check and restore cannot run; and `_restore_plan` refuses a restore when today's file is not JSON.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **ADM.163 Admin database search that bypasses the job queue**
  Boss, 1:05 PM EST 12-18 (admin redesign, item 3): replaces the what has been made so far link. Default view is the last changed 50 per page; a search bar takes field directives (planet-class, star-class, stars:N), with built-in help and Discord-style autocomplete. It reads the database directly, never through the job queue.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **ADM.164 An Orbital update admin section**
  Boss, 12-18 (admin redesign, item 5): shows what the last orbital update changed and can run it by hand.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **ADM.165 A Downloaded data admin page**
  Boss, 1:33 PM EST 12-18 (admin redesign): each downloaded dataset has its own download, delete and backup buttons, plus global versions of the same, for backups and offline installs.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **ADM.166 An Idealize option on a planet's admin page, beside Regenerate**
  Boss, 1:44 PM EST 12-18: in the admin items for a planet, along with Regenerate, an Idealize option that tweaks the planet's existing stats (temperature, gravity, composition and the rest) toward a more idealized version of its class. It runs only when the admin asks for it and never during generation. Reuse the admin edit path (`admin/edits.py`, `planets.remake_end_stages`) so everything that depends on the changed numbers is remade, and keep the logged change visible on the page.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

## SEC: Security

The login protection of 2026-10-01 (SEC.1, SEC.20 to
SEC.28: the always-on activity log, per-address and per-username
lockouts, trusted devices, the password blocklist and hashing cost,
two-factor sign-in and the fail2ban example) shipped in PRs #217, #220
and #221.

Design: [docs/design/operations/login-brute-force-protection.md](design/operations/login-brute-force-protection.md)

- [ ] **SEC.33 Release gate: a full security code audit of the whole code base, done before every major or minor version change (8.1 first)**
  Boss, 2026-10-21, 5:10 PM EDT: before 8.1 is stamped finished there
  must be a full security code audit, and it MUST be done before every
  single major or minor version change (8.1, 8.2 and on to 9.0 and 10.0;
  the 8.0.NNNN builds are exempt). One standing item: it stays open and
  is re-run for each major or minor version change, never retired.
  Confirmed and narrowed to this wording by Boss, 8:01 PM EDT
  2026-10-22: required whenever the major or minor number changes, not
  for build numbers. Scope: every route, API
  endpoint and form; sign-in, sessions, cookies, CSRF, rate limits and
  lockouts; authorization and every admin page; all SQL and any string
  built into a query; file, path and upload handling and the tile cache
  and jobs directory; the stored-XSS and output-escaping paths in
  templates and JavaScript; the Content-Security-Policy and headers;
  secrets, config and settings handling; the dependency list and its
  known vulnerabilities (pip and npm lockfiles); the install, update and
  deployment scripts and the systemd and Apache or nginx examples; the
  Redis and job-queue inputs; and anything new since the last pass (use
  git log since the last audited release). Run the repository's own
  static checks and add a scanner pass where one can run without the
  network. Done: for the release, a dated report
  (/mnt/project-files/reports/release-audit-security-<version>.md,
  linked from the goal issue and logged on this item as 'Release log:
  <version>, <EDT date and time>, <commit>') that names the commit
  audited, lists what was covered and what was not, and files every
  finding as its own item (a high or critical finding blocks the release
  until fixed and merged; the rest are filed with an owner). The release
  is not stamped while the report for its version is missing, or while a
  finding it marks blocking is open. Proposed owner: its own thread,
  started when the version nears close (8.1: after the whole-sphere
  audits TEST.185, TEST.184, TEST.159 and TEST.160 merge, so the audit
  sees the final code); it must not be the lane that wrote the code
  under audit.
  Ordering (TODO thread, 6:40 PM EDT 2026-10-21): this audit runs after
  the performance profile PERF.146 so it sees the final code.
  Owner: a new audit thread, started when PERF.146 closes (Boss, 7:44
  PM EDT 2026-10-22: all five cores on 8.1; this replaces any earlier
  owner line).
  Method: follow /mnt/project-files/reports/audit-playbook-2026-10-22.md
  (the coordinator, relayed 7:58 PM EDT 2026-10-22 as the lane's clock
  reads).
  Gate rule (Boss, 8:04 PM EDT 2026-10-22): the
  version is not stamped while a confirmed Critical or High finding is
  open; Mediums are filed with owners; data loss, corruption or broken
  seed reproducibility counts as High. This holds unless Boss
  specifically authorizes an exception.
  Prerequisites: none. Related: TEST.261.
  Release log: 8.1 first pass, 6:00 PM EST on 2026-11-06, d371f13e1 (report /mnt/project-files/reports/release-audit-security-8.1.md, verdict PASS WITH FILED ITEMS, no Critical or High; findings filed as SEC.37 to SEC.42; the delta pass runs at the end of 8.1).

- [ ] **SEC.51 (bug) The activity log pattern ends in \Z**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **SEC.52 (bug) cachebuild trusts its marker files**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **SEC.53 (bug) A refuse marker is believed only from root or the site user**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **SEC.54 (bug) lift_lockout with an empty user lifts nothing**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **SEC.55 (bug) Ten admin read routes ask for a fresh login**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **SEC.57 (bug) The job argument encoder stores the MySQL password in the Redis job hash**
  api_jobs.encode_argument; it also reaches the append-only file. Bug hunt find 14.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

## TEST: The test suite

From the test suite plan of 2026-10-01 (Boss: "build me a list of TEST
items (TEST.x) to build our testing suite to cover all edge cases, and
prepare to do another solid full on bug hunt. Don't implement just plan
for it"). Each item ends with its areas in brackets. "Suspected bug"
means read from the code, not reproduced yet; the bug hunt confirms or
clears each one.

### Infrastructure and CI

- [ ] **TEST.169 Admin page browser tests: every admin page and task works end to end after the streamline**
  Boss (2026-10-16, 12:52 AM EDT): "also we need to run an interface
  update on everything once this is done so all the controls work
  properly, then run the ADM update chain since our admin pages need
  desperately to be streamlined and fixed, they aren't very usable."
  Done: a browser test per admin task of the audit (ADM.55): add a
  sector, regenerate, backfill, erase, edit an object, read a job and
  its log, change a setting, confirm and cancel a queue action; fails on
  a console error, a bad response or a control that does nothing. Runs
  after ADM.56 and again at the end of the chain.
  Scope after the review (2026-10-16 review): the per-task scripts for
  the admin tasks of ADM.55 (add a sector, regenerate, backfill, erase,
  edit an object, read a job and its log, change a setting, confirm and
  cancel a queue action), written on the harness of TEST.168; it adds
  nothing to the failure rules.
  Prerequisites: TEST.168. Related: TEST.168, ADM.55.

- [ ] **TEST.175 Edit everything end to end: the headline scenarios with approval and undo**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. Browser and server tests of
  the headline cases as an admin would run them: change an A planet to
  class M and approve the rearranged system; move a star in a sector;
  change an orbit; change a region's density and approve the added and
  removed systems; regenerate a star to a specification keeping its name
  and a planet; then undo each. Done: one test per case, each asserting
  the stored rows before, after approval and after undo.
  Prerequisites: ADM.77, ADM.71, ADM.72, ADM.74, ADM.80,
  TEST.168.
  Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **TEST.176 Plan engine properties: any sequence of edits leaves every system valid, and undo restores every row**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. A randomised test over many
  seeded systems: apply random plans (moves, orbit edits, class changes,
  star changes) and assert every system still validates and no locked
  aspect changed; undo them in reverse and assert every stored row
  equals the original. Done: the test, runs in the gate with a fixed
  seed set and in `full` with a larger one.
  Prerequisites: ADM.76, ADM.60, ADM.77. Related: ADM.57.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **TEST.177 Edited sectors survive repair, regeneration and the golden seed**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. A golden-seed test with edits
  applied: rebuild the sector from its seed (DB.17) and from parity
  (DB.9) and assert the replayed journal gives the edited rows; assert a
  generator epoch change lists the rows that cannot replay instead of
  dropping them. Done: the test.
  Prerequisites: ADM.61, ADM.80. Related: ADM.57, TEST.77.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **TEST.178 Roles end to end: user, moderator and admin through the whole request chain**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three roles, User, Moderator and Admin (plus the Owner tier above Admin); users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. Browser and server tests: a user requests, a moderator
  approves and it applies; a moderator requests and only an admin can
  approve; an admin edits with preview and confirm and no second
  approver; a self-approval is refused; a role change takes effect at
  once; a hidden request stays hidden. Done: one test per case.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): say "three roles plus
  the Owner tier": User, Moderator and Admin are the roles, and the
  Owner is an account tier above Admin (ADM.86, USR.2), not a fourth
  role.
  USR.23 (email notices) was deferred to a later version (Boss, 11:08 AM EST on 2026-11-07), so this test no longer needs it and skips the notices.
  Prerequisites: USR.18, USR.19, USR.16, USR.21, USR.22, ADM.68.
  Related: USR.25.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **TEST.179 Permission matrix test: every route and page checked for every role against the catalogue**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three roles, User, Moderator and Admin (plus the Owner tier above Admin); users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A generated test walks the route map and the page list and
  asserts the response for user, moderator, admin and Owner matches the
  catalogue, so a new route without a permission fails. Done: the test
  in the gate.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): say "three roles plus
  the Owner tier": User, Moderator and Admin are the roles, and the
  Owner is an account tier above Admin (ADM.86, USR.2), not a fourth
  role.
  Prerequisites: USR.14. Related: USR.25.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **TEST.180 Backup and repair end to end: take a full archive, lose the control schema and the live parity file, restore and repair, and prove the galaxy and the logins come back**
  Boss (2:00 PM EDT): "we also have to build a way to use that data so
  build that out and let's make this targetted for v9.0 so incorporate
  the chain for these (restore / repair using backups) with that due
  date. Settings page is v8.1". Target 8.9 (the backups and repair
  chain, umbrella ADM.91); the settings page and the settings backups
  stay in 8.1 (ADM.83 to ADM.85). All backup pieces are parts of one
  `.tar.bz2` archive (ADM.87); retention is `settings.backups_kept`
  (default 20, 1 to 200). One scenario test on a small galaxy: take a
  full archive (settings, control, parity), damage sectors in the galaxy
  database, delete the live parity file, drop the control schema, then
  restore the control part, repair from the archive, run the check and
  sign in again; also an archive with a corrupted part refused, one-part
  restore leaving the others alone, retention keeping the newest full
  archive, and every restore refused while the update guard is on. Done:
  the test in the gate, with the run named in the PR.
  The nightly step's own unit tests (due and not due, the pruning by
  kind) belong to OPS.55; this scenario only checks that retention keeps
  the newest full archive.
  Prerequisites: ADM.89, DB.42, ADM.90, OPS.55. Related: ADM.91.

- [ ] **TEST.182 Put one block-first backfill into the golden galaxy**
  Split from GEN.42 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). TEST.77's golden galaxy runs a
  backfill whose blocks are too small to take the candidate path; force
  the candidate path for one block (a test hook) and update the golden
  through the `golden_update` tool, with the epoch bump. Done: the
  golden contains a block-first backfill and fails when the candidate
  path's draws change.
  Owner: unassigned (was Lane 15) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: GEN.309. Related: GEN.42.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 16) (galaxy fill).

- [ ] **TEST.204 Family plausibility tests: masses, sizes, indices, bulge shares, bar fractions and arm pitch fall inside the published ranges**
  Boss (2026-10-16, 8:48 PM EDT, for 9.4): different galactic models for
  generation based on known galaxy types, as a chain of required items
  counted back from 9.4. Over many seeds, each family's drawn masses,
  sizes, Sérsic indices, bulge-to-total, bar fractions and arm pitch
  angles fall inside the ranges GEN.378 states, and the scaling
  relations show their slopes (mass-size, mass-metallicity,
  stellar-to-halo, M-bulge); the real galaxies' numbers are reference
  points the draw must be able to produce, never presets; a failure
  lists the parameter and the mass bin, like TEST.196.
  Addition (TODO thread, 2026-10-21): the lever ranges of the shape
  dials (GEN.601, ranges sourced by GEN.609) are plausibility bounds
  too: a test sweeps every slider across its range at several seeds and
  asserts the family stays inside the published bands, and that the
  warning of GEN.606 fires only outside them.
  Prerequisites: GEN.389. Related: TEST.196, GEN.366.
  Design: [docs/design/galaxy/galaxy-types.md](design/galaxy/galaxy-types.md)

- [ ] **TEST.212 A radiation sweep over every class: transmission, greenhouse, shielding and dose agree with the composition**
  Boss (2026-10-16, 11:58 PM EDT, composition joins the 9.0 headline):
  "atmosphere composition and planet/moon/star/everything composition is
  going to be the joint headline of v9.0 ... we need to know the
  compounds, minerals, and such make up both atmospheres and stellar
  bodies of all sorts, what is there and all the stats needed to include
  it in our calculations. The idea is that every body will have figures
  on its composition based on actual science and not made up where we
  can avoid it. I'm perfectly ok with drawing the density and other
  figures we draw now and then filling in compositions that fit that
  designation. That is perfectly fine, or we can pick the most basics
  and build either way works." Plan note:
  docs/design/composition/composition-model.md. Generate planets and moons of every
  class and check: the band transmissions are between 0 and 1 and follow
  the mixture; the greenhouse follows the infrared opacity; the dose
  follows the column, the cutoff and the ground's composition; the
  stored temperature agrees with the albedo and greenhouse that the
  radiation gives; habitability reads the same numbers; and the text
  quotes them. Done: it passes on a generated galaxy and fails when any
  rule is broken (a test that breaks each in turn).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.444, GEN.446. Related:
  TEST.209,
  TEST.210, TEST.211.
  Owner: unassigned (was Lane 14) (proposed by the TODO thread, the same planet generation
  code as the atmosphere items Boss gave it; to be confirmed).
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): one shared fixture: a generated galaxy holding every
  planet, moon and star class, built as a census check on TEST.186's
  harness; TEST.209, TEST.210, TEST.211 and TEST.212 are four rule sets
  over it, not four builds.

- [ ] **TEST.222 Remove the NumPy 2.5 deprecation filter around the skimage marching-cubes call once scikit-image stops raising it**
  Found by Lane 15 while fixing TEST.188 (2026-10-17, 12:50 PM EDT as the
  lane reported; merged #2050), filed by the TODO thread. The NumPy 2.5
  deprecation comes from inside scikit-image's marching cubes, not from
  our call, so Lane 15 filters that warning around the call in the nebula
  mesh builder. Do: when a released scikit-image no longer raises the
  warning, delete the filter and its comment from the nebula mesh
  builder. Done: the filter is gone, `python -W
  error::DeprecationWarning -m pytest -q src/tests -k nebula_shape`
  passes without it, and the pinned scikit-image version in the
  requirements is the one that fixed it. Waits on an upstream release,
  so it is not part of a version's build; check the pinned version when
  the requirements are next locked.
  Prerequisites: none. Related: TEST.188.

- [ ] **TEST.226 Tests for the plan configuration and its two switches: the interior is identical with each combination, off generates nothing beyond the boundaries, addresses outside them are refused, the 8.1 sphere is the all-on case**
  Boss, 2026-10-17, 4:31 PM EDT: "begin planning for the halo and
  intergalactic generation to be a switch that defaults to off, put that
  in for 8.5 please, we'll get it working first." Changed by Boss,
  2026-10-17, 4:48 PM EDT: "Make there be 2 switches, halo and satellite
  galaxies, both default to off, halo doesn't mean satellite galaxies,
  they are separate commands used to configure the plan. That plan
  configuration tells scatter and sector generation the boundaries of
  the sector plan and control how far scatters can go around the galaxy
  and what sector addresses are valid." Done: a test that generates the
  same seed with every combination of the halo and the satellite
  galaxies (both off, either, both on) and compares the interior
  sectors, bright stars and phenomena inside the outline row for row; a
  test that with a switch off no new row is made beyond the boundary it
  controls and none of its commands was selected, and that content
  already stored stays readable for display, search and routing after
  the switch is turned off (Boss, card 7); a test that sector generation
  refuses an address outside the configured boundaries with the reason,
  naming the switch that is off (the refusal supersedes GEN.235's
  generate-anywhere-in-reach rule and `outside_ok`), and that scatter
  and sector generation take their boundaries only from the
  configuration; the whole-sphere audits (TEST.159, TEST.160, TEST.185)
  run with both switches on and say so; a migration test that an
  existing galaxy with halo or satellite content reads those switches as
  on and one without as off. Owner: Quality (proposed).
  Prerequisites: GEN.538, GEN.539, GEN.540. Related: GEN.538, GEN.539,
  GEN.540, TEST.159, TEST.160, TEST.185.
  Decided (Boss, 2026-10-17, card tapped 4:56 PM EDT, "Migrate in 8.5",
  relayed by the coordinator): a galaxy created in 8.1 keeps its halo
  and satellite content, and the 8.5 migration sets that galaxy's halo
  and satellite galaxy switches to on if it holds that content (each
  switch on its own); only a galaxy created after 8.5 defaults both off.
  No change to 8.1.
  Decided (Boss, 2026-10-21, 9:21 to 9:24 PM EDT, eight cards in the
  Plan configuration design thread; report
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  card 7 keeps stored content visible when a switch is turned off, so
  "nothing drawn, picked or offered beyond the boundaries" no longer
  holds; the tests above are worded to that. Add a test that turning a
  switch on later makes only the missing kind-and-region runs (decision
  5), and that `plan` refuses, naming the halo command, when its outline
  would pass a stored halo reach.
  Decided (Boss, 2026-10-21, 9:26 to 9:29 PM EDT, cards 9 to 11, section
  "Sub-option to card 7" of
  /mnt/project-files/reports/gen537-plan-configuration-decisions-2026-10-22.md):
  a test (GEN.620) that after a removal no row remains in the region,
  its cells are refused with the reason, the interior is identical, and
  switching on again regenerates the region from the seed with the same
  object IDs.

- [ ] **TEST.239 Tests for the unified chain: determinism by host, representation counts per kind and level, rogue and comet rates, derived remnant shares**
  Part of GEN.550 (Boss's request, 2026-10-17, 11:19 and 11:21 PM EDT as
  the coordinator relayed). Design draft
  /mnt/project-files/design-drafts/unified-star-like-objects.md (the design thread 'Unify star-like objects (2026-10-17)'; now docs/design/architecture/unified-star-like-objects.md, approved by Boss's eight cards on the design draft, taps 11:28 to 11:31 PM EDT, 2026-10-17, as the coordinator relayed (each the draft's recommended option)). Owners are Boss's card D7. U13 of the draft. Determinism by host:
  a system rebuilt from its seeds and stored members equals the stored
  one at every depth. Representation: counts per kind and per level
  (TEST.159, TEST.160), the multiplicity audit for planet and moon
  levels (TEST.162), the star composition sweep including the brown
  dwarf and remnant branches (TEST.211). Rates: rogue and comet rates
  against the cited ones, and the derived remnant shares against Boss's
  densities (U5) as targets that show the gap. Done: each test exists
  and passes, none is skipped or loosened. Owner: unassigned (was Lane 14) (Boss's card D7, 2026-10-17, 11:28 to 11:31 PM EDT as the coordinator relayed; Lane 14's 8.4 items stay held until its 8.1 chain is built) with the test lane, 8.4 phase 4. Standing rules
  for the whole chain: NO FIXED CONTENT (nothing copied from the Solar
  System or the Milky Way), the database schema is not a constraint, no
  backward-compatibility shims, every draw through the one wrapper
  `util/draw.py` (GEN.56), every recalled source verified by a lane
  before use under the standing source rules, and any change to a drawn
  value bumps the generator epoch (OPS.56 rule).
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.554, GEN.558, GEN.559. Related: GEN.550, TEST.159,
  TEST.160, TEST.162, TEST.211.
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): the Owner line's
  wording "Lane 14's 8.4 items stay held until its 8.1 chain is built" is
  stale: the hold is lifted. Lane 14 started its 8.4 items in the draft
  order of GEN.550 (in progress, reported 1:31 PM EDT 2026-10-18 on the
  lane's clock, on GEN.553 and GEN.565) and GEN.565a merged as #2274
  (reported 4:33 PM EDT 2026-10-18).
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **TEST.240 Round-trip and registry tests for the mass object core: every kind's stored row round-trips, and no kind table is named in a list the registry should own**
  Part of the unified orbited-body chain (GEN.550; design note
  docs/design/architecture/mass-object-class.md, decided: Boss's cards, as the
  coordinator relayed with the wake times converted: E2 tapped
  'Representability floor' at 11:46 PM EDT; E1 typed 'ok, I approve in
  the hybrid approach you outlined, let it to TODO and ship to into the
  plan' in the unified star-like objects thread at 11:48 PM EDT; E3
  tapped 'Inside host chain' at 11:48 PM EDT; E4 tapped 'Plan only' at
  11:49 PM EDT; the object-ID card 'IDs stay stable' at 11:49 PM EDT
  (2026-10-17)). Owners follow Boss's card D7 (Lane 14 chain and classes,
  Lane 11 storage). U13a of the design. Do: a test that every kind's
  stored row round-trips through the core and its profile (store, load,
  equal), and a test that fails if a kind table is named in a list that
  the kind registry should own (a grep-style check over the modules that
  held the 22-site lists). Done: both exist and run in the normal suite.
  Owner: unassigned (was Lane 14) with the test lane (Boss's card D7), 8.4 phase 4.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Prerequisites: GEN.565, DB.74. Related: GEN.550, TEST.239.
  Moved to 8.2 by Boss, 9:19 PM EST on 2026-11-11 ('plan approved', unified-chain cross-check, reports/unified-chain-crossref-2026-11-12/): the full recursion and the code and storage rebuild wait until the 8.1 fixes are in.

- [ ] **TEST.261 Release gate: a full bug hunt audit of the whole code base and its behaviour, done before every major or minor version change (8.1 first)**
  Boss, 2026-10-21, 5:10 PM EDT: before 8.1 is stamped finished there
  must be a full bug hunt audit, and it MUST be done before every single
  major or minor version change (8.1, 8.2 and on to 9.0 and 10.0; the
  8.0.NNNN builds are exempt). One standing item: it stays open and is
  re-run for each major or minor version change, never retired.
  Confirmed and narrowed to this wording by Boss, 8:01 PM EDT
  2026-10-22: required whenever the major or minor number changes, not
  for build numbers. Scope: the whole product as a user
  and an admin meets it, not only the diff. Every page and API route is
  driven on a freshly built galaxy and on a migrated database; every
  command and CLI path is run end to end (generate, plan, scatter, warm,
  migrate, update.sh, the maintenance timers); the map at every zoom
  level and the System, Sector and Galaxy views are opened at the edges
  of the data (empty sectors, the widest shell, the seam and the black
  hole); the job and queue paths are killed and resumed (stale locks,
  dead tasks, planetgen:run:active); the whole test suite runs with
  `scripts/test.py full --check`, and the flaky and skipped tests are
  listed and explained; the open bugs in docs/TODO.md and the 'could not
  reproduce' list are re-tried on the release candidate; the logs of the
  run are read for warnings and swallowed errors; and a fuzz and
  property pass covers the inputs the tests do not. Done: for the
  release, a dated report
  (/mnt/project-files/reports/release-audit-bug-hunt-<version>.md,
  linked from the goal issue and logged on this item as 'Release log:
  <version>, <EDT date and time>, <commit>') that names the commit
  audited, what was run and what was not, the full-suite result, and
  every bug found filed as its own item with kind, test, failure text,
  whether it fails on main, frequency and reproducer; a bug that breaks
  a headline feature, loses or corrupts data or stops a run blocks the
  release until fixed and merged, the rest are filed with an owner. The
  release is not stamped while the report for its version is missing, or
  while a bug it marks blocking is open. Proposed owner: Bug Hunt (it
  runs the audit; the fixes go to the owning lanes); the 8.1 pass starts
  when the whole-sphere audits merge and the security audit has begun.
  Ordering (TODO thread, 6:40 PM EDT 2026-10-21): this audit runs after
  the performance profile PERF.146 so it sees the final code.
  Owner: a new audit thread, started when PERF.146 closes (Boss, 7:44
  PM EDT 2026-10-22: all five cores on 8.1; this replaces any earlier
  owner line).
  Method: follow /mnt/project-files/reports/audit-playbook-2026-10-22.md
  (the coordinator, relayed 7:58 PM EDT 2026-10-22 as the lane's clock
  reads).
  Gate rule (Boss, 8:04 PM EDT 2026-10-22): the
  version is not stamped while a confirmed Critical or High finding is
  open; Mediums are filed with owners; data loss, corruption or broken
  seed reproducibility counts as High. This holds unless Boss
  specifically authorizes an exception.
  Dead-code pass (Boss, 8:04 PM EDT 2026-10-22): this audit includes
  removing old code that nothing uses any more, in small PRs, one
  area at a time. Code built for a pending feature stays (for example
  physics/body_positions.py, light_travel.py and planet_zones.py, whose
  callers are open items); keep anything tied to an open or planned
  item, and say in each PR which item keeps what is left.
  Prerequisites: none. Related: SEC.33.

- [ ] **TEST.314 Only classify writes the class column, and the class is recomputed when an input is edited**
  Step C5 of the condition-based classes build (design draft
  design-drafts/condition-based-classes-2026-10-23.md section 7, from
  Boss's 6:09 PM EDT 2026-10-23 decision that the class is assigned
  after generation from the finished body). Filed by the TODO thread at
  12:12 AM EDT 2026-10-24 because the steps had no item numbers. Part of
  GEN.647 and GEN.646. Do: a test that no code other than classify
  writes the class, and that editing a stored input recomputes it. Done:
  both tests pass. Owner: Condition-based classes lane.
  Prerequisites: GEN.679.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 03) (classes).

- [ ] **TEST.381 First live test pass of nations, cities and ports on a generated galaxy, before the 8.4 stamp**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." As
  TEST.380 does for species and polities: generate a galaxy, run
  `settlements`, read a planet page, a nation, a city and a port, check
  the dominance and the city to nation split against the design, and
  file every wrong or unclear result as its own bug item. Done: a dated
  report in reports/ and every finding filed. Version 8.4, phase 2.
  Owner: unassigned (was Lane 04). Rules for every item of this tree: draws go through
  draw.py (one named stream per draw, order fixed); a PR that changes
  drawn output carries `tests.golden_update --reason ... --affects
  population` and takes the next epoch; every number it adds has a unit
  or scale (GEN.772) and a column_units entry (new numeric columns in
  db/column_units.py); every stand-in value gets a GEN.725 registry row
  with its tier and tweak labels; tests are `scripts/test.py changed
  --resume` only; no fixed content from the Milky Way or the Solar
  System.
  Research (2026-10-09, Progress): Also check the governments: the
  option's count against the result, every homeworld inside its
  territory and each territory holding several worlds and sectors
  (POP.27).
  Prerequisites: POP.23. Related: TEST.380, TEST.261, POP.27.

- [ ] **TEST.382 First live test pass of the world population and the trade routes on a generated galaxy, before the 8.5 stamp**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." Generate a galaxy with spaceports, run `world-population` and
  `trade-routes`, read the pages and the map layer, check the
  populations against the habitability scores, the routes against the
  hop limit and the partner rule, the three map tools, and file every
  wrong or unclear result as its own bug. Done: a dated report in
  reports/ and every finding filed. Version 8.5, phase 4. Owner: unassigned (was Lane 04).
  Rules: draws through draw.py (GEN.774 streams); a PR that changes
  drawn output carries `tests.golden_update --reason ... --affects
  population` and the next epoch; every number has a unit or scale
  (GEN.772) and a column_units entry; stand-ins get GEN.725 registry
  rows with tier and tweak labels; a new command follows the PERF.120
  rules (one command does one thing); tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: POP.34. Related: TEST.380, TEST.381, POP.33, MAP.310, NAV.63.

- [ ] **TEST.386 First live test pass of the resource locations on a generated galaxy, before the 8.4 stamp**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" Generate a galaxy, run
  `resource-scan`, read the belt, field and giant pages, the lists and
  the POI filter on the maps, check the scores against the composition
  and the design's examples, and file every wrong or unclear result as
  its own bug. Done: a dated report in reports/ and every finding filed.
  Version 8.4, phase 2. Owner: unassigned (was Lane 04). Rules: draws through draw.py;
  stand-ins get GEN.725 registry rows with tier and tweak level; every
  number has a unit or scale (GEN.772) and a column_units entry; a
  change to drawn output carries `tests.golden_update --reason ...
  --affects fill` and the next epoch; tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Part of the resource locations tree: GEN.798, DB.106, GEN.799,
  MAP.312, UX.223, TEST.386, NAV.64, ADM.133, DOC.81, API.34, MAP.313;
  nothing in 8.1.
  Prerequisites: MAP.312, UX.223. Related: TEST.380, TEST.381, TEST.382.

- [ ] **TEST.443 Reclassification after an edit: an edited planet or moon changes class when its conditions cross a rule, and keeps it when they do not**
  The remainder of TEST.301 (its sweep part merged as #3619 with Bug 2:
  every planet and moon has a class of its own kind, classify is total
  and pure, the stored class equals the class the conditions give). It
  needs the edit path of 8.6 (ADM and map editing call classify again,
  DB.90). Do: a test that edits a body across a rule boundary
  (temperature, pressure or composition) through the plan engine and
  finds the new class and PHI-6 colour after approval, and one that
  edits a field not used by the rules and finds the class unchanged;
  undo restores the class. Version 8.6. Owner: unowned until 8.6.
  Changed by best-fit classes GEN.1205 to GEN.1208 (2026-10-31 9:46 AM
  EDT): Under best-fit (GEN.1207) a reclassification after an edit
  changes the letter when another class scores a higher match, and keeps
  it when the same class stays best; the test should assert on the best
  match, and also that class_match and the runner-up are recomputed.
  Prerequisites: ADM.80. Related: TEST.301, DB.90, TEST.176.

- [ ] **TEST.492 Census re-baseline for every oddity share and the prevalence suite rows (one pass after train 9)**
  Weird worlds build (Boss, 4:15 PM EDT 2026-10-30, goal issue #4117;
  design docs/design/systems/weird-worlds.md). Secondary and tertiary
  sources and stand-ins are accepted when each is registered in GEN.725
  with tier and tweak level; every rate marked [R] in the design must be
  confirmed by the lane that builds it. Test work with the trains: the
  share of each oddity among its gated population inside the literature
  range, and the isolation test. Owner: Bug 2 (train runner). Version
  8.1.
  Rings added (4:19 PM EDT 2026-10-30): The census also covers the ring
  shares (GEN.1054 to GEN.1058, design section 9) and the giant tilt
  (GEN.1053, GEN.1058): one pass after train 9.
  Prerequisites: GEN.1047.
  Design: [docs/design/systems/weird-worlds.md](design/systems/weird-worlds.md)
  Owner change (TODO) (2026-11-06 6:05 PM EST, efficiency hand-off, awaiting the lane's word): Lane 11 takes it: the oddity wiring chain as one stacked PR (modules by Lane 21, Aux 7, Lane 14 and Aux 3 are in the repo), then TEST.492 once.

- [ ] **TEST.582 Temperature coverage sweep: set the Blue cut and the Green and Yellow edges on a sweep that includes cold-mean worlds with warm regions and hot-mean worlds with cool regions, then re-baseline the TEST.430 prevalence census**
  Boss, 7:32 PM EST on 2026-11-04, decided the temperature coverage plan
  (reports/temperature-coverage-2026-11-04.md, section 9). Do: sweep the
  livable share over many generated worlds plus the report's ten example
  worlds, set the lenient Blue cut near 0.8 so Earth reads Blue and the
  Green and Yellow edges, register each as a stand-in in GEN.725 with
  tier and tweak level (L3 when tuned on the sweep); the score now rises
  as well as falls, so check cold-mean worlds with a large warm region
  and hot-mean worlds with cool regions and list which read higher and
  lower than the old mean-based score; re-baseline the TEST.430
  prevalence census after GEN.1265. Done: the sweep report in reports/,
  the registered thresholds, and the census green. Proposed owner: Lane 04
  (prevalence census owner), after GEN.1265. Filed by the TODO thread.
  Prerequisites: GEN.1265. Related: GEN.1265, TEST.430, GEN.725.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 03) (classes).

- [ ] **TEST.623 Contrast and browser colour tests for all six look and theme combinations (cockpit, chart, phosphor, each in light and dark)**
  Boss (5:54 PM EST on 2026-11-05) chose the Glass cockpit look as the
  pilot's console default and wants the other two looks, Chart room and
  Phosphor, available to users as selectable themes. Mockups with
  measured token values:
  /mnt/project-files/mockups/pilot-console-2026-11-05/. Do: extend the
  token contrast checker and the browser colour and layout tests to run
  every shared component and the main pages in all 3 x 2 combinations,
  failing on any text pair under 4.5 to 1, any control border under 3 to
  1, or any state shown by colour alone. Done: the test runs in the
  changed-files gate whenever a token file changes.
  Prerequisites: UX.132, UX.266, UX.267. Related: UX.43, UX.131, UX.132,, UX.268, UX.269, UX.270.
  UX.266, UX.267.

- [ ] **TEST.625 Ships and stations tests: position against the course planner, the arrival job, refused orbits, and determinism of generated traffic**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: tests that vessel_position agrees
  with the planner's travel times, that the arrival job flips states and
  appends a leg once, that an unstable orbit is refused with a reason,
  and that generated traffic from the trade flow is the same for the
  same galaxy and seed. Done: the file runs in the changed-files gate
  whenever a ships module changes.
  Prerequisites: USR.29, POP.11, MAP.391. Related: USR.10.

- [ ] **ADM.139 In the admin console, an option to look at and reset manually edited items that were generated (8.2)**
  Boss (2:21 PM EST on 2026-11-07, as the coordinator relayed), while answering GEN.229, where a re-roll leaves systems in admin-edited sectors alone and names them: "in the admin console for 8.2 lets have an option to look at and reset manually edited items that were generated". Do: an admin page that lists every generated item (sector, system, star, planet, moon, phenomenon) an admin has edited by hand, from the edit record the edit tools keep, showing what was edited and the generated value it replaced, with a reset for one item or a chosen set that restores the generated value by drawing it again from the item's own seed (the way the GEN.229 re-roll does) and records who reset it and when. A reset never touches facilities or a placed bright star without naming them first. Done: the page lists edited items with their original and edited values, a reset restores the generated value and clears the edit mark, a test covers a reset of one item and of a set, and the edit record keeps the history. Lock-free. Goal issue #2350. Version 8.2. Owner: none yet (a waiting lane takes it when 8.2 opens, confirmed with TODO). Filed by the TODO thread.
  Prerequisites: none (runs after GEN.229, merged). Related: GEN.229, ADM.43.

- [ ] **GEN.1434 Derived sky and clock fields from physics: gravitational time dilation, the host's sky size, the eclipse calendar and the solar-lens focus distance**
  Boss, 10:58 AM EST on 2026-11-08 (card answers relayed by the coordinator): rebuild the flavor text as a data file after train 18, GEN.1399 lands first as filed; the file is a gated tree that is walked so only options that work are gathered, classless, gates on properties of the planet or system only, life lines for all nine life classes, more kinds of objects covered; the derelict, wreck, megastructure and signal lines become an on/off ancient works setting chosen at galaxy planning; add the physics set only (not unobtainium or spice). Design: /mnt/project-files/design-drafts/flavor-text-gated-tree-2026-11-08.md. Findings: /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md. Lines: /mnt/project-files/reports/flavor-text-rewrites-2026-11-08.md. Do: the four derived values per body from stored mass, radius, orbit and host (report section 5.3 of /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md), as computed functions with units in the registry, each with a caller (the flavor slots of GEN.1430 and the Sensor view); stand-ins registered in GEN.725. Done: the Sun-Earth case, a close white dwarf case and a moon-eclipse case give the textbook values. Lock-free if derived only.
  Mutual-effects scope (Boss, 2:58 PM EST on 2026-11-08, 'everything in a system effects everything else in the system'; docs/design/generation/system-interactions.md): the sky size, the eclipse calendar and the clock fields count every source and every body of the system in the sky (second suns from GEN.1443, sibling planets and moons as eclipsers and transits), not the host and one moon alone; where a field stays host-only, say why and register it in GEN.725.
  Version 8.2. Owner (TODO, proposed 2026-11-08, confirm with TODO before taking): unassigned (proposed Lane 07 for the eclipse calendar and Lane 02 for the sky size; both lanes are closed). Prerequisites: none. Related: GEN.1430.
  Filed by the TODO thread.
  Boss, 7:24 PM EST on 2026-12-09: moved to 8.2 (a new feature with no owner; 8.1 keeps to physics and stable generation).

- [ ] **GEN.1435 Ancient works setting: tag the derelict, wreck, megastructure and signal lines (57 of 82) and a per-galaxy on/off choice at galaxy planning, on the same screen and storage as the fictional materials setting**
  Boss, 10:58 AM EST on 2026-11-08 (card answers relayed by the coordinator): rebuild the flavor text as a data file after train 18, GEN.1399 lands first as filed; the file is a gated tree that is walked so only options that work are gathered, classless, gates on properties of the planet or system only, life lines for all nine life classes, more kinds of objects covered; the derelict, wreck, megastructure and signal lines become an on/off ancient works setting chosen at galaxy planning; add the physics set only (not unobtainium or spice). Design: /mnt/project-files/design-drafts/flavor-text-gated-tree-2026-11-08.md. Findings: /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md. Lines: /mnt/project-files/reports/flavor-text-rewrites-2026-11-08.md. Do: tag nodes ancient_works (with sub-family tags) in the tree; a per-galaxy flag stored with the galaxy plan next to the fiction settings (DB.116 family, ADM.143 page fields, the CLI flag); the walk skips any tagged node when the flag is off. Default: ON in config.json (Boss, 3:27 PM EST on 2026-11-08: '1, on default'); the setting turns it off. Done: with the flag off no option from a tagged node is ever offered (the settings test of GEN.1438). Rides the 8.2 setting work.
  Version 8.2. Owner (TODO, proposed 2026-11-08, confirm with TODO before taking): unassigned. Prerequisites: GEN.1430. Related: ADM.143, GEN.1410, DB.116.
  Filed by the TODO thread.

- [ ] **GEN.1436 Natural signal resolution: sensor readings for unknown-origin signals that resolve to a cause (pulsars, giants with volcanic moons, masers)**
  Boss, 10:58 AM EST on 2026-11-08 (card answers relayed by the coordinator): rebuild the flavor text as a data file after train 18, GEN.1399 lands first as filed; the file is a gated tree that is walked so only options that work are gathered, classless, gates on properties of the planet or system only, life lines for all nine life classes, more kinds of objects covered; the derelict, wreck, megastructure and signal lines become an on/off ancient works setting chosen at galaxy planning; add the physics set only (not unobtainium or spice). Design: /mnt/project-files/design-drafts/flavor-text-gated-tree-2026-11-08.md. Findings: /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md. Lines: /mnt/project-files/reports/flavor-text-rewrites-2026-11-08.md. Do: signal lines whose cause is computed from stored properties (report section 6 of /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md), shown on the Sensor view channels; no signal is invented that the physics does not support. Done: each resolved signal names its real source and a census sample shows them. Lock item. Needs the Sensor view channels.
  Version 8.2. Owner (TODO, proposed 2026-11-08, confirm with TODO before taking): unassigned. Prerequisites: GEN.1430. Related: UX.286, UX.287.
  Filed by the TODO thread.

- [ ] **GEN.1438 Flavor tree tests: classless gates, quantities exist, every line reachable, coverage per life class and scope, order independence, plain words, settings pruning**
  Boss, 10:58 AM EST on 2026-11-08 (card answers relayed by the coordinator): rebuild the flavor text as a data file after train 18, GEN.1399 lands first as filed; the file is a gated tree that is walked so only options that work are gathered, classless, gates on properties of the planet or system only, life lines for all nine life classes, more kinds of objects covered; the derelict, wreck, megastructure and signal lines become an on/off ancient works setting chosen at galaxy planning; add the physics set only (not unobtainium or spice). Design: /mnt/project-files/design-drafts/flavor-text-gated-tree-2026-11-08.md. Findings: /mnt/project-files/reports/flavor-text-and-sci-fi-anomalies-2026-11-08.md. Lines: /mnt/project-files/reports/flavor-text-rewrites-2026-11-08.md. Do: the seven tests of section 5 of the design: no gate names a class letter, planet_class, a class fit or a derived class field (extend the class-last audit to scan the file); every gate quantity is in the quantity table; a census sample offers every line at least once (rare lines listed with a reason); coverage per medium, energy source, rung and scope; the same body yields the same line in any build order; every line passes the plain-words check with sample slot values; with a setting off, no tagged option is ever offered. Done: the tests pass on the file of GEN.1430. Lock-free, ships with GEN.1430.
  Version 8.2. Owner (TODO, proposed 2026-11-08, confirm with TODO before taking): unassigned (proposed Lane 13, closed; with GEN.1430). Prerequisites: GEN.1430. Related: GEN.1430.
  Filed by the TODO thread.
  Boss, 7:24 PM EST on 2026-12-09: moved to 8.2 (a new feature with no owner; 8.1 keeps to physics and stable generation).

- [ ] **GEN.1466 Galactic tide and passing stars on the outer edge of a system: the local galactic field sets the Oort-type cloud, the outer limit and the stability of very wide companions**
  Boss, 6:15 PM EST on 2026-11-08 (asked for gravity from every object in a system, even tiny ones); Lane audit reports/gravity-audit-2026-11-08.md, gap 3. Approved by Boss (6:17 PM EST on 2026-11-08, 'Send it to TODO for Train 21 build'): the whole all-objects gravity plan, GEN.1446 to GEN.1462 and these six gap items, is planned into Train 21 (order and lanes in docs/plan/lanes.md). Design note: docs/design/generation/system-interactions.md; every simplification goes in GEN.725. Do: the galaxy already has a gravity engine (galaxy/gravity_kernel.py, gravity_tree.py and db/gravity_grid.py) that treats a system as one point; feed its local tidal field and the encounter rate of passing stars into each system's outer edge, the extent of its comet cloud (GEN.1453, GEN.1457) and the stability screen of very wide companions. Read the galaxy code first and report which inputs exist. Stand-ins registered in GEN.725. Done: a system's outer edge depends on its place in the galaxy; a sample shows the spread; the galaxy and system scales stay separate in the code. Lock item (epoch) if a stored value changes.
  Version 8.2. Owner (TODO, proposed 2026-11-08, confirm with TODO before taking): unassigned (proposed Lane 16, closed). Prerequisites: none. Related: GEN.1453, GEN.1457, GEN.1456.
  Filed by the TODO thread.
  Split (TODO sweep, 2026-11-12): slice 0 lock-free: the galactic tide and passing-star terms as pure functions with tests (unwired); slice 1 lock: wire. Slice 0 can start now on its own branch and merge after the gate; slice 1 rides the earliest train.
  Slice 1 done (Train 68, PR 7616, 2026-11-30): the system edge reads the galaxy's own tide; cloud edge at 1 percent surviving share (TD1, 6.341, L2, recalled). Stays open for the later slices.
  Boss, 7:24 PM EST on 2026-12-09: moved to 8.2 (a new feature with no owner; 8.1 keeps to physics and stable generation).

- [ ] **DOC.114 Full refresh of all documents of all types against main: READMEs, design notes, plan files, reports, change notes, generated pages and help text**
  Boss, 6:13 PM EST on 2026-11-08 (as the coordinator relayed): 'do a full document update, ALL documents of ALL types, consolidate planning documents, and make sure to do a full refresh, unify all of our planning documents as best you can into one source, and let's also do a script that will build HTML pages that github will serve us up for us from the docs directory, also review and read through every single commit, todo, choice, issue, etc alive or dead, and add past choices and paths and trends to our design documents. Give it its own thread.' Owner: the docs thread (started by the coordinator). Docs only, lock-free; nothing is deleted, only archived; every live item stays with its number and link. Stage 1. Do: read every document under docs/ and the root READMEs, bring each into line with the code on main (names, numbers, versions, paths, finished items), fix broken links, and list what was changed in a report. Done: the docs tests pass and the report lists every file touched. Reuse the existing generators (scripts/build_todo_docs.py and the global docs build).
  Version 8.1. Prerequisites: none. Related: DOC.115, DOC.116, DOC.117.
  Filed by the TODO thread.
  Owner (TODO sweep, 2026-11-12): the docs thread.

- [ ] **DOC.117 History sweep: read every commit, item, choice, issue and pull request, alive or dead, and add past choices, rejected paths and trends to the design documents**
  Boss, 6:13 PM EST on 2026-11-08 (as the coordinator relayed): 'do a full document update, ALL documents of ALL types, consolidate planning documents, and make sure to do a full refresh, unify all of our planning documents as best you can into one source, and let's also do a script that will build HTML pages that github will serve us up for us from the docs directory, also review and read through every single commit, todo, choice, issue, etc alive or dead, and add past choices and paths and trends to our design documents. Give it its own thread.' Owner: the docs thread (started by the coordinator). Docs only, lock-free; nothing is deleted, only archived; every live item stays with its number and link. Stage 4. Do: read the commit history, TODO items (open, retired and dropped), Boss's decisions, issues and PRs, and write into the design documents what was chosen, what was rejected and why, and how each design changed over time (trends); one section per design area, with the item numbers and PRs as links. Reuse the existing decision and progress records (progress ledger, reports, memory of Boss decisions). Done: each design note has a history section; the docs tests pass; nothing invented, every statement traceable to a commit, item or report.
  Version 8.1. Prerequisites: DOC.114. Related: DOC.115.
  Filed by the TODO thread.
  Owner (TODO sweep, 2026-11-12): the docs thread.

- [ ] **API.43 A galaxy key and the site identity call: a short key made from the galaxy seed and the ID layout, stored with the galaxy and never changeable by hand, and GET /api/site returning it with the base address and API version**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: compute 8 hex digits from SHA-256 of the galaxy seed plus the Object ID layout, store it with the galaxy (reuse the galaxy settings storage and the Alembic runner, a migration, the unit registry if any), never editable by hand; add GET /api/site (name proposed, TODO decides) returning the galaxy key, the base address, the API version and whether the lookup contract is on; a wiped database with a new seed gets a new key, so an old link reads as 'from another map'. Done: the key is stable for one seed and differs for another; the call answers for the right key; the docs list the route.
  Version 9.1, phase 1. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: none. Related: API.44, DOC.118.
  Filed by the TODO thread.

- [ ] **API.44 The short address /o/<Object ID> that finds the kind and redirects, and one stable answer from /api/objects/<ref> that tells 'no longer charted' from 'wrong map'; check the anonymous read rule**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: add /o/<ID> that looks up the kind and redirects to /object/<kind>:<ID> or /phenomenon/<type>/<id> (reuse the existing object routes and reference_link helper pattern); /api/objects/<ref> answers a missing body with 'no longer charted' and the parent system ID when it can, and a ref carrying another galaxy key with 'wrong map'; write down and test whether anonymous reads of /api/objects/<ref> are allowed (the audit found none documented). Done: tests for each answer; the rule is documented.
  Version 9.1, phase 1. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: none. Related: API.43, DOC.118.
  Filed by the TODO thread.

- [ ] **SEC.47 Integration keys: issue, hash, scope, rotate and revoke an API key made by the PlanetGen owner for a linked site, limited to read-only calls on the object API and the site identity call**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: reuse the account-token library (USR.28) and the secret rules of the config writer where they fit; a key is shown once, stored hashed, sent in a header over https only (never in a URL), limited to read-only calls on /api/objects/<ref>, /sheet and /api/site (no admin, no editing, no debug fields), with a last-used time, a rate limit and an audit entry; a wrong, revoked or expired key is refused and logged. Done: tests for scope, hashing, rotation, revocation and the rate limit; no key appears in a log or backup in clear.
  Version 9.1, phase 1. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: USR.28. Related: ADM.152, ADM.153.
  Filed by the TODO thread.

- [ ] **ADM.152 An Owner-only Integration keys screen: make, name, show once, rotate and revoke a key for a linked site, with its last use and audit**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: one Owner page (after password re-entry, like the other Owner settings) on the admin settings pages, built from the existing admin page templates, listing each key's name, linked site, created and last-used time, and offering make, rotate and revoke; plain words, in-universe wording; a key failure shows as a warning here and never to visitors. Done: the page works end to end on the key store of SEC.47; admin-only users cannot open it; web and admin tests pass.
  Version 9.1, phase 1. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: SEC.47. Related: ADM.153.
  Filed by the TODO thread.

- [ ] **ADM.153 The wiki settings section in config.json: switch, base and API addresses, write-only API key, link label, timeouts and cache lives, with the request-forgery guard; fix the stale doc line**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: a new wiki section in config.json (the removed one does not come back with its old fields) validated by the pydantic sections with the three tiers: enabled (off, admin), base_url and api_base_url (empty, Owner, https only), api_key (write-only secret), link_label ('Wiki', admin), timeout_seconds, cache_seconds, negative_cache_seconds (2, 300, 60, admin, with limits); PLANETGEN_* overrides; the request-forgery guard (https only, no redirect to another host, refuse private and loopback addresses unless set on the command line, response size cap, JSON only); add the admin settings entry; fix the wiki line in docs/design/interface/settings-seo-and-accounts.md. Done: the settings validate, secrets never print, the guard refuses each bad address in a test, and the doc line is correct.
  Version 9.1, phase 2. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: none. Related: SEC.47, ADM.152, API.45, OPS.69.
  Filed by the TODO thread.

- [ ] **API.45 The lookup client: one place that knows the contract GET <site>/api/v1/links?ref=..., with timeout, Redis cache, negative cache, breaker and a batch call**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: one module that knows the contract (like reference_urls), built on the shared outbound HTTP helper and the Redis cache; timeout about 2 seconds, one retry at most, a cache of a few minutes for a hit and less for a miss, a breaker that stops asking for a minute after a few failures in a row, and a batch call for a whole system; public pages only, title, kind and address; the answer lives only in Redis (never MySQL, never a backup, never read by a generator); a version header check; write it for a list of linked sites, each with a kind (wiki today, surface later), so a second site is one config entry, not a rewrite. Done: tests against a small stand-in server (a fixture, not shipped) for hit, miss, slow, down, wrong key, wrong galaxy key and the breaker.
  Version 9.1, phase 2. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: ADM.153. Related: API.46, API.47.
  Filed by the TODO thread.

- [ ] **API.46 GET /api/objects/<ref>/linked-pages: the wiki pages about an object, asked of the wiki lazily and returned short**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: the endpoint asks the lookup client (API.45) for the pages whose planetgen_ref matches the object's (galaxy key, Object ID), and for a system one batch call for all its bodies; returns title, kind and address, at most the list the panel shows and the rest on request; when the wiki is off, down or the key is bad it answers an empty list quickly; no visitor identity is sent to the wiki. Done: tests for each answer; the map and every page work with the wiki down.
  Version 9.1, phase 2. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: API.45. Related: API.43, API.44.
  Filed by the TODO thread.

- [ ] **UX.296 The Wiki panel on object and phenomenon pages, the mark on system tree rows, and the Help menu and footer link**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: after the property sheet on every star, planet, moon, belt, comet and phenomenon page, a lazy Wiki panel (up to five pages, Show more for the rest) filled from API.46; a small mark on system tree rows where a body has pages, fetched when the row opens; a plain link to the wiki's front page in the Help menu and footer when enabled and base_url are set (no call); wording from link_label, in-universe words (no 'model', 'generated' or 'seed'); nothing on map tiles, labels or the 3D views; the References section stays about sources of numbers. Reuse the existing panel, About and tree-row code. Done: pages show the panel when the wiki answers and nothing when it does not; the text-rule crawl passes; web tests pass.
  Version 9.1, phase 3. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: API.46. Related: ADM.153.
  Filed by the TODO thread.

- [ ] **TEST.710 Tests that the wiki link can never harm the map: wiki down or slow, wrong galaxy key, GM-only pages never listed, and no wiki text in MySQL**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: using the stand-in server of API.45: wiki down, slow and rate-limited; a wrong key; a ref from another galaxy key; a response with a GM-only page (never listed); a leak-style test that nothing from a lookup reaches the database or a backup; a test that a generator and the habitability and life code never read wiki data. Done: the tests pass and fail when each rule is broken on purpose.
  Version 9.1, phase 4. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: UX.296. Related: API.45, API.46, SEC.47.
  Filed by the TODO thread.

- [ ] **DOC.118 A developer page for spakr's author: the identifier spec, the galaxy key, the stability rules, the site and object calls, the integration key rules and the lookup contract**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: one page in the docs (reuse the generated route and column inventories) with the ID syntax (a regex), the galaxy key, what stays stable (a system ID is stable, a body number moves when the system is rebuilt, nothing is stable across seeds), GET /api/site, /o/<ID>, /api/objects/<ref>, the key rules and the lookup contract; a user-facing help line; and the version map note that 9.1 is reopened. Done: the page is linked from the docs index and the docs tests pass.
  Version 9.1, phase 4. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: none. Related: API.43, API.44, API.46, DOC.119.
  Filed by the TODO thread.

- [ ] **DOC.119 A request to the spakr owner: a typed planetgen_ref field on place pages, a links lookup for public pages with a batch form, and an API version header**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: write the request as a document for Boss to hand to the spakr repository (this repository does not edit spakr): the typed planetgen_ref field (galaxy key and Object ID) on the page types that sit in a place (Place first, replacing the free-text map_ref use), search by that field and GET /api/v1/links?ref=... returning public pages only with title, kind and address in a batch form, a narrow read-only API key for an integration (its AUTH.6), and a stable API version header; plus the suggestions for its own plan (a 'View on the map' link, a card from our API, a ref picker, a link checker for stale galaxy keys). Done: the document exists and Boss has it.
  Version 9.1, phase 4. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: none. Related: DOC.118.
  Filed by the TODO thread.

- [ ] **API.47 The linked-sites list for the third project: each linked site has a kind (wiki, surface later) and the body page shows each kind in its own labelled block**
  Boss, 7:03 PM EST on 2026-11-08 (as the coordinator relayed): 'new feature for 9.1, have TODO build a plan, we will be interfacing with the following project as a wiki-style site to store information beyond what this stores. The idea being that a user will go to the main wiki site for game information, characters, and additional race information and such that won't get stored here. The info will be essentially the game's manual while this site (planetgen) is the game's starmap.' The project is github.com/dwhagar/spakr; a later, unstarted project will link a body to its terrain and map. Boss decided (7:06 PM EST): the two sites connect with API keys made by the owner of each side, each holding the other's API URL. Design: /mnt/project-files/design-drafts/wiki-integration-spakr-2026-11-08.md (D1 to D8). PlanetGen stores no wiki content and the wiki stores no map data; nothing from the removed wiki code (OPS.69) comes back; the spakr repository is not edited from here. Do: turn the single wiki entry into a list of linked sites, each with a kind and its own key and addresses, and show each kind in its own labelled block on the body page ('Wiki', later 'Surface map'), so the terrain and map project needs only to answer the same call keyed by (galaxy key, Object ID). Optional within 9.1; do it after the first entry works. Done: a second entry in the config (a stand-in) shows its own block; tests pass.
  Version 9.1, phase 4. Owner: waiting on spakr's public API and field search (Boss, 7:07 PM EST on 2026-11-08: hold 9.1 until spakr has its API); nothing is started in PlanetGen. Prerequisites: API.45. Related: UX.296.
  Filed by the TODO thread.

- [ ] **USR.32 Optional account sync between PlanetGen and the wiki site (spakr): one sign-in for both, as a later feature**
  Boss (7:08 PM EST on 2026-11-08, decision card on the wiki plan): the two sites keep separate accounts in 9.1, and an optional account sync between PlanetGen and spakr comes later. Do: after both sites have accounts working and 9.1 has shipped, design an opt-in link between a PlanetGen account and a spakr account (the user links them on purpose, from both sides, and can unlink at any time); no password or sign-in secret is ever shared, only a signed claim over the same owner-made integration keys of SEC.47; roles stay separate unless Boss decides otherwise. Write the design note first and show Boss before any code. Done: a design note, approved by Boss, then the build items.
  Version later (after 9.1). Owner: not started; waits for 9.1 and for the accounts of 8.2 (TODO proposes the accounts lane then). Prerequisites: SEC.47, USR.28. Related: DOC.118.
  Filed by the TODO thread.

- [ ] **GEN.1493 The air reads the dust and comet influx: late accretion from the belts and giants of the system feeds the planet's atmosphere, which needs the planet and belt generation order changed**
  Found by Lane 22 in GEN.1453 (2026-11-09). Today a planet's late accretion is one Solar-System number (0.7 percent of its mass times mass^-1/3, GEN.739) worked out inside the planet's atmosphere draw, which runs before the system adds its belts, so a belts-and-giants influx cannot feed the air. Slice A (the derived influx index of every planet, GEN.1440 with GEN.1453) comes first. Do: design first (a note under docs/design/), then the build: let the atmosphere draw read the influx from the system's belt and comet reservoirs, shielded or scattered by the giants and stirred by a companion, in place of the single late-accretion number, without a second path; a lone star with the Solar System's architecture must stay inside the published range. This reorders the planet and belt draws, so it is a lock item with a wide epoch (--affects plan, scatter, fill). Reuse the slice A influx function; stand-ins registered in GEN.725.
  Version 8.2. Owner (TODO, proposed 2026-11-09, confirm with TODO before taking): unassigned (proposed Lane 06, closed), design first; lock item for a later train. Prerequisites: GEN.1453. Related: GEN.1440, GEN.1453, GEN.739.
  Filed by the TODO thread.
  Design note for slices 2 and 3 (Lane 06, PR 7154, docs/design/composition/late-accretion-from-the-system.md): three questions sent to Boss 10:07 PM EST 2026-11-17 (two fitted L4 numbers for inward share by giant mass; comets as a source; keep floor and ceiling until the census). Slice 3 census may start.
  Slice 3 census (Lane 06, PR 7159, 10:35 PM EST 2026-11-17, reports/gen1493-veneer-by-architecture-2026-11-18.md): in 240 Sun-like systems 71 percent of rocky planets sit on the veneer floor (51 percent for default stars), every planet of giant systems is at the floor, median veneer 0.04 percent of mass against 0.2 to 0.7 published. Slice 2 must read the reservoir the system had (primordial disk, giant-scattered material, outer-disk comets), possibly a stored primordial disk mass. Slice 2 waits on Boss's three answers.
  Boss, 5:44 and 5:45 PM EST 2026-11-20: (a) yes, giant-dependent inward share with two fitted L4 numbers; (b) yes, comets count only for stars with an outer disk; (c) floor and ceiling kept until slice 2. Slice 2 PR 7324 merged in Train 52, PR 7368, merged 11:05 AM EST 11-21.
  TODO, 2026-11-22: Boss, 2:31 PM EST 2026-11-21: build slice 3 (the scattering step). PR 7379, census reports/gen1493-slice3-census-2026-11-22.md (median late material 2.47 to 0.137 percent of planet mass); Boss, 8:52 PM EST 2026-11-21: merge in the next train (Train 54). GEN.1828 answered why the giant groups stay at the floor; Boss closed it with no further research.
  TODO, 2026-11-22: slice 3 merged in Train 54, PR 7386.
  Boss, 7:24 PM EST on 2026-12-09: moved to 8.2 (a new feature with no owner; 8.1 keeps to physics and stable generation).

- [ ] **GEN.1559 Rewire burn-down: every physics module, function, registry row, data file, dataset and column that the wiring guard lists as unread and not by design gets wired, retired or marked by design, class-moving ones first**
  Boss, 6:48 PM EST on 2026-11-11 ("Wait, why is that not wired in? Didn't we do a full rewire pass?"), after the census thread found atmosphere_retention.energy_limited_loss_fraction built and read by nothing. The wiring guard (GEN.754, scripts/wiring_guard.py) lists about 124 unread items not marked by design (modules, functions, registry rows, data files, datasets, columns), all with an open item named in docs/design/research/wiring-register.md but nobody assigned. Do: take the list by the item that names it, give each a lane, and for each decide wire, retire (it duplicates production code, as energy_limited_loss_fraction does) or mark by design with the reason. Class-moving ones first: GEN.1523 (four modules; not SH3 as a cap, see GEN.1558), GEN.1019 (co2_far_wing), GEN.684 (ground_albedo), GEN.994 (equilibrium_edges, hot_condensates); then the rest by count: GEN.1201, GEN.1092, GEN.105, GEN.1150, GEN.1110, GEN.1016, GEN.471, GEN.492, GEN.444, GEN.361, GEN.1022. Reuse rule: before wiring, check production code for the same physics. Done: wiring_guard prints zero unread not by design (TEST.718 makes it a release gate); a report of what was wired, retired or marked and which moved a class share.
  Status (TODO, 2026-11-19): Lane 05's list is in: GEN.524 (PR 7286), GEN.1644 (PR 7287, Train 51), GEN.361 (PR 7304). GEN.360 (shared asteroidfield.js generator) stays open and unowned.
  Version 8.1. Owner (TODO, 2026-11-12): triage done by Lane 14 in reports/wiring-triage-2026-11-11.md (124 unread not by design: 93 wire, 9 of them already in flight in PRs 5976, 6000, 5990, 6013, 6023 and the Train 24 fudge table; 16 retire or confirm as duplicates; 15 hold for features not built). Owners per item as that table names them: Lane 04 GEN.1523 (helium, hycean in flight; atmosphere_retention retired as a duplicate, SH3 by GEN.1558), Lane 02 GEN.1019 and GEN.684, Lane 03 GEN.994 (hot_condensates), GEN.524 and GEN.1110 (hold), Lane 06 GEN.1201, GEN.1092, GEN.1150, GEN.1151, GEN.1022, GEN.1021, Lane 05 GEN.1016, Lane 15 GEN.492, Lane 07 GEN.361 and GEN.444, Lane 16 GEN.1070, GEN.346, GEN.291, GEN.332 and GEN.105 (hold); Lane 14 prebuilds, retires the traced duplicates (planet_zones.flux_at in PR 6085, confirmed by Lane 05; atmosphere_retention with GEN.1558; photometry.bolometric_correction_v is marked by design instead, it is the strict Flower fit that sky_photometry extends) and builds TEST.718 (PR 6084). Prerequisites: none. Related: GEN.754, GEN.1523, GEN.1558, TEST.718.
  Filed by the TODO thread. Top priority (Boss).
  TODO, 2026-11-22: Lane 05 reports its part of the list closed (2026-11-21).

- [ ] **UX.305 (bug) Search facet tooltips for planet classes are empty: db/query.py (about lines 7177 and 7317) reads PLANET_CLASSES[letter]["description"], removed in GEN.1212**
  From the class description audit (as reported 9:58 PM EST on 2026-11-11; report reports/class-descriptions-vs-code-2026-11-12.md; text-only fixes in PR 6142). Do: read planet_class_text.description instead, and test that each class facet has a tooltip. Lock-free.
  Version 8.1 (Class M and class fixes, under Boss's fix-all of 2026-11-11). Owner (TODO, 2026-11-12): unassigned (was Lane 13). Prerequisites: none. Related: GEN.1212. Boss's call on the choice where noted.
  Filed by the TODO thread.
  Deferred (Boss, 10:01 PM EST on 2026-11-11: "leave the code bugs alone for now. File them but we are going to revisit them after we apply our other generation fixes"; the shown text was made to match today's code in PR 6142). Do not build until the generation fixes are in.

- [ ] **GEN.1622 (bug) The climate model gives Venus 586 K (real 735 K) and Titan 114 K (real 94 K): no cloud greenhouse and no haze cooling in thick airs**
  Data audit batch 1, D2 (report reports/data-audit-2026-11-11.md, with file and line). Do: add a cloud greenhouse term and haze anti-greenhouse for thick airs from the research ([R....] ids only), check Venus and Titan analogues. Lock item.
  Version 8.1. Owner (TODO, 2026-11-12): unassigned (was Lane 02, closed). Prerequisites: none. Related: GEN.1586, GEN.1613, GEN.1781, GEN.2044 (newer; the Venus twin and the dry column are the same shortfall: a Venus twin keeps a 407 K ocean where a saturated column gives 517 K; settle the cloud and haze terms here after GEN.2044's humidity fix is measured).
  Deferred (Boss, 10:01 PM EST on 2026-11-11: code bugs are filed and revisited after the other generation fixes).
  Filed by the TODO thread.

- [ ] **GEN.1639 (bug) The shape-setting temperature has no latent heat or convective loss, so with canonical 26Al every rocky body over about 100 km and every ice-rock body over 200 km comes out round (Proteus, Hyperion, Phoebe and Pallas analogues would be round)**
  Lane 21 (as the lane reported 1:24 AM EST on 2026-11-12), found while wiring GEN.1201 (PR 6175; gap written in gap-filling-plan section 6.162). Do: add latent heat of ice melting and convective (or hydrothermal) heat loss to physics/shape_temperature.py from the research ([R....] ids only), and check the analogues against their measured shapes. Lock item (changes roundness).
  Measured by Lane 04, 4:27 AM EST 2026-11-16: with the generator's own 26Al draw the sweep is sane (ice-rock round from about 150 km, rock from about 300 km); only canonical 26Al rounds everything from 30 km. Ice latent heat moves the shape temperature about 4 percent, so it cannot fix the canonical case; the deciding physics is heat loss from a melting body (convection, hydrothermal flow) and formation time after the 26Al clock, neither sourced. Parked until Lane 06's small-body population exists to measure on, and until sources for formation time and convective loss are found.
  Version 8.1. Owner (TODO, 2026-11-12): unassigned (was Lane 04, closed). Prerequisites: GEN.1201. Related: GEN.1201.
  Deferred (Boss, 10:01 PM EST on 2026-11-11: code bugs are filed and revisited after the other generation fixes).
  Filed by the TODO thread.

- [ ] **GEN.1642 Real-gas fugacity coefficients in gas_equilibrium.solve (Peng-Robinson for the species with critical constants, stand-ins for the rest), replacing the GEN.1613 fO2 clamp**
  Lane 15 (as the lane reported 5:51 AM EST on 2026-11-12), from GEN.1613: the failing solves are dry high-pressure airs whose held mantle fO2 (10^4.1 bar) exceeds the total pressure (9,255 bar), which an ideal gas cannot hold. GEN.1613 clamps the held log fO2 as a registered stand-in; this item replaces the clamp with real-gas fugacity coefficients (Peng-Robinson with critical constants for the 34 species that have them, stand-ins from sigma for the rest, registered in GEN.725). Moves every high-pressure air by a few percent (Venus-like worlds included). Research first, then a lock item.
  Version 8.1. Owner (TODO, 2026-11-12): unassigned (was Lane 02, closed). Prerequisites: GEN.1613. Related: GEN.1613, GEN.1622.
  Deferred (TODO, 2026-11-12): after the generation fixes, with the other deferred code items (Boss, 10:01 PM EST on 2026-11-11).
  Filed by the TODO thread.

- [ ] **GEN.1654 One air closure shared by surface_air.solve, biogenic_oxygen.store_air and the stored greenhouse factor**
  Boss, 3:37 PM EST on 2026-11-12: "start a bug fix scan. I want to avoid having fixes on top of fixes ... reducing it down to streamlined efficient code that does the same thing". Scan: /mnt/project-files/reports/layered-fixes-simplification-scan-2026-11-12.md (section B, with file:line, shape, risk and output impact). Fixes bug-sweep H2.1. Output changes; can share GEN.1652's epoch.
  Version 8.1. Owner (TODO, 2026-11-12): unassigned (was Lane 02, closed; moved from Lane 14). Prerequisites: none (built in parallel with GEN.1651/1652). Related: GEN.1655, GEN.1652.
  Boss, 4:08 PM EST on 2026-11-12: "All right fix all of the stacked bug fix recommendations. Hold train 26 until all epoch and generator code from that is in. Work on all non-lock code outside and let's move on to scan."
  Boss, 4:09 PM EST on 2026-11-12: "Some of these fixes are getting really close to our unified mass object to-do items ... have the Fable thread check out the design notes for the unified mass item train and tree ... Start reshaping the code into that even if it doesn't finish it". Hold lifted: the reshaped list is filed (below).
  Reshaped toward the unified mass object design (/mnt/project-files/reports/layered-fixes-reshape-to-mass-object-2026-11-12.md, scan thread as it reported 4:14 PM EST on 2026-11-12): an AirSetting on PlanetaryBuildState, and a frozen AirRecord written to the profile's air fields by one function. Same output as filed.
  Filed by the TODO thread.
  Boss, 12-20 (sweep card): re-check after PR 7868 (the air stack) merges, then keep, shrink or retire (sweep card 10).

- [ ] **GEN.1655 rebalance_co2 folded into surface_air's fixed-point loop instead of storing an unfinished iteration**
  Boss, 3:37 PM EST on 2026-11-12: "start a bug fix scan. I want to avoid having fixes on top of fixes ... reducing it down to streamlined efficient code that does the same thing". Scan: /mnt/project-files/reports/layered-fixes-simplification-scan-2026-11-12.md (section C, with file:line, shape, risk and output impact). Fixes bug-sweep H2.2. Same PR and epoch as GEN.1654.
  Version 8.1. Owner (TODO, 2026-11-12): unassigned (was Lane 02, closed; moved from Lane 14). Prerequisites: GEN.1654. Related: GEN.1654.
  Boss, 4:08 PM EST on 2026-11-12: "All right fix all of the stacked bug fix recommendations. Hold train 26 until all epoch and generator code from that is in. Work on all non-lock code outside and let's move on to scan."
  Boss, 4:09 PM EST on 2026-11-12: "Some of these fixes are getting really close to our unified mass object to-do items ... have the Fable thread check out the design notes for the unified mass item train and tree ... Start reshaping the code into that even if it doesn't finish it". Hold lifted: the reshaped list is filed (below).
  Reshaped toward the unified mass object design (/mnt/project-files/reports/layered-fixes-reshape-to-mass-object-2026-11-12.md, scan thread as it reported 4:14 PM EST on 2026-11-12): an AirSetting on PlanetaryBuildState, and a frozen AirRecord written to the profile's air fields by one function. Same output as filed.
  Filed by the TODO thread.
  Boss, 12-20 (sweep card): re-check after PR 7868 (the air stack) merges, then keep, shrink or retire (sweep card 10).

- [ ] **GEN.1664 StarSystem.hosts (host, orbiters) becomes the one list, replacing planets, secondary_planets and member_planets (135 sites) and the 52 binary_type tests; store and load loop once**
  Boss, 4:08 PM EST on 2026-11-12: "fix all of the stacked bug fix recommendations ... Have the thread scan the rest of the codebase". Second-pass scan: /mnt/project-files/reports/layered-fixes-second-pass-2026-11-12.md (section N5). Output unchanged, no epoch; lock-free. Slice two of GEN.1656, a prerequisite of GEN.556; check order on the golden.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 14). Prerequisites: GEN.1656. Related: GEN.1656, GEN.556.
  Filed by the TODO thread.
  TODO, 2026-12-09: PR 7343 closed unmerged (stale). The item stays open and has no owner.

- [ ] **GEN.1781 In hydrogen-rich airs (over 10 percent H2) doubling methane cools the ground (cold gas dwarfs 4 K, one 2,300 K class I body 42 K): is hydrogen pair absorption missing from the infrared-active gases, or is this a real anti-greenhouse? (measure first)**
  Lane 02, 2:40 AM EST 2026-11-17, found while building TEST.790 (PR 7019): the controlled greenhouse test had to scope out airs with over 10 percent H2 because they cool when methane is doubled; the code does not flag hydrogen collision-induced (pair) absorption as infrared-active. Do: check whether the radiative path counts H2-H2 and H2-He pair absorption (a major greenhouse source in hydrogen airs) and how methane's stratospheric absorption enters (a Titan-like anti-greenhouse is real physics); report which part is physics and which is a gap, then fix the gap so the TEST.790 scope can widen to hydrogen airs. Report before any change that moves output.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, one refit with GEN.1796.1780 (was Lane 05 (moved from Lane 02)). Prerequisites: none. Related: TEST.790, GEN.1732.
  Filed by the TODO thread.
  From GEN.1780 (2:06 AM EST 2026-11-18): the round-3 refit lands here once both stated-accuracy bounds pass untouched; also check the 211 K plateau (10 of 656 clear airs with no starlight, effective temperature at its 69 K floor, where the reference model sits flat). Folded with GEN.1796 (cold dense nitrogen airs) so the table is refit once.

  Build: PR 7176 (Lane 13), lock item with the Train Manager (12:18 AM EST 2026-11-18); the sector kill test compares sector_paths and rogue rows.
- [ ] **PERF.282 Stage 9 workers copy the stellar-evolution tables: hold them as flat numpy arrays so the copy is shared**
  Lane 13, OPS.279 measure (4:20 AM EST 2026-11-19, /mnt/project-files/engine/ops279/REPORT.md): each worker copies 341 MB, 256 MB of it only through reference counts on the stellar-evolution tables; gc.freeze did not help. Do: store the tables as flat numpy arrays read in place, measure worker memory and Stage 9 time before and after. Gated: build only if the OPS.247 trial log shows Stage 9 limited by memory.
  Version 8.1. Owner (TODO, 2026-11-19): unassigned (was Lane 13), lock-free, gated on OPS.247. Prerequisites: OPS.247, OPS.279. Related: OPS.270, PERF.281.
  Filed by the TODO thread.

- [ ] **GEN.1803 (bug) The model gives every untabled infrared gas a stand-in band whose opacity is per kilogram, so heavy molecules are absurd absorbers (S8 70 K, SF6 63 K, C6H6 55 K at a share of 1e-6 in Earth's air, against N2O 1.8 K)**
  Lane 02, 1:38 PM EST 2026-11-19, while measuring the per-gas infrared strengths for GEN.1621 (b): line_opacity row IR1 (tier T7) sets the untabled gases' band per kilogram. Do: give the untabled infrared gases sourced band strengths (per molecule or per band, registered with tier), re-measure their GEN.1621 weights (32 flagged remeasure in infrared_strength.json) and the table rows that read them. No per-kilogram stand-in left.
  Version 8.1. Owner (TODO, 2026-11-19): unassigned (was Lane 02, closed), after GEN.1621, lock item. Prerequisites: GEN.1621. Related: GEN.1621, GEN.1629, GEN.1796, GEN.725.
  Filed by the TODO thread.
  First physics thread, 2026-12-09 (find 16, section 5): the stand-in band also grows with pressure (0.003 Pa of SO3 moves the model 100 K on a 62 bar air); 291 of 440 stored airs hold such gases, worth 5 K or more on 17 of 83 mild wet worlds (formic acid at 5 to 15 parts per billion: 8 to 12 K).

- [ ] **TEST.822 (bug) Job-engine tests red on plain main: interrupted galaxy run, window spawn history, work units galaxy run**
  Lane 13, 7:56 PM EST 2026-11-22, identical on plain main: test_interrupted_galaxy_run (3 cases, "no sector was saved" after 8 minutes), test_window_spawn folds_the_history (passes alone, fails in its file), test_work_units::test_a_galaxy_run_stores_each_of_its_stages_once_and_follows_its_sector_units (hangs to the timeout). Do: check whether OPS.293 changes any, then find each cause; no timeout raised, no test skipped.
  Version 8.1. Owner (TODO, 2026-11-22): unassigned (was Lane 13), lock-free. Prerequisites: none. Related: OPS.293, OPS.247.
  Filed by the TODO thread.
  TODO, 2026-11-23: (a) merged in PR 7406; (b) approved at 4 systems with the 480 s limit kept; (c) still to be timed (Lane 13).
  TODO, 2026-12-01: (b) done in PR 7642 (4 systems, 480 s kept, causes fixed: PERF.300 and the supervisor ending each case); 7478 closed. (c) still open.

- [ ] **OPS.296 (bug) Find what removes a running job's engine_jobs row**
  Lane 14, 2026-11-23: job_runner read the state of its engine_jobs row with no row check and failed with a TypeError when the row was gone (seen on a slow box in test_reset_job_empties_a_real_database). The control schema is its own database that a reset does not touch, so the cause is unknown. PR 7412 makes the runner log an error once per step and run on. Do: find what removes the row from that log line; then close.
  Version 8.1. Owner (TODO, 2026-11-23): unassigned (was Lane 14), lock-free. Prerequisites: none. Related: OPS.295.
  Filed by the TODO thread.

- [ ] **PERF.287 The whole-galaxy fingerprint keeps its output out of memory**
  Lane 15, 1:40 AM EST 2026-11-23 (OPS.247): after PERF.286 the whole-galaxy fingerprint (9,040,227 sector rows) still grew to 4.2 GB, and a second whole-galaxy run was killed by the kernel at 6.2 GB; the command keeps every (label, digest) line for its output. Do: stream or spill the output so memory stays flat with galaxy size; no raised limit; report peak memory on a large galaxy.
  Version 8.1. Owner (TODO, 2026-11-23): unassigned (was Lane 13), lock-free. Prerequisites: none. Related: PERF.286, OPS.247.
  Filed by the TODO thread.

- [ ] **GEN.1706 Calibrate the Class M tier dial values by census once the phase 1 bugs are fixed**
  Boss, 11:17 to 11:19 PM EST on 2026-11-13 (the Class M tier card, "Build now, calibrate after fixes"). Do: after GEN.1694 to GEN.1698 merge, set each tier's dial values from the GEN.1705 meter; first-pass values are registered as stand-ins in GEN.725 with tier and tweak level. Measured by the Class M thread on PR 6469 (2026-11-14): first-pass tier rates per 1,000 Sun-like systems are 0, 0, 2.5, 5.0 and 12.5 against targets none, 1, 10, 33 and 100; the water dial at share 1 reaches about 46 percent of final-zone candidates (icy-origin ones and planets moved into the ecosphere after their body is drawn are not reached), so calibration must decide whether the dials also act on moved planets.
  Boss, 9:28 PM EST on 2026-11-14: "increase sparse to be 1 in 500, and crawl up from there"; 9:30 PM EST: "So let's say 1 in 10 for top end, split the rest logarithmically from Sparse to Abundrant". New tier targets (in PR 6575, GEN.1721 slice 1): Sparse 1 in 500, Scattered 1 in 135, Plentiful 1 in 37, Abundant 1 in 10 Sun-like systems (were 1,000, 100, 30, 10). Calibrate to these against the Science baseline of 1 in 2,800 (95 percent 0.1 to 2.0 per 1,000; census /mnt/project-files/reports/train28-census-2026-11-14/five-classes-2800.md). Blocked in practice by GEN.1720.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Class M and Blue thread). Prerequisites: GEN.1698, GEN.1720, GEN.1704, GEN.1705. Related: GEN.725, GEN.1708, GEN.1721.
  Filed by the TODO thread.

- [ ] **ADM.155 Default recipe as a JSON file with a "Set as default" button, a reset-or-hot-update prompt when the shipped default changes, and every recipe stored as a named JSON file with its creator**
  Boss, 9:41 AM EST on 2026-11-14 (project chat): "There will be a default recipe JSON file that will hold all the defaults the user wants. We'll add a button to the generator workflow labeled "Set as default" that will set as default whatever settings the user has currently put in. An "Update" that shows this default JSON recipe has changed will automatically ask the user if they wish to reset to default or attempt a hot update. The hot update will attempt to change any defaults in the recipe that were still defaults from the last run if they've changed. [...] Add a name flag to the JSON recipe index. All recipes will be stored as JSON files within the recipe subdirectory. The recipes subdirectory will be ignored by Git. We'll have a default recipe JSON example in examples that, upon first run, will be copied over. If it doesn't exist it'll be copied from the example automatically during the update or install to create our default JSON recipe. JSON recipe files will also have a name field and will contain the username that created them. If no username is specified they will be said to be created by CLI". Then, 9:41 AM EST: "We don't have to do that until 8.2 but if any of that work seems really relevant to what we're doing already, we can go ahead and do those pieces now". Do: (1) recipes move from the control database (ADM.125, admin/recipes.py, generate_recipes tables) to JSON files in a git-ignored recipes/ directory, each with a name and the creating username ("CLI" when none), with an index carrying the names; (2) examples/ gets the shipped default recipe, copied to recipes/ on first run and by update.sh and install when missing; (3) a "Set as default" button in the Generate workflow writes the current settings as the default recipe; (4) when update.sh brings a changed shipped default, the user is asked to reset to it or to hot update, which changes only the fields still equal to the old shipped default. No compatibility shim for the database recipes (moved once). Nothing pulled into 8.1: no 8.1 work touches the Generate recipes now (the 8.1 "recipe" items are atmosphere recipes, a different thing).
  Version 8.2. Owner (TODO, 2026-11-14): to be routed when 8.2 opens. Prerequisites: none. Related: ADM.125, API.28, UX.307.
  Filed by the TODO thread.

- [ ] **API.49 Default system settings as a JSON file format: the inputs a user can set when a system is created (for example the kind of star to look for)**
  Boss, 9:43 AM EST on 2026-11-14 (project chat): "Also for 8.2 create a sequence of JSON file formats. Specify the inputs for what a default system should look like so the user can specify that when a system is created. These are the system settings and it should contain things like what kind of star we're looking for. Leave the planning of that till 8.2 but I want it in there so that we can decide later what we want to have specified and whatnot, but not yet. Have to build that out but put all the to-do items for 8.2 and forward. Let's have this planetary default be 8.3". Placeholder: what the format specifies is planned when 8.2 opens, not now. Builds on ADM.155 (recipes as named JSON files).
  Version 8.2. Owner (TODO, 2026-11-14): to be routed when 8.2 opens. Prerequisites: ADM.155. Related: ADM.155, API.28.
  Filed by the TODO thread.

- [ ] **API.50 Default planet settings as a JSON file format: the inputs a user can set for the planets of a created system**
  Boss, 9:43 AM EST on 2026-11-14 (project chat): "Also for 8.2 create a sequence of JSON file formats. Specify the inputs for what a default system should look like so the user can specify that when a system is created. These are the system settings and it should contain things like what kind of star we're looking for. Leave the planning of that till 8.2 but I want it in there so that we can decide later what we want to have specified and whatnot, but not yet. Have to build that out but put all the to-do items for 8.2 and forward. Let's have this planetary default be 8.3". Placeholder for the planetary half (8.3): what the format specifies is planned later. Follows API.49.
  Version 8.3. Owner (TODO, 2026-11-14): to be routed when 8.3 opens. Prerequisites: API.49. Related: ADM.155, API.28.
  Filed by the TODO thread.

- [ ] **GEN.1727 Check the lichen 256 K photosynthesis floor in the GEN.1724 report against its source paper before it is used as a refuge limit**
  From GEN.1724 (/mnt/project-files/reports/life-adaptations-climate-2026-11-14.md): the figure is quoted second-hand. Do: read it from the paper or a verified second-hand citation (reports/secondhand-citations-2026-10-24.md if the paper is out of reach) and correct the report and the registry row.
  Version 8.1. Owner (TODO, 2026-11-14): unassigned (was the research thread "Research life adaptations to hot and cold", closed). Prerequisites: none. Related: GEN.1724, GEN.1723.
  Filed by the TODO thread.

- [ ] **GEN.1746 Air history events (flood basalts, impacts, snowballs) on a body-keyed random stream, mass extinctions, a life ages table, API and page**
  Boss picked option 1 "Full history, events, life ages" at 11:23 AM EST 2026-11-15 (GEN.1739; report reports/air-history-design-gen1739-2026-11-15.md, sections 5 and 7).
  Boss, 5:50 PM EST 2026-11-19 (card): the LA1 life-age threshold is 30 percent of species killed: an extinction that kills 30 percent or more ends a life age (about one age per 10 Myr). Lane 02 builds the next slice on it and registers it in GEN.725.
  Version 8.1. Owner (TODO, 2026-11-16): unassigned (was Lane 02, closed; GEN.1745 slice 2 is built); lock item. Prerequisites: GEN.1745, GEN.1740. Related: GEN.1739, GEN.1740.
  Progress (TODO, 2026-11-19): slice 1 air events (EV1 to EV8, stand-in section 6.313, R5319 to R5322) merged in PR 7249 at 4:45 AM EST; slice 2 life ages cut at mass extinctions (LA1, LA2, section 6.314) merged in PR 7256.
  Filed by the TODO thread.
  LA1 registered as Boss's choice in PR 7321 (merged 2:22 AM EST 2026-11-21). Boss, 5:52 PM EST 2026-11-20 (slice 4): extinctions never kill microbial life; they can reset animal grades and civilization. Slice 3 (migration 0273) is PR 7348, Train 53.
  TODO, 2026-11-22: slice 3 (life ages table, migration 0273) merged in Train 53, PR 7383. Slice 4 remains (Lane 02).
  TODO, 2026-11-22: slice 4 (extinction effects, section 6.326) merged in Train 57, PR 7404; Boss 3:25 PM EST 2026-11-22: keep as built.
  Sweep (2026-12-20): GEN.2097 (newer) gives every planetary body an air history, replacing the 11-16 rule of GEN.1745 slice 2 that skipped bodies under 500 Pa. The events and life ages here apply to every body that has an air history, so a thin-air body takes them too.
  Boss, 12-20 (sweep card): the air events and life ages run for every body with an air history, thin and near-airless ones included (GEN.2097, sweep card 5).

- [ ] **GEN.1373 Ice giant materials: rock-heavy mixed interiors, diamond precipitation, MgO and SiO2 and water miscibility, ammonia in the superionic phase**
  Real-material gaps (research, 2026-11-07; Boss, 5:24 PM EST on
  2026-11-07, as the coordinator relayed: all non-fictional generation
  from the report is built in 8.1, the Solar Crystal and fictional
  materials go to 8.2; earlier rulings of 5:20 PM EST: widen GEN.798 to
  rocky crusts, accept the star-sample fits). Build plan:
  /mnt/project-files/research/real-material-8.1-build-plan-2026-11-07.md
  (this item is N20 there); gaps report:
  /mnt/project-files/research/real-material-gaps-for-8.1-2026-11-07.md;
  data index:
  /mnt/project-files/research/real-material-data-index-2026-11-07.md.
  Size M; lock. Target: wave 4, train 21. The giant interior has no
  ice-giant materials. Do: build them on the species split of GEN.1372.
  Owner (proposed by TODO, 2026-11-07, confirm with TODO before taking;
  one lock-free item at a time while waiting): Lane 14. Rules: open the
  primary or an accepted secondary source of every recalled value before
  it enters GEN.725; draws through draw.py; every stand-in gets a
  GEN.725 row with tier and tweak level; every number has a unit or
  scale and a column_units entry; a change to drawn output carries
  tests.golden_update --reason ... --affects fill and the next epoch;
  tests are scripts/test.py changed --resume; no fixed content from the
  Milky Way or the Solar System; built code needs a caller.
  Prerequisites: GEN.1372. Related: GEN.1372.

- [ ] **GEN.1408 Fictional materials part 1: the fiction table (the four fictional materials only: Kyber crystal, Solar crystal, Aurora crystal and Tritanium; each with its kind, default inclusion and default name)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. The fictional-materials table. Do: `generation/fictional_materials.py` with `MATERIALS`, one frozen row per material (id, default name, help sentence, needs text) for the four invented materials only: Kyber, Solar crystal, Aurora crystal and Tritanium (section 2; Boss's rule of 10:38 AM EST on 2026-11-08: all real materials, including deuterium, tritium, spodumene and neutron-degenerate matter, always exist and are never settings), and a strict loader (repeated id, default name equal to a real material name or alias, row with no draw: refused; empty table loads). Done: the table loads, tests cover each refusal. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: none. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1409 Fictional materials part 2: name rules (a custom name per material, allowed characters, length, uniqueness, and the fallback to the default name)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Custom name rules. Do: `clean_material_name` (section 4.4): NFKC, tidy white space, 2 to 40 characters, letters digits space hyphen apostrophe, no clash with a real material, element or class name or another material's name in the galaxy, a name only for a material that is on. Done: a test per rule; the clash message names the clash. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1408. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1410 Fictional materials part 3: the settings object and its config default (per-material include flag and custom name)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. The settings object and deployment default. Do: `FictionSettings` (frozen map id to name or None), constructors from flags, form and stored rows, canonical text form; `generation.fiction` key in `config.json`, `config.schema.json`, `config.json.example` (empty by default), unknown id refused. Done: round-trip test across all constructors; the default applies at plan time only. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1408, GEN.1409. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **DB.116 Fictional materials part 4: the galaxy_fiction table and the plan write (the chosen settings are stored with the galaxy at generation time; migration)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Storage of the setting. Do: table `galaxy_fiction` (`material_id` primary key, `custom_name` NULL; a row means the material is on), migration, `schema.sql`, `models.py`, `store.py` write in the plan's transaction and read beside the pins, rebuilt by every plan, galaxy wipe, fingerprint list; a plan with different settings on a galaxy that has sectors is refused with a sentence naming the stored settings (the seed rule at `run_plan.py` lines 355 to 361). Done: migration up and down test, refusal test, an all-off galaxy's fingerprint unchanged. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1410. Migration; no epoch. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **ADM.143 Fictional materials part 5: the Generate page fields, the CLI flags and the docs table for the per-material setting and custom names**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Generate page, command line and docs. Do: a "Fictional materials" group on the plan fields (checkbox, name box with the default as placeholder, help line, All and None links), the Review text, `planetgen plan --fiction ID[=NAME]` and `--no-fiction`, the generated block in `docs/reference/cli.md`, and a parity test (every table row has a flag value, a field, a help line and a docs row). Done: the New galaxy, Plan a new galaxy and Plan actions carry the setting; a saved recipe keeps it; the parity test fails on a missing piece. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1410, DB.116. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **API.42 Fictional materials part 6: read routes for a galaxy's fiction settings and the galaxy page line**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Read side. Do: the skeleton gains `fiction`; `GET /galaxy/fiction` (every table row with on state, name, default name, kind, plus the canonical text); the same text beside the seed on `/galaxy/shape` and the galaxy status page ("none" for a galaxy planned before). Done: route test and page test; API version bump. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: DB.116. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1411 Fictional materials part 7: the biomass index (the gate for the three life-gated crystals)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Biomass index. Do: `physics/biomass.py`, `biomass_index(life, now_gyr)` from share, complexity weight and years of life, clamped 0 to 1, weights and thresholds registered in GEN.725 (tier educated guess, L2 weights, L4 thresholds). Done: zero life gives 0; monotone in share, complexity and age; clamps to 1. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: none. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1412 Fictional materials part 8: the material label resolver (shows the custom name, or the default, or nothing when the material is off)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Label resolver. Do: `material_label(material_id, settings)` (custom name, else default name if on, else the real name or None) and the single place every reader gets the word; a guard test that no web or API module hard-codes a default name. Done: resolver test, guard test. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1410. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1413 Fictional materials part 9: the crystal occurrence stage (draws where Kyber, Solar and Aurora crystal occur; takes the epoch)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. The crystal occurrence stage. Do: `generation/rare_materials.py` and the fill stage after life: for each crystal that is on, the biomass and age gate, a per-material stream keyed by material id and body through `draw.py`, the shared cause (placeholder 0.6), Solar Grade A or B (5 percent B, never C), field size; no draw and no record for a material that is off; hooked into the admin regenerate paths; the settings reach the stage through the skeleton and sector context. Done: statistics tests over 1e5 bodies, off equals absent, toggle invariance, material independence; goldens and the epoch entry (`affects: ["fill"]`); a wiring-register line until the record is read. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: API.42, GEN.1411. Epoch. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **DB.117 Fictional materials part 10: the per-body rare-material table (migration)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Per-body record. Do: table `body_rare_material` (`object_id`, `material_id`, `grade` NULL, `field_kg`, `age_gyr`), migration, models, `column_units` (kg, Gyr), store write from the stage, wipe and fingerprint lists. Done: migration up and down, a stage run stores and a regenerate replaces the rows. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1413. Migration. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1414 Fictional materials part 11: the crystal rows and their GEN.725 registry rows**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Crystal rows. Do: rows `carbon13_diamond` (isotope-scaled from `carbon_diamond`) and `aurora_corundum` (the `corundum` row with the dopant and inclusion list), the Kyber stand-in once Boss answers its composition, source key `fiction-stand-in`, GEN.725 registry rows with `Wrong if` and `Result lands as`. Done: the committed `materials.json` equals the build; the strict loader accepts the rows. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1408. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1415 Fictional materials part 12: Tritanium rows and the reduced-body ore law**
  Boss's 10:38 AM EST ruling (all real materials always exist): osbornite and khamrabaevite are real minerals and belong in the 8.1 mineral table, not here; add them there if missing and keep only Tritanium as the fictional entry.
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Tritanium. Do: row `tritanium_carbonitride` (`osbornite` and `khamrabaevite` are real minerals and come from the 8.1 table; ask TODO to add them there if missing); the ore law on reduced, carbon-rich rocky bodies reading star C/O, star Ti (the 8.1 star-element item), redox and ore potentials; placeholder rate registered at L4. Done: statistics test, no draw when off, gate test. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1413, GEN.1414, and the 8.1 star Ti, redox and ore-potential items. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **UX.293 Fictional materials part 15: pages, body JSON and the search filter show the included materials with their chosen names**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Pages, body JSON, search. Do: a plain-words line per material on planet, moon and rogue planet pages, `rare_materials` in the body JSON (resolved name, stable id), a search filter (by id; the box also accepts the resolved name), the map legend and sitemap entry; every line marked fictional. Done: page, API and search tests; API version bump. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1412, DB.117. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **ADM.144 Fictional materials part 17: edit custom names after generation**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Admin rename (firm, Boss question 3 option 1). Do: on the admin page of ADM.145 (design section 4.5 block 1), a rename box for each material that is on in this galaxy, changing only `galaxy_fiction.custom_name` through GEN.1409's rules; nothing is regenerated, no draw or record changes. Done: rename test, clash message test, the status page and pages show the new label. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: DB.116, GEN.1412, and ADM.145. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **TEST.699 Fictional materials part 19: the toggle invariance and off-equals-absent suite (a galaxy with a material off is identical to one made without it)**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Invariance suite and browser test. Do: the three properties of section 7.1 as a standing suite; a browser test of the Generate group. Done: suite and test pass in the changed-only run. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1413, ADM.143. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **DOC.110 Fictional materials part 20: reference docs and help for the setting**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Reference docs. Do: `docs/design/composition/fictional-materials.md`, a README row, one line in `reproducible-galaxies.md` section 7 naming `galaxy_fiction`, the cli reference, wiring-register lines for anything unread. Done: docs build, links resolve. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1413, ADM.143, API.42, UX.293, TEST.699. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **ADM.145 Fictional materials admin page A: list the four materials with default state and name from config.json and the galaxy's stored state**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Fictional materials admin page, read side. Do: a page in the admin pages (route and API under `/api/admin/fiction`, registered in `adminregistry.py`) listing the four materials with their default on/off and default name from `config.json`, this galaxy's stored state and names (read only, "fixed when the galaxy was planned"), the maker line (seed, release, epoch, canonical settings text) and the help and "where it can occur" lines (design 4.5). A galaxy planned before 8.2 says "Fictional materials: none". Done: page and API tests, admin login required. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: GEN.1410, DB.116, API.42. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **ADM.146 Fictional materials admin page B: set the config.json defaults (on or off and default name per material) through the settings writer, with backup and audit**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Admin page, defaults. Do: on the same page, set each material's default on/off and default name; saved to `generation.fiction` through `util/settings_writer` (backup archive, atomic write, audit row per change, 409 on a changed file, the reason shown when the file cannot be written); role as the Admin settings page's `writer_role()`. Done: save test with backup and audit, hash-conflict test, unwritable-file test; the Generate form's prefill follows the saved default. Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: ADM.145, GEN.1410. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **ADM.147 Fictional materials admin page C: show how many bodies hold each material**
  Boss, 10:28 AM EST on 2026-11-08: plan for 8.2 a setting for fictional materials inclusion, per material, with the option to create or specify a custom material name for each; this must be done at galaxy generation time; Boss answered the design questions at 10:41 AM EST (option 1 on all seven; defaults in config.json, generation always lets him turn materials on or off per galaxy; a new admin page in 8.2) and ruled at 10:38 AM EST that all real materials always exist. Admin page, counts. Do: how many bodies hold each material in this galaxy, with a link to the search filter. Done: counts match `body_rare_material`; zero is shown as "none made here". Design: /mnt/project-files/design-drafts/fictional-materials-setting-2026-11-08.md (section numbers refer to it); items: /mnt/project-files/design-drafts/fictional-materials-items-2026-11-08.md. Every item runs scripts/test.py changed --resume, adds a changes/*.md note, and registers any stand-in in GEN.725.
  Version 8.2. Owner: none yet. Prerequisites: ADM.145, DB.117. Related: GEN.725.
  Filed by the TODO thread.

- [ ] **GEN.1382 Ore processes build, weathering and pegmatite deposits (bauxite and laterite, REE and Li pegmatites)**
  Real-material gaps (research, 2026-11-07; Boss, 5:24 PM EST on
  2026-11-07, as the coordinator relayed: all non-fictional generation
  from the report is built in 8.1, the Solar Crystal and fictional
  materials go to 8.2; earlier rulings of 5:20 PM EST: widen GEN.798 to
  rocky crusts, accept the star-sample fits). Build plan:
  /mnt/project-files/research/real-material-8.1-build-plan-2026-11-07.md
  (this item is N10 part 4 there); gaps report:
  /mnt/project-files/research/real-material-gaps-for-8.1-2026-11-07.md;
  data index:
  /mnt/project-files/research/real-material-data-index-2026-11-07.md.
  Size M; lock. Target: wave 4, train 21. Third slice. Do: store the
  deposit fields from the design. Owner (proposed by TODO, 2026-11-07,
  confirm with TODO before taking; one lock-free item at a time while
  waiting): Materials 1 (new lane, proposed). Rules: open the primary or
  an accepted secondary source of every recalled value before it enters
  GEN.725; draws through draw.py; every stand-in gets a GEN.725 row with
  tier and tweak level; every number has a unit or scale and a
  column_units entry; a change to drawn output carries
  tests.golden_update --reason ... --affects fill and the next epoch;
  tests are scripts/test.py changed --resume; no fixed content from the
  Milky Way or the Solar System; built code needs a caller.
  Prerequisites: GEN.1371. Related: GEN.798.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 08) (materials, reserved; a waiting lane may take it).

- [ ] **GEN.1383 Ore processes build, carbonatite, kimberlite and unconformity uranium deposits**
  Real-material gaps (research, 2026-11-07; Boss, 5:24 PM EST on
  2026-11-07, as the coordinator relayed: all non-fictional generation
  from the report is built in 8.1, the Solar Crystal and fictional
  materials go to 8.2; earlier rulings of 5:20 PM EST: widen GEN.798 to
  rocky crusts, accept the star-sample fits). Build plan:
  /mnt/project-files/research/real-material-8.1-build-plan-2026-11-07.md
  (this item is N10 part 5 there); gaps report:
  /mnt/project-files/research/real-material-gaps-for-8.1-2026-11-07.md;
  data index:
  /mnt/project-files/research/real-material-data-index-2026-11-07.md.
  Size M; lock. Target: wave 4, train 21. Fourth slice, needs the mantle
  reservoirs for kimberlite. Do: store the deposit fields from the
  design. Owner (proposed by TODO, 2026-11-07, confirm with TODO before
  taking; one lock-free item at a time while waiting): Materials 1 (new
  lane, proposed). Rules: open the primary or an accepted secondary
  source of every recalled value before it enters GEN.725; draws through
  draw.py; every stand-in gets a GEN.725 row with tier and tweak level;
  every number has a unit or scale and a column_units entry; a change to
  drawn output carries tests.golden_update --reason ... --affects fill
  and the next epoch; tests are scripts/test.py changed --resume; no
  fixed content from the Milky Way or the Solar System; built code needs
  a caller.
  Prerequisites: GEN.1382. Related: GEN.798.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 08) (materials, reserved; a waiting lane may take it).

- [ ] **TEST.686 Real-material closing gate: a composition census over a generated sample (each new element and mineral appears where physics says and nowhere it should not) and a check that every stand-in the set added has its GEN.725 row**
  Boss, 10:38 AM EST on 2026-11-08: all real materials always exist. The census also checks that every stable isotope of the elements present and the major compounds can be drawn (GEN.1420, GEN.1421).
  Real-material gaps (research, 2026-11-07; Boss, 5:24 PM EST on
  2026-11-07, as the coordinator relayed: all non-fictional generation
  from the report is built in 8.1, the Solar Crystal and fictional
  materials go to 8.2; earlier rulings of 5:20 PM EST: widen GEN.798 to
  rocky crusts, accept the star-sample fits). Build plan:
  /mnt/project-files/research/real-material-8.1-build-plan-2026-11-07.md
  (this item is N26 there); gaps report:
  /mnt/project-files/research/real-material-gaps-for-8.1-2026-11-07.md;
  data index:
  /mnt/project-files/research/real-material-data-index-2026-11-07.md.
  Size M; free. Target: after the last wave, feeds SEC.33 and TEST.261.
  The end-of-version gate for this set. Do: run the census, check the
  registry rows and report where any element or mineral appears against
  the physics. Owner (proposed by TODO, 2026-11-07, confirm with TODO
  before taking; one lock-free item at a time while waiting): Materials
  1 (new lane, proposed). Rules: open the primary or an accepted
  secondary source of every recalled value before it enters GEN.725;
  draws through draw.py; every stand-in gets a GEN.725 row with tier and
  tweak level; every number has a unit or scale and a column_units
  entry; a change to drawn output carries tests.golden_update --reason
  ... --affects fill and the next epoch; tests are scripts/test.py
  changed --resume; no fixed content from the Milky Way or the Solar
  System; built code needs a caller.
  Prerequisites: GEN.1383, GEN.1370, GEN.1369. Related: TEST.261, GEN.725.
  Owner (TODO sweep, 2026-11-12): unassigned (was Lane 08) (materials, reserved; a waiting lane may take it).

- [ ] **GEN.1384 Reduced-body recipes read the sulfide, nitride and carbide rows: the metal ground and the reduced taxa name pyrite, pyrrhotite, pentlandite, chalcopyrite, oldhamite, niningerite, alabandite, daubreelite, osbornite and sinoite instead of troilite and kamacite stand-ins**
  Real-material gaps (research, 2026-11-07; Boss, 5:24 PM EST on
  2026-11-07, as the coordinator relayed: all non-fictional generation
  from the report is built in 8.1). Build plan:
  /mnt/project-files/research/real-material-8.1-build-plan-2026-11-07.md.
  Lane 15 (as the lane reported 5:50 PM EST on 2026-11-07), found while
  building GEN.1356: the rows exist and are tagged vocabulary-only, but
  the metal ground still names troilite and kamacite as its stand-ins
  for pyrite and the reduced-body taxa name troilite alone. Do: swap the
  recipes to name the new rows by the redox and sulfur state of the body
  (the reduced-body setting of the real-material report: oldhamite,
  niningerite, alabandite and daubreelite on enstatite-like and
  Mercury-like bodies), remove the vocabulary-only tags the swap makes
  stale (TEST.685), and register the stand-ins. Size S. Lock item,
  target train 18. Owner (proposed by TODO): unassigned (was Lane 02). Rules: draws
  through draw.py; every stand-in gets a GEN.725 row with tier and tweak
  level; a change to drawn output carries tests.golden_update --reason
  ... --affects fill and the next epoch; tests are scripts/test.py
  changed --resume; no fixed content from the Milky Way or the Solar
  System; built code needs a caller.
  Prerequisites: none (runs after GEN.1356 merges). Related: GEN.1356, GEN.475, GEN.477, TEST.685.

- [ ] **GEN.1391 Minor core elements: Cr, Mn, P and Cu partition between the core and the mantle, read from the star element set (GEN.1360) and the core split (GEN.1364)**
  Lane 23 (as the lane reported 9:33 PM EST on 2026-11-07), follow-on to GEN.1364 (core composition split). Do: add Cr, Mn, P and Cu to the core make-up by their partition between metal and silicate (redox and pressure dependent), taking the totals from the star element set; store as columns with units; stand-ins in GEN.725 with tier and tweak level. Size M; lock (epoch and a migration). Target: train 19. Owner (proposed by TODO): unassigned (was Lane 07), after GEN.1364 and GEN.1360 have merged. Rules: tests are
  scripts/test.py changed --resume.
  Prerequisites: GEN.1364. Related: GEN.842.
  Filed by the TODO thread.

- [ ] **GEN.1392 Reduced cores and the dynamo energy scale: let rock FeO reach below IW-3.3 so Mercury-like Si-rich cores occur, and re-tune the compositional dynamo energy that stopped most small-body dynamos**
  Lane 23 (as the lane reported 9:33 PM EST on 2026-11-07), follow-on to GEN.1364 (core composition split). From GEN.1364's known limits: the rock FeO only reaches IW-3.3, so Mercury-like Si-rich cores are never drawn; and scaling the compositional energy by core size stopped most small-body dynamos, so it was left unscaled. Do: widen the redox range with a physical lower bound, check the census of dynamo on and off against the measured magnetic fields of small bodies (tier and tweak level in GEN.725), keep Earth's mix unchanged. Size M; lock. Target: train 19. Owner (proposed by TODO): unassigned (was Lane 07), after GEN.1364. Rules: tests are
  scripts/test.py changed --resume.
  Prerequisites: GEN.1364. Related: GEN.842.
  Filed by the TODO thread.

- [ ] **GEN.1395 Tune a gas giant's carbon-to-oxygen ratio to observed Sun-like giants and to what physics expects**
  Boss (9:43 PM EST on 2026-11-07, as the coordinator relayed), answering Lane 14's two findings from GEN.1363. Boss: yes, tune it as best we can to observed Sun-like giants and what physics expects. GEN.1363 part C makes a giant's C/O come from the disc where it formed; the disc alone puts sampled Sun-like giants' median near 0.34 where the retrieved giants' median is 0.57, because the recipe draws heavy-element enrichments of 3 to 80 times the star's and the solids are oxygen-rich (docs/design/composition/disc-condensation.md sections 3 and 4). Do: find which of the enrichment range, the solid accretion share, and the carbon-rich gas accretion window moves the median and the spread toward the retrieved distribution without leaving what the disc physics allows; register every tuned number in GEN.725 with tier and tweak level (L2 when tuned to a published statistic); keep the spread; census before and after. Lock (epoch). Size M. Target: train 19, after GEN.1363 merges. Owner (proposed by TODO): unassigned (was Lane 03). Rules: tests are
  scripts/test.py changed --resume.
  Measured by Lane 14 (report /mnt/project-files/reports/gen1395-giant-co-measure-2026-11-08.md); the build is GEN.1471, and GEN.1395 retires when GEN.1471 merges.
  Prerequisites: GEN.1363. Related: GEN.1268, GEN.1471.
  Filed by the TODO thread.

- [ ] **TEST.660 The moon class ranges are re-baselined with the real body counts after the last 8.1 train**
  Lane 04 (as the lane reported, 7:40 PM EST on 2026-11-06), from the TEST.656 verdicts: the census moon cells hold 1 to 78 bodies against 500 to 700 in the reference ranges, because captured moons became irregulars (GEN.1082 to 1084). Lane 04 found on 2026-11-08 that the first half cannot be done: the class census reads the class, tier and life ceiling of a finished body, and an irregular moon (generation/irregular_moons.py IrregularMoon) carries only mass, radius, density, composition, taxon and orbit, with no class letter, atmosphere, tier or life, so there is nothing for the census to read. Do: after the last 8.1 train merges, re-measure the moon cells and rebuild their ranges (TEST.430 rows) with the real body counts (the range formula already widens with a small count), so the sampling-width flags clear; no change to the census harness. Done: the moon cells carry ranges built from their real counts and the census has no flag from sampling width. The F5V ecosphere range question (life ceiling 0.902 against a range top of 0.736, likely GEN.1397) is decided in the same re-baseline. Version 8.1. Owner: unassigned (was Lane 04), held until the last 8.1 train merges.
  Filed by the TODO thread.
  Prerequisites: none. Related: TEST.656, TEST.430, GEN.1160.

- [ ] **TEST.629 Browser test: every kind in the property sheet shows a Sensor view on its page and in the map info panel, with the readout line and the estimate label where an input is not stored**
  Sensor view (Boss, 6:46 PM EST on 2026-11-05, S1 to S4 all option 1;
  proposal
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md).
  Version 8.2. Lock-free, no migration, no epoch. Owner: none yet. Filed
  by the TODO thread.
  Prerequisites: MAP.394, MAP.395, MAP.396.

- [ ] **TEST.630 Browser tests for the View menu: the existing controls keep working through the builder, search, reset, counts and keyboard use on the three maps**
  View menu (Boss, 6:50 PM EST on 2026-11-05, option 1 on all four
  design cards; design
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md
  sections 4 and 5). Version 8.5. Lock-free, no migration, no epoch.
  Owner: none yet. Filed by the TODO thread.
  Prerequisites: UX.280, UX.281.

- [ ] **TEST.840 (bug) The queue page's phone accessibility check fails under load**
  test_web_a11y: axe scrollable-region-focusable on #queue-waiting > .table-scroll fails under gate load. Find the race and fix the wait.
  Version 8.1. Owner (TODO, 2026-11-26): unassigned (was Lane 13), lock-free.
  Filed by the TODO thread.

- [ ] **TEST.853 A supported way to force a civilization into a test galaxy**
  Tests that need a civilization hunt for seeds; give them a supported setting instead.
  Version 9.2. Owner (TODO, 2026-11-27): unassigned (was Lane 15).
  Filed by the TODO thread.

- [ ] **TEST.831 (bug) test_moon_composition runs over its limit**
  Filed 7:20 AM EST 11-24: the moon composition fixture runs the climate and life stages it does not read. Part 1 merged (PR 7465: the origin test builds without the air-history record). Part 2, the fixture, waits for PERF.289. Same seeds, no raised limit.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 06), lock-free. Related: PERF.289.
  Filed by the TODO thread.

- [ ] **TEST.832 (bug) test_region_order_independence runs over its limit on main**
  Filed 7:25 AM EST 11-24. Blocked on PERF.289, then rerun; never a raised limit or a cut in seeds.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 06), lock-free. Related: PERF.289.
  Filed by the TODO thread.

- [ ] **TEST.878 (bug) Sheet fill audit misses magnetopause_rp**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **TEST.880 (bug) test_finish_run_generation cases miss 900 s alone**
  About 38 min a case; the air history solve (PERF.301).
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.882 (bug) Census sample fixture tests always hit 900 s when picked**
  Pickers must know alone files; draw the fixture once.
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was Train Manager).
  Filed by the TODO thread.

- [ ] **TEST.889 (bug) leversliders.js rounds a number with toPrecision**
  Red on main since 11-13.
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **TEST.891 (bug) test_web_generate's system test takes up to 98 s of 120**
  The air history solve.
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.892 (bug) The hostile fuzz galaxy test misses its cap**
  Table builds fixed (PR 7671, 7687); the rest is the air history solve.
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.908 (bug) Small bodies near B supergiants ask for 23,000 to 49,000 K**
  Hidden on main by Train 71's draws; three fuzz star-type cases on 10529bd83. A check case for GEN.1957, GEN.1933 and GEN.1961, built from stored numbers. Harness reports/test908/.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was physics review), lock, second PR.
  Filed by the TODO thread.

- [ ] **TEST.912 (bug) Fifteen whole-system tests over their limit alone**
  1,367 to 3,206 s against 900 s alone on main; repeats shared in PR 7710. The rest is the air history solve.
  Version 8.1. Owner (TODO, 2026-12-04): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.
  TODO, 2026-12-10: `test_nebula_field_composition`'s sector test also runs past 900 s on main (PERF.301).

- [ ] **TEST.913 (bug) The moon ring test builds 60 systems over its limit**
  Builder shared in PR 7710; still over 500 s.
  Version 8.1. Owner (TODO, 2026-12-04): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.914 (bug) test_generation_mix's sample takes 6,366 s against 3,000**
  250 systems in one stream, left as the sample.
  Version 8.1. Owner (TODO, 2026-12-04): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.916 (bug) The VY Canis Majoris case in test_examples is not seeded**
  Failed once in the Train 72 gate; seed the stream and pin the case.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02).
  Filed by the TODO thread.

- [ ] **TEST.917 (bug) test_work_units galaxy-run test misses its limit**
  Red on main; the air history solve.
  Version 8.1. Owner (TODO, 2026-12-04): unassigned (was Lane 14), waits on PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.926 (bug) test_redraw_rates' harness depends on the machine's load**
  The rate it measures must come from counted work, not wall time on a busy box. No bound is loosened.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 02).
  Filed by the TODO thread.

- [ ] **TEST.932 Function tests of the job engine's small functions**
  test_fn_queue_small.py, 179 tests.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **TEST.933 Function tests of the job engine's judges**
  test_fn_queue_judges.py.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **TEST.936 (bug) rich_galaxy_cache.key_of hashes comments and templates**
  Every PR rebuilds the rich galaxy (over an hour). The key must hash only what changes the built galaxy.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.937 (bug) The site_db build takes 1,140 s against 900 s on a 4-core box**
  test_web_nearby's fixture builds 8 systems per test. Build once per module; the root cost is PERF.301.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.938 (bug) test_near builds its galaxy per test from random sectors**
  45 s to 28 min per test. Build once per module from a fixed seed.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.941 (bug) test_work_units' galaxy run went past 3,840 s; its own 3,600 s limit did not stop it**
  With PERF.304.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.944 (bug) The SQL tap misses parameter locks sent through a cursor**
  queue/sqltap.py Tap.__enter__ makes its cursor wrapper in a loop and reads the method late, so execute never passes its parameters to tables_of and GET_LOCK(%s) through a real cursor records no lock. Bind the method like the original, and test a parameter lock through a cursor. Latent: no check reads locks yet.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), PR 4.
  Filed by the TODO thread.

- [ ] **TEST.949 The pinned galaxy test runs past its cap alone**
  `test_golden_seed::test_the_pinned_galaxy_is_the_pinned_one` takes 1h 15m alone; the cost is the air history. No cap lift and no smaller galaxy: it waits on PERF.301.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, after PERF.301 (was Lane 14).
  Filed by the TODO thread.

- [ ] **TEST.950 Two forced-system tests run past 900 s**
  `test_systems.py`'s belt and habitable-world tests (G2V and K3V, 15 systems each) run past the cap. No cap lift: it waits on PERF.301.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 14), after PERF.301.
  Filed by the TODO thread.

- [ ] **TEST.952 pick_tests matches env inside envelope**
  `pick_tests` takes `env` (from `env.py`) as a substring, so a migration diff picks the slow envelope tests.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.953 Failure reruns drop the run's pytest options**
  `scripts/test.py` reruns lose the run's pytest options (the 900 s cap from `pytest.ini`), rerun each test of a TEST.190 dead-fixture module in its own process, and set two log variables that `key_of` hashes, so the dump is never reused.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, with TEST.936 (was Lane 13).
  Filed by the TODO thread.

- [ ] **TEST.956 The thin-air locked planet seed search runs past the 900 s cap**
  `test_oddities_wiring`'s seed search (TEST.714, up to 40 seeds, two M3V planets) takes 867 to 1,723 s. Pin keys with GEN.2016's key-range work; never raise the cap.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, with GEN.2016 (was Lane 02).
  Filed by the TODO thread.

- [ ] **TEST.957 (bug) With no test Redis a test that runs a real plan writes to the product's Redis**
  With `PLANETGEN_TEST_REDIS_URL` unset such a test reaches `redis://127.0.0.1:6379/0`, a live queue, and fails at the control database login. It must skip with no Redis server like the others; fix in conftest, in one place.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **TEST.959 (bug) The site galaxy fixture of test_web_a11y takes 4,797 s alone**
  Against the 900 s cap; main is past 3,240 s too. Cost, not a hang: never raise the cap. Related: PERF.301.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned.
  Filed by the coordinator.

- [ ] **TEST.960 (bug) test_work_queue's parallel galaxy run goes past its hang guard**
  3,720 and 3,840 s on main and on the PR alike; later alone on 57c9bfa8 it took 1,140 s, so it is cost, not a hang. Plan: a cheap fixed seed through `tests.fuzz_support.deterministic_entropy`; never raise the guard.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned.
  Filed by the coordinator.

- [ ] **TEST.963 (bug) The world-requested redraw baseline is stale**
  `tests/data/redraw_rate_expectations.json` predates GEN.1702: main's rate is 28.8 request misses a system against 9.68 measured before. Confirm the rise is GEN.1702's intended effect, then re-measure with `measure --count 600` (bug hunt find 95). Beside TEST.926.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned.
  Filed by the coordinator.

- [ ] **TEST.964 (bug) redraw_rates.unregistered_kinds misses kinds with no ceiling**
  It checks only KINDS, not kinds with no ceiling in their group, so it does not do what its docstring says; `disk_edge.scatter` fired 24 times in 12 systems unchecked (bug hunt find 96). Beside TEST.926.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned.
  Filed by the coordinator.

- [ ] **TEST.965 (bug) The hosted full suite does not finish and its slow files are skipped**
  From PR 7855 (12-16): even at 32 shards the full suite on GitHub's runners does not finish in the job cap, and `scripts/data/hosted_skip.txt` lists 12 files skipped in the PR check. Fix with TEST.936 (narrow the dump key) plus a cached dump; never raise a hang limit.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **TEST.966 (bug) test_deploy_scripts and the linux-update job fail on non-root log folder warnings**
  On a hosted runner the tests run as a non-root user and the log folder ownership warnings fail them (PR 7855 notes).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **TEST.967 (bug) test_helium_fractionation is red on the hosted runner**
  0.268 against the 1.1 x 0.245 bound; check whether it is red on main or only on the platform.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **TEST.968 Rerun the 400-system Class M meter and the near-miss table after Trains 75 and 76**
  Boss chose HOLD on the fix-layer card (5:49 AM EST 12-18). After both trains merge, rerun the meter and the near-miss table (reports/fix-layer-2026-12-18/, nearmiss.py, groups.py), then ask Boss again whether to build the switchable fix search. Beside the census Boss asked for when Train 75 merges.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **TEST.969 (bug) test_sweep_atmosphere's temperature rule is red on main**
  Found by the Train 75 gate thread (11:02 PM EST 12-16). Its aerosol-airless red was fixed on the train; this one is on main as well.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **TEST.970 Measure the air stack: default census and the Abundant meter on the PR 7868 branch**
  Nobody has measured PR 7868 on the 102 frozen seas, which is its whole point. Run the default 5,000 census (about 7 to 8 hours) and the Abundant meter (about 4h 35m) on its branch, paired with main and with PR 7867 applied, in the cloud (long-run rule). Report M, M-family, frozen seas, worlds over 343 K and the stage time, in EST.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, before PR 7868 merges. Plan order 2 PR 7868 and its measurement (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **TEST.971 Measure PR 7866: default census and a complex-cell count**
  None of GEN.2090 to GEN.2093 was measured (the box had no datasets or MySQL). Run the default census and count complex cells, animals and sentient worlds per class before and after, in the cloud. Also settle the red CI on the PR (a hang in test_deferred_sectors, a download timeout, a sleep flagged in web/warmup.py that its diff does not touch).
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, before PR 7866 merges. Plan order 7 life gate (PR 7866) (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **TEST.972 Run the paired lever harness for 400 systems after PR 7868 merges**
  The harness (19 levers) has run 14 of 400 systems; about 3 hours per 200. After the air stack merges, run it so GEN.2037, 2039, 2040, 2098 to 2103 get a measured gain and not reasoning. In the cloud.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, after PR 7868. Plan order 6 frozen seas and water cover (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2028.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **TEST.973 The life baseline before anything in the removal plan moves (phase 2)**
  At the default Life energy: the Class M meter, a census of animals and sentient worlds by class, and a shadow sweep of today's windows. Files saved so the rebaseline (TEST.974) compares like with like. Also record the 12-18 counts: producers 10,641, multicellular 920, complex cells 431, technological 1.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 10 baseline and library (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2088.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **TEST.974 Rebaseline the life stages and the prevalence bands after the removal plan (phase 8)**
  Record the new bands; "sentience is rarest" stays as a check and not a cap.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 15 close and rebaseline (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2117.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **TEST.975 Life cycles C8: close, census and rebaseline once at the end**
  Slice C8 of `reports/life-cycles-plan-2026-12-21/life-cycles-plan-2026-12-21.md`. One census, golden and Class M meter at the end of the life-cycle stack, registry rows, and the stand-in sensitivity pass for the stand-ins C2 to C6 register. Goes with the final rebaseline so the golden is renewed once.
  Version 8.1. Owner (TODO, 2026-12-21): unassigned. Plan order: life cycles, last, with the final rebaseline (TEST.974). Prerequisites: GEN.2129, GEN.2130, GEN.2131, GEN.2132, GEN.2133, UX.364.
  Filed by the coordinator (Boss, 5:49 PM EST 12-21, card option 1, widened at 5:50 PM EST: all nine slices C0 to C8 are 8.1, none waits for 8.2).

## USR: User accounts

- [ ] **USR.1 User accounts**
  Boss (2026-10-01): "a full user level interface to allow users to
  bookmark this will, of course, require an email loop for password
  setting / resetting, invite only, so only an admin can invite a user
  which is done by unique link". Today there are only admin accounts:
  `admin_users`, `admin_sessions`, `admin_api_keys` and
  `admin_audit_log` in `stellarObjects/control_schema.sql`, managed by
  `stellarObjects/adminAuth.py`. Install seeds one admin with a random
  first password and `must_change_credentials`
  (`bootstrap_control_schema`), and nothing in the web interface or the
  CLI adds another account. There is no email support and no
  saved-bookmark feature (pages only have bookmarkable URLs). Order:
  USR.2, then USR.3 and USR.4, then USR.5, USR.6 and USR.7.
  Login protection already exists per username
  (`src/html/api/loginbackoff.py`, PR #131) and is planned per IP
  address (SEC.1); both must cover user logins, password resets and
  invite links too, as must SEC.20's logging and SEC.26's second
  factor.
  Research (2026-10-09, settings-seo-and-accounts.md): order stays; add
  one shared table `account_tokens` used by USR.4, USR.5 and USR.6
  (itsdangerous is not used for these tokens). The text names stale
  paths (`stellarObjects/control_schema.sql`,
  `stellarObjects/adminAuth.py`, `src/html/api/loginbackoff.py`); the
  files are now `src/planetgen/db/control_schema.sql`,
  `src/planetgen/admin/auth.py` and `src/planetgen/admin/throttle.py`
  with `api/loginguard.py`.

  Headline: 8.2 (user accounts, with sign-up by an email invitation that
  only an admin can send).
  - [ ] **USR.2 Accounts with roles: user, moderator, admin and Owner**
    Boss: "Admin can
    then make a user admin or take away admin rights on everything but the
    primary 1st admin account generated at install, that'll have a
    designation of 'Owner' and no other account can override that." Done:
    one accounts table in the control database (with an email address)
    holding a role per account (user, moderator, admin, Owner; moderator
    is stored and valid from the start, has no permissions until 10.0
    and no page assigns it, Boss 2026-10-16, 1:43 PM EDT); exactly one
    Owner,
    which is the account install creates; an admin page where admins
    promote a user to admin or demote an admin to user, refused for the
    Owner; sessions and API keys that work for every role while the
    admin-only pages and API routes stay admin-only; each role change
    written to the audit log. Question (decided below): does
    `admin_users` become
    this table (renamed, with a role column) or do users get their own
    table? Which existing account becomes Owner on a server that already
    has several admins (the lowest id?)? Can an admin demote themselves,
    or another admin? Can an admin delete or disable a user account? Do
    users get API keys?
    Research (2026-10-09, settings-seo-and-accounts.md): answer the open
    questions as in B7: one table with a role column (renamed to
    `accounts` in a follow-up; open question for Boss, default: add
    columns now); the lowest id becomes Owner; a database-level
    single-Owner unique index on a generated column; admins cannot
    demote themselves; admins disable users, only the Owner disables
    admins; delete by self or Owner; admins create API keys only at
    first. Add the console CLI `planetgen.cli.accounts
    --set-owner/--reset-password`. The control schema is the next
    Alembic revision after the current one.
    Decided (2026-10-10): Boss (19:16Z, Accept all): one accounts table
    with a role column (add the columns now, rename later); the lowest
    id is the Owner.
    Roles must fit 10.0 (roles and permissions, USR.25) without a
    rebuild: the role is one text column holding one of the four values;
    every admin-only page, route and command goes through one guard
    (`require_role`) so 10.0 swaps that single function for the
    permission check `can()` (USR.12, USR.14); no code outside that
    guard compares a role; the role change page of this item writes the
    audit row through one function that 10.0 reuses for the moderator
    role (USR.13).
    Split (2026-10-16, Boss 1:07 PM EDT: look at each item for smaller
    chunks and shared work): this item is now the umbrella and is done
    when its subitems are: DB.58, USR.26, USR.27. It mixes a
    control-database migration (role, email, status, single-Owner index
    and, per the later flows, the shared token and invite tables), the
    role model in sessions, API keys and guards (which USR.3, USR.4,
    USR.5, USR.7, USR.8 and API.6 actually wait for), an admin page and
    a console CLI.
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 9: ADM.86 stays in
  8.1 on the Owner account stub USR.31; the full accounts of this item
  replace the stub in 8.2.

  - [ ] **USR.3 SMTP settings in the admin config**
    Boss: "We'll use SMTP for
    email which means admin config needs SMTP settings." Done: SMTP host,
    port, security (STARTTLS or TLS), username, password and From address,
    set from an admin page (and the config file/installer), with a "send
    test email" button; one small mail module that every flow in USR.4
    to USR.6 uses, which logs failures and never shows the SMTP
    password. Question (decided below): is the SMTP password kept in the
    config
    file (like the database password) or in the control database, and is
    it encrypted there? Who can change SMTP settings: any admin, or only
    the Owner? What do invites and resets do when SMTP isn't configured
    (show the link to the admin to pass on by hand?)?
    Research (2026-10-09, settings-seo-and-accounts.md): answer as in
    B9: stdlib smtplib, Owner-only (SMTP, `base_url`, From address; open
    question for Boss, default yes), password in the user's
    `config.json` (replaceable, never read back), no SMTP means invites
    show the link only; sent from an RQ job.
    Decided (2026-10-10): Boss (19:16Z, Accept all): SMTP settings are
    Owner-only; the password lives in the user's `config.json`, not the
    database.
    The SMTP form sits on the settings page of 8.1 (ADM.84) and its
    Owner-only tier is ADM.86 (Boss, 2026-10-16, 1:43 PM EDT).
    Scope after the review (2026-10-16 review): adds the smtp.* options
    (Owner tier, the password in `config.json`) to the settings model
    and builds the mail module and the "send test email" action; the
    form is the generated settings page (ADM.84 and ADM.86), not a
    second form.

  - [ ] **USR.4 Invite-only sign-up by unique link**
    Boss: "only an admin can
    invite a user which is done by unique link, admin can select how many
    uses the link has or if it expires in 1 hour, 4, 6, 12, 24, 3 days, 7
    days, 1 month, 1 year, or never. Likewise invite # of uses the link
    gets can be infinite but infinite and never expire in combo ask for
    confirmation as this is not recommended." Done: an admin page that
    creates invite links (a random token stored hashed, like session
    tokens) with a use count (a number, or infinite) and one of the
    expiry choices above; infinite uses together with never expires asks
    the admin to confirm and says it isn't recommended; a list of invites
    with uses left, expiry and who made them, and a way to revoke one;
    opening a valid link lets someone register (username, email), then
    USR.5's email loop sets their password; the account is a user, not
    an admin. Question (decided below): does an admin optionally type
    the invitee's
    email so the link is sent for them, or only copy the link? Is the
    invite page rate-limited, and is there a cap on open invites? Does
    a multi-use link record who used it?
    Research (2026-10-09, settings-seo-and-accounts.md): add the
    `invite_uses` table, atomic redeem, an open-invite cap of 50 and
    rate limits (B5).
    Decided (2026-10-10): Boss (19:16Z, Accept all): invites capped at
    50 open at once; the invitee email is optional.
    Scope after the review (2026-10-16 review): the invite page (use
    count, expiry choices, confirmation for infinite plus never, the
    open-invite cap of 50, revoke, the list) and registering through a
    valid link; tokens and `invite_uses` come from the account-token
    library and the first child of USR.2. Placed after USR.5 because its
    sign-up ends in the set-password email loop.

  - [ ] **USR.5 Email loop for setting and resetting passwords**
    Boss: "an
    email loop for password setting / resetting". Done: a new account
    sets its first password from an emailed link; "forgot password" on
    the login page emails a reset link; links are single-use, short-lived
    (stored hashed) and end the account's other sessions once used; the
    page never says whether an email address has an account; resets are
    rate-limited per address and per IP alongside the existing login
    backoff and SEC.1. Question (decided below): how long a reset link
    lasts
    (30 minutes? 1 hour?); does changing the email address also need an
    email confirmation to the old and new addresses; does the Owner's
    reset need anything extra?
    Research (2026-10-09, settings-seo-and-accounts.md): lifetimes:
    reset 30 minutes, first-password 24 hours, email change 1 hour; a
    notification email on password and email change; an Owner reset asks
    for the TOTP code when enrolled.
    Decided (2026-10-10): Boss (19:16Z, Accept all): reset links last 30
    minutes, a first password link 24 hours, an email change 1 hour with
    confirmation.
    Scope after the review (2026-10-16 review): the emailed set-password
    and forgot-password flows, per-address and per-IP limits, ending
    other sessions on use; tokens come from the account-token library.
    Placed before USR.4, which needs it.

  - [ ] **USR.6 Owner transfer**
    Boss: "The owner CAN (with specific approval
    and double password confirmation and email loop confirmation) assign
    owner to someone else who then has to accept via email loop." Done:
    only the Owner can start a transfer, from a page that asks them to
    confirm the choice explicitly, enter their password twice, and then
    confirm from an email link; the chosen account then gets an email and
    must accept from its own link; only when both are done does Owner
    move; every step goes to the audit log. Question (decided below):
    what the old
    Owner becomes (admin?); does the new Owner have to be an admin
    already; how long the pending transfer lasts and whether the Owner
    can cancel it; what happens if the Owner loses their email or
    password (recovery from the server's command line?).
    Research (2026-10-09, settings-seo-and-accounts.md): the state
    machine of B10: the old Owner becomes admin; the target must be an
    admin with TOTP; it expires after 48 hours; the Owner can cancel;
    the confirm link lands on a neutral page because of
    `SameSite=Strict`.
    Decided (2026-10-10): Boss (19:16Z, Accept all): the old Owner
    becomes an admin; the target must be an admin with 2FA; a pending
    transfer expires in 48 hours.
    Scope after the review (2026-10-16 review): the Owner-transfer state
    machine and its pages; tokens come from the account-token library.

  - [ ] **USR.7 A user-level interface with bookmarks**
    Boss: "a full user
    level interface to allow users to bookmark". Done: signed-in users
    (any role) get an account page and can bookmark sectors, systems,
    planets, phenomena and NAV courses, see them in a list, name them and
    remove them; bookmarks are stored per account in the control
    database. Question (decided below): which objects can be bookmarked,
    and can
    users also add notes? What else a user can do that an anonymous
    visitor can't (is the site still public to read, or sign-in only?)?
    Do bookmarks survive a galaxy regenerate (object ids change), and if
    not, what does a broken bookmark show? Per-browser bookmarks
    (`static/bookmarks.js`, MAP.23) shipped in PR #234; storing them in
    the database still needs decision 4 of the drill-down design and a
    migration.
    Research (2026-10-09, settings-seo-and-accounts.md): nothing new
    beyond B11 (forced sign-in would force `seo.indexing=off`).
    Decided (2026-10-10): Boss (19:16Z, Accept all): the site stays
    public to read; bookmarks are for signed-in users; notes come later.
    Scope after the review (2026-10-16 review): the account backend of
    the saved-list store (one `user_saved(account_id, kind, name,
    payload, galaxy_instance, created_at)` table in the control database
    for every kind (bookmark, course), the routes for a user's own rows
    only, the account page and the one-time import of
    the browser list); the list and rename UI is UX.47's.
    Note (UX.236 #4448) (9:05 AM EDT 2026-10-31, as Lane 15 reported):
    The preferences page (/preferences) stores map.regionLanding,
    map.blackHoleDensity and map.labelBuffer per browser in localStorage
    under the keys the map reads (src/html/static/mappreferences.js,
    preferencespage.js). When the account page lands, move the same keys
    into the account and add the signed-in API route to read and write
    them, with the browser values as the signed-out fallback; the page
    and the map reads stay as they are.

  - [ ] **USR.8 Every signed-in user can generate a one-off system**
    Boss (2026-10-02 05:16Z): "TODO Item, all users can generate a
    one-off system, but you have to be logged in." Checked on main: the
    one-off system page (`/admin/generate/system` and its `/download`,
    `html/web/system_page.py`) is admins only (`_admin_or_redirect` /
    `_admin_or_403` from `generate_page.py`), and the only accounts
    today are admin accounts, so anonymous visitors already can't use it
    and nothing needs changing until user accounts exist. Done: once
    USR.2 adds the user role, any signed-in account (user, admin or
    Owner) can open the one-off page from a link outside the admin menu
    (for example `/generate/system`, with the old admin URL
    redirecting), with the same options and output; it still never saves
    to the database; anonymous visitors are sent to sign in; the rest of
    `/admin/generate` stays admin-only; a test covers anonymous, user
    and admin. Decided (Boss, 2026-10-10 18:44Z, default approved): a
    per-user limit, since each system runs the generator in a separate
    process for about a second (default: 30 one-off systems per hour per
    user account, admins and the Owner unlimited, a clear message when
    the limit is reached, the count kept in the control database).
    Research (2026-10-09, settings-seo-and-accounts.md): change "the
    count kept in the control database" to Redis through Flask-Limiter
    (`moving-window`, key `user:<id>`), add a concurrency cap, and make
    both numbers settings (`limits.one_off_per_hour` 30,
    `limits.one_off_concurrent` 3). The text names
    `html/web/system_page.py`; the file is
    `src/planetgen/web/system_page.py`. Decided (Boss, 2026-10-10
    18:44Z, defaults approved; default): user sessions last 30 days
    while admins stay at 12 hours (moved to the second child of USR.2, a
    role-aware session lifetime that applies at every sign-in; this item
    keeps the page route, the per-user limit and the concurrency cap).
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the order
  is USR.2, then USR.3, then USR.5, then USR.4, then USR.6 and USR.7
  (USR.4 is placed after USR.5, 2026-10-16 review; USR.28 first, with
  USR.26 and USR.27 under USR.2).
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 12, "Control
  database plus cap": the one-off generation limit store is the control
  database as decided on 2026-10-10 18:44Z, plus the concurrency cap and
  the two settings from the 2026-10-09 research; Redis through
  Flask-Limiter is not used for this limit.
  Research (2026-10-09, Progress): SEC.36 (#3189) added account pictures
  (admin_users.avatar, POST and DELETE /api/auth/avatar, an account page
  section). The Users page and account deletion that USR.1 builds must
  show the picture and call adminAuth.forget_avatar_file on deletion.

- [ ] **USR.9 `seo.privacy_note` text, "download my data" and "delete my account" on the account page**
  A `seo.privacy_note` text setting shown on the account page, plus
  "download my data" and "delete my account" (B11). Not asked for by
  Boss; drop if unwanted.
  Needs USR.7 (the account page and the bookmarks) and the roles child
  of USR.2; "delete my account" is the delete-by-self rule USR.2 sets,
  and the data export reads each account list through the saved-list
  store so saved courses join it when NAV.19 lands (2026-10-16 review).
  Deferred to later versions (Boss, 11:08 AM EST on 2026-11-07, from the defer list): out of 8.1 and its phase, kept in the plan, nothing deleted.
  Prerequisites: USR.26.
  Design: [docs/design/interface/settings-seo-and-accounts.md](design/interface/settings-seo-and-accounts.md)

- [ ] **USR.11 A "home" field on user accounts: where the Galaxy Map zooms to when it opens**
  GitHub issue #1232 (Boss, 2026-10-14 13:27Z): "users have the option
  to specify where to zoom into. Add a 'home' field to user accounts
  that will specify the location to zoom into." Done: a signed-in user
  can set a home (a star system, sector or position, picked from the map
  or the object page), it is stored on the account (Alembic migration,
  Foundations lane 1 owns migrations), and the Galaxy Map opens flown in
  to it instead of the largest group of created sectors (MAP.190); users
  without a home get the default. Owner: not assigned.
  Scope after the review (2026-10-16 review): the home field on the
  account and the override of the default; the default (the largest
  group) comes from the charted-regions library (MAP.190).
  Decided (Boss, 2026-10-16, 9:43 PM EDT, in the Lane 11 thread:
  "Confirmed drop 'home', we will choose viewing based on where sectors
  are generated."): the galaxy has no home position; this item (a user's
  own home field) is unchanged and is the only home.
  Prerequisites: MAP.189. Related: MAP.189, MAP.190, USR.8.

- [ ] **USR.12 Permission catalogue and one `can()` check: user, moderator, admin and Owner as data**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. Name every permission the site checks (edit own account,
  request an edit, approve a user request, approve a moderator request,
  confirm and apply a plan, manage roles, change settings, see the audit
  log) and the role-to-permission map for user, moderator, admin and
  Owner, as data in `planetgen/admin/permissions.py` with one
  `can(account, permission, object=None)` that every route, page and CLI
  command will call. Owner keeps everything an admin has plus the
  Owner-only options of the settings page. Done: the catalogue and the
  check with tests for every role and permission, and a generated table
  in docs.
  Plan (6:20 PM EST on 2026-11-05): moved from 10.0 to 8.2 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): the permission check must exist before 8.3 to 8.6
  add admin routes, so every new route starts on it; it rides on the
  accounts work of 8.2.
  Prerequisites: none. Related: USR.2, ADM.86.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.14 Move every route, page and command from "is admin" checks to permission checks**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. Replace every direct role test (`role == "admin"`, admin-only
  decorators, template checks) in the API, the web pages and the CLI
  with `can()`, so a new role needs no edit to a route. Done: no raw
  role comparison is left in `src/planetgen` (a test scans for them),
  and the existing admin and user tests pass unchanged.
  Plan (6:20 PM EST on 2026-11-05): moved from 10.0 to 8.2 (Boss asked
  for foundations spread back and no version doing all the work, 5:48 PM
  EST on 2026-11-05): the permission check must exist before 8.3 to 8.6
  add admin routes, so every new route starts on it; it rides on the
  accounts work of 8.2.
  Prerequisites: USR.12. Related: USR.2.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.15 Submit an edit request: a user proposes an edit and the plan engine computes what it would change**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A user (or a moderator) chooses an object and an edit from the
  operations their role may request (the catalogue lists them; a user
  starts with text aspects such as names and descriptions, and no
  structural changes), writes a short reason, and the plan engine
  (ADM.58) validates it and stores it as a plan in state requested, with
  the requester, their role and the role that must approve. Done: the
  submit flow for the object pages, validation that refuses an operation
  the role may not request, the stored plan with its computed diff, and
  tests for each role.
  Prerequisites: USR.12, ADM.59. Related: USR.25, ADM.57.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.16 Request queue: who sees what**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A page listing requests: a user sees their own; a moderator
  sees every user request and their own; an admin sees every request;
  filters by state, object and requester. Done: the queue page and API
  route with the visibility rules checked through `can()`, and tests
  that nobody sees a request the rules hide.
  Prerequisites: USR.15. Related: USR.25.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)
  Folded in (2026-11-07, Boss approved the TODO plan): USR.20 "My requests" in the user interface: state of each request and withdraw. Its Done line: the page section with a browser test.

- [ ] **USR.17 Approve, reject or send back a request, by role: moderators decide user requests, admins decide moderator requests**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. The decision rule: a user request is decided by a moderator or
  an admin, a moderator request by an admin, an admin needs none; nobody
  decides their own request. Approve applies the plan through ADM.60
  (the audit shows the requester and the approver); reject and send-back
  keep the reason. Done: the decision rules with tests for every role
  pair (including the refused self-approval), and the apply through the
  plan job.
  Prerequisites: USR.16, ADM.60. Related: USR.25, ADM.60.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.18 Approver screen: the requester's note, the plan preview and the decision buttons**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. The page an approver opens: the reason, the object, the plan
  preview of ADM.66 (before and after, objects touched, warnings), the
  requester's earlier requests, and approve, reject and send-back with a
  note. Done: the screen reusing the approval screen, and a browser test
  for a moderator approving a user request and an admin approving a
  moderator request.
  Prerequisites: USR.17, ADM.66. Related: USR.25, ADM.66.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.19 Comments on a request between the requester and the approver**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A short thread on each request (DB.39): the approver asks, the
  requester answers; the requester can edit and resubmit, which
  recomputes the plan. Done: the thread on the request page, resubmit,
  and tests for ordering and permissions.
  Prerequisites: USR.17. Related: USR.25.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.21 Request lifecycle: stale, withdrawn and expired requests**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A request is stale when an object it touches changed after it
  was submitted (the stale check of ADM.59); a stale request goes back
  to the requester to resubmit; a pending request expires after 30 days.
  Done: the three transitions with tests, and the queue marks them.
  Prerequisites: USR.17. Related: USR.25, ADM.59.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.22 Request limits: a per-user cap on open requests, a rate limit, and blocking a user from requesting**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A user may hold at most 5 open requests and submit at most 20
  a day (settings on the settings page); a moderator or admin can stop
  an account from requesting, with the reason in the audit. Done: the
  limits and the block with tests, using the same pattern as the login
  rate limit.
  Prerequisites: USR.15. Related: USR.25, SEC.1.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.23 Email notices: a request was submitted, decided or sent back**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. Approvers are emailed when a request needs them, and
  requesters when it is decided, through the queue-job mail module of
  USR.3; each account chooses on or off. Done: the notices as queue
  jobs, the setting on the account page, and a test with a captured
  mailbox.
  Deferred to later versions (Boss, 11:08 AM EST on 2026-11-07, from the defer list): out of 8.1 and its phase, kept in the plan, nothing deleted.
  Prerequisites: USR.17. Related: USR.25, USR.3.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.25 Headline of 10.0: roles and permissions, user edit requests and moderators**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. Umbrella of 10.0, broken into items in the 10.0 version file;
  it is done when its items are. Headline: 10.0 (roles and permissions:
  user edit requests, moderators and admins).
  Prerequisites: USR.27, USR.14, TEST.178, TEST.179, DOC.55.
  Related: USR.1, ADM.57.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **USR.26 Roles in sessions, API keys and route guards; the Owner rules; the accounts CLI**
  Split from USR.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Sessions and API keys carry the
  account's role; admin-only pages and API routes stay admin-only for
  every key and session; the Owner cannot be demoted, disabled or
  overridden, an admin cannot demote themselves, admins disable users
  and only the Owner disables admins, delete is by the account itself or
  the Owner, each role change is written to the audit log. User sessions
  last 30 days and admin sessions 12 hours (decided on USR.8, but it is
  a session rule). The console CLI `planetgen.cli.accounts
  --set-owner/--reset-password` is the recovery path. Done: a test per
  role over the guarded routes and keys, the Owner rules each refused,
  the lifetimes, and the CLI.
  Includes the role-aware session lifetime (users 30 days, admins 12
  hours; Boss, 2026-10-10 18:44Z, default approved), moved from USR.8
  (2026-10-16 review).
  Decided (Boss, contradiction sweep cards, taps 6:10 to 6:12 PM EDT
  2026-10-18, as the coordinator reported them): fork 9: ADM.86 stays in
  8.1 on the Owner account stub USR.31; this item replaces the stub with
  the full roles in 8.2.
  Prerequisites: none. Related: USR.2, SEC.32 (done, #2667).

- [ ] **USR.27 Admin Users page: list accounts, promote, demote, disable and delete**
  Split from USR.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). An admin page lists accounts with
  role and status; admins promote a user to admin or demote an admin to
  user (refused for the Owner), disable users, and the Owner also
  disables admins and deletes accounts, using child b's rules. Done: the
  page does each action, refuses what the rules refuse, and every change
  shows in the audit log.
  Prerequisites: USR.26. Related: USR.2.
  Folded in (2026-11-07, Boss approved the TODO plan): USR.13 Moderator role: assign and remove it on the admin accounts page, with the audit entry. Its Done line: the page actions, the audit rows and tests that a moderator holds exactly the moderator permissions.

- [ ] **USR.28 Account tokens: one issue-and-redeem library for invite, first-password, reset, email-change and owner-transfer links**
  Found in the split review (2026-10-16, Boss 1:07 PM EDT: look at each
  item for smaller chunks and shared work, 1:33 PM EDT: shared
  foundations). A small library over the `account_tokens` table (from
  USR.2:a): issue a random token stored hashed with a purpose (invite,
  first_password, reset, email_change, owner_transfer_old,
  owner_transfer_new), an account and an expiry; redeem atomically so a
  token works once and fails after expiry; revoke; the per-purpose
  lifetimes of Boss's decisions (reset 30 minutes, first password 24
  hours, email change 1 hour, owner transfer 48 hours); a hook for the
  rate limits the flows add. No flows and no pages. Done: tests for
  single use under two concurrent redeems, expiry, wrong purpose, hash
  only in the database, and the lifetimes.
  Prerequisites: none. Related: USR.4, USR.5, USR.6.

- [ ] **USR.29 Vessel and station objects: add, move along a course and list, with ownership**
  Split from USR.10 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). The library and API for the object of
  child a: a signed-in user adds a ship or station with a position and a
  course taken from the route planner (NAV.4; this may change later,
  Boss 2026-10-14), the object is owned by its user and visible to
  everyone (no limit per user yet), the orbital update moves it along
  its course, and each step is recorded as its track. The same function
  is what the population pass calls for a generated vessel (POP.11).
  Done: add, list, get and track routes with the usual API scopes,
  ownership checks, and tests for a course, a track and a refused edit
  by another user.
  Boss decision (6:20 PM EST on 2026-11-05): S1: the position is derived
  from the course, the departure time and the speed (NAV.77), not
  stepped by the nightly run; the item becomes the vessel API, the
  arrival job (one indexed query on arrival time and state that flips
  docked or parked and appends a finished leg) and one admin setting for
  a ceiling on objects per account (empty by default). Storage is DB.111
  (8.5).
  Prerequisites: NAV.4, GEN.105. Related: USR.10, DB.111, NAV.77.

- [ ] **USR.30 Add a ship or station from a page and see it and its track on the maps**
  Split from USR.10 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). The signed-in user's page to add an
  object, the object page, and the drawing of the object and its track
  on the Galaxy Map, the Sector Map and the System Map where the
  position falls. Done: the pages and the track drawing, and a browser
  test that adds a ship, sees it on the Sector Map and sees its track
  grow after an orbital update.
  Prerequisites: USR.29. Related: USR.10.
  Folded in (2026-11-07, Boss approved the TODO plan): MAP.221 Station and vessel icons on the Galaxy Map. Its Done line: the two kinds in the registry with their toggles, and a browser test that finds a user's ship and a scattered station.

## OPS: Installers, hosting, CI, releases

OPS.1 shipped with the version scheme in `changes/README.md`.

- [ ] **OPS.55 Nightly full backup: a backup step in the daily maintenance run that takes every part into one archive, with a schedule setting and a nightly retention setting**
  Boss (2026-10-16, 2:06 PM EDT): "Yes plese." to a nightly full backup
  from the daily maintenance run. Target 8.9 (the backups and repair
  chain, umbrella ADM.91). The maintenance logic of OPS.16 (`--if-due`,
  `--only STEP`, lock, log, exit codes) gets a `backup` step that calls
  `planetgen.backup.take` of ADM.87 with every registered part
  (settings, control database ADM.88, parity data DB.40), so archives
  are taken without a click. The archive manifest carries a kind
  (`manual`, `settings-save`, `nightly`). The step is due when no
  nightly archive exists for the local day and the local hour has
  reached `settings.nightly_backup_hour` (0 to 23, default 4; the
  scheduler may call the script hourly), and it is switched off by
  `settings.nightly_backup` (default on). Nightly archives are pruned by
  their own count, `settings.nightly_backups_kept` (1 to 60, default 7),
  while `settings.backups_kept` (default 20, 1 to 200) keeps counting
  manual and settings-save archives, so a week of nightly archives never
  pushes out the archive an admin took by hand; the newest archive
  holding every part is never pruned. A failed step logs, exits non-zero
  like any other step and leaves the earlier archives alone; a run that
  finds the guard on (maintenance, an update, a run) skips and is
  retried when next due. The options go into the ADM.42 model and show
  on the settings page. Done: the step with tests for due and not due,
  off, a failure that leaves archives alone, pruning by kind, and a
  second run started during the first exiting at once; the daily run
  lists the step in its log.
  Prerequisites: ADM.88. Related: OPS.16, ADM.87,
  ADM.91.

- [ ] **OPS.299 (bug) After a reload the site health check reads HTTP 000 for about 60 s**
  Filed 6:15 PM EST 11-23 (log /mnt/project-files/bugs/update-2026-11-23/). Recording merged (PR 7427, masked by Boss's rule: first 4 and last 2 characters). Stays open until a slow update names the cause; a per-probe health log was added to the ask (11-24).
  Version 8.1. Owner (TODO, 2026-11-23): unassigned (was Lane 13), lock-free. Related: OPS.300, OPS.310.
  Filed by the TODO thread.

- [ ] **OPS.300 (bug) The empty-galaxy warm-up takes about 64 s for each part**
  Filed 6:15 PM EST 11-23. Recording merged (PR 7428: the warm-up says where its first seconds go). Stays open until a slow update names the cause.
  Version 8.1. Owner (TODO, 2026-11-23): unassigned (was Lane 13), lock-free. Related: OPS.299.
  Filed by the TODO thread.

- [ ] **OPS.307 (bug) A run's cancel route is not recorded**
  Boss cancelled Run 42 himself at 6:26 PM EST 11-24; the run record does not say how it was stopped. Narrowed: record the route only.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 13). Related: OPS.309.
  Filed by the TODO thread.

- [ ] **OPS.308 (bug) A supervisor restart does not carry a held run's live rows on**
  From Boss's Work Queue paste, 11-24.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 13). Related: OPS.307.
  Filed by the TODO thread.

- [ ] **OPS.309 (bug) The run page shows made-so-far counts by stage**
  The run page shows the counts made so far by stage from stored rows, with the time of the count, without cancelling the run.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 13). Related: OPS.307.
  Filed by the TODO thread.

- [ ] **OPS.310 (bug) The update's Recording the version key step went from 14 s to 13 min**
  Between 8.0.4750 and 8.0.4783, with no progress shown. Find the cause and report progress with real counts.
  Version 8.1. Owner (TODO, 2026-11-24): unassigned (was Lane 13). Related: OPS.299.
  Filed by the TODO thread.

- [ ] **OPS.313 (bug) Run 60's page says the job process ended and nothing said how**
  Seen three times (Boss's Queue page, 11-26). Record the cause.
  Version 8.1. Owner (TODO, 2026-11-26): unassigned (was Lane 13). Related: OPS.314.
  Filed by the TODO thread.

- [ ] **OPS.315 (bug) 372 jobs wait with 0 ready on dead parents and held runs**
  322 bulk and 50 maintenance jobs waited (oldest 11d 4h) on dead parents or held runs from 11-20 to 11-24. Release or cancel orphans and show why a job waits.
  Version 8.1. Owner (TODO, 2026-11-26): unassigned (was Lane 13). Related: OPS.314.
  Filed by the TODO thread.

- [ ] **OPS.317 (bug) The engine's _hold_while_paused ignores a halt**
  Bug sweep (11-26).
  Version 8.1. Owner (TODO, 2026-11-26): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **OPS.318 (bug) Link.send reads EMSGSIZE on a big payload as SupervisorGone**
  Bug sweep (11-26): a SEQPACKET send of a big payload fails with EMSGSIZE and is read as the supervisor gone; chunk or cap the payload.
  Version 8.1. Owner (TODO, 2026-11-26): unassigned (was Lane 13).
  Filed by the TODO thread.

- [ ] **OPS.338 The command line redo**
  Boss, 3:18 PM EST 12-01: yes, after the cleanup and the bug hunt. Step 1: a one-page command list for Boss as a card. Notes: reset's wipe counts after a resume, the benchmark plural, reset exiting 1 with no content table; ADM.157 makes sectors --center-sector take a printed id.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, after DOC.121 and the bug hunt (was Lane 15).
  Filed by the TODO thread.
  TODO, 2026-12-10: the cleanup's slices 9c, 9d, 9e and 8e found texts for the redo: `measure_sky_backfill` (help range and its stored-output line), `measure_infrared_strength` (MIN_WEIGHT text), `giant_scatter_census` and `measure_tile_cache` (decimal hours, against the HMS rule), four fits that run in full on --help, migration 0091's and legacy `env.py`'s texts, `create-cache-dir.sh`'s cache-off line, and the Object ID page text (DOC.127).

- [ ] **OPS.343 (bug) The generate update refusal ends in a traceback**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.351 (bug) Fair share is charged for engine jobs**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), Lane 13 reviews.
  Filed by the TODO thread.

- [ ] **OPS.352 (bug) A SIGKILL that is not a memory kill does not grow the claim**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.353 (bug) A script's memory gate claim is renewed**
  Claims expired after 120 s, so a held run was invisible from minute 2.
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), Lane 13 reviews.
  Filed by the TODO thread.

- [ ] **OPS.354 (bug) The database probe's wait does not restart**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.358 (bug) The Queue page shows the memory gate's sentence**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.359 (bug) PLANETGEN_MEMORY_GATE=0 switches nothing off**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.362 (bug) lightjobs.claim_of errors on a missing claim**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.363 (bug) _reap names the supervisor**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.364 (bug) runline keys under planetgen:**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.367 (bug) A canceled step is not sent SIGTERM every quarter second**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.368 (bug) A failed runner kills every process of the step**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt).
  Filed by the TODO thread.

- [ ] **OPS.371 (bug) Stop everything works with Redis down**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.372 (bug) Stop everything reports a process it could not signal**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.373 (bug) controls.ask waits past the client's read timeout**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.374 (bug) A dead template's running job is not lost**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.375 (bug) Stop everything finds the template and supervisor**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), Lane 13 reviews.
  Filed by the TODO thread.

- [ ] **OPS.376 (bug) Light job tickets do not starve a visitor's job**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.377 (bug) Cancel checks a pid is ours before signalling**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.378 (bug) Joining the waiting line is one atomic step**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.379 (bug) pid_alive answers for damaged ids**
  Version 8.1. Owner (TODO, 2026-12-02): unassigned (was bug hunt), second job engine PR.
  Filed by the TODO thread.

- [ ] **OPS.380 (bug) pagerun.read counts STARTING_LIMIT from job creation**
  Multi-step jobs read as interrupted between steps. Bug hunt find 11.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 2.
  Filed by the TODO thread.

- [ ] **OPS.381 (bug) One failed Cancel look on a dead control connection stops a step**
  job_runner._run_step; step_done on a dead connection records a failure. Bug hunt find 12.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 2.
  Filed by the TODO thread.

- [ ] **OPS.382 (bug) A non-object step-times.json fails every job**
  job_runner._record_step_seconds raises AttributeError. Bug hunt find 13.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 2.
  Filed by the TODO thread.

- [ ] **OPS.384 (bug) The disk gate holds a run only once per supervisor life**
  After Retry a second fill does not drain. Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **OPS.385 (bug) A memory kill no longer writes its killed_memory job_profiles row**
  Since PR 7111; _grow drops peak_mb. Bug hunt find 17.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **OPS.388 (bug) beatjudge measures its wait from the last count change**
  Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **OPS.389 (bug) Two messages read 'the run None before'**
  units.py and wrapper.py. Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), job engine PR 3.
  Filed by the TODO thread.

- [ ] **OPS.392 Run the determinism files nightly on main**
  Boss, 7:23 PM EST on 2026-12-09: the order tests, finish_run, fingerprint, every_object, deferred sectors and fuzz files run each night on the newest main instead of in each physics train. A red is rerun alone, and the merge that caused it gets a revert item. The Train Manager dispatches the run across the lanes with no gate that night, from the first night after Train 74 merges.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was Train Manager).
  Filed by the TODO thread.

- [ ] **OPS.393 (bug) Warm-up paging spins forever when the listing total overcounts**
  `web/warmup.py` `_objects` pages by the listing's total and never ends when fewer rows exist.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), pages PR.
  Filed by the TODO thread.

- [ ] **OPS.402 (bug) Queue pressure reads the host's memory pressure inside a container**
  `queue/pressure.read` trusts `/proc/pressure/memory`; read the cgroup's `memory.pressure`, or the worse of it and available memory.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **OPS.403 (bug) The cloud setup script imports rq**
  `examples/cloud-environment/setup-planetgen-env.sh` imports rq (gone since OPS.235) under `set -e`.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **OPS.404 datasets.sh logs a component the log record does not know**
  `datasets` is not in `logrecord.COMPONENTS`; the shell log-format guard must read every tracked shell script.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was bug hunt), patch.
  Filed by the TODO thread.

- [ ] **OPS.407 (bug) A Unix socket Redis address makes every client raise TypeError**
  `redisclient._build` sets socket_keepalive on every client, which redis-py's Unix socket connection refuses, so `healthy()` raises instead of returning False. Fix: keepalive only for redis:// and rediss:// (bug hunt find 77). Patch on branch local/ops407.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **OPS.408 (bug) Under cgroup v1 the memory gate sees no container limit**
  `memorygate._cgroup_available_mb` reads the v2 names memory.max and memory.current in the v1 folder (bug hunt find 78). Own commit in the OPS.402 patch (branch local/ops408).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue, with OPS.402.
  Filed by the coordinator.

- [ ] **OPS.410 (bug) check-steps with --steps-json fails with a Python error on text that is not a list**
  Fix: refuse a step list that is not argument lists, by name (branch local/ops410, proven 2,177 passed). Lands after ADM.162 (both change cli/generate.py).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **OPS.411 (bug) The pressure report names its kills file from the last dot of the path**
  `cli/pressure report --csv` splits at the last dot of the whole path; use the file name alone (os.path.splitext). Bug hunt find 90, branch local/ops411, low.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **OPS.412 (bug) check-db exits 1 for a usage error**
  `run_check_db`'s two usage errors should exit `db_check.EXIT_UNCHECKED` (2), not 1 (bug hunt find 93). Not built; the probe is in the bug hunt's findings.md.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, bug hunt queue.
  Filed by the coordinator.

- [ ] **OPS.413 (bug) The stage number differs in three places and the description sticks at stage 4**
  Boss, 12-18: the run header says Stage 4 of 23, the run list 8 of 20 and the log 11 of 23; the description stays on stage 4 while the log shows later stages. One stage number, one total, one description, everywhere. Thread Fix stalled massive-stars stage.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned, thread Fix stalled massive-stars stage. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.414 (bug) The massive-stars stage opening hangs after the backfill, and Resume run prints nothing**
  New-galaxy log job-20261215-220737-0244 stalls after the Stage 11 backfill with Waiting for plan of stage 9: job opening of stage mass for 6 h and more, no counts; Resume run of finish-run 20261215-220948-9816eb52 prints only self-tuning lines, then nothing for 15 minutes or more, and gives no wait reason. Needs a box to reproduce. Thread Fix stalled massive-stars stage (running).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned, thread Fix stalled massive-stars stage. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.415 (bug) A cache warm-up must wait and retry while the galaxy is locked**
  The warm-up failed at 12:03 AM EST 12-18 because /galaxy answered 503 during generation, and the run was held. It waits and retries on a 503 while the galaxy is locked instead of failing.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.416 (bug) Only one held warm-up may exist**
  8 or more held warm-up runs piled up since 12-12 (every warm-up failed on the /galaxy 503). Boss: only one held warm-up at a time.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.417 The admin Clear button wipes errors, past job logs and all runs, and keeps timings**
  Boss, 12-18: a Clear button on the queue page that clears errors, past job logs and ALL runs including held ones to a clean job list, but keeps the timings and the learned claims. Part one rides the thread Fix stalled massive-stars stage.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.418 A setting for days to keep old job data**
  Boss, 12-18: the last job of each job type is always kept; the others are deleted after the setting's days, default 30; 0 keeps everything; the maximum is the largest unsigned integer.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.419 (bug) The backfill shows no progress bar in debug mode**
  Run 103 sat at Bright-star backfill 923 of 935 units for 6 h with the page reading not answering. Thread Fix stalled massive-stars stage.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned, thread Fix stalled massive-stars stage. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.420 (bug) Stale waiting queue rows 28 to 32 days old never clear**
  597 waiting bulk and maintenance jobs 28 to 32 days old are never cleared (queue page, 12-18). Pairs with OPS.418.
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

- [ ] **OPS.421 (bug) test_example_files_lint reports the runner image's own systemd units**
  On GitHub's runner image systemd-analyze reports the host's own units (10 failures); the lint must read only the repo's example files (PR 7855 notes).
  Version 8.1. Owner (TODO, 2026-12-18): unassigned. Priority: high (Boss, 12-18).
  Filed by the coordinator.

## DOC: Documentation

- [ ] **DOC.7 The Galaxy Map help page: layers, zoom, fly-through, Color by, select modes, bookmarks and the locate box**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: every control and gesture on /galaxy: the opening
  view, the layer and ring menus, zooming and the fly-through camera
  (MAP.146 when built), Color by, Select mode, the block, slab and wedge
  menus, nebula and territory overlays, bookmarks, and how big a tile is
  and why a sector may be empty. Screenshots are captured by script so
  they can be regenerated. The page is a Markdown file in docs/help/
  built into the Help section, linked from each page it describes, and
  updated by any later change to those features (a feature item is not
  done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.8 The sector help pages: the sector list, a sector page, the sector map and the sector scene**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: the sectors list (/sectors), the sector page
  (/sector/<id>) with its star-system table, the sector map and 3D
  scene, sector paths and neighbours, what the sector address means, and
  the admin edit panel that appears for admins. The page is a Markdown
  file in docs/help/ built into the Help section, linked from each page
  it describes, and updated by any later change to those features (a
  feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.9 The star system help pages: the system list, a system page, the system map and the planets, moons and belts shown**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: the systems list (/systems), the system page
  (/system/<id>), the system map and scene (orbits, scale, time), the
  tables of stars, planets, moons and belts, the habitability index
  (GEN.83/GEN.89) and what each column means with its units. The page is
  a Markdown file in docs/help/ built into the Help section, linked from
  each page it describes, and updated by any later change to those
  features (a feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.10 The search and navigation help pages: search, nearby, the nav page and routes**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: search (/search), nearby search (/nearby), the nav
  page (/nav), routes between systems and across sectors,
  within-N-parsec search, travel times (NAV.11, built), and how
  unknown space and asteroid fields affect a course. The page is a
  Markdown file in docs/help/ built into the Help section, linked from
  each page it describes, and updated by any later change to those
  features (a feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.11 The reference browser help pages: species, polities, object classes and phenomena**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: /species, /polities, /classes and /phenomena with
  their detail pages: what each field means, how classes and codes are
  named, and how a phenomenon differs from a star system. The page is a
  Markdown file in docs/help/ built into the Help section, linked from
  each page it describes, and updated by any later change to those
  features (a feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.12 The account help pages: signing in, two-factor, the account page, API keys and bookmarks**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: /login, the one-time code step, /account, two-factor
  setup, API keys and their scopes (API.9 when built), bookmarks (UX.47
  when built) and what is stored about a signed-in user. The page is a
  Markdown file in docs/help/ built into the Help section, linked from
  each page it describes, and updated by any later change to those
  features (a feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.13 The Generate page help pages: layer specs, spans, radial fills, directives, one-off systems and jobs**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: /admin/generate and its job pages: the layer specs,
  Customize window, spans and radial fills (ADM.28, ADM.29, ADM.30),
  directives (GEN.96), random neighbourhoods (GEN.97), the one-off
  system generator (/admin/generate/system) and its download, reading a
  job log and the progress bars, and what a regeneration changes. The
  page is a Markdown file in docs/help/ built into the Help section,
  linked from each page it describes, and updated by any later change to
  those features (a feature item is not done until its help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.14 The admin help pages: the queue, the stats page, settings, lockouts and the naming key**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: /admin, /admin/queue and its tree, confirm and
  action pages, /admin/stats (naming key, lockouts; the galaxy settings panel goes with ADM.50),
  the worker count and the performance statistics (PERF.32), and which
  actions cannot be undone. The page is a Markdown file in docs/help/
  built into the Help section, linked from each page it describes, and
  updated by any later change to those features (a feature item is not
  done until its help text is).
  Note (2026-10-21, 5:34 PM EDT as the lane reported): PERF.142 and
  PERF.143 merged (#2345); the queue help page names the reset command
  `python3 -m planetgen.cli.reset_jobs` (with `--dry-run`) and `sudo
  ./update.sh --reset-jobs`, and says a killed run no longer blocks new
  runs. PERF.143's console help list entry waits for the console items
  (8.7), because no console help list exists in the code yet.
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.15 A glossary and units help page: coordinates, scales, sector paths, object IDs, time and the in-universe wording**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: the coordinate frames (galactic, sector, system),
  the unit ladder and when a unit switches (UX.22, UX.23, UX.78 (done, PR #1562), UX.81),
  sector addresses and paths, the object ID (GEN.170), the epoch and
  time scales, and the in-universe terms (UX.42, done), each with a worked
  example. The page is a Markdown file in docs/help/ built into the Help
  section, linked from each page it describes, and updated by any later
  change to those features (a feature item is not done until its help
  text is).
  Added requirement (2026-10-30 5:17 AM EDT): Every number on the help
  pages and the glossary states its unit; API.33 closes only when this
  holds (the CLI half is merged in #3958).
  Prerequisites: DOC.57. Related: DOC.6.
  Folded in (2026-11-07, Boss approved the TODO plan): API.33 API field descriptions, the help pages and the CLI output: every number states its unit (scan) (bug). Its Done line: every API field that is a quantity names its unit, and a test over the OpenAPI document fails on a quantity field with no unit.

- [ ] **DOC.16 The API help page for visitors: what the API is, how to get a key, and where the reference lives**
  Boss (2026-10-09 23:53Z): "Add to-do items to build static
  documentation pages for all features accessible through the web
  interface." Done: a short non-developer page on the API (/api): what
  it can do, getting a key, rate and upload limits, versioning (API.22),
  and a link to the full reference in docs/reference/api.md; kept in step with
  that file. The page is a Markdown file in docs/help/ built into the
  Help section, linked from each page it describes, and updated by any
  later change to those features (a feature item is not done until its
  help text is).
  Prerequisites: DOC.57. Related: DOC.6.

- [ ] **DOC.18 Last pass: re-run the documentation sweep when the other DOC items are done and Phase 1 is complete**
  Boss's instruction (2026-10-14 18:06Z): bring the docs current once
  Phase 1 is done. Items merged after the sweep (for example PERF.86,
  UX.102, OPS.45, the fly-through map MAP.151 to MAP.155, MAP.150, the
  logging standard) will have changed things the DOC items above cannot
  know about. Done: the sweep is run again on main, anything new is
  fixed in the same pass, README's headline feature list and the release
  headline are checked, and the result is recorded here.
  Prerequisites: DOC.50.
  Related: DOC.4.
  Runs last: re-run the sweep when the other 8.1 DOC items are done
  (2026-10-16 review).
  Owner: unassigned (was Lane 15) (Boss's lanes to 8.1, 2026-10-17, 10:06 AM EDT; lane
  assignment
  /mnt/project-files/reports/core1-5-lanes-to-8-1-2026-10-17.md). This replaces any earlier owner line on this item.
  Decided (Boss, 2026-10-17, 10:57 PM EDT, two cards answered in the
  project chat, relayed by the coordinator): 'Sweep first': DOC.19 is
  dropped from this sweep's prerequisites, so the sweep runs without it;
  DOC.19 is written after the logging standard (UX.102's chain) is
  built. DOC.47 is done (#2037). The sweep still waits on the other
  prerequisites listed.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Owner (TODO sweep, 2026-11-12): the docs thread.

- [ ] **DOC.54 Admin help: how to edit, regenerate, lock, approve and undo**
  Boss (2026-10-16, 1:07 PM EDT), headline of 8.6 (ADM.57): the admin
  has complete control; the world adjusts to what the admin wants, after
  the admin approves the generation plan. A help page for the admin
  chain: the plan and its states, approving and rejecting operations,
  the keep-or-regenerate matrix, locks, density edits, undo and the
  history page, with a screenshot of the A to M example. Done: the page
  in the help section (DOC.6 template) and a link from every approval
  and regen screen.
  Needs the help framework (first child of DOC.6, built in 8.6 phase 2),
  so the headline can close (2026-10-16 review).
  Prerequisites: TEST.175, ADM.68. Related: ADM.57, DOC.6.
  Design: [docs/design/interface/edit-everything.md](design/interface/edit-everything.md)

- [ ] **DOC.55 Help: roles, edit requests and how an approval works**
  Boss (2026-10-16, 1:43 PM EDT), headline of 10.0 (USR.25): three
  roles, User, Moderator and Admin; users submit edit requests,
  moderators approve user requests, admins approve moderator requests,
  and an admin's own edits need no approval (only the preview and
  confirm of ADM.66). Build on the accounts of 8.2 and the change plans
  of 8.6. A help page for the roles, what each can request and approve,
  how to submit a request and follow it, and what moderators and admins
  see. Done: the page in the help section (DOC.6 template).
  Prerequisites: TEST.178. Related: USR.25, DOC.6.
  Design: [docs/design/interface/roles-and-requests.md](design/interface/roles-and-requests.md)

- [ ] **DOC.56 Backups, restore and repair: the deployment guide and the help page**
  Boss (2:00 PM EDT): "we also have to build a way to use that data so
  build that out and let's make this targetted for v9.0 so incorporate
  the chain for these (restore / repair using backups) with that due
  date. Settings page is v8.1". Target 8.9 (the backups and repair
  chain, umbrella ADM.91); the settings page and the settings backups
  stay in 8.1 (ADM.83 to ADM.85). All backup pieces are parts of one
  `.tar.bz2` archive (ADM.87); retention is `settings.backups_kept`
  (default 20, 1 to 200). `docs/deployment` and the help section
  (DOC.6): what a backup holds and does not (the galaxy database is not
  in it), where the archives live and their retention, how to take one,
  how to restore the settings, the control database or the parity data,
  how to repair the galaxy from parity and from an archive, what the
  guard refuses, and the `mysqldump` requirement. Done: the guide and
  the help page, linked from the settings page and the repair page.
  Prerequisites: TEST.180. Related: ADM.91, DOC.6.

- [ ] **DOC.58 Help coverage test: every user-facing route has a help page and every help page has a route**
  Split from DOC.6 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). A test lists every user-facing route
  (the route map the app already has) and fails when a route has no help
  page or a help page has no route; admin routes are covered by the
  admin pages. It runs in the gate. Done: the burn-down allowlist that DOC.57 ships is removed once DOC.7 to DOC.16 and DOC.54 exist, leaving only the allow-list file for routes that are deliberately undocumented (each entry needs a reason); the test itself is DOC.57's.
  Prerequisites: DOC.7, DOC.8, DOC.9, DOC.10, DOC.11, DOC.12,
  DOC.13, DOC.14, DOC.15, DOC.16, DOC.54. Related: DOC.6.
  The coverage test runs without the allowlist once every page exists
  (2026-10-16 review).
  Decided (Boss, contradiction sweep card, tapped 7:31 AM EDT 2026-10-21
  "Apply all 29", as the coordinator reported it): DOC.57 ships the
  coverage test with the burn-down allowlist, and this item removes the
  allowlist and keeps only the allow-list file of deliberately
  undocumented routes, each with a reason.
  Lane 15 (as the lane reported, 12:19 PM EDT) (2026-10-31 1:10 PM EDT):
  DOC.84 added the Help > Life pages (/help/life,
  /help/life/abundance|trend|security|suitability|stages|classes and
  /help/life/classes/1 to 9) as menu pages, not "?" header links; the
  route-to-help test of this item must know these routes. DOC.57 (the
  help framework) does not exist yet.

- [ ] **DOC.66 Docs: the composition model of stars, bodies and atmospheres, the radiation it derives and the sources of every number**
  Boss (2026-10-16, 11:58 PM EDT, composition joins the 9.0 headline):
  "atmosphere composition and planet/moon/star/everything composition is
  going to be the joint headline of v9.0 ... we need to know the
  compounds, minerals, and such make up both atmospheres and stellar
  bodies of all sorts, what is there and all the stats needed to include
  it in our calculations. The idea is that every body will have figures
  on its composition based on actual science and not made up where we
  can avoid it. I'm perfectly ok with drawing the density and other
  figures we draw now and then filling in compositions that fit that
  designation. That is perfectly fine, or we can pick the most basics
  and build either way works." Plan note:
  docs/design/composition/composition-model.md. The data model and physics pages
  describe the element, gas, materials and stellar tables, the stored
  and derived composition of stars, surfaces and small bodies, the
  atmospheric and surface radiation, the migrations and the sweeps, with
  the sources of every number and the research lanes' notes merged.
  Done: the pages name each value, where it comes from and which check
  covers it.
  Owner: none for now, returned to the pool (Boss, 7:44 PM EDT
  2026-10-22: work outside 8.1 is paused until 8.1 is complete; Lane 14
  held it before; this replaces any earlier owner line).
  Prerequisites: TEST.212. Related: DB.70.
  Owner: unassigned (was Lane 14) (proposed by the TODO thread, the same planet generation
  code as the atmosphere items Boss gave it; to be confirmed).

- [ ] **DOC.71 Docs for the System rule: database-schema.md, the system view in docs/design and the header of system_tree.py**
  Part of the unified orbited-body plan (GEN.550; design note
  docs/design/architecture/unified-system-barycentre.md, decided: Boss's nine cards
  on the System design, as the coordinator relayed with the wake times
  converted: S1, S2, S4, S5, S6, S7, S8 and S9 tapped between 12:10 and
  12:13 AM EDT on 2026-10-18, S3 at 12:15 AM EDT ('Most massive, pairs
  stay binary'), every one the recommended option: S1 a member's stored
  orbit is its barycentre about the central object (a planet's stored
  state is the barycentre of the planet and its moons), S2 the central
  object's offset is derived on read and never stored (the wobble
  columns go), S3 the most massive member is the central object and
  comparable-mass pairs stay binary nodes, S4 a system node takes a
  central child and any number of members, S5 a stand-in size cut of 1
  km diameter for hosting satellites plus fit and stability checks, S6
  moons may have satellites through the same gate with a tidal-survival
  gate row first (the odds start at zero; this supersedes 'moons are the
  lowest level'), S7 the point class's system frame measures from the
  top-level barycentre with a new local frame from the immediate
  parent's barycentre, S8 the stored values change in the 8.4 revision
  with DB.73 and DB.67 to DB.71, S9 a System is a view (rows with a
  common parent link, cached sums)). Boss's message of 12:03 AM EDT,
  2026-10-18 (project chat): a System is unified rules around the
  central object (as binary stars are done now); every object other than
  the central object can be another system with that object as its
  central object, down to small objects that get no satellites; all
  objects follow the same physics, so the origin of the system's space
  is the gravitational center and the central object may move around it.
  Item SY11 of the note. Proposed owner, not assigned by a card: Lane 15.
  Do: update `docs/design/database-schema.md` for the removed columns
  and the parent link, write the system view into docs/design (one rule
  instead of four origin conventions), and rewrite the header of
  `physics/system_tree.py`. Done: the docs gate passes and no page
  describes a second origin convention.
  Prerequisites: GEN.576, DB.78, GEN.578. Related: GEN.550, GEN.552,
  GEN.315, GEN.565.
  Design: [docs/design/architecture/unified-system-barycentre.md](design/architecture/unified-system-barycentre.md)
  Moved to 8.2 with the barycentre items it needs (GEN.576 to GEN.578), under Boss's 9:19 PM EST plan (TODO, 2026-11-12).

- [ ] **DOC.76 Docs for the condition-based classes: the rule table, the planet class pages and the help**
  Decided (Boss, 6:09 PM EDT 2026-10-23, card option 3 of GEN.644, 'A
  then D', relayed by the coordinator): 'Let's go with 3, since we're
  doing compositions, let's leave out the class designation until planet
  generation is completed, then fill in the classes based on the
  atmosphere (even no atmosphere) composition / pressure, average
  surface temperature, terrestrial composition (i.e. a rocky planet
  composition), gas composition (for gas giants), same for moons. The
  reason I did classes the way they are now is because I didn't know how
  to get the compositions correct.' Proposal and options:
  /mnt/project-files/reports/phi6-and-planet-classes-proposal-2026-10-23.md
  (options A, B, C are retired). Part of GEN.644 (design) and GEN.643
  (the habitable rule). Owner: Habitability lane D unless stated.
  docs/design (the class pages and the habitability index), the user
  help (DOC.75 area) and the database schema document. Done: the docs
  state the rules, the derived class column and the PHI-6 relation, and
  the old letter tables are gone.
  Prerequisites: DB.90. Related: GEN.645, DOC.75.
  Owner (as the class lane reported, 6:24 PM EDT 2026-10-23, recorded by
  the TODO thread): the Condition-based planet classes lane builds this
  item (its design draft:
  /mnt/project-files/design-drafts/condition-based-classes-2026-10-23.md,
  notes /mnt/project-files/reports/class-lane-notes-2026-10-23.md);
  Habitability lane D keeps GEN.645 and GEN.643. This replaces
  'Habitability lane D' above for the build.
  Changed by best-fit classes GEN.1205 to GEN.1208 (2026-10-31 9:46 AM
  EDT): Class pages show the percent match from GEN.1207 (for example M
  92 percent, O 41 percent) and the line about a world changing class as
  its conditions change; the rule table text must describe positive
  conditions and shoulders, not row order (GEN.1205, GEN.1208).

- [ ] **DOC.81 Help page: resource locations, what the scores mean and how to find them on the map**
  Boss, 10:29 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2,
  asteroid belts or fields that have valuable materials (gold, minerals,
  iron, etc etc etc) also should be on the POI list to be highlighted,
  same reason gas giants are there (hydrogen fuel and water in the form
  of ice) valuable resource locations.  Have foundations of each
  starting in 8.2 and going as far as 9.0" A help page for the resource
  locations: the resource kinds, the score from 0 to 9 and how it is
  worked out, where the points of interest and the filters are, the
  nearest-resource tool, and the pages that show them, in the
  pilot's-console voice. Done: the page exists, links from the help
  index and the object pages, and the coverage test lists it. Version
  8.7, phase 1. Owner: Aux 6 style. Rules: draws through draw.py;
  stand-ins get GEN.725 registry rows with tier and tweak level; every
  number has a unit or scale (GEN.772) and a column_units entry; a
  change to drawn output carries `tests.golden_update --reason ...
  --affects fill` and the next epoch; tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Part of the resource locations tree: GEN.798, DB.106, GEN.799,
  MAP.312, UX.223, TEST.386, NAV.64, ADM.133, DOC.81, API.34, MAP.313;
  nothing in 8.1.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: UX.223, NAV.64. Related: DOC.6, DOC.9.

- [ ] **VIEW.6 Settle the handedness of the generated galaxy before mapping real sky coordinates**
  The generated galaxy rotates counterclockwise about +Z and the real
  one clockwise about the north pole. Settle which frame sky charts and
  the neighbour galaxies use. Decided (Boss, 2026-10-10 18:44Z, defaults
  approved; default): keep the
  project's rotation; for neighbour galaxies use the proper embedding of
  multiple-galaxies.md 2.2 (longitude 90 along the rotation, b flipped);
  a sky chart's own l and b are measured in the generated frame and
  labelled as such.
  Prerequisites: none.
  Design: [docs/design/orbits/sky-view.md](design/orbits/sky-view.md)

- [ ] **VIEW.8 A dust model for the sky: the galactic extinction law and `nebulae.extinction_av`**
  The galactic law of sky-view.md 2.5 plus the use of
  `nebulae.extinction_av`.
  Boss decision (5:46 PM EST on 2026-11-05): the nebula side takes the
  same law as the disk (Boss approved the realistic-dust model): A_V =
  N_H / 2.21e21 x dust-to-gas(Z) / dust-to-gas(solar) x the class
  survival, from the column and dust that nebula_composition.makeup
  already stores, one law for the disk and the clouds; it reads the dust
  model VIEW.43 and waits on it.
  Design: [docs/design/orbits/sky-view.md](design/orbits/sky-view.md)

- [ ] **VIEW.11 Photometry library: apparent magnitude, bolometric correction, blackbody colour and the extinction law**
  Split from VIEW.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Pure array functions in
  planetgen/physics/photometry.py with no database: the
  bolometric-correction table (replaced by VIEW.9),
  `apparent_magnitude`, the blackbody colour table (desaturated for
  faint stars, with the 'boost colour' option), and the extinction law
  applied to a magnitude and a colour (A_V 1.0 per kpc in the galactic
  plane, the horizon extinction left to child d). Done: the library with
  tests against the numbers of sky-view.md (Sun -0.07, A_B/A_V 1.3226,
  Sun B-V to 5,778 K), and the HYG calibration test of VIEW.10 run
  against it.
  The blackbody colour is GEN.416 in 9.0 (Boss, 2026-10-16, 11:24 PM
  EDT, the atmosphere colour chain); this item extends that module with
  the magnitude, bolometric correction and extinction law.
  Contradiction sweep (Boss's request, 2026-10-18, 5:44 PM EDT; the
  newer note wins, report todo-contradictions-2026-10-18.md): the HYG
  calibration test is VIEW.12's (VIEW.10 was folded into VIEW.12, Boss,
  2026-10-16, 11:58 PM EDT), not VIEW.10's.
  VIEW.9 merged as #4508 (Star 2, as the lane reported) (2026-10-31 1:30
  PM EDT): physics/photometry.bolometric_correction_v ([R1392] with
  [R4407] coefficients, read from the paper) answers 3,500 to 50,000
  K and raises outside; M_bol of the Sun 4.74 goes with it. Nothing
  reads it yet: this item wires it, and decides what a star cooler than
  3,500 K gets (no value is invented in the library). The wiring guard
  function check (TEST.520) will list it until this item reads it.
  Prerequisites: VIEW.1. Related: VIEW.2.

- [ ] **VIEW.12 Sky catalogue: the stars an observer sees, with direction, brightness and light-time**
  Split from VIEW.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). planetgen/galaxy/sky.py: for an
  observer (a planet, a moon or a position) arrays of position,
  luminosity, temperature and uid from `bright_stars`, generated stars
  and the sky tiers of VIEW.7, the vectorised first-order `sky_vectors`
  and the retarded-time step (age and luminosity at the time the light
  left; the position shift is under a tenth of a pixel), the 6.5
  magnitude cut, and the 'sky incomplete' state until the planet's tiers
  have run. Done: `sky_from(observer)` returning about 9,000 stars at V
  <= 6.5 for a seeded planet, with tests for the cut, the light-time
  step and the incomplete state.
  Consolidation sweep (Boss, 2026-10-16, 11:58 PM EDT; applied
  2026-10-17): VIEW.10 folded in. Also the HYG calibration test (HYG is
  read from a developer machine and not committed): a generated sky has
  about 9,000 stars at V <= 6.5. Pillow is not declared; revisit only if
  VIEW.3 adds burned-in text (the 2026-10-16 review).
  Built code waiting for its caller (audit research, relayed 8:03 PM EDT
  2026-10-22 as the lane's clock reads): `physics/light_travel.py` is built and
  tested but no production Python imports it yet; this item is one of its planned callers. Boss (8:04 PM
  EDT): code built for a pending feature stays.
  Prerequisites: VIEW.11. Related: VIEW.2.

- [ ] **VIEW.13 Galactic band: the glow of the unresolved stars and dust along each line of sight**
  Split from VIEW.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). planetgen/galaxy/sky_band.py: the
  ray-march over the galaxy density for the unresolved glow, cached by
  quantised position, with the dust model of VIEW.8 (the galactic law
  and `nebulae.extinction_av`) applied along the ray. Done: the band as
  an image array for an observer, compared against the resolved counts
  of child b, with a cache test.
  Light version done (Lane 21, #5042) (12:35 AM EST on 2026-11-05):
  The 8.2 light version is merged: a 256 x 128 equirectangular glow
  image in galactic axes (row 0 north pole, column 0 at longitude -180),
  3 linear channels a texel, value 10^(-0.4(SB-22)) times a 4500 K tint
  (stand-in GLW1 in 6.174), little-endian half floats, 196,608 bytes.
  The sky's meta.band gives {key, width, height, format rgb16f, href};
  the page fetches href plus &key=<key> (GET
  /system/<id>/sky/band?limit=, raw bytes). API twin: GET
  /api/systems/<id>/sky/band?limit= (JSON, base64). SKY_VERSION is 2.
  The first band per 50 pc cell can take tens of seconds (full galaxy
  shape load), then it is cached. Wire format section 3.2. This item
  stays open for the full 9.0 version (the planet's own sky, VIEW.14
  onward).
  Prerequisites: VIEW.11, VIEW.8. Related: VIEW.2.

- [ ] **VIEW.14 Orientation and horizon: the planet's own sky, time of day and twilight**
  Split from VIEW.2 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). The observer's frame from the
  planet's spin pole (north), axial tilt, rotation phase and latitude
  (GEN.104), the horizon frame (east is North x Up,
  navigation-frames.md), twilight and horizon extinction, and the
  planet's own star's glare; the chart's own l and b are labelled as
  measured in the generated frame (VIEW.6). Done:
  `horizon_view(observer, time)` with tests for a pole, the equator and
  a tilted planet.
  Built code waiting for its caller (audit research, relayed 8:03 PM EDT
  2026-10-22 as the lane's clock reads): `physics/body_positions.py` is built and
  tested but no production Python imports it yet; this item is one of its planned callers. Boss (8:04 PM
  EDT): code built for a pending feature stays.
  Prerequisites: VIEW.12, VIEW.13, VIEW.6. Related:
  VIEW.2.

- [ ] **VIEW.15 Whole-sky PNG: Hammer-Aitoff projection, written with numpy and zlib, cached and served by the API**
  Split from VIEW.3 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Draw the stars and band of VIEW.2 as
  a Hammer-Aitoff chart (star size and colour by apparent brightness,
  peak intensity and sigma from sky-view.md section 7, gamma-encoded
  after summing), write the PNG with numpy and `zlib` (no new
  dependency), cache it by system uid, epoch bucket, projection, size,
  limiting magnitude and version key, and serve `GET
  /api/systems/<id>/sky.png?proj=hammer&mag=6.5` with the usual scopes.
  Done: the route returns a cached PNG for a seeded system, a second
  request is a cache hit, and a test checks star positions against the
  projection.
  Prerequisites: VIEW.11, VIEW.12, VIEW.13. Related: VIEW.3.

- [ ] **VIEW.16 Constellations: the seeded partition over the brightest stars, stored per system, named by the codec, with Bayer labels**
  Split from VIEW.3 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). The algorithm of sky-view.md section
  6 (seeds 20 degrees apart, one minimum spanning tree per region, 12
  stars each, over the 500 to 900 brightest stars), deterministic from
  the system's seed so a planet keeps its figures, stored through child
  b, named with the codec names of VIEW.4, and the Bayer letters
  assigned by apparent magnitude (derived, not stored). Done: the
  library and its stored result for a seeded system, with tests for
  determinism, stability when the limiting magnitude changes slightly,
  and unique names.
  Prerequisites: VIEW.12. Related: VIEW.3.

- [ ] **VIEW.17 Constellation overlay: SVG lines and names over the sky chart, and the planet-sky card**
  Split from VIEW.3 (2026-10-16, Boss 1:07 PM EDT: look at each item for
  smaller chunks and shared work). Draw the figures and their names as
  an SVG overlay on the PNG of child a (the PNG stays cacheable and the
  labels sharp), with a toggle, and register the planet-sky card with
  ADM.44's card renderer. Done: the overlay on the planet's page and the
  card, and a browser test that toggles the figures and finds a named
  constellation.
  Prerequisites: VIEW.15, VIEW.16. Related: VIEW.3.

- [ ] **VIEW.18 Headline of 9.0: the view from a planet, with its starmap, its picture and its constellations**
  Boss (2026-10-16, 11:42 PM EDT, card "View from a planet"): the view
  from a planet is the headline of 9.1 and the gravity map is the second
  feature. This item is done when its items are: the starmap seen from a
  planet (VIEW.2) and the picture of the view with constellations
  (VIEW.3), which carry the sky catalogue, the photometry library, the
  galactic band, the horizon and the constellations beneath them, on the
  sky data and research of 8.2 and the atmosphere colour of 9.0.
  Headline: 9.0 (the view from a planet: the sky from any planet or
  moon, with real constellations, rendered as a picture). A hand version
  bump needs Boss's word.
  Built code waiting for its caller (audit research, relayed 8:03 PM EDT
  2026-10-22 as the lane's clock reads): `physics/light_travel.py` is built and
  tested but no production Python imports it yet; this item is one of its planned callers. Boss (8:04 PM
  EDT): code built for a pending feature stays.
  Prerequisites: none. Related: VIEW.1, MAP.167, GEN.421.
  Folded in (2026-11-07, Boss approved the TODO plan): VIEW.1 View from a planet. Its Done line: pick a planet (or moon), and get every star visible from it with its direction and brightness as seen there, placed where it was when the light now arriving left it (light-travel time back along its galactic orbit; the correlative update now moves everything along galactic orbits, GEN.6, PR #157).

- [ ] **VIEW.26 System sky S7b: a one-off command for sectors charted earlier: build the sky tiers on demand (Generate console and CLI)**
  Plan: reports/system-sky-from-the-system-2026-11-04.md (research
  thread, Boss 5:17 PM EST on 2026-11-04: the System View background
  starfield is the sky that system sees, each star at its true direction
  and distance and placed where it was when its light left it). 8.2
  stream; label S7b of S1 to S22 in section 7. Do: a command in the
  Generate console and the CLI that builds the S7 sky tiers for sectors
  that were charted before S7 landed, by sector or region, with a
  progress line. Uses the S7 function and changes no generated value
  beyond what S7 does for a newly charted sector. Done: tests.
  Lock-free, no migration. Boss decided at 5:29 PM EST on 2026-11-04
  (1.2, 2.1, 3.3): a lighter 8.2 backdrop (stored stars and glow only;
  VIEW.7, VIEW.8, VIEW.11, VIEW.12 and VIEW.13 STAY in 9.0 and this part
  overlaps its 9.0 twin where noted, build it so the 9.0 item can reuse
  it); the limiting magnitude is a setting with default 7.5, lower on
  phones; missing stars are built when a system is charted, no visit
  job. Goal #4907. Filed by the TODO thread.
  Prerequisites: VIEW.25.

- [ ] **VIEW.39 System sky S21 (optional): aberration of the observer's motion, default off**
  Plan: reports/system-sky-from-the-system-2026-11-04.md (research
  thread, Boss 5:17 PM EST on 2026-11-04: the System View background
  starfield is the sky that system sees, each star at its true direction
  and distance and placed where it was when its light left it). 8.2
  stream; label S21 of S1 to S22 in section 7. Do: two lines of GLSL for
  the aberration of the observer's own motion, off by default. Done: a
  shader test. Lock-free, no migration. Boss decided at 5:29 PM EST on
  2026-11-04 (1.2, 2.1, 3.3): a lighter 8.2 backdrop (stored stars and
  glow only; VIEW.7, VIEW.8, VIEW.11, VIEW.12 and VIEW.13 STAY in 9.0
  and this part overlaps its 9.0 twin where noted, build it so the 9.0
  item can reuse it); the limiting magnitude is a setting with default
  7.5, lower on phones; missing stars are built when a system is
  charted, no visit job. Goal #4907. Filed by the TODO thread.
  Prerequisites: VIEW.33.

- [ ] **VIEW.40 System sky S22 (optional): cross-fade between the Galaxy Map's stars and the sky at the system, after the continuous zoom**
  Plan: reports/system-sky-from-the-system-2026-11-04.md (research
  thread, Boss 5:17 PM EST on 2026-11-04: the System View background
  starfield is the sky that system sees, each star at its true direction
  and distance and placed where it was when its light left it). 8.2
  stream; label S22 of S1 to S22 in section 7. Do: after the zoom
  redesign (MAP.334 to MAP.338, all done), cross-fade the Galaxy Map's
  star points into this sky as the camera enters a system. Done: browser
  test. Lock-free, no migration. Boss decided at 5:29 PM EST on
  2026-11-04 (1.2, 2.1, 3.3): a lighter 8.2 backdrop (stored stars and
  glow only; VIEW.7, VIEW.8, VIEW.11, VIEW.12 and VIEW.13 STAY in 9.0
  and this part overlaps its 9.0 twin where noted, build it so the 9.0
  item can reuse it); the limiting magnitude is a setting with default
  7.5, lower on phones; missing stars are built when a system is
  charted, no visit job. Goal #4907. Filed by the TODO thread.
  Prerequisites: VIEW.35.

- [ ] **DOC.104 Headline of 8.7: full help for all pages, with the pilot's console look**
  Boss (5:44 PM EST on 2026-11-05) approved 8.7 with the headline 'Full
  help for all pages' (P1 of reports at
  design-drafts/versions-8-7-8-8-8-9-proposal-2026-11-05.md; the
  headline wording was his at 5:40 PM EST). This item is done when its
  items are: the help pages for every screen (DOC.7 to DOC.16, DOC.81),
  the coverage test (DOC.58) and the console look (UX.43, after the
  design brief UX.130 that Boss approves first). Headline: 8.7 (full
  help for all pages: every page explains itself, with the pilot's
  console look as the second feature). A hand version bump needs Boss's
  word. Version 8.7. Filed by the TODO thread.
  Prerequisites: DOC.58, UX.43, DOC.81.

- [ ] **VIEW.46 The dust layer's thickness comes from the galaxy potential's vertical force (GEN.115) and the 40 pc floor goes**
  Boss (5:46 PM EST on 2026-11-05) approved the realistic-dust
  recommendations, option 1 on all five questions
  (reports/view20-realistic-dust-2026-11-05.md): dust built from the
  galaxy's own gas, nearly clear small galaxies are accepted,
  metallicity by galaxy mass, the gradient per scale length, and a
  smooth disk first with the central molecular zone as a later item. Do:
  replace the disk-only gravity in the layer thickness with
  galaxy.potential.vertical_force (the bulge and the dark halo
  included), drop the 40 pc floor and its stand-in DU4 once the centre's
  extinction is checked on a lane machine with datasets. Lock-free, no
  migration, no epoch. Version 8.3. Owner: none yet. Filed by the TODO
  thread.
  Prerequisites: GEN.115. Related: GEN.115, VIEW.8.

- [ ] **DOC.105 Docs for politics: the help page for borders, contested systems, splits and the map time control, and the design note**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: a help page
  (borders and territories, what contested and at war mean, why a polity
  splits, the time control, how an admin lock holds a polity) and the
  design note in docs/design/habitability/population-and-politics.md
  with the stand-in tiers. Done: both pages, linked from the Help menu,
  and the help coverage test passes.
  Prerequisites: MAP.390, UX.271. Related: POP.24.

- [ ] **DOC.106 Docs for ships and stations: the help page (states, courses, tracks, how the ship's place is found) and the design note**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: a help page for ships and stations
  (the four states, what a course and a track are, the warp and fold
  speeds, the four places, generated traffic) and the design note with
  the stand-ins (cargo per ship by tech band, the share of a route's
  flow carried by ship, the icon cluster size). Done: both pages, linked
  from the Help menu, and the help coverage test passes.
  Prerequisites: TEST.625. Related: USR.10.

- [ ] **DOC.107 Docs: the Sensor view (what it shows for each kind, the estimate labels, the API route) in the help and the design notes**
  Sensor view (Boss, 6:46 PM EST on 2026-11-05, S1 to S4 all option 1;
  proposal
  /mnt/project-files/design-drafts/sensor-view-proposal-2026-11-05.md).
  Version 8.2. Lock-free, no migration, no epoch. Owner: none yet. Filed
  by the TODO thread.
  Prerequisites: MAP.394, MAP.395, MAP.396.

- [ ] **DOC.108 Docs: the View menu (headings, search, reset, how a layer declares its heading) in the help and the design notes**
  View menu (Boss, 6:50 PM EST on 2026-11-05, option 1 on all four
  design cards; design
  /mnt/project-files/design-drafts/view-menu-many-options-ux274-2026-11-05.md
  sections 4 and 5). Version 8.5. Lock-free, no migration, no epoch.
  Owner: none yet. Filed by the TODO thread.
  Prerequisites: UX.280, UX.281.

- [ ] **DOC.121 Comments and docstrings across the code, then one dead-code pass**
  Boss, 12-01 (priority): comments and docstrings package by package in slices, each proven code-identical; then one PR that removes dead code and the wiring-register lines it clears. Generated docs rebuilt in each PR.
  Version 8.1. Owner (TODO, 2026-12-01): unassigned (was cleanup thread).
  Filed by the TODO thread.
  TODO, 2026-12-15: the thread was retired by Boss at 5:02 PM EST 12-15. Slice 10d is pushed without a PR (branch claude/project-thread-vjioia, cad18c1d8 on main dfe50a698; its gate stopped at 53 percent, one CeilingReached to rerun on main first; draft in /mnt/project-files/tools/doc121-cleanup/slice10d/). Unfiled finds: `describe/hierarchy.py:81` prints "8-star star system." for 8 or more stars (low); `docs/reference/cli.md:97` and the `cli/generate.py:334` docstring name --force-class where the real option is --class; the `planet.py:428` comment says validate_system calls finish_climate where it is `_settle_to_final_age`; the `run_system.build_system_config` comment on HABITABLE_WORLD contradicts its code.

- [ ] **VIEW.49 (bug) stars_in_sphere misses the built black holes, neutron stars and quasars of generated sectors**
  sky_sphere.py. Bug hunt find.
  Version 8.1. Owner (TODO, 2026-12-09): unassigned (was bug hunt), database PR.
  Filed by the TODO thread.

- [ ] **DOC.126 (bug) The page builders hold 22 British spellings and no guard reads them**
  Fix the words and add a spelling test over scripts/build_*.py.
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, after Train 74 (was Lane 16).
  Filed by the TODO thread.

- [ ] **DOC.127 The Object ID example shows 10 sector digits**
  `format_id` writes 14; the example `FE81000A2B-0000005-000` appears in `object_uid.py` (twice), `objectref.py`, `item_pages.py`, `nav_page.py`, `asteroid_field.py` and migration 0221. Page text goes to OPS.338.
  Version 8.1. Owner (TODO, 2026-12-10): unassigned (was Lane 16).
  Filed by the TODO thread.

- [ ] **DOC.129 (bug) The docs site pages mark a star's type, a page number and a suspended hyphen as formulas**
  The same fault as UX.352 in `scripts/build_docs_site.py`; regenerates docs/site. Only after Train 75 merges (its regenerated pages overlap Train 75's stand-in pages).
  Version 8.1. Owner (TODO, 2026-12-15): unassigned, after Train 75.
  Filed by the coordinator.

- [ ] **DOC.130 Add the franchise inspirations to the References page and check each against its copyright page**
  Boss, 9:02 AM EST 12-19: Star Trek, Babylon 5, The Expanse and the Alien films (plus the 16 authors of S01 to S16 already in PR 7866), each with a copyright notice. Titles, authors, years and publishers were written from memory and must be checked against each copyright page before the page is merged; the holder of a franchise may be a studio or an estate. The page carries the disclaimer line, and a test checks every entry has all columns. Draft: reports/scifi-inspiration-references-draft-2026-12-19.md.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned, after PR 7866. Plan order 14 fiction setting and references (docs/plan/unified-plan-2026-12-19.md).
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

- [ ] **DOC.131 A tweak register page: every fiction and fringe value with its source rung, index and item**
  Boss, 12-19: every tweak, fictional or fringe, appears in the real docs. Generate one page from the stand-in registry (after GEN.2104 adds the columns) that lists each fiction (F1 to F6 and later) and fringe (F1 to F35) row with its rung, absurdity index, tier, tweak level, source and item. Until then the tables in docs/design/habitability/earth-assumption-removal-plan.md and class-m-obstacles-and-fix-ranking.md are the register.
  Version 8.1. Owner (TODO, 2026-12-19): unassigned. Plan order 14 fiction setting and references (docs/plan/unified-plan-2026-12-19.md). Prerequisites: GEN.2104.
  Filed by the coordinator (Boss, 12-19: unify the plan, prioritise applying every discussed change).

## POP: Population and politics

Population, species and polities (POP.1 to POP.6) shipped in PRs #169 to
#184.

- [ ] **POP.11 Scatter space vessels and stations for the races in their territories**
  GitHub issue [#1226](https://github.com/dwhagar/planetGen/issues/1226)
  (Boss, 2026-10-12 23:27Z): "Also part of population and tech, have the
  ability to scatter space vessels and stations for appropriate races
  within their territories." Done: the population pass places vessels
  and stations for species whose tech level allows them, inside their
  territory, as stored objects like the user objects of USR.10. Which tech
  level allows vessels and which stations is set from the tech-level
  design (docs/design/research/imported/technological-assessment.md and the "Tech levels"
  section of population-and-politics.md, POP.8, done in PR #1422). Owner: not assigned.
  Prerequisites: USR.29. Related: POP.7 (done, PR #1461), POP.10, POP.33.
  (done, PRs #1517 and #1524), USR.10.
  Boss decision (6:20 PM EST on 2026-11-05): S5: generated traffic is
  derived from the trade flow of the trade routes (a flow of cargo over
  a route length gives the number of ships in transit) and is not stored
  per ship; the item keeps its stations from POP.21.

- [ ] **POP.13 A species editor: create and edit species and their environment limits**
  Boss (2026-10-15 04:15Z): "Add a TODO item, I want the system to allow
  one to list all races that would be able to inhabit that environment.
  That means all species must also have that information. Add another
  TODO item for species editor." Done: an admin page lists the species
  and edits one or creates one: name, homeworld, life chemical, build,
  climate, size, the six tech indexes and tech level (`tech_source`
  becomes admin, the column POP.9 added for this), and the environment
  limits of POP.12 with the generated defaults shown beside each so an
  admin can see what was changed; saving checks the values (ranges, a
  homeworld that exists, a unique name) and refreshes the "could live
  here" lists; an admin-made species is marked as such and survives a
  reseed like other admin edits. Same shape as the facility type editor
  (POP.10, done) and the same admin patterns (ADM.9). Owner: UX
  for the page, Generate for the checks. Phase 2: nothing
  in Phase 1 needs it once POP.12 stores the data; Boss can pull it
  forward.
  Note (Lane 14, relayed 8:15 AM EDT 2026-10-23 as the lane reported, with
  POP.14 merged as #2651): the placement check and the consistency report
  exist now and generation and the homeworld call the check; the editor's
  save is the one call site still missing, so saving a species or a
  placement in this editor must call the POP.14 check before it writes.
  Prerequisites: none. Related: POP.10 (done, PRs #1517 and #1524),
  POP.9, ADM.9.
  Moved to phase 2 with the shell as its prerequisite, so it is built on
  the shared table, form and confirmation and is not missed by the audit
  and the conversion (2026-10-16 review).

- [ ] **POP.16 Design: settlements and nation-states on a planet with a technological civilization (the tech gate, nation count and dominance laws, the city size law, the city to nation draw, space ports), with the sources and stand-in tiers**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Write
  docs/design/habitability/settlements.md and get Boss's answers on the
  open points. It decides: (1) the tech gate, the lowest tech band at
  which a species' homeworld gets cities and nations (the Agrarian band
  of the tech table, TL 0.5 and above, is the proposal; a Primal species
  gets none) and the tech at which space ports and stations scatter
  (Atomic, TL 2.5 and above, for orbital stations; Fusion, 3.5 and
  above, for in-system ports); (2) the number of nation-states on a
  planet, drawn from the habitable land area, the species' traits and
  the tech band (a stand-in law, tier and sources named); (3) each
  nation's dominance, a power score from its land share, its population
  and the tech spread, with one or more nations flagged dominant; (4)
  the city size law for the capital and the ten largest cities
  (rank-size with a tech-limited largest city and the planet's carrying
  capacity as the cap); (5) the draw that assigns each city to a nation,
  a probability weighted by city size and nation dominance so that a
  more powerful nation tends to hold the biggest cities, the capital
  going to the dominant nation; (6) what is fixed (all of it, until 9.2)
  and which fields 9.2 will make dynamic; (7) how it composes with the
  existing species, polities and territories (a polity still owns
  systems; nations are on one planet) and with editing (8.6). Open
  points to ask Boss through the coordinator only if the research cannot
  settle them. Done: the design is in
  docs/design/habitability/settlements.md with its sources and its
  stand-in list, and every later item of this tree cites it. Owner: a
  research thread (Math 1 style) with Aux 11 for the page parts. Version
  8.2, phase 3 (the foundation). Rules for every item of this tree:
  draws go through draw.py (one named stream per draw, order fixed); a
  PR that changes drawn output carries `tests.golden_update --reason ...
  --affects population` and takes the next epoch; every number it adds
  has a unit or scale (GEN.772) and a column_units entry (new numeric
  columns in db/column_units.py); every stand-in value gets a GEN.725
  registry row with its tier and tweak labels; tests are
  `scripts/test.py changed --resume` only; no fixed content from the
  Milky Way or the Solar System.
  Prerequisites: none. Related: POP.7, POP.8, POP.9, POP.10, GEN.725,
  GEN.772.
  Research (2026-10-09, Progress): Also decides the governments rules of
  POP.25 to POP.27: the separation between homeworlds, the reach floor,
  the way chance-extra civilizations are held back, and the largest
  count a galaxy can hold.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 11) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.

- [ ] **POP.17 Which worlds get settlements: the tech gate and the planet inputs (habitable land area, carrying capacity) for a species whose civilization is dated**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." For
  every species with a dated civilization at or above the design's gate
  band, compute the inputs the later items read: the planet's habitable
  land area (from the land fraction, radius and the habitability of the
  surface), the carrying capacity in people (from the tech band, the
  land and the food score) and the settlement flags (cities yes or no,
  ports yes or no). Stored on the species row or a small
  `settlement_inputs` table (one of the two, named in the design). Done:
  a species below the gate gets no cities and no nations, a species at
  the gate gets inputs, the unit tests cover each band edge, and nothing
  is shown yet. Version 8.4, phase 2. Owner: unassigned (was Lane 15) style (the
  population commands). Rules for every item of this tree: draws go
  through draw.py (one named stream per draw, order fixed); a PR that
  changes drawn output carries `tests.golden_update --reason ...
  --affects population` and takes the next epoch; every number it adds
  has a unit or scale (GEN.772) and a column_units entry (new numeric
  columns in db/column_units.py); every stand-in value gets a GEN.725
  registry row with its tier and tweak labels; tests are
  `scripts/test.py changed --resume` only; no fixed content from the
  Milky Way or the Solar System.
  Research (2026-10-09, Progress): Reads the simulated populations of
  POP.30 for the carrying capacity and the size of the largest city.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: DB.103, GEN.774. Related: POP.9, POP.7, POP.30.

- [ ] **POP.18 Nation-states on a planet: how many, their land shares, names, governments, power and which are dominant**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Draw
  the nation count for each gated world, split the habitable land among
  them, name them, give each a government form (the 14 forms of
  program_constants.GOVERNMENT_FORMS, distinct from the polity forms or
  the same list, as the design says), compute each nation's dominance
  (power) and flag the dominant nation or nations. Rows go to `nations`;
  the species' polity (if spacefaring) links to the dominant nation.
  Fixed once drawn until 9.2. Done: every gated world has between one
  and the law's maximum nations, shares sum to the habitable land, at
  least one nation is dominant, and the draws are reproducible from the
  planet's uid. Version 8.4, phase 2. Owner: unassigned (was Lane 15) style. Rules for
  every item of this tree: draws go through draw.py (one named stream
  per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.17. Related: POP.8.

- [ ] **POP.19 Cities: the capital and the ten largest cities of a planet, their populations, names and positions on land**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." For
  each gated world draw the ten largest cities (fewer when the world's
  population or tech cannot support ten) with populations from the
  design's rank-size law capped by carrying capacity, choose the world's
  capital, name each city, and place each on a land position (latitude,
  longitude and elevation) from the planet's surface so none sits in an
  ocean, a pole beyond habitability or on top of another city. Rows go
  to `cities` with no nation yet. Fixed until 9.2. Done: populations
  fall in rank order, the capital is flagged, positions are on land and
  apart by the design's minimum distance, and a test covers a small and
  a large world. Version 8.4, phase 2. Owner: unassigned (was Lane 15) style. Rules for
  every item of this tree: draws go through draw.py (one named stream
  per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.17. Related: POP.8.

- [ ] **POP.20 Cities belong to nation-states: a probability draw weighted by city size and nation dominance, with the capital in the dominant nation**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Assign
  each of the ten largest cities (and the capital) to a nation by a draw
  whose weight rises with the nation's dominance and the city's size, so
  a more powerful nation tends to hold the biggest cities; the world
  capital goes to the dominant nation (the first of them if there are
  several); every nation with land gets at least its capital where the
  nation count allows. Writes `cities.nation_id` and the nation's own
  capital. Fixed until 9.2. Done: over a sample of 1,000 worlds the
  dominant nation holds more of the top three cities than its land share
  would give, no city is unassigned, and the draw is reproducible from
  the planet's uid. Version 8.4, phase 2. Owner: unassigned (was Lane 15) style. Rules for
  every item of this tree: draws go through draw.py (one named stream
  per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Research (2026-10-09, Progress): The dominant nation of a planet links
  to its species' government (polity) when the species is space-faring
  (governments: POP.26).
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.18, POP.19. Related: POP.8.

- [ ] **POP.21 Station and space port scatter: orbital stations, space ports and starbases placed for each nation and polity from the tech gate, as stored facilities**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Using
  the existing `facilities` table (kinds station, starbase, outpost,
  colony; placements orbital and standalone; facility types and ratings
  of POP.10; affiliation to a polity), place stations and space ports
  for each gated nation and spacefaring polity inside their territory: a
  space port in orbit or on the surface at each world capital and at the
  larger cities, orbital stations around worlds of a polity, starbases
  at chokepoints of the territory, counts and tech limits from the
  design (Atomic and above for orbital stations, Fusion and above for
  in-system ports). The facility gets its nation and city links. Fixed
  until 9.2. This carves the station part out of POP.11 (which keeps the
  space vessels); the map shows them once MAP.307 (8.3) has the filters.
  Done: no station for a species below the gate, every placed facility
  sits inside its owner's territory, and the draws are reproducible.
  Version 8.4, phase 2. Owner: unassigned (was Lane 15) style. Rules for every item of
  this tree: draws go through draw.py (one named stream per draw, order
  fixed); a PR that changes drawn output carries `tests.golden_update
  --reason ... --affects population` and takes the next epoch; every
  number it adds has a unit or scale (GEN.772) and a column_units entry
  (new numeric columns in db/column_units.py); every stand-in value gets
  a GEN.725 registry row with its tier and tweak labels; tests are
  `scripts/test.py changed --resume` only; no fixed content from the
  Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.20. Related: POP.10, POP.11, MAP.307, USR.29.

- [ ] **POP.22 The settlements stage: its own command, its place in the galaxy run and the rescan rules**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." Wire
  the gate, nations, cities, assignment and port scatter as one
  registered command `settlements` (PERF.120: one command does one
  thing; its inventory entry and test_command_rules pass), a stage of
  the galaxy run after `territories`, and rescan rules: re-running over
  an unchanged world draws nothing new, a world whose species or tech
  changed is redrawn only for the parts that depend on the change, and
  an edited nation or city (8.6) is never redrawn. Epoch bump with
  `--affects population`. Done: `planetgen settlements` runs on a
  generated galaxy, the galaxy run lists it as its own stage, and the
  rescan tests pass. Version 8.4, phase 2. Owner: unassigned (was Lane 15) style. Rules
  for every item of this tree: draws go through draw.py (one named
  stream per draw, order fixed); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and takes the
  next epoch; every number it adds has a unit or scale (GEN.772) and a
  column_units entry (new numeric columns in db/column_units.py); every
  stand-in value gets a GEN.725 registry row with its tier and tweak
  labels; tests are `scripts/test.py changed --resume` only; no fixed
  content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.21. Related: PERF.120, PERF.125.

- [ ] **POP.23 Pages and API for nations, cities and ports: the planet page sections, nation and city pages, species and polity links**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2." The
  planet page gets a Nations section (name, government, share of land,
  population, dominant marker) and a Largest cities section (rank, name,
  nation, population, capital marker, position), each nation and city
  has its own object page and API entry, the species and polity pages
  link to their nations, and the station and space port rows link to
  their city. Sections absent when the world has none (absent values
  hidden, UX rules), collapsed at start, with units on every number
  (GEN.772). Done: pages and API for a sample world, sections hidden for
  a world below the gate, and a browser test. Version 8.4, phase 2.
  Owner: Aux 6. Rules for every item of this tree: draws go through
  draw.py (one named stream per draw, order fixed); a PR that changes
  drawn output carries `tests.golden_update --reason ... --affects
  population` and takes the next epoch; every number it adds has a unit
  or scale (GEN.772) and a column_units entry (new numeric columns in
  db/column_units.py); every stand-in value gets a GEN.725 registry row
  with its tier and tweak labels; tests are `scripts/test.py changed
  --resume` only; no fixed content from the Milky Way or the Solar
  System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.22. Related: UX.143, UX.211, DOC.15.

- [ ] **POP.24 Settlements become dynamic: nations and cities grow, borders and dominance shift and cities change hands over time**
  Boss, 9:27 PM EDT 2026-10-24 (relayed by the coordinator): "I want to
  say somewhere in the 8.x chain I want to add editable civilizations,
  station / space port scatter, capital city and 10 largest cities on a
  planet with sentient life with a sufficient tech level, as well as
  nation-states within a planet and dominant nation-states, all will be
  fixed until 9.2 comes along when we'll make them dynamic. Largest
  cities will be said to be in control of different nation states based
  on probability draw for size with dominance (i.e. how powerful is that
  nation state it should get the biggest cities). TODO should build this
  tree out but no items in 8.1, earliest foundation goes in 8.2."
  Version 9.2 turns the fixed settlements of the 8.x chain dynamic, on
  the time and update machinery of 8.3: city populations grow and
  shrink, nations rise and fall in dominance, cities change nation, new
  cities appear and ports follow their owners, all as slow steps of the
  orbital-update style nightly run with a journal so an admin edit (8.6)
  is never undone by the simulation unless the admin allows it. This
  item holds the version's place; its breakdown (growth law, border
  drift, trade) follows Boss's answers on 9.2. Done: breakdown filed
  with items, sources and stand-in tiers. Version 9.2. Owner: not
  assigned. Rules for every item of this tree: draws go through draw.py
  (one named stream per draw, order fixed); a PR that changes drawn
  output carries `tests.golden_update --reason ... --affects population`
  and takes the next epoch; every number it adds has a unit or scale
  (GEN.772) and a column_units entry (new numeric columns in
  db/column_units.py); every stand-in value gets a GEN.725 registry row
  with its tier and tweak labels; tests are `scripts/test.py changed
  --resume` only; no fixed content from the Milky Way or the Solar
  System.
  Research (2026-10-09, Progress): Builds on the stored growth state and
  territory history of DB.104 and the governments of POP.26 and POP.27:
  9.2 advances reach and claims and appends history rows; it never
  rebuilds a government's start.
  Boss decision (6:20 PM EST on 2026-11-05): the 9.2 design is approved
  (cards of 6:00 PM EST on 2026-11-05): the breakdown is POP.46, DB.110,
  POP.48, POP.49, POP.50, POP.51, ADM.138, MAP.390, UX.271, TEST.624,
  DOC.105, with the foundations built back: the step registry in the
  orbital update GEN.1293 (8.3), the constants POP.46 and storage DB.110
  (8.4), borders on the maps MAP.389 (8.5). POP.35 and POP.36 move into
  9.2. There is no separate history clock.
  Plan (6:20 PM EST on 2026-11-05): Headline: 9.2 (territories that grow
  and shift over time on the map, with borders drawn and polities that
  trade). This item is done when the items it needs are done.
  Prerequisites: ADM.131, TEST.381. Related: POP.8, ADM.81, DB.104, POP.26, POP.27, POP.48, POP.49, POP.50, POP.51, ADM.138, MAP.390, UX.271, TEST.624, DOC.105.

- [ ] **POP.25 Option: how many space-faring governments the galaxy has (a number, or natural), on the Generate page, the CLI, the API and the stored plan**
  Boss, 9:30 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2 we
  need an option to specify how many space-fairing governments there
  are, and have it generated so we can have those territories dynamic in
  9.2 as well, and we need to be able to specify how many space-fairing
  governments there are, these would be governments who control multiple
  worlds and sectors within the map, the homeworld of said government
  must be within their territory. Build that out from 9.1 being
  finalized backwards to no earlier than 8.2." Built backwards: 9.2
  needs the governments' growth state and a history to extend (DB.104),
  which needs governments generated to a count (POP.26) with territories
  of several worlds and sectors around the homeworld (POP.27), which
  needs the option and its storage (POP.25), which needs the design
  (POP.16). All of it lands in 8.2, so 8.3 to 9.1 sit on a stable base
  and nothing in 8.1 changes. A space-faring government here is a polity
  of the existing population pass. Add the setting
  `spacefaring_governments`: an integer from 0 up, or `natural` (the
  default: the 1 in 1,000 civilization chance decides, as today). It is
  a field on the Generate page with a hint line ("how many space-faring
  governments the galaxy should have; natural lets chance decide"), a
  flag `--governments N` on `planetgen population` and `planetgen
  galaxy`, a field in the generate API request and recipe, and it is
  stored with the galaxy plan so a revise job (GEN.764) and a rescan
  read it. The estimate on the Generate page and the CLI refuse a count
  the galaxy cannot hold (more than its life worlds capable of a
  civilization, with the reason) before any drawing, as the directive
  check of GEN.180 does. Done: the option is accepted, stored and echoed
  on the plan and the galaxy page; a refused count says why; `natural`
  changes nothing. The effect arrives with POP.26 in the same version.
  Version 8.2, phase 3. Owner: unassigned (was Lane 15) style (Generate and commands).
  Rules: draws through draw.py (GEN.774 streams); a PR that changes
  drawn output carries `tests.golden_update --reason ... --affects
  population` and the next epoch; every number has a unit or scale
  (GEN.772) and a column_units entry; stand-ins get GEN.725 registry
  rows with tier and tweak labels; tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Boss decision G1 (5:44 PM EST on 2026-11-05): the option is a tilt,
  not a command (G1 option 1): the number asked for scales the odds that
  a species becomes space-faring so the expected count equals N, nothing
  is forced and nothing is cancelled, and the result is reported (asked
  N, the dice gave M). Store the asked number and the result. The 9.2
  rule that nothing is created from nothing holds.
  Prerequisites: POP.16. Related: GEN.180, GEN.764, PERF.125.

- [ ] **POP.26 Generate toward the requested number of space-faring governments by tilting the odds that a species becomes space-faring (nothing forced, nothing cancelled), homeworlds spread apart, and report what came out**
  Boss, 9:30 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2 we
  need an option to specify how many space-fairing governments there
  are, and have it generated so we can have those territories dynamic in
  9.2 as well, and we need to be able to specify how many space-fairing
  governments there are, these would be governments who control multiple
  worlds and sectors within the map, the homeworld of said government
  must be within their territory. Build that out from 9.1 being
  finalized backwards to no earlier than 8.2." Built backwards: 9.2
  needs the governments' growth state and a history to extend (DB.104),
  which needs governments generated to a count (POP.26) with territories
  of several worlds and sectors around the homeworld (POP.27), which
  needs the option and its storage (POP.25), which needs the design
  (POP.16). All of it lands in 8.2, so 8.3 to 9.1 sit on a stable base
  and nothing in 8.1 changes. A space-faring government here is a polity
  of the existing population pass. When the option is a number N: if the
  natural count is below N, force civilizations on the N minus natural
  best-suited life worlds (highest habitability and life score, a
  civilization age drawn conditioned to the Interstellar era or later)
  and report `met_forced` as GEN.180 does; if above N, found only N
  governments (the choice by the oldest civilization with a draw for
  ties) and keep the others as species that are not space-faring in this
  galaxy (the design POP.16 picks one: re-draw their age below the
  Interstellar start, or keep the species and found no polity; it must
  not delete a species). Homeworlds of the N governments are drawn so
  they lie apart by at least the design's separation (about twice the
  base reach, so each has room to hold several worlds and sectors); if
  the galaxy cannot give N separated homeworlds the run reports the
  largest it could and why. Each government records its homeworld
  system. All draws reproducible from the galaxy seed. Done: a galaxy
  generated with N=5 has exactly 5 polities, each with a distinct
  separated homeworld, `met_forced` appears when chance would give
  fewer, and the same seed gives the same five. Version 8.2, phase 3.
  Owner: unassigned (was Lane 15) style. Rules: draws through draw.py (GEN.774 streams); a
  PR that changes drawn output carries `tests.golden_update --reason ...
  --affects population` and the next epoch; every number has a unit or
  scale (GEN.772) and a column_units entry; stand-ins get GEN.725
  registry rows with tier and tweak labels; tests are `scripts/test.py
  changed --resume`; no fixed content from the Milky Way or the Solar
  System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Boss decision G1 (5:44 PM EST on 2026-11-05): replaces the forcing
  text of this item: do not force a civilization on any world and do not
  cancel one that physics allowed (G1 option 1). The requested number
  tilts the odds of a species becoming space-faring so the expected
  count equals N; the run reports what came out (natural, N met, or
  asked N and got M); a user who wants a different count repeats the run
  with another seed. The held-back and met_forced states are dropped.
  Spacing ruling (2026-11-07, 1:58 PM EST, read from Boss's decision G1 of 5:44 PM EST on 2026-11-05 that no civilization physics allowed is cancelled, and from his rule that a civilization is never forced): the homeworld spacing only lowers the odds of a new space-faring homeworld near an existing one and never removes a natural civilization; a hard minimum distance is not used.
  Prerequisites: POP.25, DB.104, GEN.774. Related: GEN.180, POP.17.

- [ ] **POP.27 Territories of several worlds and sectors: every government's homeworld is inside its territory, a government that really reaches only its own system holds one system and the page says why, and the check is a test**
  Boss, 9:30 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2 we
  need an option to specify how many space-fairing governments there
  are, and have it generated so we can have those territories dynamic in
  9.2 as well, and we need to be able to specify how many space-fairing
  governments there are, these would be governments who control multiple
  worlds and sectors within the map, the homeworld of said government
  must be within their territory. Build that out from 9.1 being
  finalized backwards to no earlier than 8.2." Built backwards: 9.2
  needs the governments' growth state and a history to extend (DB.104),
  which needs governments generated to a count (POP.26) with territories
  of several worlds and sectors around the homeworld (POP.27), which
  needs the option and its storage (POP.25), which needs the design
  (POP.16). All of it lands in 8.2, so 8.3 to 9.1 sit on a stable base
  and nothing in 8.1 changes. A space-faring government here is a polity
  of the existing population pass. Change the territories pass so a
  government's territory is never a lone system: a reach floor (a
  stand-in with tier and sources) gives every government at least a
  design minimum of systems across at least two sectors where the galaxy
  has them within range, and the claims resolution (the weighted Voronoi
  split of the existing pass) keeps each homeworld system in its own
  government's territory by construction and as a tested invariant. When
  two governments' floors overlap the stronger claim wins and the
  loser's floor is satisfied from its other side or reported. The
  territory is written with its first history row. Done: for any seed,
  every polity owns at least the minimum systems and sectors (or has a
  reported reason), no system has two owners, and every homeworld system
  belongs to its own polity; a property test runs over 50 seeds. Version
  8.2, phase 3. Owner: unassigned (was Lane 15) style. Rules: draws through draw.py
  (GEN.774 streams); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and the next
  epoch; every number has a unit or scale (GEN.772) and a column_units
  entry; stand-ins get GEN.725 registry rows with tier and tweak labels;
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Boss decision G2 (5:44 PM EST on 2026-11-05): the minimum territory is
  a report, not a fix (G2 option 1): a government keeps its homeworld
  inside its territory, and one that really reaches only its own system
  holds one system and its page says why; the reach floor is not raised
  to meet a minimum. A lone-system polity is allowed.
  Prerequisites: POP.26. Related: PERF.125.

- [ ] **POP.28 Show the governments: the option and result on the Generate page and galaxy page, a government page with its worlds, systems and sectors, and the territories overlay legend**
  Boss, 9:30 PM EDT 2026-10-24 (relayed by the coordinator): "For 8.2 we
  need an option to specify how many space-fairing governments there
  are, and have it generated so we can have those territories dynamic in
  9.2 as well, and we need to be able to specify how many space-fairing
  governments there are, these would be governments who control multiple
  worlds and sectors within the map, the homeworld of said government
  must be within their territory. Build that out from 9.1 being
  finalized backwards to no earlier than 8.2." Built backwards: 9.2
  needs the governments' growth state and a history to extend (DB.104),
  which needs governments generated to a count (POP.26) with territories
  of several worlds and sectors around the homeworld (POP.27), which
  needs the option and its storage (POP.25), which needs the design
  (POP.16). All of it lands in 8.2, so 8.3 to 9.1 sit on a stable base
  and nothing in 8.1 changes. A space-faring government here is a polity
  of the existing population pass. The galaxy page and the Generate page
  show the requested count and the result (natural, N met, N
  met_forced); each government's page lists its homeworld, capital, the
  number of worlds, systems and sectors it holds and links to them; the
  Territories overlay legend lists the governments with their colours
  and sizes (every number with its unit or noun, GEN.772); the API
  returns the same. Sections hidden when absent, collapsed at start.
  Done: pages and API for a galaxy with N=5, and a browser test of the
  legend. Version 8.2, phase 3. Owner: Aux 6 and Lane 12 (the overlay
  legend). Rules: draws through draw.py (GEN.774 streams); a PR that
  changes drawn output carries `tests.golden_update --reason ...
  --affects population` and the next epoch; every number has a unit or
  scale (GEN.772) and a column_units entry; stand-ins get GEN.725
  registry rows with tier and tweak labels; tests are `scripts/test.py
  changed --resume`; no fixed content from the Milky Way or the Solar
  System.
  Boss decision G1 (5:44 PM EST on 2026-11-05): the result line reads
  natural, N met, or asked N and got M (G1 option 1); there is no
  met_forced.
  Prerequisites: POP.27. Related: UX.143, MAP.132, UX.211.

- [ ] **POP.29 Design: the world population simulation from habitability scores and the trade routes between spaceports (partner selection, hop runs, the global route list, the map filters, the nearest-route query)**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." Write docs/design/habitability/trade-routes.md with its
  sources and stand-in tiers. It decides: (1) the population simulation:
  a world's population is a logistic growth toward a carrying capacity
  set by the habitability scores (Suitability, the food score from Flora
  and Fauna, the land area), the tech band and the civilization's age,
  one closed form per world with a seeded noise draw, so a later dynamic
  version (9.2) can step it in time; (2) which civilizations trade:
  spaceport owners only (POP.21, tech from the settlements design), the
  largest by population first; (3) the partner rule (a gravity model:
  demand rises with the two populations and falls with distance, a cap
  on routes per port, hubs); (4) the hop run: each route is a hop-by-hop
  run on the existing navigation graph (galaxy/nav_graph.py,
  `nav_course` route mode) with a hop length limit from the tech band,
  and what a route stores (the endpoints, the hop list of systems, the
  length in light-years, the hop count, the travel time at the owner's
  tech); (5) the global trade route list: one list for the whole galaxy,
  readable from every account (not per account), changed only by
  generation and by admin editing; (6) the map filter, the routes
  leaving a selected object, and the nearest-route query (nearest
  spaceport with routes, and the nearest point on any route's path where
  someone could put themselves in the way: the nearest system on a hop
  path and the nearest point on a hop segment); (7) what is fixed until
  9.2 makes it dynamic. Done: the design is in the docs with its sources
  and its stand-in list, and every later item of the tree cites it.
  Owner: a research thread with Lane 12 for the map parts. Version 8.2,
  phase 3. Rules: draws through draw.py (GEN.774 streams); a PR that
  changes drawn output carries `tests.golden_update --reason ...
  --affects population` and the next epoch; every number has a unit or
  scale (GEN.772) and a column_units entry; stand-ins get GEN.725
  registry rows with tier and tweak labels; a new command follows the
  PERF.120 rules (one command does one thing); tests are
  `scripts/test.py changed --resume`; no fixed content from the Milky
  Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: POP.16. Related: POP.16, POP.21, GEN.725, NAV.5.

- [ ] **POP.30 World population simulation from habitability scores: population, carrying capacity and growth state for every world with a civilization, as its own command and galaxy stage**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." Implement the design's simulation: for every species with a
  dated civilization, the population of its homeworld and of any other
  inhabited world is the logistic value at the civilization's age toward
  the carrying capacity from the stored Suitability and food scores, the
  land area and the tech band, with the seeded noise draw; store
  population, carrying capacity and the growth state (so the dynamic
  version steps from it). It is its own registered command
  `world-population` and a stage of the galaxy run after `population`
  and before `territories`, with rescan rules (an unchanged world draws
  nothing, a changed habitability score recomputes the value only).
  Epoch bump with `--affects population`. Done: a world with a higher
  habitability score and a longer-lived civilization holds more people
  in a sample of 1,000 worlds, populations never exceed capacity, and
  the same seed gives the same populations. Version 8.3, phase 4. Owner:
  Lane 15 style (population commands) with Aux 3 for the habitability
  inputs. Rules: draws through draw.py (GEN.774 streams); a PR that
  changes drawn output carries `tests.golden_update --reason ...
  --affects population` and the next epoch; every number has a unit or
  scale (GEN.772) and a column_units entry; stand-ins get GEN.725
  registry rows with tier and tweak labels; a new command follows the
  PERF.120 rules (one command does one thing); tests are
  `scripts/test.py changed --resume`; no fixed content from the Milky
  Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Prerequisites: DB.105, POP.29, GEN.774. Related: POP.8, PERF.125,
  PERF.120.
  Research (2026-10-09): Note from MAP.318 (#3483, Lane 11, about 4:02 PM
  EDT as the lane reported): db/population_slot.py ranks worlds with
  people by head count first and the rest by habitability score
  (rank_key, rank, population_of), and region_totals is empty until
  POP.30 stores head counts; the charted-regions API gives a region
  'population' only when it has a count, and the population sort column
  in galaxyregionlist.js stays hidden until a region has the field. When
  POP.30 stores head counts, feed them to population_slot and the client
  column shows with no further map work.

- [ ] **POP.31 Population on the pages and API: world population, capacity and share of capacity on the planet, species and polity pages**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." Show each inhabited world's population with its unit (people),
  the carrying capacity and the share of capacity, and a species' and a
  polity's total population, on the object pages and in the API; hidden
  when absent, in the Properties list, collapsed sections at start.
  Done: pages and API for a sample world and species, and a browser
  test. Version 8.3, phase 4. Owner: Aux 6. Rules: draws through
  draw.py (GEN.774 streams); a PR that changes drawn output carries
  `tests.golden_update --reason ... --affects population` and the next
  epoch; every number has a unit or scale (GEN.772) and a column_units
  entry; stand-ins get GEN.725 registry rows with tier and tweak labels;
  a new command follows the PERF.120 rules (one command does one thing);
  tests are `scripts/test.py changed --resume`; no fixed content from
  the Milky Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.30. Related: UX.211, GEN.772.

- [ ] **POP.33 Generate the trade routes: a hop-based run on the navigation graph between each pair of spaceports, saved in the one global route list**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." For each pair chosen by the partner rule, run the existing
  hop-by-hop pathfinding (`galaxy/nav_graph.build_route_graph` and
  `shortest_path` through `nav_course` in route mode, k-nearest
  neighbors graph with island links) from the origin spaceport's system
  to the destination's, with the hop length limit of the owner's tech
  band, and save the route (endpoints, hop list, length, hop count,
  travel time, volume) in `trade_routes` and `trade_route_hops`. A pair
  with no path inside the hop limit is reported, not saved. Its own
  registered command `trade-routes` and a galaxy stage after
  `settlements`. Rescan: unchanged routes are kept, a route whose port
  is gone is dropped, an admin-edited route is never redrawn. Epoch bump
  with `--affects population`. Done: every saved route is a connected
  hop chain within the hop limit from a spaceport to a spaceport, routes
  are reproducible from the seed, and a test runs 20 seeds. Version 8.5,
  phase 4. Owner: unassigned (was Lane 15) style with the navigation lane. Rules: draws
  through draw.py (GEN.774 streams); a PR that changes drawn output
  carries `tests.golden_update --reason ... --affects population` and
  the next epoch; every number has a unit or scale (GEN.772) and a
  column_units entry; stand-ins get GEN.725 registry rows with tier and
  tweak labels; a new command follows the PERF.120 rules (one command
  does one thing); tests are `scripts/test.py changed --resume`; no
  fixed content from the Milky Way or the Solar System. Part of the
  trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Lane 15) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.33. Related: NAV.5, NAV.6, PERF.125.
  Folded in (2026-11-07, Boss approved the TODO plan): POP.32 Trade partners: which spaceports trade with which, by the gravity model on population and distance, with a cap per port and hubs. Its Done line: no route between ports below the tech gate, the pair count obeys the cap, and the same seed gives the same pairs.

- [ ] **POP.34 The global trade route list: a page and an API every account can read, with filters by polity, route length, hop count and spaceport**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "I want you
  to put in a tree by 8.9 to have the system build trade routes, space
  lanes between the largest civilizations. That means we're also going
  to have to have population simulations based on habitability scores so
  To Do needs to build that into the workflow. Start no lower than 8.2
  with a target destination of being done by 8.9 so that by 9.1 we can
  make the trade routes dynamic. The trade routes should use the
  existing pathfinding navigation systems where they will do hop-based
  runs. As in you will set up and generate routes between civilizations
  with a high enough tech level to have spaceports. Between those
  spaceports those will be saved in a global trade route list, which
  will be accessible from all user accounts. It will also have to have a
  filter to see on the star map the paths in question. The filter will
  also need to be able to have the user select an object in the star map
  and then view trade routes going away from that object. It will also
  need to be able to find the nearest trade route either by spaceport
  or, surely, by where they could put themselves in the path of a trade
  route." One list for the galaxy at `/trade-routes` and in the API,
  readable from every account, paged, sortable and filterable by polity,
  by length (light-years), by hop count and by a spaceport or system;
  each route has its own object page with the hop chain, the owners and
  the travel time (units on every number, GEN.772). Not per account: no
  account owns a route. Done: pages and API for a sample galaxy, the
  same list from two accounts, and a browser test. Version 8.5, phase 4.
  Owner: Aux 6 and Aux 12 (API). Rules: draws through draw.py (GEN.774
  streams); a PR that changes drawn output carries `tests.golden_update
  --reason ... --affects population` and the next epoch; every number
  has a unit or scale (GEN.772) and a column_units entry; stand-ins get
  GEN.725 registry rows with tier and tweak labels; a new command
  follows the PERF.120 rules (one command does one thing); tests are
  `scripts/test.py changed --resume`; no fixed content from the Milky
  Way or the Solar System. Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 12) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.33. Related: UX.143, DOC.15.

- [ ] **POP.35 Dynamic world populations: populations step forward with the nightly update from the stored growth state, so cities and capacity follow the habitability scores over time**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "...so that
  by 9.1 we can make the trade routes dynamic." (Population simulations
  from habitability scores and trade routes between spaceports, built by
  8.9.) The 8.3 simulation stores population, carrying capacity and
  growth state; this item steps the logistic growth each nightly update
  (the orbital update's schedule, GEN.212) with the stored seed noise,
  applies habitability changes (a world whose conditions change loses or
  gains capacity) and records the change. Done: a world's population
  follows its capacity across 100 simulated nights, and rerunning the
  same nights gives the same numbers. Version 9.2, phase 4. Owner: Core
  5 style. Rules: draws through draw.py; a PR that changes drawn output
  carries `tests.golden_update --reason ... --affects population` and
  the next epoch; every number has a unit or scale (GEN.772) and a
  column_units entry; stand-ins get GEN.725 registry rows with tier and
  tweak labels; tests are `scripts/test.py changed --resume`; no fixed
  content from the Milky Way or the Solar System. Part of the trade
  tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Boss decision (6:20 PM EST on 2026-11-05): moves into 9.2 (Q5); it
  steps through the orbital update's registered step, with the dt it is
  given.
  Prerequisites: POP.30. Related: POP.24, GEN.212.

- [ ] **POP.36 Dynamic trade routes: routes grow, shift and close as populations, ports and territories change, using the same hop pathfinding**
  Boss, 9:38 PM EDT 2026-10-24 (relayed by the coordinator): "...so that
  by 9.1 we can make the trade routes dynamic." (Population simulations
  from habitability scores and trade routes between spaceports, built by
  8.9.) Trade routes become dynamic: each nightly update recomputes the
  partner demand from the live populations and ports (POP.35), adds
  routes between newly eligible spaceports, reroutes a route whose hop
  chain is no longer reachable, closes a route whose port is gone or
  whose owners are at war once 9.2 lands, and keeps the global list and
  the map filters current. An admin-edited route is never changed. Done:
  a test with a new port adds a route and a destroyed port closes one,
  and the map layer shows the change. Version 9.2, phase 4. Owner: Core
  5 style with Lane 12. Rules: draws through draw.py; a PR that changes
  drawn output carries `tests.golden_update --reason ... --affects
  population` and the next epoch; every number has a unit or scale
  (GEN.772) and a column_units entry; stand-ins get GEN.725 registry
  rows with tier and tweak labels; tests are `scripts/test.py changed
  --resume`; no fixed content from the Milky Way or the Solar System.
  Part of the trade tree: POP.29 to POP.36, DB.105, MAP.309, MAP.310, NAV.63, TEST.382.
  Boss decision (6:20 PM EST on 2026-11-05): moves into 9.2 (Q5); it
  reads the derived at-war flag to close routes.
  Prerequisites: POP.33, POP.35, MAP.309. Related: POP.33, POP.24, POP.49.

- [ ] **POP.40 Species traits take radiation tolerance, pressure and air tolerance, thermal range and day length from the homeworld (G1, step 1)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). population/model.py species_traits takes only gravity and
  surface temperature. Add the surface dose, pressure, air, thermal
  range and day length of the homeworld to the traits of the species
  that lives there, with the unit of each and the stand-ins in the
  GEN.725 registry. Done: a species on a high-dose world has a radiation
  tolerance and one on a thin-air world a pressure tolerance, stored and
  shown. Version 8.4, phase 2. Owner: the population lane with Aux 4.
  Rules: no backward-compat shims; every number has a unit or scale
  (GEN.772); a changed generated value carries `tests.golden_update
  --reason ... --affects <stage>` and the next epoch; tests are
  `scripts/test.py changed --resume`.
  Prerequisites: POP.17. Related: POP.38, POP.17, GEN.445.

- [ ] **POP.41 Facility ratings (health, housing, maintenance, resources) read the host's dose, pressure, air and temperature (G1, step 2)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). facility_suggest.gather reads only phi4, a fixed richness and
  a fixed size. Make the ratings read the host's surface dose, pressure,
  air and temperature (and Suitability and the food rung through
  POP.37), so a facility on a hostile world rates differently from one
  on a mild world. Done: two hosts that differ only in dose rate
  differently, test-pinned. Version 8.4, phase 2. Owner: the population
  lane. Rules: no backward-compat shims; every number has a unit or
  scale (GEN.772); a changed generated value carries
  `tests.golden_update --reason ... --affects <stage>` and the next
  epoch; tests are `scripts/test.py changed --resume`.
  Prerequisites: POP.37. Related: POP.38, POP.37.

- [ ] **POP.42 Facility need and upkeep read the equipment kit the host requires (eq_body_*, eq_rad_suit*, eq_gas_filter, eq_co2_scrub, eq_dust, eq_supply*, eq_shelter*, outside_hours) (G1, step 3)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). Nothing in population/ reads physics/equipment.py. A facility
  on a world that needs a pressure suit and a dose-limited stay carries
  the kit as an upkeep cost and a technology need (the species' tech
  index must reach the kit's level). Done: a facility on a world that
  needs a pressure suit has the kit listed in its upkeep and rates lower
  on maintenance. Version 8.4, phase 2. Owner: the population lane with
  the equipment owner. Rules: no backward-compat shims; every number has
  a unit or scale (GEN.772); a changed generated value carries
  `tests.golden_update --reason ... --affects <stage>` and the next
  epoch; tests are `scripts/test.py changed --resume`.
  Prerequisites: POP.41. Related: POP.38, GEN.445.

- [ ] **POP.43 Settlement and facility pages say why: the species traits and the host's dose, air and kit behind each rating (G1, step 4)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). The species, settlement and facility pages show the traits of
  POP.40 and the host's dose, pressure, air and kit behind each rating
  of POP.41 and POP.42, each with its unit. Done: a browser test on a
  sample facility shows the reasons. Version 8.4, phase 2. Owner: Aux 6
  style. Rules: no backward-compat shims; every number has a unit or
  scale (GEN.772); a changed generated value carries
  `tests.golden_update --reason ... --affects <stage>` and the next
  epoch; tests are `scripts/test.py changed --resume`.
  Owner (housekeeping) (2026-10-30 2:55 PM EDT): released to the pool:
  the owner named above (Aux 6) is a retired lane. A waiting lane takes
  it, confirmed with TODO, one lock-free item at a time.
  Prerequisites: POP.40, POP.42. Related: POP.38, UX.188.

- [ ] **POP.44 Register the facility constants (_WEIGHTS, FACILITY_HOST_RICHNESS, FACILITY_KIND_SIZE, FACILITY_RATING_*) in the GEN.725 registry with tier and tweak level (G6, step 1)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). These hand-set constants decide every facility rating and are
  not in docs/design/research/stand-in-values.md. Add a row for each
  (source, tier, tweak level, falsifier, replacing item). Done: every
  constant has a row and `scripts/build_stand_in_values.py --check`
  passes. Version 8.4, phase 2. Owner: the population lane with the
  GEN.725 owner. Rules: no backward-compat shims; every number has a
  unit or scale (GEN.772); a changed generated value carries
  `tests.golden_update --reason ... --affects <stage>` and the next
  epoch; tests are `scripts/test.py changed --resume`.
  Prerequisites: POP.37. Related: POP.39, GEN.725.

- [ ] **POP.45 A facility's richness reads the host's stored composition and resource scores instead of a per-type constant (G6, step 2)**
  Unused stored values audit chain
  (reports/unused-stored-values-audit-2026-10-24.md, Boss 10:16 PM EDT
  and 10:35 PM EDT 2026-10-24: make each a chain, with a GitHub goal
  issue). Richness comes from the host's belt composition and resource
  scores (GEN.799) and surface minerals (GEN.441) where they exist,
  falling back to the registered constant only for hosts without
  composition. Done: a facility on a metal-rich belt rates higher on
  resources than one on a bare rock. Version 8.4, phase 2. Owner: the
  population lane. Rules: no backward-compat shims; every number has a
  unit or scale (GEN.772); a changed generated value carries
  `tests.golden_update --reason ... --affects <stage>` and the next
  epoch; tests are `scripts/test.py changed --resume`.
  Prerequisites: POP.44, GEN.799. Related: POP.39, GEN.799, GEN.441.

- [ ] **POP.46 Politics constants as settings and registry rows: the reach cap (100 ly), the hysteresis margin, the contested ratio, the cohesion gain and loss, the split threshold and the city growth spread, each with tier and tweak level in GEN.725**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: add the constants
  as settings with defaults and range checks (the reach cap stays 100 ly
  as a setting, Q4), and register each as a stand-in with tier and tweak
  level so later research can replace it: the cohesion constants from
  the published model of state rise and fall (educated guess from a
  published model, L3 once tuned on the sweep), the hysteresis margin
  (educated guess, L3), the contested ratio, the split threshold, the
  city growth spread (Gibrat's law). Done: the settings page shows them,
  the registry rows exist, and nothing reads them yet except the
  existing reach law, which now reads the cap setting.
  Prerequisites: POP.27. Related: POP.24, GEN.725.

- [ ] **POP.47 Station and vessel places are physics-checked: a station or ship is placed only in orbit inside the stable fraction of the body's Hill radius, at a Lagrange point, in a belt or at rest at a point in a frame, and an unstable orbit is refused**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.3
  design in
  /mnt/project-files/design-drafts/ships-and-stations-9-3-design-2026-11-05.md:
  a vessel's position is derived from its course, departure time and
  speed (no nightly stepping), four states (docked, parked, underway,
  waiting at a waypoint) with no fuel or loss, a warp or fold factor
  from the speed tables with each race using its tech band's top, four
  physics-checked places for stations and ships, generated traffic
  derived from trade flow and never stored per ship, borders block
  nothing, clustered map icons. Do: a function that accepts one of four
  places (orbit around a body, a Lagrange point, a belt or field, a
  point in a frame) and refuses an orbit outside the stable fractions
  the moon code already holds (the clearance ledger's prograde and
  retrograde fractions of the Hill radius), with the reason in words;
  POP.21 places generated stations through it so generated and user
  stations obey one rule. Done: tests for each place, each refusal and
  the reasons, and the stand-ins it uses are registered.
  Prerequisites: POP.21. Related: POP.21, USR.29, POP.11.

- [ ] **POP.48 Claim strength and frontier ownership in the political step: strength is population times a tech factor times cohesion, a system goes to the polity with the largest strength over distance, and it changes hands only when a challenger beats the holder by the hysteresis margin**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: replace the
  from-scratch territory recompute with a step that runs inside the
  orbital update (the registered step of the 8.3 step registry) with the
  dt it is given; the reach law still grows the distance reach until the
  cap; every change writes a journal row. Done: tests that borders do
  not flicker (a challenger just under the margin changes nothing), that
  the same total time gives the same owners at any batching, and that a
  locked polity is skipped.
  Prerequisites: GEN.1293, POP.46, DB.110, POP.35, DB.104. Related:
  POP.24.
  Folded in (2026-11-07, Boss approved the TODO plan): ADM.138 The political step skips locked polities, nations and cities and shows the lock in the editors; releasing a lock lets the step move it again. Its Done line: tests of a locked polity, nation and city left alone for 100 steps and of the release.
  Folded in (2026-11-07, Boss approved the TODO plan): TEST.624 Politics tests: determinism over 100 steps at different batchings, no flicker, a split, a locked case, and polity count and area in a sane range on a census galaxy. Its Done line: the file runs in the changed-files gate whenever a politics module changes.

- [ ] **POP.49 Contested systems and the derived war state: a system whose two best claims are within the contested ratio is marked contested, and two polities with a contested frontier are at war, which closes trade between them and changes nothing else**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: compute the
  contested mark in the political step and the derived at-war flag per
  pair of polities; show both on the system, polity and map pages;
  POP.36 reads the flag to close routes. No combat is simulated and no
  population or territory is lost to war. Done: tests for the mark, the
  flag, a pair leaving the contested state, and the trade closure.
  Prerequisites: POP.48. Related: POP.24, POP.36.

- [ ] **POP.50 Cohesion and splits: a polity's cohesion rises on contested frontier systems and falls with the share of territory far from its capital, and below the split threshold the polity splits along its weakest line into polities of the same species**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: the cohesion
  number per polity in the political step; a split makes new polities
  from the existing species only, with governments drawn from the 14
  forms and names from the name codec, and the journal records it.
  Nothing is created from nothing and no species or civilization is
  made. Done: tests of a split, of a polity that holds together, of a
  split's determinism, and a check on a census galaxy that polity count
  and total area stay in a sane range.
  Prerequisites: POP.49. Related: POP.24.

- [ ] **POP.51 Planet level in the political step: nations drift in dominance by a slow power score, cities change nation by the same weighted draw as at generation re-run with current dominance (the dominant nation keeps its capital), city sizes grow by a proportional law with a spread capped by carrying capacity, and ports follow their city's owner**
  Boss (cards answered 6:00 PM EST on 2026-11-05) approved the 9.2
  design in
  /mnt/project-files/design-drafts/politics-and-territories-9-2-design-2026-11-05.md:
  one real-time clock (the political step uses the orbital update's dt,
  there is no separate history clock), no combat but a derived contested
  state that closes trade, a cohesion number with splits, the 100 ly
  reach cap kept as a setting, hard border lines on the Sector and
  System Maps with haze on the Galaxy Map, and past borders shown by a
  map time control. Nothing is created from nothing: new polities come
  only from splits of existing ones. Draws go through draw.py on a
  stream named by the object and the step number. Do: the planet-level
  half of the step, keeping the size distribution of cities stable (the
  rank-size law is checked, not forced). Done: tests of dominance drift,
  a city changing nation, the capital rule, the carrying-capacity cap
  and determinism across batching.
  Prerequisites: POP.48, POP.35. Related: POP.24, POP.17, POP.19.

