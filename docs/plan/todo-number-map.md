# TODO number map: old numbers and tree IDs to category IDs

## Next free IDs

A new item, subitem or bug takes its category's next free ID, and the
same PR moves that row up by one. Each category's counter is its next free number minus one (the highest
ID ever issued in it, which is also its item count). The table only
allocates IDs; since 2026-10-10 it no longer feeds the version (BUILD
counts stamped releases, see `changes/README.md`).
`scripts/bump_version.py --check` fails if `docs/TODO.md` uses an ID at
or past a category's next free one, so a stale row is caught before a
release is stamped.

| Category | Next free ID |
|---|---|
| UX | UX.373 |
| MAP | MAP.444 |
| NAV | NAV.85 |
| GEN | GEN.2315 |
| PERF | PERF.307 |
| DB | DB.156 |
| API | API.63 |
| ADM | ADM.167 |
| SEC | SEC.76 |
| TEST | TEST.989 |
| USR | USR.33 |
| OPS | OPS.449 |
| DOC | DOC.139 |
| VIEW | VIEW.50 |
| POP | POP.52 |

## Why this exists

Until 2026-10-01, `docs/TODO.md` numbered its items with running numbers
("1." to "111."). Those numbers are now replaced by permanent category IDs
such as `UX.1` or `MAP.16` (see [TODO.md](../TODO.md) for the scheme):
the category and a plain running count within it, like the database
schema version.

For a short time on 2026-10-01 (PR #189, merged about 06:05Z, to the
flat-ID PR) the IDs were a tree with dots for subitems, such as
`MAP.2.1.1`. Boss then asked for flat IDs ("CATEGORY.NUMBER (sequential,
like the DB version, no points on the category items, just as item coutn
on each, simple)"). Every dotted ID was replaced; "Tree IDs to flat IDs"
below maps them, for the commits, PR titles (#189, #190) and the old
tags that cite them. Everything else in this document uses the flat IDs.

The old numbers live on in places that can't be edited:
[CHANGELOG.md](../../CHANGELOG.md) entries ("TODO items 40 and 41"),
commit messages and pull request titles on GitHub ("(TODO 70, 71)"), and
older versions of the docs and code comments. This document maps every
old number ever used in `docs/TODO.md`, open or finished, to its new ID.

One old number can mean several different items. Before about 21:00 UTC
on 2026-09-30 the file was renumbered many times ("renumber the rest"),
and several branches carried different numberings at the same time.
After that, finished items were deleted without renumbering, but a few
numbers were still reused or collided (see the notes). So an old number
only means something together with the date it was written.

This map was built from the full history of `docs/TODO.md` on `main`
and every branch (126 commits, 2026-09-23 to 2026-10-01, up to release
7.40.0 and PR #160, then updated for the 30 commits that touched it up to
release 7.58.2 and PR #180), from CHANGELOG.md, from commit and PR titles, and
from the docs and code comments that cite numbers.

## How to use it

1. Find the date (UTC) of the thing that cites the number: the commit
   or the PR (GitHub shows both). Every known CHANGELOG citation is
   already resolved under "Where old numbers are cited".
2. Look up the number in the main table and pick the row whose date
   range covers that date.
3. If two rows overlap (parallel branches), pick the one whose title
   matches what the citing text describes. The notes list every known
   overlap.

Date ranges run from the first commit that gave the number that meaning
to the last commit (on any branch) that still had it. A number kept its
meaning until the next commit that changed it, so a citation a little
after the end of a range still belongs to it. A range that ends at
2026-10-01 05:29Z (the 7.58.2 release stamp, the last change before this
update) means the number still had that meaning in TODO.md at 7.58.2.
For an item finished after 7.40.0, the range ends when the PR that
deleted it merged to `main` (its branch had deleted it a little
earlier). All times are UTC.

IDs for open items are the ones in the renumbered TODO.md. Finished items
got IDs too, in the same categories, so a citation of a finished item
still resolves; those IDs are permanent and never reused. Statuses give
the release in CHANGELOG.md and the PR that shipped the item. Every
release note that was pending at 7.40.0 has since been released (7.40.1
to 7.42.0), so no status says "next release" any more.

## The numberings, by date

| From (UTC) | Numbering |
|---|---|
| 2026-09-23 and before | No numbers. "Phase 0" to "Phase 5" in older docs are roadmap phases, not items, and are all complete. |
| 2026-09-24 01:32Z (PR #71) | First numbering, 1 to 15. |
| 2026-09-24 01:57Z to 02:27Z | The PR #73 branch renumbered its copy (1 OOM, 2 skeleton, 3 cache ...) while `main` kept the first numbering and only dropped item 1 at 02:18Z (PR #72). See note 1. |
| 2026-09-24 02:27Z (PR #73) | Renumbered 1 to 10. |
| 2026-09-24 02:53Z (branch; `main` at 05:51Z, PR #81) | Renumbered 1 to 9. Unchanged until 2026-09-30. |
| 2026-09-30 16:44Z (branch; `main` at 18:09Z, PR #106) | The Galaxy Map plan inserted as 3 to 12; 1 to 18. |
| 2026-09-30 16:49Z and 16:51Z (same branch) | A new 8 and a new 14 inserted; 1 to 20. |
| 2026-09-30 18:14Z to 18:39Z (branch only) | Boss's notes inserted; 1 to 37. See note 9. |
| 2026-09-30 18:39Z (`main` at 18:41Z, PR #109) | 1 to 42. Items 1 to 38 keep these numbers from here on. |
| 2026-09-30 19:02Z (`main` at 19:16Z, PR #110) | Security findings 39 to 52, generation bugs 53 to 58, Population 59 to 62. See note 7. |
| 2026-09-30 20:01Z (branch; `main` at 20:04Z, PR #111) | Web pages 59 to 62, Population 63 to 66. |
| 2026-09-30 20:07Z (`main` at 20:23Z, PR #112) | Security findings fixed: 39 Hardening, 40 to 45 bugs, 46 to 49 web pages, 50 to 53 Population. |
| 2026-09-30 20:43Z (`main` at 20:44Z, PR #114) | 50 installers, Population 51 to 54 (final). |
| 2026-09-30 20:48Z (`main` at 21:04Z, PR #115) | Windows jobs written as 54 on its branch, 55 after the merge. |
| 2026-09-30 about 21:00Z onward | No more renumbering: finished items deleted, new items appended (55 to 92). Exceptions: notes 2, 5 and 6. |
| 2026-10-01 04:50Z to 05:27Z (branch; `main` at 05:27Z, PR #175) | New items appended: 93 to 95, the Galaxy Map bugs 96 to 99 (added in merge commit 8767450), 100, 101, 102 and 103. No renumbering. See note 13. |
| 2026-10-01 05:40Z to 05:44Z (branch; `main` at 05:46Z, PR #185) | New items appended: 104 to 108. No renumbering. |
| 2026-10-01 05:50Z to 05:56Z (branch; `main` at 05:56Z, PR #187) | New items appended: 109 to 111. No renumbering. The category IDs replaced the numbers in the docs-refresh PR, after `main` at 05:56Z (PR #187). |

## Main table: old number to new ID

Sorted by old number, then date.

| Old | Date range (UTC) | New ID | Title | Status |
|---|---|---|---|---|
| 1 | 2026-09-24 01:32Z to 02:02Z | OPS.2 | Apache OOM-killed on the production server | done in 5.47.0, PR #72 |
| 1 | 2026-09-24 02:25Z to 2026-09-30 18:09Z | PERF.2 | Cache so pages don't hit the database every request | done in 7.56.0, PR #178 |
| 1 | 2026-09-30 18:14Z to 22:15Z | UX.6 | Every distance in its most meaningful unit | done in 7.10.0, PR #122 |
| 2 | 2026-09-24 01:32Z to 02:18Z | MAP.7 | Remove the large sphere marker for a star in a sector | done in 5.47.1, PR #73 |
| 2 | 2026-09-24 01:57Z to 02:02Z | MAP.6 | Unfilled-sector skeleton draws as a sphere | done in 5.47.0, PR #72 (test added in 5.47.1, PR #73) |
| 2 | 2026-09-24 02:25Z to 2026-09-30 18:09Z | MAP.10 | Draw the Measure distance path around obstacles | done in 7.22.0, PR #135 |
| 2 | 2026-09-30 18:14Z to 22:36Z | UX.7 | Planet list: type chip, habitable-moon chip, belt distances | done in 7.12.0, PR #126 |
| 3 | 2026-09-24 01:32Z to 02:18Z | MAP.8 | System Map orbital paths back, not over bodies | done in 5.47.1, PR #73 |
| 3 | 2026-09-24 01:57Z to 02:02Z | PERF.2 | Cache so pages don't hit the database every request | done in 7.56.0, PR #178 |
| 3 | 2026-09-24 02:25Z to 05:38Z | MAP.11 | Every kind of phenomenon on the Sector Map, clickable | done in 5.51.0, PR #81 |
| 3 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | MAP.5 | Rework the Galaxy Map | replaced on 2026-09-30 by MAP.31 to MAP.42 and MAP.1 |
| 3 | 2026-09-30 16:44Z to 18:09Z | MAP.31 | Spiral arms stand out in the density shading | done in 7.9.0, PR #120 |
| 3 | 2026-09-30 18:14Z to 22:36Z | UX.8 | A less dense top bar (gear menu) | done in 7.11.0, PR #126 |
| 4 | 2026-09-24 01:32Z to 02:18Z | MAP.9 | Star glow renders as an opaque shell | done in 5.47.1, PR #73 |
| 4 | 2026-09-24 01:57Z to 02:02Z | MAP.10 | Draw the Measure distance path around obstacles | done in 7.22.0, PR #135 |
| 4 | 2026-09-24 02:25Z to 05:38Z | MAP.5 | Rework the Galaxy Map | replaced on 2026-09-30 by MAP.31 to MAP.42 and MAP.1 |
| 4 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 4 | 2026-09-30 16:44Z to 18:09Z | MAP.32 | Scale readout in sectors, pc and ly | done in 7.9.0, PR #120 |
| 4 | 2026-09-30 18:14Z to 2026-10-01 00:34Z | UX.9 | Tag search: collapsible groups and phenomena | done in 7.22.1, PR #135, and 7.29.0, PR #143 |
| 5 | 2026-09-24 01:32Z to 02:18Z | MAP.6 | Unfilled-sector skeleton draws as a sphere | done in 5.47.0, PR #72 (test added in 5.47.1, PR #73) |
| 5 | 2026-09-24 01:57Z to 02:02Z | MAP.11 | Every kind of phenomenon on the Sector Map, clickable | done in 5.51.0, PR #81 |
| 5 | 2026-09-24 02:25Z to 05:38Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 5 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 5 | 2026-09-30 16:44Z to 18:09Z | MAP.33 | Hybrid master-wedge slot rule (schema v35) | done in 7.13.0, PR #129 |
| 5 | 2026-09-30 18:14Z to 23:21Z | GEN.1 | Real-world rates for interstellar objects | done in 7.18.0, PR #136 |
| 6 | 2026-09-24 01:32Z to 02:18Z | PERF.2 | Cache so pages don't hit the database every request | done in 7.56.0, PR #178 |
| 6 | 2026-09-24 01:57Z to 02:02Z | MAP.5 | Rework the Galaxy Map | replaced on 2026-09-30 by MAP.31 to MAP.42 and MAP.1 |
| 6 | 2026-09-24 02:25Z to 05:38Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 6 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 6 | 2026-09-30 16:44Z to 18:09Z | MAP.34 | Mega-blocks sized from the pixel scale | done in 7.17.0, PR #134 |
| 6 | 2026-09-30 18:14Z to 23:21Z | GEN.2 | Rogue planet mass bins | done in 7.18.0, PR #136 |
| 7 | 2026-09-24 01:32Z to 02:18Z | MAP.10 | Draw the Measure distance path around obstacles | done in 7.22.0, PR #135 |
| 7 | 2026-09-24 01:57Z to 02:02Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 7 | 2026-09-24 02:25Z to 05:38Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 7 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 7 | 2026-09-30 16:44Z to 18:09Z | MAP.35 | Continuous blocks and a Slice control | done in 7.9.0, PR #120 |
| 7 | 2026-09-30 18:14Z to 22:54Z | GEN.3 | A supermassive black hole in every galaxy | done in 7.15.0, PR #132 |
| 8 | 2026-09-24 01:32Z to 02:18Z | MAP.11 | Every kind of phenomenon on the Sector Map, clickable | done in 5.51.0, PR #81 |
| 8 | 2026-09-24 01:57Z to 02:02Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 8 | 2026-09-24 02:25Z to 05:38Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 8 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 8 | 2026-09-30 16:44Z | MAP.38 | Block info on click | done in 7.25.0, PR #142 |
| 8 | 2026-09-30 16:49Z to 18:09Z | MAP.36 | One solid of blocks for filled and unfilled sectors | done in 7.25.0, PR #142 |
| 8 | 2026-09-30 18:14Z to 2026-10-01 05:05Z | PERF.2 | Cache so pages don't hit the database every request | done in 7.56.0, PR #178 |
| 9 | 2026-09-24 01:32Z to 02:18Z | MAP.5 | Rework the Galaxy Map | replaced on 2026-09-30 by MAP.31 to MAP.42 and MAP.1 |
| 9 | 2026-09-24 01:57Z to 02:02Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 9 | 2026-09-24 02:25Z to 05:38Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 9 | 2026-09-24 02:53Z to 2026-09-30 17:58Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 9 | 2026-09-30 16:44Z | MAP.39 | Smooth zooming | done in 7.32.0, PR #147 |
| 9 | 2026-09-30 16:49Z to 18:09Z | MAP.38 | Block info on click | done in 7.25.0, PR #142 |
| 9 | 2026-09-30 18:14Z to 23:48Z | MAP.10 | Draw the Measure distance path around obstacles | done in 7.22.0, PR #135 |
| 10 | 2026-09-24 01:32Z to 02:18Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 10 | 2026-09-24 01:57Z to 02:02Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 10 | 2026-09-24 02:25Z to 05:38Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 10 | 2026-09-30 16:44Z | MAP.40 | Keep three.js; record why | done, PR #153 (docs only, shipped with 7.36.0) |
| 10 | 2026-09-30 16:49Z to 18:09Z | MAP.39 | Smooth zooming | done in 7.32.0, PR #147 |
| 10 | 2026-09-30 18:14Z to 22:03Z | MAP.31 | Spiral arms stand out in the density shading | done in 7.9.0, PR #120 |
| 11 | 2026-09-24 01:32Z to 02:18Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 11 | 2026-09-24 01:57Z to 02:02Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 11 | 2026-09-30 16:44Z | MAP.1 | Galaxy Map follow-ups (edge cases) | done in 7.42.1, PR #168 |
| 11 | 2026-09-30 16:49Z to 18:09Z | MAP.40 | Keep three.js; record why | done, PR #153 (docs only, shipped with 7.36.0) |
| 11 | 2026-09-30 18:14Z to 22:03Z | MAP.32 | Scale readout in sectors, pc and ly | done in 7.9.0, PR #120 |
| 12 | 2026-09-24 01:32Z to 02:18Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 12 | 2026-09-24 01:57Z to 02:02Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 12 | 2026-09-30 16:44Z | MAP.41 | Remove the server's leftover density sampling | done in 7.9.0, PR #120 |
| 12 | 2026-09-30 16:49Z to 18:09Z | MAP.1 | Galaxy Map follow-ups (edge cases) | done in 7.42.1, PR #168 |
| 12 | 2026-09-30 18:14Z to 22:42Z | MAP.33 | Hybrid master-wedge slot rule (schema v35) | done in 7.13.0, PR #129 |
| 13 | 2026-09-24 01:32Z to 02:18Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 13 | 2026-09-30 16:44Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 13 | 2026-09-30 16:49Z to 18:09Z | MAP.41 | Remove the server's leftover density sampling | done in 7.9.0, PR #120 |
| 13 | 2026-09-30 18:14Z to 23:14Z | MAP.34 | Mega-blocks sized from the pixel scale | done in 7.17.0, PR #134 |
| 14 | 2026-09-24 01:32Z to 02:18Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 14 | 2026-09-30 16:44Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 14 | 2026-09-30 16:49Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 14 | 2026-09-30 16:51Z to 18:09Z | UX.10 | Timestamps in the viewer's own time zone | done in 7.21.0, PR #135 |
| 14 | 2026-09-30 18:14Z to 22:03Z | MAP.35 | Continuous blocks and a Slice control | done in 7.9.0, PR #120 |
| 15 | 2026-09-24 01:32Z to 02:18Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 15 | 2026-09-30 16:44Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 15 | 2026-09-30 16:49Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 15 | 2026-09-30 16:51Z to 18:09Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 15 | 2026-09-30 18:14Z to 2026-10-01 00:35Z | MAP.36 | One solid of blocks for filled and unfilled sectors | done in 7.25.0, PR #142 |
| 16 | 2026-09-30 16:44Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 16 | 2026-09-30 16:49Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 16 | 2026-09-30 16:51Z to 18:09Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 16 | 2026-09-30 18:14Z to 2026-10-01 00:35Z | MAP.38 | Block info on click | done in 7.25.0, PR #142 |
| 17 | 2026-09-30 16:44Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 17 | 2026-09-30 16:49Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 17 | 2026-09-30 16:51Z to 18:09Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 17 | 2026-09-30 18:14Z to 2026-10-01 01:44Z | MAP.39 | Smooth zooming | done in 7.32.0, PR #147 |
| 18 | 2026-09-30 16:44Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 18 | 2026-09-30 16:49Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 18 | 2026-09-30 16:51Z to 18:09Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 18 | 2026-09-30 18:14Z to 2026-10-01 02:31Z | MAP.40 | Keep three.js; record why | done, PR #153 (docs only, shipped with 7.36.0) |
| 19 | 2026-09-30 16:49Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 19 | 2026-09-30 16:51Z to 18:09Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 19 | 2026-09-30 18:14Z to 2026-10-01 04:16Z | MAP.1 | Galaxy Map follow-ups (edge cases) | done in 7.42.1, PR #168 |
| 20 | 2026-09-30 16:51Z to 18:09Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 20 | 2026-09-30 18:14Z to 22:03Z | MAP.41 | Remove the server's leftover density sampling | done in 7.9.0, PR #120 |
| 21 | 2026-09-30 18:14Z to 22:03Z | MAP.42 | Wedge lines from the center | done in 7.9.0, PR #120 |
| 22 | 2026-09-30 18:14Z to 23:48Z | UX.10 | Timestamps in the viewer's own time zone | done in 7.21.0, PR #135 |
| 23 | 2026-09-30 18:14Z to 2026-10-01 00:34Z | ADM.2 | Generate a column and a shell | done in 7.27.0, PR #143 |
| 24 | 2026-09-30 18:14Z to 2026-10-01 01:58Z | ADM.3 | Generate buttons on unfilled sectors (Sector Map, Galaxy Map) | done in 7.27.0 (PR #143) and 7.34.0 (PR #151) |
| 25 | 2026-09-30 18:14Z to 2026-10-01 05:05Z | UX.17 | A view that suits each phenomenon | done in 7.57.0, PR #178 |
| 26 | 2026-09-30 18:14Z to 2026-10-01 04:37Z | UX.18 | Show phenomena's octant and nearest systems | done: storage in 7.33.0 (PR #149), pages in 7.48.0 (PR #167) |
| 27 | 2026-09-30 18:14Z | GEN.6 | Finish the correlative update (galactic motion) | done in 7.37.0, PR #157 |
| 27 | 2026-09-30 18:39Z to 2026-10-01 03:53Z | GEN.10 | Generate nebulae and remnants with their stars, and map them | done in 7.30.0 (PR #144), 7.36.0 (PR #153) and 7.41.1 (PR #148) |
| 28 | 2026-09-30 18:14Z | NAV.1 | Courses in "bearing mark mark" on nested frames | done in 7.14.0, PR #130 (see note 4) |
| 28 | 2026-09-30 18:39Z to 23:32Z | GEN.11 | Class nebulae and remnants A-W | done in 7.19.0, PR #138 |
| 29 | 2026-09-30 18:14Z | NAV.2 | Warp and fold speeds | done in 7.8.0, PR #121 |
| 29 | 2026-09-30 18:39Z to 2026-10-01 00:35Z | GEN.12 | Record what sits inside a nebula | done in 7.24.0, PR #140 |
| 30 | 2026-09-30 18:14Z | DB.1 | Starbases, colonies and outposts in the database | done in 7.35.0, PR #152 |
| 30 | 2026-09-30 18:39Z to 2026-10-01 01:34Z | GEN.13 | Names that follow one standard | done in 7.31.0, PR #145 |
| 31 | 2026-09-30 18:14Z | UX.5 | Place facilities from the web interface | done in 7.47.0, PR #167 |
| 31 | 2026-09-30 18:39Z to 23:32Z | GEN.14 | Class asteroid fields | done in 7.19.0, PR #138 |
| 32 | 2026-09-30 18:14Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 32 | 2026-09-30 18:39Z to 2026-10-01 02:35Z | GEN.6 | Finish the correlative update (galactic motion) | done in 7.37.0, PR #157 |
| 33 | 2026-09-30 18:14Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 33 | 2026-09-30 18:39Z to 2026-10-01 02:57Z | NAV.1 | Courses in "bearing mark mark" on nested frames | done in 7.14.0, PR #130 (see note 4) |
| 34 | 2026-09-30 18:14Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 34 | 2026-09-30 18:39Z to 21:54Z | NAV.2 | Warp and fold speeds | done in 7.8.0, PR #121 |
| 35 | 2026-09-30 18:14Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 35 | 2026-09-30 18:39Z to 2026-10-01 02:24Z | DB.1 | Starbases, colonies and outposts in the database | done in 7.35.0, PR #152 |
| 36 | 2026-09-30 18:14Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 36 | 2026-09-30 18:39Z to 2026-10-01 04:37Z | UX.5 | Place facilities from the web interface | done in 7.47.0, PR #167 |
| 37 | 2026-09-30 18:14Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 37 | 2026-09-30 18:39Z to 2026-10-01 04:24Z | API.1 | Create a system inside an existing sector | done in 7.43.0, PR #170 |
| 38 | 2026-09-30 18:39Z to 2026-10-01 04:24Z | API.2 | Edit a system's generated content | done in 7.43.0, PR #170 |
| 39 | 2026-09-30 18:39Z to 18:41Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 39 | 2026-09-30 19:02Z to 20:27Z | SEC.3 | Seeded admin/password login claimable | done in 7.5.0, PR #112 |
| 39 | 2026-09-30 20:07Z to 22:53Z | SEC.16 | Hardening (HSTS, lock file, login backoff, input bounds) | done: HSTS in 7.5.0 (PR #112); rest as SEC.17 to SEC.19 |
| 39b | 2026-09-30 21:37Z to 22:27Z | SEC.18 | Upper bounds on admin generation inputs (cited as "39b") | done in 7.10.2, PR #118 (see note 8) |
| 39c | 2026-09-30 21:39Z to 21:54Z | SEC.19 | Hashed lock file for pip dependencies (cited as "39c") | done in 7.7.0, PR #119 (see note 8) |
| 39a | 2026-09-30 22:33Z to 22:51Z | SEC.17 | Per-username login backoff (cited as "39a") | done in 7.14.1, PR #131 (see note 8) |
| 40 | 2026-09-30 18:39Z to 18:41Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 40 | 2026-09-30 19:02Z to 20:27Z | SEC.4 | Web-user compromise can become root via the installer | done in 7.5.0, PR #112 |
| 40 | 2026-09-30 20:07Z to 23:25Z | GEN.15 | Moons orbit outside their planet's Hill sphere (bug) | done in 7.18.1, PR #137 |
| 41 | 2026-09-30 18:39Z to 18:41Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 41 | 2026-09-30 19:02Z to 20:27Z | SEC.5 | HTML pages have no rate limit | done in 7.5.0, PR #112 |
| 41 | 2026-09-30 20:07Z to 23:25Z | GEN.16 | Moons can orbit inside their planet (bug) | done in 7.18.1, PR #137 |
| 42 | 2026-09-30 18:39Z to 18:41Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 42 | 2026-09-30 19:02Z to 20:27Z | SEC.6 | /tmp fallback for jobs and tile cache can be hijacked | done in 7.5.0, PR #112 |
| 42 | 2026-09-30 20:07Z to 22:43Z | GEN.17 | A close binary's planets inside the binary (bug) | done in 7.13.1, PR #128 |
| 43 | 2026-09-30 19:02Z to 20:27Z | SEC.7 | Debug log is mode 0666 | done in 7.5.0, PR #112 |
| 43 | 2026-09-30 20:07Z to 23:09Z | GEN.18 | A planet's Hill sphere overlaps the belt inside it (bug) | done in 7.16.1, PR #133 |
| 44 | 2026-09-30 19:02Z to 20:27Z | SEC.8 | Login time reveals which usernames exist | done in 7.5.0, PR #112 |
| 44 | 2026-09-30 20:07Z to 22:08Z | GEN.19 | A binary's secondary outweighs its primary (bug) | done in 7.9.1, PR #123 |
| 45 | 2026-09-30 19:02Z to 20:27Z | SEC.9 | Changing credentials leaves other sessions logged in | done in 7.5.0, PR #112 |
| 45 | 2026-09-30 20:07Z to 21:53Z | GEN.20 | Sector growth ignores black holes and neutron stars (bug) | done in 7.6.1, PR #116 |
| 46 | 2026-09-30 19:02Z to 20:27Z | SEC.10 | Sector wiki link accepts any scheme | done in 7.5.0, PR #112 |
| 46 | 2026-09-30 20:07Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 46 | 2026-09-30 20:08Z to 23:48Z | UX.11 | Paginated list of every system | done in 7.20.0, PR #135 |
| 47 | 2026-09-30 19:02Z to 20:27Z | SEC.11 | /api/databases lists the control schema | done in 7.5.0, PR #112 |
| 47 | 2026-09-30 20:07Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 47 | 2026-09-30 20:08Z to 2026-10-01 00:34Z | MAP.12 | Arc-segment wireframe on the Sector Map | done in 7.29.1, PR #143 |
| 48 | 2026-09-30 19:02Z to 20:27Z | SEC.12 | Public endpoints return raw database errors | done in 7.5.0, PR #112 |
| 48 | 2026-09-30 20:07Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 48 | 2026-09-30 20:08Z to 22:36Z | UX.12 | System page: one ordered list of everything in orbit | done in 7.12.0, PR #126 |
| 49 | 2026-09-30 19:02Z to 20:27Z | SEC.13 | CSRF token not tied to the login session | done in 7.5.0, PR #112 |
| 49 | 2026-09-30 20:07Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 49 | 2026-09-30 20:08Z to 2026-10-01 04:37Z | MAP.4 | System Map names never overlap | done in 7.21.1, PR #135 (see note 3) |
| 50 | 2026-09-30 19:02Z to 20:27Z | SEC.14 | New API key's value rides in the flash cookie | done in 7.5.0, PR #112 |
| 50 | 2026-09-30 20:08Z to 20:48Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 50 | 2026-09-30 20:43Z to 2026-10-01 02:57Z | OPS.3 | PowerShell installers and macOS-safe bash scripts | done in 7.16.0, PR #125 (see note 4) |
| 51 | 2026-09-30 19:02Z to 20:27Z | SEC.15 | Nothing sets config.json's permissions | done in 7.5.0, PR #112 |
| 51 | 2026-09-30 20:08Z to 20:48Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 51 | 2026-09-30 20:43Z to 2026-10-01 04:37Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 52 | 2026-09-30 19:02Z to 20:27Z | SEC.16 | Hardening (HSTS, lock file, login backoff, input bounds) | done: HSTS in 7.5.0 (PR #112); rest as SEC.17 to SEC.19 |
| 52 | 2026-09-30 20:08Z to 20:48Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 52 | 2026-09-30 20:43Z to 2026-10-01 04:37Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 53 | 2026-09-30 19:02Z to 20:27Z | GEN.15 | Moons orbit outside their planet's Hill sphere (bug) | done in 7.18.1, PR #137 |
| 53 | 2026-09-30 20:08Z to 20:48Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 53 | 2026-09-30 20:43Z to 2026-10-01 04:37Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 54 | 2026-09-30 19:02Z to 20:27Z | GEN.16 | Moons can orbit inside their planet (bug) | done in 7.18.1, PR #137 |
| 54 | 2026-09-30 20:43Z to 2026-10-01 04:37Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 54 | 2026-09-30 20:48Z | OPS.4 | Generate page jobs on native Windows | done in 7.9.2, PR #124 |
| 55 | 2026-09-30 19:02Z to 20:27Z | GEN.17 | A close binary's planets inside the binary (bug) | done in 7.13.1, PR #128 |
| 55 | 2026-09-30 20:48Z to 22:12Z | OPS.4 | Generate page jobs on native Windows | done in 7.9.2, PR #124 |
| 55 | 2026-09-30 23:48Z to 2026-10-01 02:41Z | GEN.21 | Star population model: population ages at sector fill | done in 7.23.0 (PR #141) and 7.38.0 (PR #159) |
| 55 | 2026-10-01 00:07Z to 00:34Z | MAP.13 | Sector Map star dots sized to giants and white dwarfs | done in 7.29.2, PR #143 |
| 56 | 2026-09-30 19:02Z to 20:27Z | GEN.18 | A planet's Hill sphere overlaps the belt inside it (bug) | done in 7.16.1, PR #133 |
| 56 | 2026-09-30 23:48Z to 2026-10-01 02:41Z | GEN.22 | Pre-place bright stars at plan time | done in 7.38.0, PR #159 (uncertain, see note 2) |
| 56 | 2026-10-01 01:19Z to 04:37Z | UX.1 | Class reference pages | done in 7.46.0, PR #167 |
| 57 | 2026-09-30 19:02Z to 20:27Z | GEN.19 | A binary's secondary outweighs its primary (bug) | done in 7.9.1, PR #123 |
| 57 | 2026-10-01 01:15Z to 05:29Z | ADM.5 | Central validate module | done, PR #235 |
| 58 | 2026-09-30 19:02Z to 20:27Z | GEN.20 | Sector growth ignores black holes and neutron stars (bug) | done in 7.6.1, PR #116 |
| 58 | 2026-10-01 01:15Z to 05:29Z | ADM.6 | Override a planet's or moon's class | done, PR #260 |
| 59 | 2026-09-30 19:02Z to 19:17Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 59 | 2026-09-30 20:01Z to 20:27Z | UX.11 | Paginated list of every system | done in 7.20.0, PR #135 |
| 59 | 2026-10-01 01:15Z to 05:29Z | ADM.7 | Override a star | done, PR #260 |
| 60 | 2026-09-30 19:02Z to 19:17Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 60 | 2026-09-30 20:01Z to 20:27Z | MAP.12 | Arc-segment wireframe on the Sector Map | done in 7.29.1, PR #143 |
| 60 | 2026-10-01 01:15Z to 05:29Z | ADM.8 | Delete and regenerate buttons, sector down | done, PR #244 |
| 61 | 2026-09-30 19:02Z to 19:17Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 61 | 2026-09-30 20:01Z to 20:27Z | UX.12 | System page: one ordered list of everything in orbit | done in 7.12.0, PR #126 |
| 61 | 2026-10-01 01:15Z to 05:29Z | SEC.1 | Lock out an IP after failed logins | done, PR #220 |
| 62 | 2026-09-30 19:02Z to 19:17Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 62 | 2026-09-30 20:01Z to 20:27Z | MAP.4 | System Map names never overlap | done in 7.21.1, PR #135 (see note 3) |
| 62 | 2026-10-01 01:44Z to 05:29Z | UX.2 | Menus sized to what they hold | done, PR #528 |
| 63 | 2026-09-30 20:01Z to 20:27Z | POP.1 | Government ownership of systems | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| 63 | 2026-10-01 01:44Z to 05:05Z | MAP.3 | A bigger Galaxy Map with controls underneath | done in 7.55.0, PR #178 |
| 64 | 2026-09-30 20:01Z to 20:27Z | POP.2 | Names for dominant species on living worlds | done in 7.49.0, PR #169 |
| 64 | 2026-10-01 02:13Z to 05:29Z | USR.2 | Roles: user, admin, Owner | open |
| 64 | 2026-10-01 02:24Z to 02:26Z | MAP.28 | Nested ladder geometry (drill-down section 3) | done in 7.41.2, PR #160 |
| 65 | 2026-09-30 20:01Z to 20:27Z | POP.3 | Database of spacefaring species | done in 7.49.0, PR #169 |
| 65 | 2026-10-01 02:13Z to 05:29Z | USR.3 | SMTP settings | open |
| 65 | 2026-10-01 02:24Z to 02:26Z | MAP.29 | Stage contents API (drill-down section 7) | done in 7.41.3, PR #160 |
| 66 | 2026-09-30 20:01Z to 20:27Z | POP.4 | Younger and older civilizations | done in 7.49.0, PR #169 |
| 66 | 2026-10-01 02:13Z to 05:29Z | USR.4 | Invite-only sign-up | open |
| 66 | 2026-10-01 02:24Z to 02:26Z | MAP.16 | Drill-down stages | done in 7.44.0, PR #171 (bug MAP.17 fixed, PR #208) |
| 67 | 2026-10-01 02:13Z to 05:29Z | USR.5 | Email loop for passwords | open |
| 67 | 2026-10-01 02:24Z to 02:26Z | MAP.20 | Generate from the sector level | open (map buttons and radius dialog done in 7.53.0, PR #177) |
| 68 | 2026-10-01 02:13Z to 05:29Z | USR.6 | Owner transfer | open |
| 68 | 2026-10-01 02:24Z to 02:26Z | MAP.21 | Sector Map pick mode and Nav links | done in 7.58.0, PR #178 |
| 69 | 2026-10-01 02:13Z to 05:29Z | USR.7 | User-level interface with bookmarks | open |
| 69 | 2026-10-01 02:24Z to 02:26Z | MAP.22 | NAV page picks on the map | done, Bookmarks select on NAV, PR #234 |
| 70 | 2026-10-01 02:24Z to 02:26Z | MAP.23 | Bookmarks | done, per-browser bookmarks (static/bookmarks.js), PR #234 |
| 70 | 2026-10-01 02:27Z to 03:54Z | MAP.28 | Nested ladder geometry (drill-down section 3) | done in 7.41.2, PR #160 |
| 71 | 2026-10-01 02:24Z to 02:26Z | MAP.24 | Address bar | done in 7.50.0, PR #172 |
| 71 | 2026-10-01 02:27Z to 03:54Z | MAP.29 | Stage contents API (drill-down section 7) | done in 7.41.3, PR #160 |
| 72 | 2026-10-01 02:24Z to 02:26Z | MAP.25 | "Show on Galaxy Map" links | open |
| 72 | 2026-10-01 02:27Z to 04:33Z | MAP.16 | Drill-down stages | done in 7.44.0, PR #171 (bug MAP.17 fixed, PR #208) |
| 73 | 2026-10-01 02:24Z to 02:26Z | MAP.27 | NAV course on the Galaxy Map | done in 7.52.0, PR #176 |
| 73 | 2026-10-01 02:27Z to 05:29Z | MAP.20 | Generate from the sector level | done: map buttons and radius dialog in 7.53.0 (PR #177), block and layer generate after 7.58.2 (PR #182, #183) |
| 74 | 2026-10-01 02:27Z to 05:05Z | MAP.21 | Sector Map pick mode and Nav links | done in 7.58.0, PR #178 |
| 75 | 2026-10-01 02:27Z to 05:29Z | MAP.22 | NAV page picks on the map | done, Bookmarks select on NAV, PR #234 |
| 76 | 2026-10-01 02:27Z to 05:29Z | MAP.23 | Bookmarks | done, per-browser bookmarks (static/bookmarks.js), PR #234 |
| 77 | 2026-10-01 02:27Z to 04:41Z | MAP.24 | Address bar | done in 7.50.0, PR #172 |
| 78 | 2026-10-01 02:27Z to 05:29Z | MAP.25 | "Show on Galaxy Map" links | done after 7.58.2, PR #188 (bug MAP.26 fixed, PR #208) |
| 79 | 2026-10-01 02:27Z to 04:51Z | MAP.27 | NAV course on the Galaxy Map | done in 7.52.0, PR #176 |
| 80 | 2026-10-01 02:41Z to 05:29Z | DOC.1 | Number TODO items by category (this renumbering) | done in the docs-refresh PR (version-scheme questions moved to OPS.1) |
| 81 | 2026-10-01 02:51Z to 05:29Z | DOC.2 | Architecture document | done in the docs-refresh PR |
| 82 | 2026-10-01 02:51Z to 05:29Z | DOC.3 | Design documents current, with reasons | done in the docs-refresh PR |
| 83 | 2026-10-01 02:55Z to 05:29Z | VIEW.2 | Starmap seen from a planet | open |
| 84 | 2026-10-01 02:55Z to 05:29Z | VIEW.3 | Render the view as a PNG with constellations | open |
| 85 | 2026-10-01 02:55Z to 05:29Z | VIEW.4 | Constellation names in the name generator | open |
| 86 | 2026-10-01 03:15Z to 05:29Z | PERF.3 | Estimate size and time before bulk generation | done, PR #238 (stats in control schema v6) |
| 87 | 2026-10-01 03:26Z to 05:29Z | UX.3 | Warn visitors while a background job changes the galaxy | done, PR #2086 |
| 88 | 2026-10-01 03:26Z to 05:29Z | PERF.4 | Second progress bar for slow plan layers | done, PR #258 |
| 89 | 2026-10-01 03:36Z to 05:29Z | PERF.5 | Scatter bright stars in stages | done, PR #229 |
| 90 | 2026-10-01 03:46Z to 05:29Z | PERF.6 | Rate-limit SQL calls, do more per call | done: investigation, then PR #222, #223 and #225 (PERF.8 caps the writers) |
| 91 | 2026-10-01 03:46Z to 05:29Z | PERF.7 | Parallelize sector and system generation | done, PR #225 and #227 |
| 92 | 2026-10-01 03:46Z to 05:29Z | PERF.8 | Parallel background work queue in the API | done, PR #225 and #227 |
| 93 | 2026-10-01 04:50Z to 05:29Z | PERF.9 | Weight the bright-star ETA by the shape of the galaxy | done, PR #258 |
| 94 | 2026-10-01 04:58Z to 05:29Z | PERF.10 | Record generation speed across a log scale of densities | done, PR #238 |
| 95 | 2026-10-01 04:58Z to 05:29Z | PERF.11 | Store each sector's expected and actual density | open |
| 96 | 2026-10-01 05:15Z to 05:29Z | MAP.43 | Wedge lines run past the galaxy's edge (bug) | done, PR #201 |
| 97 | 2026-10-01 05:15Z to 05:29Z | MAP.47 | Bright stars vanish when zoomed out (bug) | done, PR #201 |
| 98 | 2026-10-01 05:15Z to 05:29Z | MAP.48 | Stars take a while to appear after a zoom (bug) | done, PR #201 |
| 99 | 2026-10-01 05:15Z to 05:29Z | MAP.37 | Generated systems are hard to find on the map (bug) | done, PR #201 |
| 100 | 2026-10-01 05:22Z to 05:29Z | MAP.17 | No free camera: drill down from a top-down view by wedge, slice and block (bug) | done, PR #208 |
| 101 | 2026-10-01 05:24Z to 05:29Z | MAP.26 | "Show on Galaxy Map" opens at the sector; map Back and Forward (bug) | done, PR #208 |
| 102 | 2026-10-01 05:27Z to 05:29Z | UX.13 | One meaningful-unit ladder for speeds | done, PR #234 |
| 103 | 2026-10-01 05:27Z to 05:29Z | UX.14 | One meaningful-unit ladder for time periods | done, PR #234 |
| 104 | 2026-10-01 05:40Z to 05:54Z | MAP.45 | Rogue planets (and maybe other objects) drawn outside the sector's wireframe (bug) | done, PR #200 |
| 105 | 2026-10-01 05:43Z to 05:54Z | UX.15 | Put an object's data beside its 3D render when there's room (bug) | done, PR #195 |
| 106 | 2026-10-01 05:43Z to 05:54Z | GEN.8 | Give rogue planets a planet class, with a rogue flag in the class constants | done, PR #245 |
| 107 | 2026-10-01 05:44Z to 05:54Z | MAP.46 | Rogue planets are hard to find on the Sector Map (bug) | done, PR #200 |
| 108 | 2026-10-01 05:44Z to 05:54Z | MAP.15 | Stars and glowing phenomena as points of light on the Sector Map | done, PR #234 |
| 109 | 2026-10-01 05:50Z to 05:56Z | MAP.30 | Slab list to the left of the map, and a 3:4 map | done (slab slider to the right of a 4:3 map), PR #234 |
| 110 | 2026-10-01 05:50Z to 05:56Z | MAP.44 | Wedge lines and ring circles run far past a zoomed-in block (bug) | done, PR #208 |
| 111 | 2026-10-01 05:50Z to 05:56Z | MAP.18 | The block under the pointer is too hard to see from above (bug) | done, PR #208 |

## Reverse lookup: new ID to old numbers

Parents marked "new parent" had no old number of their own.

| New ID | Title | Old numbers (date range, UTC) | Status |
|---|---|---|---|
| ADM.1 | Admin editing: overrides, delete, regenerate (new parent) | none | done (all subitems: PRs #235, #244, #260) |
| ADM.2 | Generate a column and a shell | 23 (2026-09-30 18:14Z to 2026-10-01 00:34Z) | done in 7.27.0, PR #143 |
| ADM.3 | Generate buttons on unfilled sectors (Sector Map, Galaxy Map) | 24 (2026-09-30 18:14Z to 2026-10-01 01:58Z) | done in 7.27.0 (PR #143) and 7.34.0 (PR #151) |
| ADM.4 | Collapsible Generate page sections; pick the center sector | none | done, PR #279 and #301 |
| ADM.5 | Central validate module | 57 (2026-10-01 01:15Z to 05:29Z) | done, PR #235 |
| ADM.6 | Override a planet's or moon's class | 58 (2026-10-01 01:15Z to 05:29Z) | done, PR #260 |
| ADM.7 | Override a star | 59 (2026-10-01 01:15Z to 05:29Z) | done, PR #260 |
| ADM.8 | Delete and regenerate buttons, sector down | 60 (2026-10-01 01:15Z to 05:29Z) | done, PR #244 |
| ADM.9 | "Place a facility": host by placement, log orbit slider, moving belt facilities (bug) | none | done, PR #211 |
| ADM.10 | Admin page to view and manage the work queue | none | done, PR #294 |
| ADM.11 | Jobs keep running after the browser closes | none | done, PR #302 |
| ADM.12 | Jobs as a tree, with timing for every node | none | done, PR #285 |
| ADM.13 | Incomplete uploads page | none | open |
| ADM.14 | Line up the Generate page's text boxes, not their headings (bug) | none | done, PR #544 |
| ADM.15 | Change the worker count from the Queue page, with a "Ludicrous Speed" mode | none | done, PR #1506 |
| ADM.16 | Prevalence controls on the Generate page | none | done, PR #506 |
| ADM.17 | The Generate page shows the galaxy's seed and version | none | dropped (Boss, 2026-10-09 20:42Z) |
| ADM.18 | The galaxy's creation settings saved as a JSON file, downloadable from the Admin dashboard | none | done, PR #816 |
| ADM.19 | The Admin dashboard lists the 18 settings backups for download | none | dropped (Boss, 2026-10-09 20:42Z) |
| ADM.20 | A "merge now" button on the Admin dashboard (low priority) | none | dropped (Boss, 2026-10-09 20:42Z) |
| ADM.21 | Input validation on Pydantic models | none | done, PR #748 |
| ADM.22 | Job logs streamed over SSE into Xterm.js, with native progress bars | none | done, PR #551 |
| ADM.23 | Log output wraps with hard line breaks (bug) | none | done, PR #508 |
| ADM.24 | A failed action's log closes before it can be read (bug) | none | done, PR #560 |
| ADM.25 | Error tracebacks don't reach the console and the web log window (bug) | none | done, PR #560 |
| ADM.26 | The bright-star backfill shows no progress bar on the web (bug) | none | done, PR #560 |
| ADM.27 | Changing a planet's class doesn't regenerate its surface conditions (bug) | none | done, PR #448 |
| ADM.28 | A simpler Generate page: layer specs, a Customize window and plain controls | none | done, PR #991 |
| ADM.29 | Fill a span of layers, rings or columns | none | done, PR #926 |
| ADM.30 | Radial generation: a cylinder of N sectors around a point | none | done, PR #934 |
| ADM.31 | Every generate action offers to show what it made on the Galaxy Map | none | done, PR #976 |
| ADM.32 | Add a star system to a sector: at the emptiest spot, at given coordinates, or at random outside every Hill sphere | none | open |
| ADM.33 | The owner can override "no room" warnings and generate anyway | none | done, PR #476 |
| ADM.34 | One admin menu per screen, holding only that screen's actions | none | done, PR #562 |
| ADM.35 | Full control from every screen: edit anything, regenerate with every input, backfill or erase what is in view | none | dropped, folded into ADM.57 |
| ADM.36 | Change an object's trajectory vector | none | open |
| ADM.37 | The Generate page's prevalence fields show "0% change" instead of each feature's real share (bug) | none | done, PR #514 |
| ADM.38 | Worker exceptions fail on Python 3.9 because _picklable_error calls Exception.add_note, which needs 3.11 (bug) | none | done, PR #627 |
| ADM.39 | Running queue jobs show an ETA (bug) | none | done, PR #800 |
| ADM.40 | The Generate page stops reporting a lost connection (bug) | none | done, PR #800 |
| ADM.41 | Every job is easy to find and cancel in the web queue, and past jobs are paginated and clean (bug) | none | done, PR #800 |
| ADM.42 | One settings model describes every config.json option | none | done, PR #912 |
| ADM.43 | A full configuration page under Admin | none | done, PR #1921 |
| ADM.44 | Web, Open Graph and SEO settings | none | done, PR #1921 |
| ADM.45 | Prevalence fields take the override share directly and must total 100% | none | done, PR #991 |
| ADM.46 | Generate page: a progress line and per-layer counts instead of one line per sector | none | dropped |
| ADM.47 | Generating a neighbourhood from the Generate page shows no per-sector stats and looks slow or silent (bug) | none | done, PR #846 |
| ADM.48 | Two test_api_auth_sweep tests fail: /admin/stats/galaxy-settings/<name> answers 302, not 403, to an unauthorised caller (bug) | none | done, PR #863 |
| ADM.49 | Galaxy shape density settings: the user changes the density range of the spiral arms, the inter-arm space, the core and the bulge | none | done, PR #1116 |
| ADM.50 | Remove the galaxy settings files and everything around them; keep only an internal record of the current galaxy | none | done, PR #1896 |
| ADM.51 | Regenerating with a class the object cannot support asks to confirm, then does it (bug) | none | done, PR #1374 |
| ADM.52 | A star system editor: plan a system as a 2D diagram or from the command line | none | open |
| ADM.53 | Admin login returns an error 500 when another job holds the row it updates, and slow pages time out (bug) | none | done, PR #1318 |
| ADM.54 | A Redis health check on the admin page: answering, append-only file on, memory policy, memory used, last save, worker count (optional) | none | done, PR #1401 |
| ADM.55 | Admin usability audit: walk every admin page and task, rank what is hard to use, and propose one layout | none | done, PR #2498 |
| ADM.56 | Streamline and fix the admin pages from the audit: one admin shell, one navigation and one pattern for tables, forms, confirmations and job logs | none | done, PR #2498 |
| ADM.57 | Headline of 8.6: edit everything, the admin can change anything and the world adjusts after the admin approves a generation plan | none | open |
| ADM.58 | Change plan engine: operations, the effect diff and the plan states, as a library | none | done, PR #3677 |
| ADM.59 | Change plan store: save, load and list plans, and mark them stale | none | open |
| ADM.60 | Apply, undo and audit a plan: one job, one activity-log entry per operation | none | open |
| ADM.61 | Edits survive repair and regeneration: replay the journal after a sector is rebuilt from its seed or from parity | none | open |
| ADM.62 | Aspect catalogue for systems, stars, planets, moons and belts: every stored field and every generation input, with how they depend on each other | none | open |
| ADM.63 | Aspect catalogue for phenomena: black holes, neutron stars, nebulae, remnants, rogue planets, comets, asteroid fields and quasars | none | dropped, folded into ADM.62 |
| ADM.64 | Keep-or-regenerate resolution: from the admin's marks to the exact set of aspects redrawn | none | open |
| ADM.65 | Locks: keep marks that stay on an object or one of its aspects, shown on the pages and honoured by every plan | none | open |
| ADM.66 | Plan approval screen: every operation with its before and after, approve, reject one, or cancel | none | open |
| ADM.67 | Plan diagram: the system before and after as the 2D diagram, and the sector with moved stars marked | none | open |
| ADM.68 | Plan history: every plan with who asked, approved, applied and undid it, and an undo button | none | open |
| ADM.69 | Keep-or-regenerate matrix: the one screen component every regen screen uses | none | open |
| ADM.70 | Specification form: "regenerate to this specification" built from the aspect catalogue and the system generator options | none | open |
| ADM.71 | Move a star system or phenomenon within its sector or to another sector, as a plan | none | open |
| ADM.72 | Edit a body's orbit: distance, eccentricity, inclination and angles, with its moons following, as a plan | none | open |
| ADM.73 | Density overrides for any region: store them, show them, and apply them to later fills | none | merged into MAP.218 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| ADM.74 | Adjust the world to a density change: a plan that adds or removes systems so a region matches its new density | none | open |
| ADM.75 | Rearrange a system around a change to a planet, moon or belt: the plan that fewest changes make valid again | none | open |
| ADM.76 | Rearrange a system around a change to a star: class, mass, luminosity or companions | none | open |
| ADM.77 | Regenerate a planet, moon or belt to a specification, with a keep set, rearranging the system if it must | none | open |
| ADM.78 | Regenerate a star or a whole system to a specification, with a keep set | none | dropped, folded into ADM.77 |
| ADM.79 | Regenerate a phenomenon to a specification, with a keep set | none | dropped, folded into ADM.77 |
| ADM.80 | Regenerate a sector or a region keeping chosen aspects: locked objects, positions, names | none | open |
| ADM.81 | Edit any stored field of any object as a plan: one generic editor driven by the aspect catalogue | none | open |
| ADM.82 | Unit finalizer: validate a system or sector, write it in one transaction, correct only a clashing name and derived columns, or reject with reasons | none | open |
| ADM.83 | Settings writer: validate, write and back up the user's config.json, with an audit row per change | none | done, PR #1857 |
| ADM.84 | Settings page under Admin: every option with its help, edit, validate and save, with a diff before saving | none | done, PR #1875 |
| ADM.85 | Settings backups, restore, import and export on the settings page | none | done, PR #1905 |
| ADM.86 | Owner-tier settings: Owner-only options behind a recent-password prompt | none | done, PR #3083 |
| ADM.87 | Backup archive: one bz2 tarball per backup holding the settings, the control database and the parity data as parts, with retention and restore of the whole or one part | none | done, PR #1857 |
| ADM.88 | Control database backup part: a dump of the planetgen_control schema (admin logins, API keys, run records) in the backup archive | none | open |
| ADM.89 | Control database restore: load a backed-up planetgen_control into a scratch schema, check it, then replace the live schema, from the command and from the settings page | none | open |
| ADM.90 | Database health and repair page: run the check, see damaged and unprotected sectors, repair from the live parity or from an archive, restore parts, as a queue job | none | open |
| ADM.91 | Backups and repair, target 8.9: one bz2 archive of the settings, the control database and the parity data, and the ways to use it (restore the control database, restore parity, repair the galaxy, the repair page) | none | open |
| ADM.92 | Admin shell: one layout, one navigation and the shared table, form, confirmation and job-log components | none | done, PR #2494 |
| ADM.93 | Move every existing admin page onto the shell and fix the defects the audit ranks above its line | none | done, PR #2494 |
| ADM.94 | Density override store and the fill read: set, undo and combine overrides for any region, and have later fills use them | none | open |
| ADM.95 | A remote run is a job: it shows in the job tree and the job page with its progress and report | none | open |
| ADM.96 | One configuration file: the user's own config.json holds every setting, and the settings.json overlay goes | none | done, PR #1857 |
| ADM.97 | The settings page can show a number as a slider: the cache size is the first one | none | done, PR #2456 |
| ADM.98 | Admin control suite research: how to pack many options into one quiet interface (admin pages, the Generate suite and the settings), a report and decision cards before anything is built | none | done, PR #2411 |
| ADM.99 | Generate suite redesign: the Generate page rebuilt inside the admin control suite so a long list of options is easy to use | none | done, PR #2498 |
| ADM.100 | Settings page redesign: plain-language groups and descriptions, and settings that cannot be changed hidden by a toggle that is on by default | none | done, PR #2456 |
| ADM.101 | Settings: words for every option: label, one-line summary, group, control and advanced flag in the settings model | none | done, PR #2411 |
| ADM.102 | Settings: view classes: editable, owner, server and overridden, with the reason an option is fixed | none | done, PR #2456 |
| ADM.103 | Settings: the new page: grouped rows, a left rail, search, a switch that shows settings that cannot be changed (off by default), a sticky save bar, per-row reset and Details | none | done, PR #2456 |
| ADM.104 | Settings: controls: switch, slider with a number box, duration, rate limit, chips and colour picker | none | done, PR #2456 |
| ADM.105 | Settings: the review page in plain language: 'Cache size: 1,024 MB to 2,048 MB', the restart list and the overridden list | none | done, PR #2456 |
| ADM.106 | Settings: the server-files disclosure and the overridden-option badge | none | done, PR #2456 |
| ADM.107 | Generate: the frame: status strip, pinned current-job panel (idle shows the last result), History tab and the Work Queue link | none | done, PR #2494 |
| ADM.108 | Generate: the task flow engine: a Start screen with six cards, a step rail, the draft carried in the URL, a Review step with the estimate, summary and command line, and Run | none | done, PR #2494 |
| ADM.109 | Generate: the Add sectors task: two choices, the four-tab place picker and how-big with a live count | none | done, PR #2494 |
| ADM.110 | Generate: the Start a new galaxy task: seed-decides shape fields, the first neighbourhood and a typed confirmation | none | done, PR #2498 |
| ADM.111 | Generate: the Scatter task: rebuild, redo some, add a dimmer step, with one Advanced block of scatter limits | none | done, PR #2498 |
| ADM.112 | Generate: prevalence, star mix and overrides as one shared Advanced block, rendered once | none | done, PR #2498 |
| ADM.113 | Generate: the one-off system on the frame, with tri-state rows as segmented controls | none | done, PR #2494 |
| ADM.114 | Generate: the Check and Wipe tasks and the History tab | none | done, PR #2498 |
| ADM.115 | Generate: Run again from History | none | done, PR #2494 |
| ADM.116 | Generate: remove the old Generate page pieces and update docs/reference/html-interface.md and the architecture table | none | done, PR #2498 |
| ADM.117 | Generate: browser tests for every task end to end, in both themes, without script and at phone width | none | done, PR #2498 |
| ADM.118 | Admin registry: pages, tasks and settings declare label, summary, keywords, role, danger level and URL, and the rail, hub and search read it | none | done, PR #2494 |
| ADM.119 | Job strip on every admin page: a thin strip that shows a running job, Cancel and the log | none | done, PR #2494 |
| ADM.120 | Command palette and /admin/search: server search over the registry, Ctrl+K and /, results for pages, tasks, settings, jobs and sectors | none | done, PR #2494 |
| ADM.121 | Typed commands that open a task's Review step pre-filled and never run by themselves | none | done, PR #2494 |
| ADM.122 | Admin keyboard set and a help overlay | none | done, PR #2494 |
| ADM.123 | Queue one next job: a single next slot that starts when the running job ends, with Cancel, shown in the job strip and History | none | done, PR #2494 |
| ADM.124 | Generate: the shape dials panel, built from the lever table: five dials of sliders with Auto, the pinned-versus-drawn read-out, any-two-of-three for mass, size and density, and the Shape dropdown | none | done, PR #2494 |
| ADM.125 | Generate: named recipes saved per admin in the control database | none | done, PR #2646 |
| ADM.126 | Generate: a live 'how big' count while typing a command or filling the form | none | done, PR #2677 |
| ADM.127 | Generate form for a new galaxy: tighter star brightness section, sliders above their boxes, a box that invokes no scatters, one degrees on arm pitch, Edge as one typed value with units (bug) | none | done, PR #2608 |
| ADM.128 | The admin one-off system page and the API schema offer the star count and the cap (stars and max_stars) | none | done (retired in the TODO docs pass of 2026-11-29) |
| ADM.129 | Admin page buttons that start the habitability re-score and the map luminosity fill through the queue | none | done, PR #3181 |
| ADM.130 | Aspects for civilizations: species, nations, cities, ports and stations in the aspect catalogue, with keep marks and locks | none | open |
| ADM.131 | Editable civilizations: edit a species, rename or split a nation, move a city, transfer a city between nations, set the dominant nation and place or remove a port, as approved plans | none | open |
| ADM.132 | After an admin edit of a planet or moon, its habitability, Suitability and life scores are recomputed, and a test proves it (check) (bug) | none | done, PR #3268 |
| ADM.133 | Admin edits of resource locations: change a belt, field or body's resource grades and scores as an aspect of the edit-everything plan, with a lock so regeneration keeps them | none | open |
| ADM.134 | /admin/queue/<run_id>/log answers 302 to a visitor, but the auth sweep expects 403 for a json_only view: test_admin_pages_send_an_admin_on_seeded_credentials_to_account and test_admin_pages_send_anonymous_visitors_to_login fail on clean main (bug) | none | done, already fixed on main (admin_queue_log aborts 403 for a visitor; Lane 15 confirmed, no change) |
| ADM.135 | The data check in front of a Generate job no longer fails because another check holds the check place, and a refusal names the run that holds it (bug) | none | done, PR #4675 |
| ADM.136 | A New galaxy job stalls waiting on a generation run started by another process, and the holder is not identified (bug) | none | done, PR #5511 |
| ADM.137 | Plan operations crash: admin/plans.py calls stabilize_star_system with a pinned keyword it no longer accepts, so 14 test_plans tests fail (bug) | none | done, PR #4723 |
| ADM.138 | The political step skips locked polities, nations and cities and shows the lock in the editors; releasing a lock lets the step move it again | none | dropped, folded into POP.48 |
| ADM.139 | In the admin console, an option to look at and reset manually edited items that were generated (8.2) | none | open |
| ADM.140 | A button on the admin Config page that updates config.json to every property the current version needs, keeping the site's existing values | none | done, PR #5620 |
| API.1 | Create a system inside an existing sector | 10 (2026-09-24 01:32Z to 02:18Z); 7 (2026-09-24 01:57Z to 02:02Z); 5 (2026-09-24 02:25Z to 05:38Z); 4 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 13 (2026-09-30 16:44Z); 14 (2026-09-30 16:49Z); 15 (2026-09-30 16:51Z to 18:09Z); 32 (2026-09-30 18:14Z); 37 (2026-09-30 18:39Z to 2026-10-01 04:24Z) | done in 7.43.0, PR #170 |
| API.2 | Edit a system's generated content | 11 (2026-09-24 01:32Z to 02:18Z); 8 (2026-09-24 01:57Z to 02:02Z); 6 (2026-09-24 02:25Z to 05:38Z); 5 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 14 (2026-09-30 16:44Z); 15 (2026-09-30 16:49Z); 16 (2026-09-30 16:51Z to 18:09Z); 33 (2026-09-30 18:14Z); 38 (2026-09-30 18:39Z to 2026-10-01 04:24Z) | done in 7.43.0, PR #170 |
| API.3 | Remote generate: generate on a local machine, upload through the API | none | open |
| API.4 | API compatibility data in the docs | none | done, PR #3543 |
| API.5 | API version and compatibility checking | none | open |
| API.6 | User-level API keys, owned by the account that created them, that can read but not upload | none | open |
| API.7 | Investigate and plan upload limits | none | done, PR #1849 |
| API.8 | Verify uploaded data before it is finalized | none | open |
| API.9 | Key scopes | none | done, PR #1033 |
| API.10 | Reservations: claimed sectors and id blocks per run | none | open |
| API.11 | Staging tables | none | open |
| API.12 | The download: seed, skeleton and name state | none | open |
| API.13 | Generation without a database | none | open |
| API.14 | Upload routes, compressed, in batches | none | open |
| API.15 | Log every API call with its user, how it came in, and its HTTP response code | none | done, PR #3136 |
| API.16 | The API reports the galaxy's seed, version and run history | none | dropped (Boss, 2026-10-09 20:42Z) |
| API.17 | Remote generation reproduces what the server would make | none | open (8.9, restored to TODO.md 2026-12-23) |
| API.18 | Generate by recipe: JSON for sectors, systems, planets, moons and phenomena | none | open |
| API.19 | Galaxy-scale recipes: build a whole galaxy, piece by piece, from JSON | none | open |
| API.20 | `require_json_body` returns 500 for a deeply nested JSON body (bug) | none | done, PR #865 |
| API.21 | Flask-Limiter puts `Retry-After` on successful responses (bug) | none | done, PR #865 |
| API.22 | An API version number: one sequential integer, shown in admin and in the status response | none | done, PR #1119 |
| API.23 | The object ID as the public reference: pages, URLs, the API, wiki links and objectref use it in place of row ids | none | done, PR #1133 |
| API.24 | GET /api/sectors/<id>/gravity: the per-zone gravity grid as JSON | none | done, PR #5266 |
| API.25 | A structured description endpoint, and Markdown and wikitext on request only | none | done, PR #1527 |
| API.26 | Bump API_VERSION for the shell, band and wedge sector address | none | done, PR #3047 |
| API.27 | A read-only profile lookup for any address in the reach, so an uncharted sector can be previewed | none | done, PR #1919 |
| API.28 | Recipe schema and runner: a recipe fixes, ranges or randomises any aspect, and a library turns it into objects | none | open |
| API.29 | Upload spool and unit states: received batches on disk, units assembled at seal, finalize as a queue job | none | open |
| API.30 | generate.py --remote: the client driver for sector and galaxy runs | none | open |
| API.31 | Every outgoing web request sends a standard User-Agent with the software, its version and the API version | none | done, PR #3047 |
| API.32 | test_fuzz_web_routes fails on a machine that has a real database named planetgen_control: every galaxy route answers 500 for db=planetgen_control (bug) | none | done, PR #2659 |
| API.33 | API field descriptions, the help pages and the CLI output: every number states its unit (scan) (bug) | none | dropped, folded into DOC.15 |
| API.34 | API and remote uploads carry resource locations: the resource fields are in the API, and an uploaded galaxy is checked for them | none | open |
| API.35 | Region names on the wire: a name on charted nodes and the stage and node endpoints, galaxy-map-wire-format.md (regions chain, step 2) | none | done, PR #3396 |
| API.36 | Optional: a region_names search table and a "Go to" box, refilled when the naming key changes (regions chain, step 6) | none | open |
| API.37 | API fields for the life class: life_class, variant, best, best score, per-class scores and the animal grade, with an API version bump | none | done, PR #3871 |
| API.38 | API and search for local names: name is the local name, a new sector field carries the place, a typed name returns every match with its sector, an ID typed in full still opens its object | none | done (retired in the TODO docs pass of 2026-11-29) |
| API.39 | /api/galaxy/nodes lists marked systems by row id, so "View system" says "no system with ID 345604" (bug) | none | done, PR #4975 |
| API.40 | Audit every link to a system or body page for row ids that should be object IDs | none | done, PR #4975 |
| API.41 | Headline of 8.9: remote build: build a galaxy on a local machine, upload it and have the server verify it, with backups and repair as the second feature | none | open |
| API.42 | Fictional materials part 6: read routes for a galaxy's fiction settings and the galaxy page line | DB.116 | open |
| API.47 | The linked-sites list for the third project: each linked site has a kind (wiki, surface later) and the body page shows each kind in its own labelled block | API.45 | open |
| API.48 | API routes use ApiError and shared helpers instead of hand-built 404s and repeated paging | none | done (PR 6893, Lane 14, merged 12:45 PM EST 11-16: thirty hand-built error returns are ApiError, one helper each for the paging past-the-end answer and the after cursor, facility_list reads through _int_arg; response bodies unchanged) |
| API.49 | Default system settings as a JSON file format: the inputs a user can set when a system is created (for example the kind of star to look for) | ADM.155 | open |
| API.50 | Default planet settings as a JSON file format: the inputs a user can set for the planets of a created system | API.49 | open |
| API.51 | The life-air API and the page chart read the stored air history, every gas | GEN.1745 | done (PR 7345, Lane 16, merged 2:24 AM EST 11-21) |
| API.46 | GET /api/objects/<ref>/linked-pages: the wiki pages about an object, asked of the wiki lazily and returned short | API.45 | open |
| API.45 | The lookup client: one place that knows the contract GET <site>/api/v1/links?ref=..., with timeout, Redis cache, negative cache, breaker and a batch call | ADM.153 | open |
| API.44 | The short address /o/<Object ID> that finds the kind and redirects, and one stable answer from /api/objects/<ref> that tells 'no longer charted' from 'wrong map'; check the anonymous read rule | none | open |
| API.43 | A galaxy key and the site identity call: a short key made from the galaxy seed and the ID layout, stored with the galaxy and never changeable by hand, and GET /api/site returning it with the base address and API version | none | open |
| API.52 | (bug) _resolved_ref's 400 example id | none | open (unassigned, was bug hunt) |
| API.53 | (bug) A facility PATCH with a null name answers 500 | none | open (unassigned, was bug hunt) |
| API.54 | (bug) A name clash answers 409 for every unique-name table | none | open (unassigned, was bug hunt) |
| API.55 | (bug) Sector routes check unique names and collapse whitespace | none | open (unassigned, was bug hunt) |
| API.56 | (bug) The star change route chooses 409 or 400 by typed errors | none | open (unassigned, was bug hunt) |
| API.57 | (bug) apiclient's population compat path is removed | none | done (PR 7732, 2026-12-09) |
| API.58 | (bug) The adjusted course speaks printed ids | none | done (PR 7732, 2026-12-09) |
| API.59 | (bug) apiclient errors share one base | none | done (PR 7684, 2026-12-02) |
| API.60 | (bug) The nearest dense-core refusal message is circular and drops smaller-rung rows | none | open (unassigned, was bug hunt) |
| API.61 | (bug) The sky route keeps the lowest ids, not the brightest | none | open (unassigned) |
| API.62 | (bug) A polity's systems list sorts by name when order alone is given | none | open (unassigned) |
| DB.1 | Starbases, colonies and outposts in the database | 30 (2026-09-30 18:14Z); 35 (2026-09-30 18:39Z to 2026-10-01 02:24Z) | done in 7.35.0, PR #152 |
| DB.2 | Asteroid field and comet composition rows are written but never read (bug) | none | done, PR #347 |
| DB.3 | resetDb while another process holds id blocks can duplicate primary keys (bug) | none | done, PR #347 |
| DB.4 | A database with an emptied schema_migrations table is treated as current (bug) | none | done, PR #342 |
| DB.5 | Several first connections to an empty database race to create the schema (bug) | none | done, PR #342 |
| DB.6 | Store the galaxy's 128-bit seed, the version that made it, and every generation run | none | done, PR #387 |
| DB.7 | The version that generated each sector, and a warning for mixed-version galaxies | none | done, PR #813 |
| DB.8 | Check a galaxy database and say whether it is damaged | none | done, PR #893 |
| DB.9 | Repair a damaged galaxy database from a parity file | none | done, PR #3460 |
| DB.10 | Repair reads the newest settings JSON and the pending deltas | none | dropped (Boss, 2026-10-09 20:42Z) |
| DB.11 | The database layer and migrations on SQLAlchemy and Alembic | none | done, PR #751 |
| DB.12 | MariaDB reads a stored -0.0 back as +0.0 (bug) | none | done, PR #442 |
| DB.13 | Every stored value in its own column, not in JSON blocks, and indexed for search | none | done, PR #766 |
| DB.14 | Sector stats keep the raw star statistics (mean age, summed luminosity, star count) and no baked color | none | done, PR #556 |
| DB.15 | A migration progress bar with the time remaining | none | done, PR #924 |
| DB.16 | Store the generator epoch and run id on each sector instead of four version text columns | none | done, PR #2522 |
| DB.17 | Repair by regenerating a damaged sector from its seed when parity cannot rebuild it | none | done (retired in the TODO docs pass of 2026-11-29) |
| DB.18 | Migration helpers for slow DDL: online indexes, instant columns and batched updates | none | done, PR #1901 |
| DB.19 | Compact or derive phenomenon rows (needed only if the mass cut is lowered to 10 solar masses or less) | none | closed, not needed at the 20 solar mass cut (PR #866); reopen if the cut is lowered to 10 solar masses or less |
| DB.20 | Object IDs in the schema: uid becomes BINARY(10), unique on its own, plus an id_counters table | none | done, PR #1055 |
| DB.21 | A deep pass for the database check: validate every star system, with the estimated time shown first | none | done, PR #1082 |
| DB.22 | Sectors saved by hand without a grid address have no stored object ID until they are saved again (bug) | none | done, PR #1127 |
| DB.23 | Store a "map luminosity" for phenomena that are faint but massive (Alembic migration) | none | done, PR #1365 |
| DB.24 | The nebula_field table: one row per field nebula cloud, built at plan time (Alembic migration) | none | done, PR #1317 |
| DB.25 | A per-level aggregate table for the 3-ary block ladder so a Galaxy Map window needs one query (Alembic migration) | none | done, PR #1376 |
| DB.26 | One migration for the habitability columns: flux variation and the air, water and suitability ratings | none | done, PR #1423 |
| DB.27 | One migration for the species tech-level columns: six indices, tech level and tech source | none | done, PR #1446 |
| DB.28 | One migration for the facility type tables and the new facility columns | none | done, PR #1476 |
| DB.29 | update.sh and every database migration refuse to start while jobs are active, unless --yes is passed or the user confirms cancelling them | none | done, PR #3645 |
| DB.30 | One migration for the per-species environment limits | none | done, PR #2520 |
| DB.31 | Store structure, not prose, for life and flavour | none | done, PR #2206 |
| DB.32 | Schema: rename ring, layer and slot to shell, band and wedge, and convert the existing galaxy in place without moving anything | none | done, PR #1607 |
| DB.33 | MySQL 8.0.46 reflects the foreign keys fk_facilities_type and fk_facility_field_values_field as RESTRICT, so check-db calls a healthy database damaged (bug) | none | done, PR #2436 |
| DB.34 | Cell key and covering index on every table that holds a position, in the shared 0093 migration | none | done, PR #1757 |
| DB.35 | Scatter rows keep their address columns and gain the point columns and the cell key | none | done, PR #1757 |
| DB.36 | Tables for change plans, their operations and the edit journal (migration only) | none | done, PR #2523 |
| DB.37 | Lock marks table (migration only) | none | done, PR #2524 |
| DB.38 | Region density overrides table (migration only) | none | done, PR #2525 |
| DB.39 | Edit request support tables (migration only): request comments and notification records | none | done, PR #2527 |
| DB.40 | Parity data backup part: the parity file of the DB repair copied into the backup archive | none | done, PR #5190 |
| DB.41 | Parity data restore: put a backed-up parity file back and check it against the database | none | done, PR #5190 |
| DB.42 | Repair the galaxy from an archive: `repair-db --from-archive` uses the parity part of a backup when the live parity file is missing or damaged | none | open |
| DB.43 | Reed-Solomon codec in the standard library: planetgen/util/rscodec.py | none | done, PR #2423 |
| DB.44 | Migration only: the sector storage checksum and the parity dirty flag | none | done, PR #2420 |
| DB.45 | Storage checksum and the dirty flag: the export, the checksum and every writer | none | done, PR #3414 |
| DB.46 | The parity file: groups, records, a delta update on every save and the stale-record rule | none | done, PR #3451 |
| DB.47 | planetgen repair-db: rebuild damaged sectors from the parity file | none | done, PR #3456 |
| DB.48 | repair-db: rebuild the table when a clustered-index page is unreadable | none | done, PR #3460 |
| DB.49 | Migration only: the leaf digest column and the shell-band tree table | none | done, PR #2521 |
| DB.50 | Migration only: structure columns for life and flavour | none | done, PR #2206 |
| DB.51 | Generation stores structure, not prose; the readers and the string searches go | none | done, PR #2206 |
| DB.52 | Migration only: drop the prose columns and tables | none | done, PR #2206 |
| DB.53 | Built-system star storage: the orbit_nodes table, stars.parent_node_id, planets.host_node_id, the catalogue columns and the disk descriptor (one Lane 11 revision) | none | done, PR #1952 |
| DB.54 | The three scatter-limit settings as galaxy_shape columns: core luminosity floor, core mass limit and halo luminosity floor | none | done, PR #1887 |
| DB.55 | One additive migration for the 8.3 schema: point columns for every kind, heaviest object per sector, asteroid-field provenance | none | done, PR #1952 |
| DB.56 | The orbital_events table (migration only): collision outcomes, mergers, splits, ejections, captures, unbinds and warnings | none | done, PR #2505 |
| DB.57 | The update records what it moved: a replace-each-run table of previous and new positions | none | open |
| DB.58 | Control-schema revision for accounts: role, email and status, the single-Owner index, account_tokens and invite_uses | none | done, PR #2536 |
| DB.59 | Nebula age and ionizing rate, and remnant age, stored | none | done, already built (v87, DB.26 and GEN.150), found by Lane 12 2026-10-16 6:05 PM EDT |
| DB.60 | Migration: record the density multiplier used on each filled sector (migration only) | none | done, PR #2526 |
| DB.61 | Migration: unnamed clusters and a star-to-cluster parent link (migration only) | none | done, PR #2528 |
| DB.62 | Upload bookkeeping tables in the control database (migration only) | none | done, PR #2537 |
| DB.63 | Table for ships and stations, user-owned or generated (migration only) | none | done, PR #2530 |
| DB.64 | Table for stored constellations (migration only) | none | done, PR #2529 |
| DB.65 | Clamp the cell key index at 2^21-1 in `cellkey.py` (`cell_index`, `cell_keys`) and in the SQL expression the migration generates | none | done, PR #2025 |
| DB.66 | The shape row carries the galaxy family and one column per density component, as a migration only | none | done, PR #2439 |
| DB.67 | Planets and moons store the albedo, the greenhouse multiplier and the molar density they were built with | none | done, PR #3474 |
| DB.68 | Planets and moons store the ozone column and the haze, dust and cloud optical depths | none | done, PR #2856 |
| DB.69 | Planets and moons store the composition fractions | none | done, PR #2751 |
| DB.70 | Planets, moons and small bodies store the surface and small-body composition shares | none | done, PR #3920 |
| DB.71 | Planets and moons store the partial pressures of the added gases, not only the ten stored today | none | done, PR #3110 |
| DB.72 | The scatter tables hold band_index as SMALLINT, which overflows from shell 20,861 outward, so the whole-sphere scatter stops at 97 percent (bug) | none | done, PR #2060 |
| DB.73 | Storage for one orbited-body model: a shared parent link for every kind, free parents, the orbit node table filled, moons storable under a rogue | none | done, PR #2863 |
| DB.74 | One generic insert and load driven by the column list, one registry of kind tables, and the shared core table with three profile tables | none | open |
| DB.75 | Object IDs stay stable: a refill that changes a system's planet or moon count keeps every surviving body's ID, and a body that changes parent keeps its ID | none | done (DB.75a PR 6378, DB.75b PR 7055, 11-17) |
| DB.76 | Column registry: every numeric column declares its table, kind and stored unit, loaded and stored through one list | none | done, PR #2487 |
| DB.77 | Precision table: each length column declares its reference frame and the largest distance at which a 10 m body keeps a metre | none | done, PR #2534 |
| DB.78 | Central-object offsets replace the wobble: the reflex_offset columns, calculate_reflex_offset, the SQL mirror and the nine binary position columns go | none | open |
| DB.79 | The object index table (migration only): one row per object of every kind the site lists, with keyset order keys and a name index | none | done, PR #2361 |
| DB.80 | `VALUES ROW(...)` key-run lists are rejected by MariaDB 10.11 although INSTALL.md supports MariaDB 10.4+ and MySQL 8.0.16+ (bug) | none | done, PR #2406 |
| DB.81 | Shape dials: the plan stores which sliders were pinned and at what value, so the galaxy page can say 'mass pinned at X, the rest drawn' | none | done, PR #2403 |
| DB.82 | The object index builder uses VALUES() in ON DUPLICATE KEY UPDATE, which test_no_new_values_function_in_on_duplicate_key_update rejects (bug) | none | done, PR #2390 |
| DB.83 | `galaxy_block_stats` has no maintainer: nothing keeps the block totals current after a scatter, a fill or an edit (bug) | none | done, PR #3476 |
| DB.84 | Every schema change on `sectors` rebuilds the whole table because of its FULLTEXT index: decide how the later DB items pay for it | none | done, PR #2984 |
| DB.85 | Globular clusters and superbubbles stored as containers: which container holds a point, and what a container holds | none | done, PR #2582 |
| DB.86 | Six columns in the column registry are declared 'unspecified': atm_density, atm_molar_density, formed_at, parabolic_mean_anomaly and two more | none | done, PR #2801 |
| DB.87 | The precision table lists the vessels table but the documented floor table does not: test_precision fails on main (bug) | none | done, PR #2541 |
| DB.88 | The vessels table has an Object ID but is not in db/kind_tables.py: test_kind_tables fails on main (bug) | none | done, PR #2545 |
| DB.89 | Giants store their interior layers: the layer boundaries, the helium share per layer, the core flag, core mass and core composition | none | done, PR #3089 |
| DB.90 | Planets and moons store the derived class and a reclassification step keeps it true after an edit or a rebuild | none | done, PR #5373 |
| DB.91 | Planets and moons store the four life scores and drop phi_bio, phi_cpx and phi_tech | none | done, PR #2930 |
| DB.92 | Planets and moons store the depth to liquid water and the thickness of the water-bearing layer (aquifers) | none | done, PR #3221 |
| DB.93 | Planets and moons store the equipment levels and regional temperatures and drop equipment_tier; the API serves one equipment object | none | done, PR #2766 |
| DB.94 | The object index, resolve_object and the search panels read the moons of free planets | none | done, PR #2881 |
| DB.95 | The sector_objects view includes the moons of free planets | none | dropped (lane B finding, 2:53 AM EDT 2026-10-24: nothing reads the sector_objects view, schema.sql is applied before migrations so a view naming moons.rogue_planet_id would break opening an older database, and DB.94 lists free moons by sector) |
| DB.96 | Store the atmosphere colour and the cloud cover on planets and moons | none | done, PR #3393 |
| DB.97 | Remove store.detect_schema_version and _VERSION_MARKERS: a database with no version row is refused with a clear message | none | done, PR #2905 |
| DB.98 | Re-baseline the Alembic migration history at the schema the server is on: delete the 72 old-schema fixtures and the per-revision migration tests, keep one upgrade-from-the-previous-release-to-head test | none | done, PR #2931 |
| DB.99 | Store the ground colour and the ice fraction on planets and moons | none | dropped (covered by the stored ground_type, grain and ground_*_fraction columns; a colour is derived when a body renderer is built) |
| DB.100 | Store all the life and evolutionary data of a world in the database and build the life paragraph from the stored results | none | done, PR #3184 |
| DB.101 | Storage and units for every physics rectification output: a column, a column_units entry and a migration shipped with its item | none | done (PR 6833, Lane 15, merged 6:55 AM EST 11-16: audit /mnt/project-files/reports/db101-storage-audit-2026-11-16.md, tests/test_stored_outputs.py; gaps filed as DB.132, DB.133, DB.134) |
| DB.102 | The version key stored with the galaxy seed carries the API version, the database schema and the generator epoch after the release version, with the zero padding shortened to make room | none | done, PR #3323 |
| DB.103 | Storage for nation-states and cities: tables, Object IDs, column units and the migration | none | open |
| DB.104 | Storage for a government's territory: homeworld system, growth state and a territory history, ready for 9.2 to make it dynamic | none | open |
| DB.105 | Storage for world population and the global trade route list: tables, Object IDs, column units and the migration | none | open |
| DB.106 | Storage for resource locations: grade, mass estimate and score per resource for belts, fields, giants and icy bodies, with column units and the migration | none | open |
| DB.107 | Region stats: the region_stats table, its save and delete hook and the charted percent (regions chain, step 1b) | none | done, PR #3383 |
| DB.108 | Total mass per sector and per region: mass_sum on the sector block stats row and on region_stats, kept by the same save and delete hook, with a backfill command (regions chain, step 1e) | none | done, PR #3465 |
| DB.109 | Optional parity follow-ups: refresh the parity file after a generation run, and keep a before-image on the edit paths so an edit is a parity delta, not a group recompute | none | done (PR 7086, 11-17) |
| DB.110 | Storage for dynamic politics: the journal table (what, old value, new value, cause, step number), lock flags on polities, nations and cities, and a cohesion column on polities, with units | none | open |
| DB.111 | Storage for vessels and stations: the vessel table (Object ID, owner, name, kind, speed table entry, state, anchor, course id, departure and arrival time, finished legs) and the owner and free-point columns on facilities if it lacks them | none | open |
| DB.112 | Drop the stored sector quadrant column and the unused quadrant filter code in db/query.py (migration) | none | done, PR #6734 (9:05 PM EST 11-15) |
| DOC.1 | Number TODO items by category (this renumbering) | 80 (2026-10-01 02:41Z to 05:29Z) | done in the docs-refresh PR (version-scheme questions moved to OPS.1) |
| DOC.2 | Architecture document | 81 (2026-10-01 02:51Z to 05:29Z) | done in the docs-refresh PR |
| DOC.3 | Design documents current, with reasons | 82 (2026-10-01 02:51Z to 05:29Z) | done in the docs-refresh PR |
| DOC.4 | Correct the stale statements the research found in docs, docstrings and comments | none | done, PR #1849 |
| DOC.5 | Rewrite the object ID docs: object-ids.md, database-schema.md and api.md | none | done, PR #1075 |
| DOC.6 | A static help section in the web interface: page template, index, per-page help links and a coverage test | none | done, PR #4651 |
| DOC.7 | The Galaxy Map help page: layers, zoom, fly-through, Color by, select modes, bookmarks and the locate box | none | open |
| DOC.8 | The sector help pages: the sector list, a sector page, the sector map and the sector scene | none | open |
| DOC.9 | The star system help pages: the system list, a system page, the system map and the planets, moons and belts shown | none | open |
| DOC.10 | The search and navigation help pages: search, nearby, the nav page and routes | none | open |
| DOC.11 | The reference browser help pages: species, polities, object classes and phenomena | none | open |
| DOC.12 | The account help pages: signing in, two-factor, the account page, API keys and bookmarks | none | open |
| DOC.13 | The Generate page help pages: layer specs, spans, radial fills, directives, one-off systems and jobs | none | open |
| DOC.14 | The admin help pages: the queue, the stats page, settings, lockouts and the naming key | none | open |
| DOC.15 | A glossary and units help page: coordinates, scales, sector paths, object IDs, time and the in-universe wording | none | open |
| DOC.16 | The API help page for visitors: what the API is, how to get a key, and where the reference lives | none | open |
| DOC.17 | Describe the object ID in api.md | none | done, PR #1133 |
| DOC.18 | Last pass: re-run the documentation sweep when the other DOC items are done and Phase 1 is complete | none | open |
| DOC.19 | After UX.102: document the log output standard for the CLI, the Generate page and admin logs | none | done, PR #4453 |
| DOC.20 | After PERF.86: rewrite the queue and scatter notes and the queue docstrings | none | done, PR #3661 |
| DOC.21 | Rewrite the package docstrings that are wrong or missing, and the queryDb mentions | none | done, PR #1698 |
| DOC.22 | Update the orbital, slow-reads, login, ops, test-suite and db-check notes to their built state | none | done, PR #1599 |
| DOC.23 | Update the nebula, object ID and map-data-layer notes to what merged | none | done, PR #1599 |
| DOC.24 | Bring Python 3.12, numba and astropy into the research notes and three source comments | none | done, PR #2086 |
| DOC.25 | Refresh docs/design/architecture/design-decisions.md: mark the reversed and built decisions | none | done, PR #1594 |
| DOC.26 | Give every design note a status line and refresh the stale ones | none | done, PR #1596 |
| DOC.27 | Update the architecture.md flows and add a design-notes index at docs/design/README.md | none | done, PR #1628 |
| DOC.28 | Rewrite the code map in docs/design/architecture/architecture.md for the planetgen packages | none | done, PR #1628 |
| DOC.29 | A docs link check in the test suite, and a note that the web interface has no help or about page yet | none | done, PR #1581 |
| DOC.30 | Fix the system-file-format.md class table, the moon blacklist and the example-systems.md module names | none | done, PR #1586 |
| DOC.31 | Fix docs/reference/html-interface.md: routes, header sections, search parameters, error pages and rate limits | none | done, PR #1625 |
| DOC.32 | Update database-schema.md: control schema, missing tables and columns, old module names | none | done, PR #1625 |
| DOC.33 | Rewrite the database-schema.md Versioning, Persistence and Planned changes sections for Alembic and v83 | none | done, PR #1625 |
| DOC.34 | Bring docs/reference/api.md up to date: endpoints, object references, errors and the Not done yet list | none | done, PR #1623 |
| DOC.35 | Document the helper command-line tools: orbits, warm_map, worker, query, migrate, reset, lockouts, dedupe, config | none | done, PR #1588 |
| DOC.36 | Sync docs/reference/cli.md with the 11 subcommands, the options and the real bright-star defaults | none | done, PR #1616 |
| DOC.37 | Rewrite the install docs for the venv install, in or right after OPS.45 | none | done, PR #1594 |
| DOC.38 | Refresh docs/reference/config.md prose after PERF.64 and PERF.24: page_cache, stored_counts, PLANETGEN_WORKERS | none | done, PR #1586 |
| DOC.39 | Fix the README facts, the documentation table and the headline rule (Boss decision) | none | done, PR #1590 |
| DOC.40 | Bring docs/reference/testing.md and docs/reference/ci-runners.md in line with ci.yml and scripts/test.py | none | done, PR #1581 |
| DOC.41 | Fix the activity-log file name in the fail2ban guide and the shipped jail | none | done, PR #1584 |
| DOC.42 | Describe what update.sh and install.sh really do today in INSTALL.md and the Apache and macOS guides | none | done, PR #1584 |
| DOC.43 | Fix the Python 3.12 and numba leftovers in the install and CI docs and the 3.10 check in the installer | none | done, PR #1584 |
| DOC.44 | Add Redis to the install and deploy docs: it is required, and no guide lists it | none | done, PR #1584 |
| DOC.45 | Reference docs follow the description layer | none | done, PR #2240 |
| DOC.46 | Docs for the spherical sector grid | none | done, PR #1627 |
| DOC.47 | Rebuild docs/design/architecture/architecture.html from the new architecture.md | none | done, PR #2037 |
| DOC.48 | Docs: the reach, the halo, the profile rules and the Wolf-Rayet and nebula-contents rules in the design notes | none | done, PR #3537 |
| DOC.49 | Docs: point the rate, anomaly, multi-star and nebula notes at the phenomena catalogue | none | merged into DOC.50 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| DOC.50 | Docs: the schema, the multi-star note and the catalogue say where the members live | none | done (PR 7565, Train 66, 2026-11-29) |
| DOC.51 | Docs: the cell key in the coordinate system and schema docs, the region note moves to built, the API states the cap and the ladder | none | done, PR #5500 |
| DOC.52 | A docs index page: links to every HTML page under docs/, each with a description of what it contains | none | done, PR #2154 |
| DOC.53 | The tuning module header names the rule for a new signed constant: the fuzz tests accept only a dict or a positive "fall" | none | done, PR #2070 |
| DOC.54 | Admin help: how to edit, regenerate, lock, approve and undo | none | open |
| DOC.55 | Help: roles, edit requests and how an approval works | none | open |
| DOC.56 | Backups, restore and repair: the deployment guide and the help page | none | open |
| DOC.57 | Help section framework: page template, index, '?' links, help search and the link check | none | done, PR #4651 |
| DOC.58 | Help coverage test: every user-facing route has a help page and every help page has a route | none | open |
| DOC.59 | Docs: the galaxy types note moves to built and the density, potential, schema, API and Generate page notes say the shape holds a family and components | none | dropped, folded into GEN.389 |
| DOC.60 | Settings note: read sections A2 and A6 of the settings and accounts design against the built one-file settings and fix what is stale | none | done, PR #2070 |
| DOC.61 | Docs: how the bubbles shape the stars, the setting values and what the drawn layer now is | none | dropped, folded into GEN.395 |
| DOC.62 | Docs: the generation cost figures and the redo scope are stale (the phenomena cut, rows, bytes and time; `--redo-scatters` leaves satellites and clusters alone) | none | done, PR #2070 |
| DOC.63 | Docs: the atmosphere data model, the gas table and how the values agree | none | done, PR #3907 |
| DOC.64 | Docs: the atmosphere colour, its method and its sources | none | done, PR #2808 |
| DOC.65 | Docs: bulk composition, the materials table and how density, mass and gravity follow | none | done, PR #3913 |
| DOC.66 | Docs: the composition model of stars, bodies and atmospheres, the radiation it derives and the sources of every number | none | open |
| DOC.67 | An architecture map Boss can drill down: project areas, modules and functions with the call flow between them, generated from the code | none | done, PR #2154 |
| DOC.68 | Generate docs/generated/execution-plan.html from scripts/build_todo_docs.py like the other plan pages | none | done, PR #2157 |
| DOC.69 | Global documents are regenerated only by the TODO thread: a stale generated page never fails a lane's gate and a lane's PR never touches one | none | done, PR #2172 |
| DOC.70 | Docs for the unit registry: units-and-number-formatting.md and database-schema.md updated, the unit rules in the registry's file header | none | done, PR #2800 |
| DOC.71 | Docs for the System rule: database-schema.md, the system view in docs/design and the header of system_tree.py | none | open |
| DOC.72 | The README lists every external file the program needs, with its URL and how to install it, and a check keeps the list complete | none | done, PR #3964 |
| DOC.73 | INSTALL.md recommends a larger innodb_redo_log_capacity for a machine that runs the full test gate | none | done, PR #3965 |
| DOC.74 | Design part 01, section 7.4: the CO2 row and its recommended CO2-2 sublimation fit are wrong in the cold; the table now says to use CO2-1 below 195.3 K (bug) | none | done, PR #2820 |
| DOC.75 | Help and docs text for the whole habitability system: the score, the symbols, the lists, the sector colouring and the map markers | none | done, PR #3052 |
| DOC.76 | Docs for the condition-based classes: the rule table, the planet class pages and the help | none | open |
| DOC.77 | Docs for the four life scores: the help text, docs/design/habitability/habitability-index.md and the database schema document | none | done, PR #3126 |
| DOC.78 | One end-to-end draw-order table from the star to the PHI-6 for the contracts file: blocks, streams and the reproducibility rule | none | done, PR #2813 |
| DOC.79 | The compressed-water-layer design document has inconsistent x=0.2 reference rows in part C | none | done, PR #3262 |
| DOC.80 | Progress docs rule: nothing after a progress block may run longer than the bar threshold without its own Step | none | done, PR #3125 |
| DOC.81 | Help page: resource locations, what the scores mean and how to find them on the map | none | open |
| DOC.82 | Region names docs and the audit check "region names stay unique among neighbours" (regions chain, step 7) | none | done, PR #3400 |
| DOC.83 | Plain-words style guide for every sentence the site writes about a planet or a star, with a test that enforces it | none | done, PR #4478 |
| DOC.84 | Help page suite for life: the four kinds of life, every life class, and the scales we use (abundance, trend, security, suitability) | none | done, PR #4506 |
| DOC.85 | Refresh the class table in docs/reference/system-file-format.md: the F, G, B and N meanings and the zone and habitable columns are from the old zone-drawn classes | none | done, PR #4499 |
| DOC.86 | Oxford comma everywhere: check lists of three or more for the serial comma, and fix every template, help page and generated sentence | none | done, PR #4787 |
| DOC.87 | References R1: link helper (reference_link(kind, id)), the anchor and URL scheme, the banned-words rule for out-of-universe words, and the crawl test | none | done, PR #4602 |
| DOC.88 | References R2: the References shell and generator (Help menu entry, /references with the Out of universe banner, scripts/build_reference_pages.py with --check, built by update.sh) | none | done, PR #4624 |
| DOC.89 | References R3: Sources pages (papers, datasets, archives, licenses, credits), each paper linking to where it is used | none | done, PR #4828 |
| DOC.90 | References R4: stand-in registry pages (every GEN.725 row, one page per stand-in with how it was made and decided, tier and level legends, filters, and the fitted-to-a-result page for L2 to L4 with tuning targets) | none | done, PR #4830 |
| DOC.91 | References R5: method pages by area, what we have and lack, and the computed scorecard; /help/properties moves here with no redirect | none | done, PR #4840 |
| DOC.92 | References R6: move the speculative chemistry out of the life help and the air chart into /references/speculative, with per-class links (including the multi-class section for GEN.1209 and GEN.1213) | none | done, PR #4838 |
| DOC.93 | References R7: strip model hints from the leftover pages (maps, sector estimates text, API docs strings) and add links at the important places | none | done, PR #4871 |
| DOC.94 | References R8: test lock: the page crawl proves no out-of-universe word outside References and every link resolves, in the gate for changed pages | none | done, PR #4874 |
| DOC.95 | References R3b (very important, first, ahead of the page build): tie every unmatched citation to its real paper, or label it not a paper, in batches by heaviest first | none | done, PR #4603 |
| DOC.96 | Remove every reference to a paper that did not resolve, and rewrite the text so it reads naturally without it | none | done, PR #4638 |
| DOC.97 | Citation links in Help > References: every citation on a References page is a link to its entry on the reference list and to its document information | none | done, PR #5500 |
| DOC.98 | Citations live only in the central registry and references.md: move them out of every other page, design document and code comment | none | done, PR #5500 |
| DOC.99 | Test lock: a citation written outside the registry and references.md fails the gate | none | done, PR #5500 |
| DOC.100 | A stable citation ID for every paper in the registry, shown in the registry, docs/REFERENCES.md and the Papers page | none | done, PR #4648 |
| DOC.101 | Imported research notes: about 140 web-page, standards and fan-wiki lines in 8 notes have no home in the reference registry | none | done, PR #4744 |
| DOC.102 | American spelling sweep of every text that is not a planet, moon or belt description: templates, help pages, static pages, star, system, sector, nebula and phenomenon text, error messages, the API and CLI help, so "colour" and the other British spellings go to zero | none | done, PR #4813 |
| DOC.103 | American spelling of stored values and API keys: cancelled, vapour, centre, flavour, ionising, oxidised, disc, link-neighbours | none | done, PR #5096 |
| DOC.104 | Headline of 8.7: full help for all pages, with the pilot's console look | none | open |
| DOC.105 | Docs for politics: the help page for borders, contested systems, splits and the map time control, and the design note | none | open |
| DOC.106 | Docs for ships and stations: the help page (states, courses, tracks, how the ship's place is found) and the design note | none | open |
| DOC.107 | Docs: the Sensor view (what it shows for each kind, the estimate labels, the API route) in the help and the design notes | none | open |
| DOC.108 | Docs: the View menu (headings, search, reset, how a layer declares its heading) in the help and the design notes | none | open |
| GEN.1 | Real-world rates for interstellar objects | 5 (2026-09-30 18:14Z to 23:21Z) | done in 7.18.0, PR #136 |
| GEN.2 | Rogue planet mass bins | 6 (2026-09-30 18:14Z to 23:21Z) | done in 7.18.0, PR #136 |
| GEN.3 | A supermassive black hole in every galaxy | 7 (2026-09-30 18:14Z to 22:54Z) | done in 7.15.0, PR #132 |
| GEN.4 | Nebulae, remnants and asteroid fields (new parent) | none | done |
| GEN.5 | Known generation bugs of 2026-09-30 (new parent) | none | done |
| GEN.6 | Finish the correlative update (galactic motion) | 27 (2026-09-30 18:14Z); 32 (2026-09-30 18:39Z to 2026-10-01 02:35Z) | done in 7.37.0, PR #157 |
| GEN.7 | Star population and bright stars (new parent) | none | done |
| GEN.8 | Give rogue planets a planet class, with a rogue flag in the class constants | 106 (2026-10-01 05:43Z to 05:54Z) | done, PR #245 |
| GEN.9 | Plan for more than one galaxy in the database | none | done, PR #1849 |
| GEN.10 | Generate nebulae and remnants with their stars, and map them | 27 (2026-09-30 18:39Z to 2026-10-01 03:53Z) | done in 7.30.0 (PR #144), 7.36.0 (PR #153) and 7.41.1 (PR #148) |
| GEN.11 | Class nebulae and remnants A-W | 28 (2026-09-30 18:39Z to 23:32Z) | done in 7.19.0, PR #138 |
| GEN.12 | Record what sits inside a nebula | 29 (2026-09-30 18:39Z to 2026-10-01 00:35Z) | done in 7.24.0, PR #140 |
| GEN.13 | Names that follow one standard | 30 (2026-09-30 18:39Z to 2026-10-01 01:34Z) | done in 7.31.0, PR #145 |
| GEN.14 | Class asteroid fields | 31 (2026-09-30 18:39Z to 23:32Z) | done in 7.19.0, PR #138 |
| GEN.15 | Moons orbit outside their planet's Hill sphere (bug) | 53 (2026-09-30 19:02Z to 20:27Z); 40 (2026-09-30 20:07Z to 23:25Z) | done in 7.18.1, PR #137 |
| GEN.16 | Moons can orbit inside their planet (bug) | 54 (2026-09-30 19:02Z to 20:27Z); 41 (2026-09-30 20:07Z to 23:25Z) | done in 7.18.1, PR #137 |
| GEN.17 | A close binary's planets inside the binary (bug) | 55 (2026-09-30 19:02Z to 20:27Z); 42 (2026-09-30 20:07Z to 22:43Z) | done in 7.13.1, PR #128 |
| GEN.18 | A planet's Hill sphere overlaps the belt inside it (bug) | 56 (2026-09-30 19:02Z to 20:27Z); 43 (2026-09-30 20:07Z to 23:09Z) | done in 7.16.1, PR #133 |
| GEN.19 | A binary's secondary outweighs its primary (bug) | 57 (2026-09-30 19:02Z to 20:27Z); 44 (2026-09-30 20:07Z to 22:08Z) | done in 7.9.1, PR #123 |
| GEN.20 | Sector growth ignores black holes and neutron stars (bug) | 58 (2026-09-30 19:02Z to 20:27Z); 45 (2026-09-30 20:07Z to 21:53Z) | done in 7.6.1, PR #116 |
| GEN.21 | Star population model: population ages at sector fill | 55 (2026-09-30 23:48Z to 2026-10-01 02:41Z) | done in 7.23.0 (PR #141) and 7.38.0 (PR #159) |
| GEN.22 | Pre-place bright stars at plan time | 56 (2026-09-30 23:48Z to 2026-10-01 02:41Z) | done in 7.38.0, PR #159 (uncertain, see note 2) |
| GEN.23 | Generate a smaller sphere, then backfill bright stars around it per sector block | none | done (schema v49, PR #226) |
| GEN.24 | Generate the galactic core on layer 0 | none | dropped (Boss, 2026-10-16, 3:00 PM EDT; superseded: layers are gone and the core is shell 0, filled by the shell mode) |
| GEN.25 | A moon reclassified after its planet moves can be too large for its planet (bug) | none | done, PR #350 |
| GEN.26 | Rogue planet surface conditions | none | done, PR #263 (schema v48; design docs/design/systems/rogue-planet-surface.md) |
| GEN.27 | Class P (glaciated world) only in the habitable zone, and fitting there | none | dropped (classes are derived from the finished body (cut-over epoch 121); Lane 14 classifier re-read 2026-10-30, reports/core4-classifier-reread-2026-10-30.md: the clause is a fixed letter rule the derived classes make moot) |
| GEN.28 | Seven new planet classes in the letter gaps (R, S, U, W, X, Y, Z) | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.29 | Sweep every planet class for sense once the new ones are in (bug) | none | done (sweep report reports/core4-class-sweep-2026-10-30.md, items GEN.1131, GEN.1132, GEN.1133) |
| GEN.30 | Bright-star thresholds: 1000 L_sun galaxy-wide, tiered backfill around generated sectors | none | done, PRs #295, #296 |
| GEN.31 | A point just under layer 0's top face lands in layer 1 (bug) | none | done, PR #353 |
| GEN.32 | Re-running an interrupted bright-star band draws it twice (bug) | none | done, PR #371 |
| GEN.33 | One class per PR, each with its tests | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.34 | Gas and ice giants come out too light, so there are no super-Jupiters (bug) | none | done, PR #350 |
| GEN.35 | Rocky planets only ever get Class D moons (bug) | none | done, PR #350 |
| GEN.36 | Moon regeneration can produce gas-giant or blacklisted moon classes (bug) | none | done, PR #350 |
| GEN.37 | 97% of planets land in the cold zone (bug) | none | done, PR #350 |
| GEN.38 | Rocky rogue planets over 10,000 km are still classed C (bug) | none | done, PR #415 |
| GEN.39 | The same seed can't reproduce the same galaxy (bug) | none | done, PR #381 |
| GEN.40 | Weed out sectors by star density before the bright-star backfill | none | done (closed 3:17 AM EST 11-17 on Lane 07's review: delivered as the block-first candidate draw GEN.308/309, epoch 75, 3.9 ms to 0.19 ms a sparse cell; literal weeding was shown wrong by GEN.42 and GEN.102 found no sector to weed; the backfill cost is the sky draw, OPS.269/PERF.275) |
| GEN.41 | Investigate: how much backfill work a density pre-pass would save | none | done, PR #812 |
| GEN.42 | A block-first draw for the backfill (umbrella) | none | open |
| GEN.43 | Don't over-filter: keep bright stars in odd places | none | done, PR #812 |
| GEN.44 | Store each sector's backfill level so finished sectors drop out of any backfill | none | done, PR #425 |
| GEN.45 | Check the rogue planet mix of terrestrial and gas giants (bug) | none | done, PR #350 (mass mix uses dN/dM ∝ M^-0.65 read per log mass; per unit mass gave 87% gas giants) |
| GEN.46 | Star system names of at most two words (bug) | none | done, PR #370 |
| GEN.47 | Nebulae almost never appear (bug) | none | done, PR #419 |
| GEN.48 | Forcing options are impractical for whole sectors; replace them with prevalence controls (bug) | none | done, PR #502 |
| GEN.49 | `+habitable_world` silently fails on hot stars (bug) | none | done, PR #373 |
| GEN.50 | `-planets +asteroid_belt` still makes an asteroid belt (bug) | none | done, PR #373 |
| GEN.51 | Forcing options only for single-system generation | none | done, PR #398 |
| GEN.52 | Prevalence controls for sector and galaxy runs | none | done, PR #502 |
| GEN.53 | The two stars of a binary don't share one age (bug) | none | done, PR #367 |
| GEN.54 | A `--star-type` secondary gets a mass that doesn't fit its type (bug) | none | done, PR #367 |
| GEN.55 | Same seed, same data: a sector's contents depend only on the seed, the version and its address (internal) | none | done, PR #3152 |
| GEN.56 | Every random draw in generation comes from the derived seeds | none | done, PR #791 |
| GEN.57 | A sector's contents depend only on the seed, the version and its address | none | done, PR #3043 |
| GEN.58 | A fingerprint of a galaxy's generated content | none | done, PR #809 |
| GEN.59 | Admin changes stored as a net difference from the generated galaxy | none | dropped (Boss, 2026-10-09 20:42Z) |
| GEN.60 | Rogue gas giants get a Jupiter-sized radius at every mass (bug) | none | done, PR #415 |
| GEN.61 | The daily merge folds pending admin changes into a new JSON file | none | dropped (Boss, 2026-10-09 20:42Z) |
| GEN.62 | Binary stars: two-word names sharing the first word, the companion's word drawn from "small" and "child" sounds, planets named for one word (bug) | none | done, PR #393 |
| GEN.63 | Planet names are unique within a sector | none | dropped: names come from IDs (GEN.67, 2026-10-07) |
| GEN.64 | A packed position ID as the name of every interstellar object and bright-sweep system | none | done, PR #406 |
| GEN.65 | A generation run fails from the web UI but not from the CLI (bug) | none | done, PR #476 |
| GEN.66 | Physics on scipy, and astropy constants and units | none | done, PR #767 |
| GEN.67 | Names from IDs for objects that have no star-derived name | none | done, PR #740 |
| GEN.68 | Research: the cheapest unique IDs for every object, unfilled sectors included | none | done, PR #623 |
| GEN.69 | A unique ID for every object, star systems and unfilled sectors included | none | done, PR #623 |
| GEN.70 | A naming key in the control database, made at galaxy creation and changeable by admin | none | done, PR #731 |
| GEN.71 | Name interstellar objects, phenomena and constellations from the codec | none | done, PR #738 |
| GEN.72 | A backfilled bright star should get a name only when its sector is generated (bug) | none | done, PR #657 |
| GEN.73 | Nebulae don't get unique names (bug) | none | folded into GEN.71 |
| GEN.74 | One point-in-space object that keeps every coordinate system in step, used by every object | none | done, PR #665 |
| GEN.75 | A nebula shape from metaballs and warped noise, as a mesh | none | done, PR #580 |
| GEN.76 | A sector with no qualifying stars never generates or is marked generated (bug) | none | done, PR #442 |
| GEN.77 | Neighborhood generation fails when its first sector is below the star threshold (bug) | none | done, PR #461 |
| GEN.78 | Some regions have a star probability of zero (bug) | none | done, PR #461 |
| GEN.79 | Bright stars only land between layers -121 and 121, so the bulge never shows (bug) | none | done, PR #461 |
| GEN.80 | Population and species generation runs on worlds without a technological civilization (bug) | none | done, PR #448 |
| GEN.81 | The console refuses runs instead of warning and doing what was asked (bug) | none | done, PR #467 |
| GEN.82 | Black holes show a Hawking temperature and luminosity of zero (bug) | none | done, PR #448 |
| GEN.83 | A planetary habitability index (PHI) | none | done, PR #1025 |
| GEN.84 | Habitability design: one score structure and reconciled thresholds | none | done, PR #803 |
| GEN.85 | Atmosphere species, partial pressures and mantle redox for every planet | none | done, PR #848 |
| GEN.86 | Stellar activity (XUV, flares) and planetary magnetic fields | none | done, PR #908 |
| GEN.87 | Surface radiation dose | none | done, PR #985 |
| GEN.88 | Hydrosphere and ocean chemistry | none | done, PR #963 |
| GEN.89 | The habitability score for every planet and moon | none | done, PR #1025 |
| GEN.90 | Refactor the planet classes around the habitability index | none | dropped (classes are derived from the finished body (cut-over epoch 121); Lane 14 classifier re-read 2026-10-30, reports/core4-classifier-reread-2026-10-30.md: the clause is a fixed letter rule the derived classes make moot) |
| GEN.91 | Classes like S and V in the hot and cold zones | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.92 | Life and its highest stage follow the habitability score | none | done, PR #2833 |
| GEN.93 | Nebula conditions in planet generation | none | dropped, folded into GEN.358 |
| GEN.94 | Feasibility study: can planets form in each nebula class, and what changes | none | done, PR #823 |
| GEN.95 | Nebula conditions applied when planets and surfaces are generated | none | dropped, split into GEN.358 and the items after it (2026-12-23) |
| GEN.96 | Generation directives for a sector (an override button) | none | done, PR #915 |
| GEN.97 | Generate N random neighborhoods | none | done, PR #950 |
| GEN.98 | Bright-star backfill from the farthest generated boundary outward | none | done, PR #795 |
| GEN.99 | Nebula volume backfill with the star types the nebula needs | none | dropped (Boss, 2026-10-16, 2:51 PM EDT: the required stars are made with the nebula, GEN.241) |
| GEN.100 | Phenomena placed galaxy-wide first and kept when sectors fill | none | done, PR #793 |
| GEN.101 | Fill order: nearest sectors first along a pruned Hilbert octree curve | none | done, PR #1807 |
| GEN.102 | Investigate filling all near-zero-density void space at once | none | done, decided no pre-fill (Boss, 2026-10-16, 5:55 PM EDT) |
| GEN.103 | Research where each star type and phenomenon belongs in the galaxy's structure | none | done, PR #1953 |
| GEN.104 | A spin vector and a realistic axial tilt for every rotating object | none | done, PR #826 |
| GEN.105 | Orbital updates | none | open |
| GEN.106 | Movement thresholds and a next-update-due column | none | done, PR #802 |
| GEN.107 | The update reports how many objects moved, changed sector, or entered or left a nebula | none | done, PR #817 |
| GEN.108 | Orbital math limits: where each method breaks down and what happens there | none | done, PR #815 |
| GEN.109 | N-body influence from every object inside the largest nearby Hill sphere plus the galactic gradient, with a Hill-radius warning | none | open |
| GEN.110 | Rogue planet collisions: asteroid fields, merged giants and new stars | none | open |
| GEN.111 | Email the admin when two objects are inside each other's Hill radius | none | open |
| GEN.112 | Plan asteroid fields and belts as object systems for rendering | none | done, PR #1849 |
| GEN.113 | Analyze the anomaly docs: which anomalies to add and how | none | done, PR #1721 |
| GEN.114 | Add the chosen anomalies to the starmap | none | split into GEN.254, GEN.255, GEN.256 and GEN.257 (2026-10-15) |
| GEN.115 | The galaxy's own gravity: a smooth disk, bulge and halo potential | none | open |
| GEN.116 | Error when generating a neighbourhood centred near the galaxy edge, awaiting Boss's error text (bug) | none | closed, not reproduced (Boss 2026-10-08) |
| GEN.117 | The Galaxy Map shows bright stars only in a thin band on the galactic plane (bug) | none | done, PR #600 |
| GEN.118 | The galaxy bulge is about 40 times too light, so edge-on views show no bulge (bug) | none | done, PR #491 |
| GEN.119 | The galaxy density model has no thick disk (bug) | none | done, PR #491 |
| GEN.120 | Integrate gatedPhonemeCodec.py into the naming package and remove it from the repo root | none | done, PR #554 |
| GEN.121 | A velocity on every object, filled at generation and stored with an epoch | none | done, PR #735 |
| GEN.122 | Orbital elements for planets, moons and comets, kept in step with the state vector | none | done, PR #741 |
| GEN.123 | The projected path of a body through a sector, saved as a spline | none | done, PR #762 |
| GEN.124 | Every object knows its sector address (ring, layer, slot), recalculated whenever its position changes | none | done, PR #729 |
| GEN.125 | Stand-alone facilities store a velocity | none | done, PR #782 |
| GEN.126 | Run an orbital update as the last step of a generation run | none | done, PR #771 |
| GEN.127 | A sector generated around a backfilled bright star gives that star a planetary system (bug) | none | done, PR #805 |
| GEN.128 | Design: multi-star hierarchies and compact-object primaries | none | done, PR #1186 |
| GEN.129 | Multi-star systems of up to twelve stars | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.130 | Compact-remnant systems at sector fill: companions and pulsar planets for neutron stars and black holes | none | done, PR #2307 |
| GEN.131 | Bright-star scatter logs how many stars it added to each layer, by type | none | done, PR #805 |
| GEN.132 | Per-sector regional rates for neutron stars and black holes, extended system-wide where the research supports it | none | done, PR #807 |
| GEN.133 | Analysis of every star type's rate against its distance from the galactic core | none | done, PR #807 |
| GEN.134 | Tune the star populations to the observed star-formation profile by galactic radius | none | done, PR #1972 |
| GEN.135 | Deterministic math helpers for every stored float, with a lint and frozen constants | none | done, PR #1927 |
| GEN.136 | Fingerprint tree: a stored leaf digest per sector and a shell-band tree of digests | none | done, PR #2617 |
| GEN.137 | Placed objects move along a galactic orbit but never by velocity times time, and phenomenon_scatter has no plan time (bug) | none | done, PR #843 |
| GEN.138 | Moon `hill_radius_km` uses the star's mass, so moon spacing and the orbit slider are wrong (bug) | none | done, PR #865 |
| GEN.139 | Orbit-update thresholds: per-object epoch, path-length rule and what the 0.01 mpc applies to (GEN.106 built) | none | dropped, folded into GEN.105 |
| GEN.140 | Orbital math guards the edge-case table adds (GEN.108 built) | none | done, PR #2473 |
| GEN.141 | Faster Kepler solver (Mikkola or Markley) with brentq as fallback | none | merged into GEN.212 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| GEN.142 | Peculiar velocity for rogue planets and asteroid fields | none | superseded by GEN.557 (folded into the wanderer body draw), 2026-10-21 |
| GEN.143 | The orbital-event admin report, the last-collisions view and a test that runs the whole collision path | none | dropped, duplicate of GEN.347 |
| GEN.144 | One distance for the Sun from the galactic centre across the constants, the density model and the design docs | none | done, PR #2473 |
| GEN.145 | Class S atmosphere rule: S keeps air unless the shoreline ratio is over 30 | none | dropped (classes are derived from the finished body (cut-over epoch 121); Lane 14 classifier re-read 2026-10-30, reports/core4-classifier-reread-2026-10-30.md: the clause is a fixed letter rule the derived classes make moot) |
| GEN.146 | Teff-dependent habitable zone from the Kopparapu table | none | done, PR #2685 |
| GEN.147 | Classes N and Q carry a life chemical and an uncapped life timeline though they are lifeless (bug) | none | done, PR #865 |
| GEN.148 | Habitability index follow-ups from the research (GEN.84 built) | none | done, PR #1457 |
| GEN.149 | Planetary-nebula central stars: 0.5 to 0.7 Msun, 1e2 to 1e4 Lsun, up to 2e5 K | none | done, PR #1760 |
| GEN.150 | H II region radius and density from the ionizing photon rate, and IMF-based nebula hosts | none | done, PR #1442 |
| GEN.151 | Supernova remnant sizes from the density-dependent Sedov-Taylor law (GEN.10 follow-up) | none | done, PR #1795 |
| GEN.152 | Nebula cloud field is 10 to 40 times too full; lower it to the observed filling (GEN.47 rate check) | none | done, PR #1239 |
| GEN.153 | Magnetar subtype of neutron star, and an age-dependent pulsar fraction | none | done, PR #1792 |
| GEN.154 | Show the Einstein radius on compact-object pages | none | done, PR #1799 |
| GEN.155 | A nuclear-cluster object for the Sgr A* sector (optional) | none | dropped (not built; decision note, PR #1716) |
| GEN.156 | Pin astropy to [R4361] and IAU 2015 constants before its first import (GEN.66 follow-up) | none | done, PR #1310 |
| GEN.157 | The `neighbor_galaxies` table drawn from the seed (the real Local Group list is a test reference only, no shipped content) | none | open |
| GEN.158 | Add a metallicity value to stars | none | done, PR #1789 |
| GEN.159 | Globular clusters: cluster table, King tables and the Milky Way catalogue | none | done, PR #1810 |
| GEN.160 | Cluster density in the sector gate, with a "cluster" population | none | done, PR #1817 |
| GEN.161 | Bright-first fill for cluster sectors | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.162 | Planet cull and blue stragglers in clusters | none | dropped, folded into GEN.326 |
| GEN.163 | Type-B pulsar planets in globular clusters (GEN.130 follow-on) | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.164 | Synthetic globular-cluster systems for generated galaxies | none | done, PR #5500 |
| GEN.165 | A comet's time-0 scene position disagrees with its stored position in a rare random system (bug) | none | done, PR #948 |
| GEN.166 | A mass_range argument on NeutronStar and BlackHole, and intermediate-mass black holes as their own kind | none | done, PR #866 |
| GEN.167 | A lowest-mass option for the phenomenon scatter: --phenomenon-min-mass, default 20 solar masses | none | done, PR #866 |
| GEN.168 | The sector fill draws the phenomena below the scatter cut | none | done, PR #866 |
| GEN.169 | Decide the phenomenon scatter rates: regional factors and the 0.1% intermediate-mass black holes | none | done, PR #1186 |
| GEN.170 | Object ID layout: an 80-bit ID of birth sector, serial and body number, with pack, unpack, format and parse functions | none | done, PR #1017 |
| GEN.171 | The sector fill gives object IDs by generation rank | none | done, PR #1055 |
| GEN.172 | Run-time births get object IDs from the counters | none | done, PR #1075 |
| GEN.173 | Deleting a body and then adding one fails with IntegrityError 1062 on uq_planets_uid (bug) | none | done, PR #987 |
| GEN.174 | Bodies an admin adds are saved with a NULL uid (bug) | none | done, PR #987 |
| GEN.175 | Regenerating a phenomenon sets its uid to NULL (bug) | none | done, PR #960 |
| GEN.176 | A nebula or remnant is born in the sector holding the centre of the space it occupies | none | done, PR #1075 |
| GEN.177 | Planetary magnetic fields: a stagnant-lid factor | none | done, PR #1410 |
| GEN.178 | Magnetic fields: the induced field of an ocean moon | none | done, PR #1447 |
| GEN.179 | Store each sector's generation directive and attempt record with the sector | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.180 | Directives: a forced fill (met_forced) after K failed draws, and refusal of impossible requests up front | none | done, PR #3188 |
| GEN.181 | Directives: refuse impossible requests up front from the compound-Poisson tables | none | merged into GEN.180 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| GEN.182 | Some comets' orbits do not bring them back: they are ejected into space (bug) | none | done, PR #938 |
| GEN.183 | A mass cut the user sets: preset values on a slider from 8 to 20 solar masses | none | done, PR #969 |
| GEN.184 | A luminosity floor the user sets: presets from 2500 to 4 million solar luminosities, default 3000 | none | done, PR #965 |
| GEN.185 | The scatter in five passes: mass-limit objects, mass-limit stars, brightest-star sector marks, the luminosity pass, then other phenomena | none | done, PR #953 |
| GEN.186 | Random neighborhoods: an option to keep away from filled space | none | done, PR #1088 |
| GEN.187 | Bright-star back scatter by mass: rings of 1, 2, 5 and 8 solar masses around filled space | none | done, PR #1059 |
| GEN.188 | Mass limit default is 8, and the mass slider and luminosity dropdown sit side by side on Generate and New galaxy | none | done, PR #1007 |
| GEN.189 | Gamma-ray burst and AGN ozone loss for the ozone_loss_flag (low priority) | none | done, PR #1800 |
| GEN.190 | The Phenomena table is empty after a web-generated galaxy: the phenomena scatter pass never runs (bug) | none | done, PR #1008 |
| GEN.191 | New galaxy ignores the mass limit slider: the plan step does not store the limit, so the scatter uses the default whatever the form says (bug) | none | done, PR #1008 |
| GEN.192 | Phenomena scatter log is thin and the Phenomena table page needs checking after a run (bug) | none | done, PR #1013 |
| GEN.193 | Phenomena table stays empty after the scatter: scattered unbuilt phenomena are not listed (bug) | none | done, PR #1019 |
| GEN.194 | Default mass limit 14 solar masses and default luminosity floor 9,000 solar luminosities | none | done, PR #1051 |
| GEN.195 | A separate mass limit for neutron stars and black holes, and the central black hole or quasar always created | none | done, PR #1081 |
| GEN.196 | One "Redo scatters" box on Generate: choose which scatters to redo, with new settings for each | none | done, PR #1093 |
| GEN.197 | Orbital event record: the `record_event` writer and the object-ID rules for ejection, capture, merger and split | none | done, PR #5500 |
| GEN.198 | The gravity field evaluator: pull, potential and tidal gradient at any point from the point masses and the galaxy potential | none | open |
| GEN.199 | Per-zone gravity grid for a sector: stored in a cache and rebuilt when the orbits update | none | open |
| GEN.200 | One shared function for the "map luminosity" of a mass: the luminosity a main-sequence star of that mass would have | none | done, PR #1252 |
| GEN.201 | Fill the map luminosity in the scatter and in existing galaxies | none | done, PR #1365 |
| GEN.202 | Scattered nebulae (planetary nebulae and remnants) join the nebula index, deduplicated by object id | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.203 | Supernova-remnant and planetary-nebula scatter densities set to the catalogued counts | none | done, PR #1239 |
| GEN.204 | Nebula host chance per O and B star lowered to the catalogued one-per-few-O-stars | none | done, PR #1239 |
| GEN.205 | `planetgen plan --redo-nebula-field`: apply the new nebula rate to an existing galaxy | none | done, PR #1325 |
| GEN.206 | A planet's description claims life where the habitability index says none can live (bug) | none | done, PR #1278 |
| GEN.207 | PHI-6: split chemistry into air and water and add a Suitability dimension to the habitability index | none | done, PR #1429 |
| GEN.208 | The habitability description is one paragraph that says where the planet falls in each category and what protection it needs | none | done, PR #1433 |
| GEN.209 | Globular clusters are parent objects for their stars and are named when their sector is filled | none | open |
| GEN.210 | The galactic core is one round disc sector in the middle of the grid, 4 pc across and 4 pc tall | none | dropped (Boss, 2026-10-16, 3:00 PM EDT; superseded: the spherical grid replaced the cylinder grid and shell 0 is the centre ball) |
| GEN.211 | Constants table instead of astropy: faster start, 29 MB less memory per process | none | done, PR #1310 |
| GEN.212 | Galactic move in the orbital update as NumPy batches (3 to 4 times on the whole update) | none | open |
| GEN.213 | Mercury-like bodies never keep their magnetic field (bug) | none | done, PR #1412 |
| GEN.214 | Planet descriptions still say PHI-4 where they should say PHI-6 (bug) | none | done, PR #1472 |
| GEN.215 | Air shows Green with 0 Air when the air pressure is 0 (bug) | none | done, PR #1478 |
| GEN.216 | Habitability text is too wordy and the Suitability sentence is oddly worded (bug) | none | done, PR #1482 |
| GEN.217 | Refresh the stored habitability numbers on existing planets and moons | none | done, PR #1492 |
| GEN.218 | One habitability describer, in the short wording | none | done, PR #2206 |
| GEN.219 | The habitability levels page and tooltips are generated from the limits | none | done, PR #2206 |
| GEN.220 | "Habitable" means the index | none | done, PR #2206 |
| GEN.221 | Short plain prose for the fixed text | none | done, PR #2206 |
| GEN.222 | Generation text output for nebulae does not list the kinds of nebulae and the layers in each slab (bug) | none | done, PR #1529 |
| GEN.223 | The nightly orbital update moves every object in the galaxy, and each object is stored as a point in space in its own columns (bug) | none | done, PR #1757 |
| GEN.224 | Spherical grid module: shells, bands, wedges, caps and the core ball | none | done, PR #1549 |
| GEN.225 | Outline and bounds on shells | none | done, PR #1551 |
| GEN.226 | Addresses on shells: designation, sector ID, seeds and object ID | none | done, PR #1607 |
| GEN.227 | Generation paths on shells | none | done, PR #1607 |
| GEN.228 | Wide binaries must be stable: the two stars and the far orbit of each keep out of each other (bug) | none | done, PR #1610 |
| GEN.229 | Repair or re-roll the wide binaries that already break the stability rule | none | done, PR #5590 |
| GEN.230 | Sector designations and object-ID birth fields cannot name bands at or beyond 2048 (bug) | none | done, PR #1757 |
| GEN.231 | Generate a whole block on the shell ladder: the generate --block mode and the block buttons come back | none | done, PR #3567 |
| GEN.232 | Cap the sector-path integration for fast bodies so one hypervelocity star cannot run for minutes (bug) | none | done, PR #1660 |
| GEN.233 | Grid reach: every cell out to 262 kpc has defined contents, and a plan-time reach setting widens the object ID to 96 bits | none | done, PR #1757 |
| GEN.234 | A measured stellar halo replaces the flat density floor, with the halo, cluster and satellite populations | none | done, PR #1763 |
| GEN.235 | One rule set for every cell: a sector profile computed from the address, and any asked sector in the reach is generated from it and saved | none | done, PR #1784 |
| GEN.236 | Kind factors in the profile: the rate per star of each rare kind times a factor from the cell, and the planet cull by metallicity | none | done, PR #1824 |
| GEN.237 | Satellite and cluster components: one table for the Magellanic Clouds, Sagittarius, dwarf galaxies and globular clusters | none | done, PR #1851 |
| GEN.238 | Wanderers: hypervelocity stars reach out to the grid, and kicked neutron stars and black holes are an ejecta population | none | done, PR #2132 |
| GEN.239 | High-velocity clouds and the Magellanic Stream as placed gas clouds (later) | none | open |
| GEN.240 | The three scatters fill the whole sphere with one algorithm: band groups, the phenomena pass on the object-first sampler, and a component pass | none | done, PR #1994 |
| GEN.241 | Every nebula gets the stars it needs as real systems made with the nebula, inside its bounds | none | done, PR #2144 |
| GEN.242 | A pre-main-sequence state for young stars, so protostars can exist as real stars | none | done, PR #2009 |
| GEN.243 | Wolf-Rayet stars and ring nebulae: a W state for the last 0.3 Myr of very massive stars, and nebula class X | none | done, PR #2178 |
| GEN.244 | Young open clusters and OB associations as components (later) | none | done, PR #2253 |
| GEN.245 | Debris disks around A and F stars (later) | none | dropped, superseded by GEN.1278 |
| GEN.246 | Luminous blue variables and hypergiants (later) | none | open |
| GEN.247 | Accreting white dwarf binaries: novae, cataclysmic and symbiotic variables, Type Ia progenitors (later) | none | dropped, superseded by GEN.271 |
| GEN.248 | Tidal streams as placed components of the halo (later) | none | open |
| GEN.249 | Be stars, carbon stars and Mira variables as star attributes (later) | none | open |
| GEN.250 | A phenomena registry: one table for every kind of object, with a completeness test | none | done, PR #1700 |
| GEN.251 | Sector fill stages on their own random streams, and a system pass so every object that can have a system rolls for one | none | done, PR #1815 |
| GEN.252 | Brown dwarfs as stars: an L, T and Y state for companions and primaries, with the brown-dwarf desert | none | done, PR #2164 |
| GEN.253 | White-dwarf pollution flag and cool white dwarf presets | none | done, PR #2681 |
| GEN.254 | Superbubble field beside the nebula field (the Local Bubble cavity) | none | done, PR #1814 |
| GEN.255 | Drawn jets: Herbig-Haro flows, microquasar jets and pulsar jets along their spin axes | none | open |
| GEN.256 | A radiation hazard score derived from distance to hot stars, Wolf-Rayet stars, remnants and magnetars | none | open |
| GEN.257 | A Fermi-bubble overlay on the Galaxy Map | none | open |
| GEN.258 | Protostars embedded in giant molecular clouds | none | done, PR #2674 |
| GEN.259 | Intermediate-mass black hole share gives about 100,000 in the Galaxy against a handful of candidates (bug) | none | done, PR #2112 |
| GEN.260 | Scatter member columns and tables: a scatter row is a system with a barycentre, a total mass and a stored tree of members | none | done, PR #1757 |
| GEN.261 | The member-tree generator: stars, brown dwarfs, remnants and protostars in stable hierarchies up to twelve members | none | done, PR #1705 |
| GEN.262 | Companions in the scatter passes: the mass, luminosity and phenomenon passes draw members, with a rate correction so pairs are not double counted | none | done, PR #1793 |
| GEN.263 | Promote every bound compact pair to the scatter, whatever its mass | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.264 | The fill builds a system from its stored members; the system pass keeps only planets, moons and belts | none | done (PR 7565, Train 66, 2026-11-29) |
| GEN.265 | Nightly motion of a system: the barycentre moves with the system mass, members are computed from their stored phase on read | none | done, PR #1766 |
| GEN.266 | Compact-binary orbit rules: a black hole or neutron star with a star, tight compact pairs and tertiaries | none | done, PR #1771 |
| GEN.267 | A MAX_STARS setting and a --stars N directive, with a prevalence knob for five or more stars | none | done, PR #2704 |
| GEN.268 | System-type registry: a SYSTEM_TYPE_RATES dict with one entry per catalogue type, and a completeness test | none | done, PR #1702 |
| GEN.269 | Interaction states in the star model: a Roche classifier, `interaction` on every pair, member state and flags, rejuvenated age and the new kinds | none | done, PR #2481 |
| GEN.270 | Close-binary types: contact, Algol, spectroscopic and eclipsing flags, tertiary shares, merger products and Be stars | none | done, PR #2879 |
| GEN.271 | White-dwarf binary types: close double white dwarfs, post-common-envelope pairs, cataclysmic variables, AM CVn, symbiotic and barium stars | none | done, PR #2928 |
| GEN.272 | Accreting compact binaries: X-ray binaries, accretion luminosity, microquasars, spider pulsars and compact triples | none | done, PR #3055 |
| GEN.273 | Young groups and trapezia: the `group` node, offset and velocity columns, a decay age and the remnant draw | none | done, PR #5500 |
| GEN.274 | Cluster-hosted compact binaries and runaway bookkeeping: `runaway_origin` and the compact companion left by a supernova | none | done (PR 7554, Train 66, 2026-11-29) |
| GEN.275 | Substellar and circumbinary types: brown-dwarf and planetary-mass companions, circumbinary disks and planets | none | dropped, superseded by GEN.331, GEN.332 |
| GEN.276 | The sphere-to-key-runs cover: `sphere_runs` over the existing cell key (at most 256 merged runs) | none | done, PR #1966 |
| GEN.277 | Design note: which of the later phenomena are scattered, backfilled or stay sector-fill-only | none | done, PR #1721 |
| GEN.278 | Magnetar scatter class: magnetars drawn as scatter rows of young neutron stars | none | done, PR #1805 |
| GEN.279 | A realistic galactic core from the density and generation model (replaces the dropped one-off nuclear-cluster object GEN.155) | none | done, PR #1728 |
| GEN.280 | Galactic core density: nuclear star cluster and nuclear disc terms in the density model, replacing the Gaussian core of ADM.49 | none | done, PR #1855 |
| GEN.281 | Galactic core cell star ceiling and fill luminosity cap: a dense cell fills only stars at or above the cap, and the unresolved count and mass are computed from the address | none | done, PR #1820 |
| GEN.282 | Galactic core gas and young terms: the central molecular zone, the nebula rate and young clusters (Arches, Quintuplet, the central parsec) | none | done, PR #2255 |
| GEN.283 | Scatter limits by place: a core luminosity floor and mass limit, a halo luminosity floor (default 500, lowest 50), and the baseline everywhere else | none | done, PR #1904 |
| GEN.284 | Planet survival at the galactic core: a metallicity factor and a survival formula instead of the hard cut | none | done, PR #2640 |
| GEN.285 | Nuclear mass components in the galactic potential for the orbital update | none | done, PR #5500 |
| GEN.286 | Horizontal-branch and AGB phases in the stellar evolution model | none | done, PR #1932 |
| GEN.287 | The stellar evolution model spreads giant-branch stars evenly in log luminosity, which probably overstates the bright giants by about a factor of two against real halo counts (bug) | none | done, PR #1932 |
| GEN.288 | Rename the PHI-6 equipment tier "Sealed suit" to "Environment suit" everywhere | none | done, PR #1779 |
| GEN.289 | Planets and moons kept as the universal point-in-space object, with point mass and movement vector stored, so perturbations have somewhere to land | none | done, PR #2108 |
| GEN.290 | An encounter search that cannot miss a pass at large steps (100 years per second) | none | dropped, folded into GEN.2160 |
| GEN.291 | A bound planet becomes a rogue planet when an encounter unbinds it: the unbind and capture test and the event log | none | dropped, folded into GEN.2160 |
| GEN.292 | Run the orbital update for a stated span in one go from the command line (elapsed years) | none | open |
| GEN.293 | Long-step rules for hypervelocity stars that leave the sector grid and for parabolic comets | none | open |
| GEN.294 | Every object in the galaxy is held as one SpatialPosition3D with its position, point mass and movement vector stored as columns | none | done, PR #1952 |
| GEN.295 | Nebulae as point groups whose shape follows the orbital update (design and research) | none | open |
| GEN.296 | The uncharted-star information panel shows the star's metallicity [Fe/H], which is already stored on bright_stars | none | open |
| GEN.297 | Calibrate the cluster generator against the Harris file: its distributions guide the laws, and no real cluster is placed in any galaxy | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.298 | Remnants read the superbubble: the remnant size at build and the remnant factor use the bubble a supernova sits in | none | done, PR #2132 |
| GEN.299 | The Quantity class (the unit class): one value, every unit version always available, all conversions and the shared ladders | none | done, PR #2490 |
| GEN.300 | Every quantity in the code moves onto the Quantity class, and hand conversions are removed | none | dropped, folded into GEN.349 |
| GEN.301 | Headline of 8.1: the new generate scatters, accurate galactic generation and scattering including the halo | none | open |
| GEN.302 | A region object: a sphere, box, shell, band, wedge or set of sectors, and the systems and phenomena inside it | none | open |
| GEN.303 | Per-cell system cap as a configuration option: `generation.cell_cap`, default 5,000, lowest 500, highest 50,000 | none | done, PR #5598 |
| GEN.304 | The canonical fingerprint encoder: floats to 9 significant digits, SHA-256, structural and float digests | none | done, PR #2578 |
| GEN.305 | Store a leaf digest at save time and build the tree: roots and region digests | none | done, PR #2617 |
| GEN.306 | Population seeds keyed on the object, not on row ids | none | done, PR #1942 |
| GEN.307 | The object-ID collision number keyed on the lower address | none | done, PR #2595 |
| GEN.308 | A block-first sampler for the backfill: a Poisson candidate count from the block's density bound, then thinning | none | done, PR #2070 |
| GEN.309 | The backfill picks the draw path per block and gives the same stars wherever it lands | none | done, PR #2934 |
| GEN.310 | Fill a whole block of the shell ladder: planetgen generate --block and the queue job | none | done, PR #3159 |
| GEN.311 | Built systems store and load their orbit tree: insert_star_system, load_star_system and serialization read and write orbit_nodes | none | done, PR #2481 |
| GEN.312 | Naming for trees: path codes (Aa, Ab, Ba) with branch words at wide splits, and planet stems such as Pikkita Ba I | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.313 | Orbital update of built systems: advance_orbital_phases for nodes and the GEN.109 hooks | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.314 | Planet zones in a hierarchy and flux sums: S-type and P-type windows per node (Holman-Wiegert) and the flux a planet receives from every member | none | done, PR #2125 |
| GEN.315 | A fill builds a system from its stored members and nodes; the system pass keeps only planets, moons, belts and disks | none | done (PR 7565, Train 66, 2026-11-29) |
| GEN.316 | Stages D and G draw a member tree for every object the fill creates, and the two-star classes are retired | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.317 | Pulsar planets and the radiation environment of neutron stars | none | done, PR #2265 |
| GEN.318 | White-dwarf and planetary-nebula-star rows of the system pass: engulfment of inner planets and the planetary nebula's circumbinary disk | none | done, PR #2307 |
| GEN.319 | Nebula rates read the profile: young and old shares, the cell's gas and the Type Ia share as profile fields | none | done, PR #2003 |
| GEN.320 | build_nebula_with_contents: every hosted nebula gets its stars as real systems inside its bounds (classes C, G, F, planetary, remnants, P and Q) | none | done, PR #2014 |
| GEN.321 | Emission regions D and E: the ionizing members of a young cluster in a Plummer sphere, cut by sector cube | none | done, PR #2144 |
| GEN.322 | Band groups and the halo term: the bright-star and mass passes cover the 262 kpc reach | none | done, PR #1991 |
| GEN.323 | The phenomena pass runs on the object-first sampler | none | done, PR #1992 |
| GEN.324 | A component pass: clusters, the Clouds and Sagittarius place their stars, and the fill adds the component's density to lambda | none | done, PR #1993 |
| GEN.325 | Planet cull in dense components by the survival formula and the metallicity factor | none | done, PR #2624 |
| GEN.326 | Blue stragglers in clusters: N_BSS scales as the core mass to the 0.4 | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.327 | The group node and the remnant draw: offset and velocity columns, a decay age, and the lightest member ejected | none | done, PR #3217 |
| GEN.328 | Groups at fill in star-forming cores and OB regions | none | done, PR #3920 |
| GEN.329 | Runaway bookkeeping: runaway_origin and the compact companion left by a supernova | none | done, PR #2634 |
| GEN.330 | Cluster-hosted compact binaries: the cluster rates replace the field fractions | none | done (PR 7554, Train 66, 2026-11-29) |
| GEN.331 | Substellar companions: brown-dwarf close (the desert) and wide companions, brown-dwarf pairs and planetary-mass companions | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.332 | Circumbinary and S-type planets, circumbinary disks and rogue planet pairs at fill | none | done, PRs #6387, #6388, #6430 (Train 27), #6495 (11:23 AM EST 11-14), #6494 in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| GEN.333 | Scatter limits by place: the tier chosen per band by the dominant lambda term, applied in the passes, the backfill and the fill | none | done, PR #1904 |
| GEN.334 | Pair closest-approach library: sweep, pair windows, window cap and chunking | none | done, PR #2473 |
| GEN.335 | One definition of the stored point columns, and a test that lists every object table | none | done, PR #1883 |
| GEN.336 | Compact and free objects hold a velocity vector and a mass: stars, black holes, neutron stars, rogue planets, interstellar comets, asteroid fields, nebulae, remnants | none | done, PR #1952 |
| GEN.337 | Epoch, vector and mass for the rest: belts, quasars, comets, facilities, scatter points and members | none | done, PR #1952 |
| GEN.338 | The galactic potential as one pure module: Hernquist bulge, Miyamoto-Nagai disk and NFW halo, with settings and the rotation-curve tests | none | done, PR #4526 |
| GEN.339 | Generated and stored galactic velocities follow the potential: the old curve is replaced, dispersions are seeded, stored velocities are reseeded | none | open |
| GEN.340 | One star stepper: kick-drift-kick in the potential, a step per object, on arrays | none | done, PR #5500 |
| GEN.341 | Influence-set search: every object inside the largest nearby Hill sphere, found by sector bounds, with cover lists and a brute-force check | none | done, PR #2473 |
| GEN.342 | The acceleration kernel: the pull of the influence set plus the galactic gradient, as one function, and the velocity update from it | none | done, PR #4530 |
| GEN.343 | The IAS15-class adaptive encounter step with the reversible Hill-radius switch (tier 3 of the propagators): host, siblings, moons and outside perturbers integrated through an encounter | none | open (unassigned) |
| GEN.344 | Hill-radius warnings by the gravitational criterion, to the debug and activity logs | none | dropped, folded into GEN.2160 |
| GEN.345 | Collision outcomes as a pure function: regime table, giant merger, fusion check, conservation | none | done, PR #2473 |
| GEN.346 | Applying a collision to the galaxy: new asteroid field, merged giant, merger-remnant star, retired bodies, events | none | dropped, folded into GEN.2160 and GEN.2136 |
| GEN.347 | The last-collisions admin view and the test that runs the whole collision path | none | dropped, folded into GEN.2163 |
| GEN.348 | Describer, CLI query lines and class page ranges take Quantity | none | done, PR #2539 |
| GEN.349 | API output and stored-column readers take Quantity; the grep test fails on a hand-written conversion factor; the old helpers are removed | none | open |
| GEN.350 | Class R, sub-Neptune, with the envelope-survival rule and the Hycean flag (class T stays: it is the sub-Neptune row of the classifier) | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.351 | Class U, icy world | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.352 | Classes W and X, subsurface ocean bodies | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.353 | Class Y, Titan-like world | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.354 | Class Z, lifeless temperate world | none | dropped (revoked by Boss's full-build sweep 8:16 PM EDT 10-29: new class letters R, U, W, X, Y and Z conflict with conditions-based classes (10-23) and 'all 20 letters stay' (10-28); the part that stands is GEN.963) |
| GEN.355 | Atmosphere retention module with its test table | none | done, PR #4132 |
| GEN.356 | Class N re-scoped as the hot, lifeless world; its life chemical and hidden timeline removed | none | dropped (classes are derived from the finished body (cut-over epoch 121); Lane 14 classifier re-read 2026-10-30, reports/core4-classifier-reread-2026-10-30.md: the clause is a fixed letter rule the derived classes make moot) |
| GEN.357 | Generation knows the cloud it sits in: surrounding_cloud extended, containers found early, StarSystem.apply_cloud | none | done, PR #3367 |
| GEN.358 | GEN.94's rules and the four exotic-environment additions reach planet formation | none | open |
| GEN.359 | Sector fill links cluster stars to their cluster and names the cluster at its first fill | none | done, PR #5334 |
| GEN.360 | Asteroid fields and belts render from their uid: one seeded generator in a shared asteroidfield.js for dust, rocks and heroes | none | open |
| GEN.361 | The asteroid field page has a 3D view | none | done (PR 7304, Lane 05, merged 4:34 PM EST 11-19: the asteroid field page has its own 3D sensor view with the real body count over 1 km, column density and freeze-out time) |
| GEN.362 | Rocks are instanced meshes in chunks with three levels of detail, within a frame budget | none | open |
| GEN.363 | Belt bodies move on the GPU: the vertex shader solves Kepler from per-instance elements | none | open |
| GEN.364 | Adaptive per-cell system cap: above the cap the luminosity floor rises per cell until what is resolved fits, brightest stars first, with no step at the ceiling | none | done, PR #1868 |
| GEN.365 | Hot white dwarf and planetary-nebula central star radius disagrees with the radius that its luminosity and temperature imply (bug) | none | done, PR #4385 |
| GEN.366 | Check the reference satellite table against [R2972]: it only tests that the derived population looks plausible | none | done, PR #4357 |
| GEN.367 | The Magellanic Clouds' gas is not in `kind_factors` and `nebula_field`: the Clouds hold stars but no nebulae | none | done, PR #5282 |
| GEN.368 | Plan the appearance rates of everything the Milky Way supplies as fixed content: the count, place and size laws, with sources, so a random galaxy draws them from its seed | none | done, PR #1960 |
| GEN.369 | Satellites drawn from the galaxy seed: count, distance, mass, size, profile, [Fe/H] and age are calculated from stated laws, with no Milky Way option | none | done, PR #2638 |
| GEN.370 | Hill spheres, keep-out spheres and the default tidal distance use the Milky Way's mass and Sol's distance for every galaxy: take the galaxy's own enclosed mass and the cell's own distance (bug) | none | done, PR #2460 |
| GEN.371 | Feasibility study: generate the satellite galaxies through the scatter, making only the region each one occupies | none | done, PR #5558 |
| GEN.372 | Numeric precision audit at galactic scale: every float coordinate and sum, how far it gets from its origin, where the first error shows, and what needs a wider or split representation | none | done, PR #1959 |
| GEN.373 | Massive multiples sit in young regions: set `prevalence` from the cell's young share, with a derived cap on the rise | none | dropped (Boss, 2026-10-17, 10:07 AM EDT, his card answer as Lane 14 reported it) |
| GEN.374 | Orbit phase formulas reduce first, and the JavaScript Kepler solver uses tolerance 1e-12: Python, SQL and JavaScript agree | none | done, PR #2473 |
| GEN.375 | Field kernel subtracts a local origin before its loop in `physics/sector_path.py` | none | done, PR #4892 |
| GEN.376 | Region test uses the haversine form for angles under 1e-3 rad in `galaxy/region.py` | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.377 | Scatter limits by place for the neutron star and black hole scatter below the cut: the core and halo tiers apply to it, not one global mass cut | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.378 | The galaxy type families: the checked design with its scaling relation table and the draw order | none | done, PR #2368 |
| GEN.379 | The density model as a list of components, each with an amplitude that may be 0, and a mass for each component | none | done, PR #2531 |
| GEN.380 | The galaxy type draw: stellar mass from a Schechter function, then the family from the mass-dependent fractions, then the halo mass | none | open |
| GEN.381 | A Sérsic spheroid as a density component: index, effective radius, axis ratios and orientation, with a mass | none | open |
| GEN.382 | The spiral family: scale length and height, bulge-to-total, bar, arm count and pitch angle from mass and Hubble stage | none | open |
| GEN.383 | The elliptical family: Sérsic index and size from mass, intrinsic axis ratios, no disk, arms or bar, an old population | none | open |
| GEN.384 | The lenticular family: a smooth disk and a large bulge, no arms, old stars and almost no gas | none | open |
| GEN.385 | The irregular and dwarf families: a clumpy exponential or Sérsic body with young stars, and an old dwarf spheroid | none | open |
| GEN.386 | Population mix, star-formation history and gas fraction by family: the young share that the nebula and profile rules read | none | open |
| GEN.387 | Globular clusters, the nuclear cluster and the central black hole follow the family's spheroid and halo | none | open |
| GEN.388 | The home position by family: one rule of the shape, with the spiral rule as the disk case | none | dropped (Boss, 2026-10-16, 9:43 PM EDT: the galaxy stores no home position; the map starts where sectors are generated) |
| GEN.389 | Galaxy creation draws the family from the seed and stores it, with the family in the log, the API and the version check | none | open |
| GEN.390 | Headline of 9.4: generate a galaxy of any known type, with spiral, lenticular, elliptical, irregular and dwarf families from one set of rules | none | open |
| GEN.391 | Superbubbles shape the stars: the design of the bubble field as a density modulation, with its bounds and touch points checked | none | open |
| GEN.392 | A bubble field handle on the galaxy shape: seed-carried bubbles with a box cut, a certified maximum factor and a bubble-free density read | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.393 | The density terms apply the bubble factors at one call site per form, with a golden test that no bubble means identical density | none | done (PR 7574, Train 67, 2026-11-29) |
| GEN.394 | The scatter bounds and the phenomena pass respect the bubble factor: a certified bound in band_majorants and per-position thinning | none | done (PR 7574, Train 67, 2026-11-29) |
| GEN.395 | Sector build follows the bubbles: the fill count from the cell mean, star positions weighted by the factor, shown in the profile and the region query | none | done (PR 7574, Train 67, 2026-11-29) |
| GEN.396 | Revisit the Yerkes class III luminosity range: 50 to 1000 solar luminosities sits above many dim red giants | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.397 | `planetgen plan` stage 2 prints the progress weight as the number of phenomena to place (bug) | none | done, PR #2124 |
| GEN.398 | The massive-star and bright-star passes place more stars than their log lines expect: 70 and 12 percent over (bug) | none | done, PR #3162 |
| GEN.399 | Research the halo mass function and compare it with the halo mass approximation GEN.368 uses | none | done, report gen399-halo-mass-function-2026-10-31.md |
| GEN.400 | The galaxy's mass chain: stellar mass from the Schechter function, the halo mass by the approximation, the virial radius and the concentration | none | done, PR #2011 |
| GEN.401 | The shape of the stars from the stellar mass: disk length and height, thick disk, bulge, bar and arms replace the generate defaults | none | done, PR #2051 |
| GEN.402 | The central black hole mass and the nuclear cluster follow the bulge: the M-bulge and M-sigma relations replace the fixed ranges | none | done, PR #2224 |
| GEN.403 | The globular cluster count follows the halo mass: the system mass from the halo mass replaces the fixed count of 157 (bug) | none | done, PR #2638 |
| GEN.404 | The Sun radii are removed: every use of a home or Sun radius becomes a calculation at the object's own position | none | done, PR #2270 |
| GEN.405 | Metallicity and rates by position from the galaxy's own model: the mass-metallicity relation and the local rates replace the fixed gradient and the quoted-at-the-Sun values | none | open |
| GEN.406 | Research the population ages and velocity dispersions by component, the thick disk scaling and the stellar halo fraction so they become laws | none | done, PR #2022 |
| GEN.407 | Correct the horizontal-branch and red giant tables to the checked sources: the RGB time law, the evolutionary flux, the HB colour row, the extreme HB luminosity and the tip | none | done, PR #1985 |
| GEN.408 | Research: verify the atmosphere sources and say what is missing | none | done, PR #1951 |
| GEN.409 | The atmosphere colour design: the checked plan for the gas table, the mixture, the stored values, ozone, aerosols and the colour model | none | done, PR #2063 |
| GEN.410 | One table of the gases and compounds that can be in an atmosphere, with every compound the descriptions mention | none | done, PR #2508 |
| GEN.411 | The atmosphere's molar density comes from its per-gas partial pressures, so mixture, pressure and density always agree | none | done, PR #3311 |
| GEN.412 | Generation records the albedo and the greenhouse multiplier it drew, and the temperature is exactly what they give | none | done, PR #2812 |
| GEN.413 | Ozone in the mixture: the column and partial pressure from the oxygen, the star's UV and the Chapman balance | none | done, PR #2761 |
| GEN.414 | Haze, dust and cloud: derived or drawn optical depths for every planet and moon | none | done, PR #2856 |
| GEN.415 | Every compound the planet descriptions mention comes from the gas table, and the atmosphere text is written from the stored mixture | none | done, PR #3472 |
| GEN.416 | Blackbody colour of a star: Planck to the CIE curves to sRGB, as the first part of the photometry library | none | done, PR #2566 |
| GEN.417 | Rayleigh optical depth of the mixture: per-gas cross sections from the table and the air column from pressure and gravity | none | done, PR #2724 |
| GEN.418 | Atmosphere colour of a solid world: the absolute colour of the air with ozone, haze, dust, cloud and the ground's bounce | none | done, PR #2768 |
| GEN.419 | Atmosphere colour of gas and ice giants, read at a reference level in the cloud tops | none | done, PR #2773 |
| GEN.420 | The descriptions show the atmosphere colour: a swatch and a word in the planet and moon facts, in every output | none | done, PR #2791 |
| GEN.421 | Headline of 9.0: what every body and atmosphere is made of, and the atmosphere colour that follows from it | none | open |
| GEN.422 | Stop the recalculation redraw and order the steps so pressure, mixture and temperature agree after the cold-side freeze-out | none | done, PR #3311 |
| GEN.423 | Atmosphere density, scale height and the greenhouse multiplier follow from the mixture | none | done, PR #3474 |
| GEN.424 | The balance gas is a named gas with its own molar mass, and habitability reads and writes the mean molar mass of the stored mixture | none | done, PR #3110 |
| GEN.425 | Research: verify the mass-radius and equation-of-state sources and say what is missing | none | done, PR #1957 |
| GEN.426 | The bulk composition design: the fractions, the equation of state, the draws and the derived density, mass and gravity | none | done, PR #2063 |
| GEN.427 | One table of the bulk materials with their equation-of-state constants and the source of each | none | done, PR #2580 |
| GEN.428 | Planets and moons draw their bulk composition fractions instead of carrying a fixed text | none | done, PR #2751 |
| GEN.429 | Bulk density, mass, radius and gravity are derived from the composition fractions with the mass-radius relation | none | done, PR #2751 |
| GEN.430 | The planet and moon descriptions state the composition from the stored fractions | none | done, PR #3378 |
| GEN.431 | Research: what is in the atmospheres of every kind of world, and the numbers each compound needs | none | done, PR #1970 |
| GEN.432 | Research: what rocky, icy and giant bodies and their small relatives are made of, and the numbers each material needs | none | done, PR #1972 |
| GEN.433 | Research: what stars and stellar remnants are made of, and the numbers each needs | none | done, PR #1972 |
| GEN.434 | Research: radiation through atmospheres and at the ground, and the numbers it needs | none | done, PR #1972 |
| GEN.435 | The stellar composition design: the abundance relations, what is stored and what is derived, and the remnants | none | done, PR #2063 |
| GEN.436 | The radiation design: atmospheric transmission and greenhouse by band, shielding by column, and the ground's own dose | none | done, PR #2063 |
| GEN.437 | The composition model: how the element, compound, material and body tables link, and what is stored against derived | none | done, PR #2063 |
| GEN.438 | One table of the elements and their isotopes: atomic data and the radioactive isotopes' half-lives and decay energies | none | done, PR #2184 |
| GEN.439 | The stellar composition relations: abundances by population, age and [Fe/H], and the remnants' layers | none | done, PR #2208 |
| GEN.440 | Star composition is derived from the stored [Fe/H], age and population, for every star, remnant and brown dwarf | none | done, PR #2208 |
| GEN.441 | Surface and crust composition: the minerals, ices and ocean on the ground, from the bulk fractions, the temperature and the air | none | done, PR #3335 |
| GEN.442 | Asteroids, comets, rings and dwarf planets draw their composition from the formation distance and the snow line | none | done, PR #2956 |
| GEN.443 | Atmospheric radiation: transmission by band and the greenhouse effect from the stored mixture, the aerosols and the cloud | none | done, PR #2910 |
| GEN.444 | Surface radiation: the ground-level dose from the air's shielding and the ground's own radiogenic content | none | done, PR #6505 in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| GEN.445 | Habitability, toxicity and the UV index read the derived radiation instead of the proxies | none | done, PR #FOLDED |
| GEN.446 | The descriptions state the composition of stars, surfaces and small bodies, and the radiation at the surface | none | open |
| GEN.447 | The wide-pair encounter limit uses the relative-velocity dispersion and the mass-weighted perturber mass | none | done, PR #2100, #2101, #2102 |
| GEN.448 | Massive stars get binaries between 0.25 and 50 AU, so the metallicity trend reaches the separations where it was measured | none | done, PR #2100, #2101, #2102 |
| GEN.449 | The companion table for mid and early B stars is raised to the observed frequencies | none | done, PR #2100, #2101, #2102 |
| GEN.450 | The star-formation profile's radial slope: reconcile the Schmidt index with the observed gradient, with the choice named | none | done, PR #2776 |
| GEN.451 | The mantle redox mean follows the meteorite building blocks: a young rocky planet starts reduced, not at the modern Earth's 3.5 above the iron-wuestite buffer | none | done, PR #2820 |
| GEN.452 | The condensation table is replaced by the checked saturation curves: the hydrogen sulphide row is a copy of the sulphur dioxide row, and carbon dioxide, sulphur dioxide and the cold gases are 2 to 20 K off (bug) | none | done, PR #3041 |
| GEN.453 | The radiation constants are corrected: the dipole cutoff scales with moment over radius squared, the dose curve against the column and the field factor follow the measured and simulated tables (bug) | none | done, PR #2726 |
| GEN.454 | Giant planets, ice giants and brown dwarfs draw their atmosphere mixture from the equilibrium chemistry sequence: by temperature, pressure, metallicity and quench | none | done, PR #2820 |
| GEN.455 | Airless bodies and comets draw an exosphere or coma from their surface composition, temperature and the star's wind: the sodium and potassium tails and the production rates | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.456 | Lava worlds and hot rocky planets draw a vapour atmosphere over the magma from the surface composition and temperature: sodium, potassium, silicon monoxide, magnesium, iron and the oxides | none | done, PR #2820 |
| GEN.457 | The small bodies and moons composition design: the taxon and comet draws, compaction, the moon origin types and the ice fraction | none | done, PR #2374 |
| GEN.458 | Each system draws its snow line, 0.2 dex around the 170 K blackbody position, and stores it once; the fixed 2.7 AU constant goes | none | done, PR #2655 |
| GEN.459 | One radiogenic module: heat from the isotope-wise decay of potassium, thorium, uranium and aluminium-26, drawn from the host star's abundances, replaces the bulk-silicate values that are 37 to 50 percent too high and the separate ground-dose draw (bug) | none | done, PR #2868 |
| GEN.460 | Giant planets and brown dwarfs get their radius and heavy-element content from the checked laws: the heavy-element mass law, the Fortney and Baraffe tables with inflation, and the burning limits shifted by metallicity and helium (bug) | none | done, PR #2912 |
| GEN.461 | The hydrosphere reads the stored water mass fraction: the compressed water-layer depth, the base pressure, the high-pressure ice and the liquidus are recomputed, and the class label follows from the water share (bug) | none | done, PR #2993 |
| GEN.462 | Ground albedo by band: the area-weighted colour of the ground, ice and ocean cover with space weathering, handed to the atmosphere colour once | none | done, PR #3920 |
| GEN.463 | The neutron star's radius is derived from sourced mass-radius relations instead of the fixed range of 10 to 13 km (bug) | none | done, PR #2112 |
| GEN.464 | The disk solids law reads the star's metal mass fraction Z over Z0, not 10 to the power of [Fe/H], which is off by 1.7 to 3 times in metal-poor alpha-enhanced stars | none | done, PR #3493 |
| GEN.465 | A second extraction pass over the sources the body and atmosphere research could not reach and that are reachable now | none | done, PR #2645 |
| GEN.466 | Moons draw their origin type, ice fraction and composition from the parent, the circumplanetary ice line and the age | none | done, PR #3282 |
| GEN.467 | The main-sequence lifetime is derived from sourced stellar relations instead of the fixed 10 Gyr for one solar mass and a power law of -2.5 (bug) | none | done, PR #2112 |
| GEN.468 | Settle the water share beyond the snow line: the Marboeuf-derived 0.14 to 0.39 of the solids against the convention of about 0.5 | none | done, PR #2644 |
| GEN.469 | The disk's star-formation history from the gas law: the local B-star share is 0.2 percent against the observed 0.04 percent | none | done, PR #2139 |
| GEN.470 | One saturation-pressure function p_sat(species, T) for the gases and ices: the Fray and Schmitt polynomials, water by Feistel and Wagner, and its tests | none | done, PR #2590 |
| GEN.471 | Clathrate hydrates and eutectic brines for icy crusts and ocean moons: the dissociation pressures and the liquid range below 273 K | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.472 | One gated possibility-table format and loader: every composition category is a table of possibilities with a class gate and a weight, drawn by the normalised weights of the rows that pass | none | done, PR #2061 |
| GEN.473 | Replace the asteroid taxon shares and the zone kernel, measured in the Solar System belt, by a derived or general distribution | none | open |
| GEN.474 | Replace the Earth rock-type library, measured on Earth, by ground types derived from the bulk composition and the melting of the mantle | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.475 | Meteorite groups become outputs and not inputs: regions of composition space reachable from the drawn bulk, with the measured groups kept as calibration | none | open |
| GEN.476 | Aluminium-26 and iron-60 follow from the star's formation environment, not from the Solar System's own value and range | none | done, PR #5500 |
| GEN.477 | The asteroid belt and field composition is drawn from the star, the distance and the belt's mass, not four names drawn uniformly from a list of 84 (bug) | none | done, found built (Lane 06 check 9:38 AM EST 11-16: physics/small_body_composition.py draw_belt and draw_field from taxon tables, called from generation/belt.py and phenomena/asteroid_field.py; makeup stored in asteroid_belts.makeup; tests test_small_body_composition, test_db124_small_body_makeup, test_small_body_wiring) |
| GEN.478 | The atmosphere possibility tables: the 16 categories and 104 rows of part 09, loaded through the gated table loader, with every row that has no sourced weight flagged and drawn from its bracket | none | done, PR #2587 |
| GEN.479 | The class atmosphere mixes contradict the checked chemistry: classes C, D and S have no mix, free oxygen sits in seven classes with no life rule, class L is 60 percent argon, E and F hold ammonia and methane at 340 to 400 K, N reads reducing and is oxidised, and I, J and T share one mix in every zone (bug) | none | done, PR #3729 |
| GEN.480 | Source the occurrence weights of bare rock, hydrogen-helium envelope and water-rich worlds and of the envelope metal fraction, by radius, mass and insolation (AR1) | none | done, PR #3853 |
| GEN.481 | Source the volatile delivery against formation distance: the water mass fraction by a_form and the snow-line law over time (AR2) | none | done, PR #3220 |
| GEN.482 | Source the magma-ocean fO2 prior against mass and the oxidation law of the later mantle (AR3) | none | done, PR #3220 |
| GEN.483 | Source the cosmic-shoreline constants and the pressure caps by retention regime (AR4) | none | open |
| GEN.484 | Source the giant planets' C/O distribution and the fraction of carbon-rich hosts (AR5) | none | done, PR #3840 |
| GEN.485 | Source the hot-Jupiter thermochemistry above 2200 K, a Kzz distribution and the edges of the 1500 K and 2200 K regimes (AR6) | none | done, PR #3840 |
| GEN.486 | Source the lava-world vapour regimes and the fraction of lava worlds that keep volatiles (AR7) | none | done, PR #3840 |
| GEN.487 | Source the evolved and frost atmospheres: cold vapour pressures, the habitable-zone coefficients, the occurrence of Titan-, Pluto- and Venus-like bodies and the abiotic O2 frequency (AR8) | none | done, PR #3848 |
| GEN.488 | Source the comet coma classes and their volatile ratios (AR9) | none | done, PR #3840 |
| GEN.489 | Source the white-dwarf and pulsar planet options (AR10) | none | done, PR #3853 |
| GEN.490 | Source the trace-gas presence weights (AR11) | none | done, PR #3853 |
| GEN.491 | Source the cloud and haze windows and yields (AR12) | none | done, PR #3853 |
| GEN.492 | Source the ground radioisotope abundances by host and the potassium depletion by body class (AR13) | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.493 | Source the initial-rotation distribution and the saturation time against stellar mass for the host-star UV regime (AR14) | none | done, PR #5500 |
| GEN.494 | Source the brown-dwarf type against temperature and the T/Y boundary near 500 to 700 K (AR15) | none | done, PR #5500 |
| GEN.495 | The comet population table: species ranges and log-normal scatters replace the draw centred on one comet, with a carbon-chain-depleted flag | none | done, PR #2596 |
| GEN.496 | The photolysis lifetime table: species lifetimes at 1 AU for the quiet Sun, the active-Sun factors and the species-specific stellar-spectrum ratios | none | done, PR #2585 |
| GEN.497 | The cold-end vapour pressures: the laboratory-corrected N2, CO, CH4, O2 and NH3 below 50 K and the Span and Wagner carbon dioxide sublimation curve | none | done, PR #2671 |
| GEN.498 | One oxygen-fugacity scale for the generator: the reference fixed, delta-IW stored on it, and the buffers converted | none | done, PR #2583 |
| GEN.499 | The lava-world vapour species and mean molar mass from temperature and composition, replacing the heavy-oxide range of 40 to 60 g/mol | none | done, PR #2820 |
| GEN.500 | The licence audit: the licence column filled for every data source, and the permission list for NIST, JPL, Leiden, Bremen and Karkoschka | none | dropped (Boss, 2026-10-17, 2:35 PM EDT, typed in the project chat: every acquired paper and dataset is usable, so no licence audit) |
| GEN.501 | Source the activity factor of the NH3 photolysis rate from the Huebner and Mukherjee rate tables | none | done, PR #2824 |
| GEN.502 | The giant branch finishes the stellar tables check: the red giant time law as a function of core mass, the tip by metallicity and the branch duration against the observed horizontal-branch ratio | none | done, PR #2112 |
| GEN.503 | The shared tuning harness: a target table, a simulate-and-compare function and a loader that refuses a tunable row without a target | none | done, PR #2753 |
| GEN.504 | The Kepler transit-plus-recovery selection model | none | done, PR #2756 |
| GEN.505 | The mass-radius sample selection model | none | done, PR #2756 |
| GEN.506 | The JWST atmosphere target-selection model | none | done, PR #2756 |
| GEN.507 | The comet admission model by heliocentric distance | none | done, PR #2756 |
| GEN.508 | The white-dwarf pollution detection and settling model | none | done, PR #2756 |
| GEN.509 | Tuned draw builder B1: the radius valley and the envelope | none | done, PR #3025 |
| GEN.510 | Tuned draw builder B2: delivery and water worlds | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.511 | Tuned draw builder B3: retention and lava worlds | none | done, PR #2756 |
| GEN.512 | Tuned draw builder B4: the iron branch | none | done, PR #3250 |
| GEN.513 | Tuned draw builder B5: redox and white-dwarf debris | none | done, PR #2756 |
| GEN.514 | Tuned draw builder B6: radioisotopes | none | done, PR #2756 |
| GEN.515 | Tuned draw builder B7: ground and petrology | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.516 | Tuned draw builder B8: giant planets | none | done, PR #2756 |
| GEN.517 | Tuned draw builder B9: brown dwarfs | none | done, PR #2756 |
| GEN.518 | Tuned draw builder B10: the chemistry module | none | done, PR #2765 |
| GEN.519 | Tuned draw builder B11: aerosol amplitude | none | open |
| GEN.520 | Tuned draw builder B12: the comet sampler | none | done, PR #2760 |
| GEN.521 | Tuned draw builder B13: belts | none | dropped, superseded by GEN.473, GEN.475, GEN.1068 |
| GEN.522 | Tuned draw builder B14: moons and Kuiper belt objects | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.523 | Tuned draw builder B15: host-star activity | none | done (PR 7611, 2026-11-30) |
| GEN.524 | Tuned draw builder B16: halogens and trace gases | none | done (PR 7286, Lane 05, GEN.1559 slice, merged 11:42 AM EST 11-19: draw_trace_gases retired, design_flags kept by design) |
| GEN.525 | Tuned draw builder B17: the design-flag registry | none | done, PR #2756 |
| GEN.526 | Satellites with gas get young and intermediate populations derived from their age history and gas, so the Clouds hold massive stars | none | done, PR #2043 |
| GEN.527 | The second star of a wide pair in a saved runaway system loads back 0.4 m/s off the system's velocity: find the cause instead of loosening the test (bug) | none | done, PR #2075 |
| GEN.528 | The rest of GEN.319: a Magellanic cell shows every class, and the scatter's planetary nebulae are weighted by the old share | none | done, PR #2077 |
| GEN.529 | The pre-main-sequence track takes its Hayashi temperature, birthline radius and energy factor from a sourced table, and the state reaches stars still contracting after 10 Myr | none | done, PR #2112 |
| GEN.530 | A pre-placed star's hosted nebula shows from its scatter row on the maps and pages | none | done, PR #2388 |
| GEN.531 | Boss's research requests from the galaxy laws research (R1 to R15): the observed stellar halo, the dwarf range, the thick disk fits and the cluster system | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.532 | The galaxy shape's thick disk, scale heights and stellar halo come from the research laws instead of the tuning.py numbers (the GEN.401 follow-up) | none | done, PR #2186 |
| GEN.533 | The galaxy shape draws bar presence, axis ratios and angle from the seed, rebuilt each time and not stored in a column | none | done, PR #2186 |
| GEN.534 | A satellite's young stars reach the system-type tables: the young-star system types name `satellite_young` | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.535 | Check the Magellanic gas fraction and supernova-remnant count against the observed Clouds, and the dwarfs that still come out with gas (Leo I) | none | done, report gen535 (GEN.1191, GEN.1192, GEN.1193, TEST.508) |
| GEN.536 | Research the velocity dispersion of molecular gas (CO) in nearby spirals to set the young stars' scale height | none | done, report gen536 (GEN.1181, GEN.1182) |
| GEN.537 | Design the plan configuration: the boundaries of the sector plan, how far scatters go, which sector addresses are valid, and the two switches halo and satellite galaxies (both default off) | none | done, design is section 10 of intergalactic-and-halo-contents.md |
| GEN.538 | The plan configuration is the single source of the plan's boundaries, scatter reach and valid sector addresses: scatter and sector generation read it and never decide them | none | open |
| GEN.539 | The halo command: its own command that switches the halo on or off in the plan configuration (default off) and sets how far the halo reaches | none | open |
| GEN.540 | The satellite galaxies command: its own command that switches the satellite galaxies on or off in the plan configuration (default off), separate from the halo | none | open |
| GEN.541 | The wide-pair perturber mass: black holes carry about twice the second moment of all stars; decide whether remnants stay in it, with the black-hole mass function checked | none | done, PR #2164 |
| GEN.542 | scripts/star_type_by_radius.py fails with a TypeError because the plan arguments now default the disk and arm options to None (bug) | none | done, PR #4309 |
| GEN.543 | Define "usable" for a P-type window so the design table's pair-node row (34% falling to 18%) can be reproduced | none | done, PR #2238 |
| GEN.544 | Revisit the disc's vertical profile: the sech-squared core has half the midplane density of the exponential fits its scale heights come from | none | done, PR #2323 |
| GEN.545 | The mean system mass (0.4 solar, recalled within a factor of 1.5) sets every galaxy's system count once GEN.404 lands: derive it from the generator's own mass distribution | none | done, PR #2434 |
| GEN.546 | Draw a disk star's age from the star formation history inside its window, not uniformly | none | done, PR #2268 |
| GEN.547 | The local B-star share is 0.12 percent against 0.04 observed: find what keeps it three times too high (strict expected failure) | none | done, PR #2268 |
| GEN.548 | Build-time downloads for the isochrone grids, the white-dwarf layers and the neutron-star equation of state, each with a checksum and a labelled stand-in until it lands | none | done, PR #2236 |
| GEN.549 | L dwarfs hotter than 1,500 K are 2 to 4 times too rare against the 20 pc census: use a cooling track that reaches them (strict expected failure) | none | done, PR #2247 |
| GEN.550 | Umbrella (placeholder): one recursive generation process for anything that can have something else orbiting it, from a planet with moons up to a group of star-like objects that each have a system | none | open |
| GEN.551 | Approve the unified orbited-body design note and its eight cards (D1 to D8) before any build of the chain | none | done, PR #2171 |
| GEN.552 | Host registry: the five fixed `system_model` values become pointers to one gated orbiter table per host class, with no change in behaviour | none | done, PR #2214 |
| GEN.553 | One star-like body draw: origin, birth, state and [Fe/H], with the initial-final relation, the remnant mass, radius and age rules in one place | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.554 | Remnant counts follow from the mass function and the star formation history, with a kick step, and Boss's research densities become test targets | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.555 | The pair builder for any masses: planet pairs, brown dwarf pairs and a planet with its moons share one stability test | none | open |
| GEN.556 | `populate(host)`: planets, belts, comets and moons come from the class tables by one recursive routine, and the system pass is absorbed | none | open |
| GEN.557 | Wanderers: a rogue planet becomes a planet with no parent, drawn by the one body chain with an origin table, a notional formation host, the population's age and motion | none | dropped, superseded by GEN.553 |
| GEN.558 | Moons of wanderers: ejection survivors and isolated-disk moons are table rows, and the fixed 20% boolean is gone | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.559 | Unbound comets: a size law and a cut, composition from the comet table, derived activity and velocity | none | open |
| GEN.560 | Research list for the chain: ejection survival of moons, circumplanetary disks of isolated planetary-mass objects, failed-supernova and direct-collapse shares, the size law of interstellar objects | none | done, PR #2924 |
| GEN.561 | The gear and equipment tier follows the words: the kit named on a body is derived from the habitability sentence, not drawn on its own | none | done, PR #2240 |
| GEN.562 | One function for the white-dwarf initial-final relation and for the neutron star and black hole mass draw, with no change in what any seed generates | none | done, PR #2220 |
| GEN.563 | The black hole density follows the mass function and the verified failed-supernova share: one constant changes, the neutron star density stays | none | done, PR #2256 |
| GEN.564 | A refill job for a galaxy under an older generator epoch: clear the fill-level rows of every sector and rebuild them without a rescatter | none | folded into GEN.764 (Lane 11, 7:32 PM EDT 2026-10-24) |
| GEN.565 | The mass object core and its three family classes: StellarObject, PlanetaryObject and SmallBody, with state and parent as data, replace the nine kind classes | none | open |
| GEN.566 | Research: the size-frequency law of small bodies, for belt members drawn on demand and the comet size cut, beside the interstellar size law of GEN.560 | none | done, PR #2800 |
| GEN.567 | Design note: the metallicity-dependent black hole density: the form of f(Z), the birth [Fe/H] of a remnant, and what the scatter reads | none | done, PR #2190 |
| GEN.568 | One registry of every unit the project uses | none | done, PR #2476 |
| GEN.569 | The Quantity value class: the number as given, every other unit answered on first read and kept, declared relations, checks | none | done, PR #2490 |
| GEN.570 | Field declaration: every unit-valued field of the mass object classes declares its kind and native unit, and the one field table serves the serializer | none | open |
| GEN.571 | Replace the ad-hoc unit conversions with the registry, by file group; the golden renews once at 8.1 | none | open |
| GEN.572 | The two rounded unit factors become exact: 63241.077 AU per light-year and 3.26156 light-years per parsec, as one epoch-changing change | none | done, PR #2243 |
| GEN.573 | The position class reads its units from the registry: length unit by key, no bare 1000 or copy of c, mass and mu a declared relation | none | done, PR #2490 |
| GEN.574 | Describe and API: qty() builds a Quantity and the {kind, si} shape becomes {kind, value, unit} | none | done, PR #2806 |
| GEN.575 | Sweep the mass object classes: the 35 unit-suffixed attributes and every quantity held under two units get one declared native unit | none | open |
| GEN.576 | system(host): the one function that groups bodies by their parent link and returns the barycentre sums, the central object's offset and the valid-system check | none | open |
| GEN.577 | Stored planet and moon states become the state of the barycentre of the body and its own members | none | open |
| GEN.578 | The point class gets the local frame and the barycentre system frame, and the system anchor is no longer the nearest star | none | open |
| GEN.579 | The hosting gate: can_host(body) in three parts and the gated table of the satellite share by size class, as labelled stand-in rows | none | done, PR #2800 |
| GEN.580 | Research: the binary and satellite fraction of small bodies by size, and the survival of sub-satellites of moons, to replace the stand-in cut of the hosting gate | none | done, PR #2800 |
| GEN.581 | primary_first(members): before a system is validated the heaviest branch becomes the primary and the others are recalculated, one function for the tree, the fill, moons and free pairs | none | open |
| GEN.582 | Origin and present-state split: fields marked origin or state in the Field table, the draw record held until validation finishes, and the zone and class re-run from the seed | none | open |
| GEN.583 | reparent: the state-preserving change of a body's parent, shared by re-primary at an event, an ejection, a capture and a merger | none | open |
| GEN.584 | The core's kinematic record: velocity, spin axis and rate, mass and epoch in the point, and the derived columns dropped | none | open |
| GEN.585 | Dimensions and unit systems in the registry: every unit carries its exponent vector, the derived kinds are listed, and a constant's number in any coherent system follows from its dimension | none | done, PR #2542 |
| GEN.586 | physics/relations.py: the named laws declared once as data, with a fast float kernel in SI and a Quantity wrapper generated from the same declaration, and a dimension test in the mathcheck gate | none | done, PR #2542 |
| GEN.587 | Replace the hand-written relation sites with the relations module, by file group; the golden renews once at 8.1 | none | open |
| GEN.588 | Optional: operator arithmetic on Quantity for the edges (mass divided by volume gives a density), unscheduled | none | open |
| GEN.589 | Research: the central molecular zone's upper cluster mass and its cloud-shock disruption, so the young clusters of the core match the few that are observed | none | done, research report (gen589-cmz-clusters-2026-10-31.md) |
| GEN.590 | Wire the downloaded isochrones, white-dwarf sequences and neutron-star tables into star composition (after Boss answers the Require / Stand-in card) | none | done, PR #2282 |
| GEN.591 | An elliptical comet's aphelion can exceed its star's Hill sphere in about 10% of runs: the comet bound test fails on main (bug) | none | done, PR #2306 |
| GEN.592 | A capped dense-core cell generates 0 systems when the star scatter was not drawn, while the resolution says 4 to 30 (observation, not traced) | none | done, PR #2327 |
| GEN.593 | Pulsar planets: the disc range stops short of PSR B1257+12's planets, and two of the three formation paths (a captured giant, an ablated companion) leave a pulsar with no planets | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.594 | Each AD dataset (AD1 to AD8) ships its best possible fallback, used only when a run is told explicitly to disregard missing files | none | open |
| GEN.595 | Replace the Solar System comet population shape (GEN.520 D6) with a derived distribution | none | done (PR 6870, Lane 06, merged 10:41 AM EST 11-16: the hand-set comet shape is registered as stand-in rows CMT1 to CMT8, section 6.303, tagged in tuning.py; a derived draw was left unfiled) |
| GEN.596 | A companion below 0.01 solar masses makes multistar.draw_member_tree raise 'no cooling track' (bug) | none | done, PR #2428 |
| GEN.597 | A rocky planet of a wide binary gets flux_variation above 1 (the insolation test passes only on seeds 0 to 59) (bug) | none | done, PR #2399 |
| GEN.598 | CLUSTER_MEAN_SYSTEM_MASS_SOL (0.4, recalled) sets the system count of globular clusters and satellites: derive it as GEN.545 derives the galaxy's | none | done, PR #2478 |
| GEN.599 | A run with missing downloaded data files refuses unless it is told explicitly to disregard them, and then uses the best possible fallback and says so in its header | none | done, PR #2560 |
| GEN.600 | The updater and the downloader print the URL of every file they load | none | done, PR #2464 |
| GEN.601 | Shape dials: the lever table, one registry row per slider (name, flag, label, unit, minimum, maximum, step, Auto default, the law it moves, range source) and the parity test | none | done, PR #2395 |
| GEN.602 | Shape dials: the command-line flags built from the lever table, and the old absolute shape options retired | none | done, PR #2403 |
| GEN.603 | Shape dials: the Scale dial: mass override, compactness in sigma, density, and the any-two-of-three pin logic with the third shown | none | done, PR #2403 |
| GEN.604 | Shape dials: the Structure dial: flatness (scale length over scale height), bulge share and bulge size (scale radius over L) | none | done, PR #2403 |
| GEN.605 | Shape dials: the Edge dial: where the galaxy ends, with the resulting radius and the expected sector and system counts shown before a plan | none | done, PR #2403 |
| GEN.606 | Shape dials: the Halo dial: dark halo mass over stellar mass and the stellar halo share, with r200 shown and a size-halo warning | none | done, PR #2403 |
| GEN.607 | Shape dials: the Census dial: star richness (systems per solar mass, equivalently the mean system mass), advanced and hidden by default | none | done, PR #2443 |
| GEN.608 | Shape dials: the Shape selector, added to the table and the Generate form unfilled: key `spiral`, flag `--shape`, one option for now | none | done, PR #2395 |
| GEN.609 | Shape dials: check the range source of every slider (size-law mass span, flatness, bulge share, bulge size, edge, halo ratios) and record each as verified, derived, bracket or placeholder | none | done, PR #2403 |
| GEN.610 | The `--nuclear-amplitude` help text defines 1 as 'the observed' nuclear cluster and disc (2.5e7 and 1.5e9 solar masses), which are Milky Way values: replace them with a draw from the galaxy's own laws | none | done, PR #2403 |
| GEN.611 | Shape dials: the pattern dial: arm contrast (crest minus trough over crest plus trough, default 0.4), with arm count and pitch angle, replacing the two arm densities | none | done, PR #2403 |
| GEN.612 | Extend the halo, stellar-to-halo and size laws down to dwarf and ultra-faint masses (below 1e8 solar masses), so the shape dials' minimum mass is reachable | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.613 | Investigate the limits of the density algorithm: for which mass, size, flatness and bulge share the galaxy density model stays valid, and what it does outside them | none | done, PR #5500 |
| GEN.614 | The nuclear disc is not softened to the grid: switch it off when its length (0.057 times the bulge radius) is under 2 pc, or soften it like the nuclear cluster | none | done, PR #5096 |
| GEN.615 | Galaxies below the low-mass cut are one disc plus a bulge: no thick disc, bar, stellar halo or nuclear structures | none | done, PR #4830 |
| GEN.616 | Average the galaxy density over each planned sector (or a 3 by 3 by 3 sample) instead of taking its centre point, for galaxies under 28 pc scale length | none | dropped (Boss, 2026-10-21 8:08 PM EDT, replaced by GEN.619) |
| GEN.617 | Show the density ratio D, the share of stars in planned sectors and the outline size under the dials and in the plan output | none | done, PR #2469 |
| GEN.618 | The stellar-to-halo inversion gives a 6e13 solar-mass halo for 2e11 solar masses of stars, the shape dials' mass ceiling: check the Moster inversion at the top end | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.619 | A variable sector edge for small galaxies: 4, 2 or 1 pc chosen by the thin disc scale length, with the one-star outline rule as a density threshold | none | open |
| GEN.620 | The region removal command: its own admin command that deletes the halo or the satellite galaxies from a made galaxy and makes their cells invalid addresses (region argument halo or satellites, needs the switch already off) | none | open |
| GEN.621 | The Scale dial's Auto default draws a galaxy about half the Milky Way's size, with an epoch bump | none | done, PR #2418 |
| GEN.622 | pulsar_radial_factor divides by zero beyond about 580 kpc galactic radius (bug) | none | done, PR #2739 |
| GEN.623 | Data tables carry no licence column or licence check; the licence information lives in DATA-LICENSE.md | none | done, PR #2596 |
| GEN.624 | Satellite galaxies scale with the host galaxy's mass: a small galaxy no longer pays for 11 satellites (decided by Boss; needs a generator epoch) (bug) | none | done, PR #2638 |
| GEN.625 | Tune the Auto galaxy defaults so the plan coverage warning never fires and the average default galaxy is at most half the Milky Way's size (decided by Boss; needs a generator epoch) (bug) | none | done, PR #2627 |
| GEN.626 | The plan's crest line and planned-share figure are wrong: print them from the built density, not a table and a fixed system mass (bug) | none | done, PR #2598 |
| GEN.627 | The outline takes satellites and clusters in by tidal reach, so the candidate sector count is 16 times too high and random starts land in empty cells (bug) | none | done, PR #2638 |
| GEN.628 | The nuclear disc is a fixed 61 times the nuclear cluster, 21 percent of a small galaxy's stars against about 3 percent for the Milky Way: draw it from a law (bug, needs a generator epoch) | none | done, PR #2620 |
| GEN.629 | The comet volatile ratio S=(CO+CO2)/H2O scatters by only 0.1 dex, too narrow against single comets: 67P's 7.8 percent is 3.6 sigma low, so the draw seldom gives its CO and CO2 together | none | done, PR #2744 |
| GEN.630 | GEN.316 part (a): the N-star StarSystem host and the stars.role 'member' migration, still building only the pairs, with readers and loaders updated | none | done, PR #2689 |
| GEN.631 | GEN.316 part (b), narrowed: stages D and G draw their members from draw_member_tree, trees of 3 or more stars build as member stars, and the old companion draw and the two-star probability table are deleted | none | done, PR #2915 |
| GEN.632 | Two code paths still hold their own vapour-pressure constants: rogue_surface.nitrogen_vapor_pressure_pa and the water curve in hydrosphere.py should read the one saturation function | none | done, PR #2938 |
| GEN.633 | The backfill after a run puts its dimmer bright stars only in sectors not yet generated, so a sector holds different systems depending on the order the sectors were generated in (bug) | none | done, PR #3043 |
| GEN.634 | The plan outline takes a whole shell in by its highest band, so the candidate sector count is 3.5 billion where about 1.0 billion expect a system (interval outline) | none | open |
| GEN.635 | The cluster system has no radial profile yet, and the dwarf end of the globular cluster count uses no occupation draw (the Carlsten fits are not built in GEN.403) | none | dropped, folded into GEN.297 |
| GEN.636 | StarSystem._orbit_ceiling_au no longer equals validation.orbit_ceiling_au after the planet survival limit, so test_system_methods_still_delegate fails on main (bug) | none | done, PR #2653 |
| GEN.637 | Re-run the GEN.625 1,000-seed all-Auto sweep on main after GEN.624 and GEN.403 (#2638) | none | done, sweep report gen637-all-auto-sweep-2026-10-28.md, no code |
| GEN.638 | Planets and belts can sit past the survival ceiling because the age is raised after they are placed, so test_wide_binary_system_generates_and_stays_within_bounds[G2V] fails in about 0.4 percent of draws (bug) | none | done, PR #2695 |
| GEN.639 | The planet-mass habitable zone limits and the pre-main-sequence runaway history left open by GEN.146 (design note 4.1) | none | done, PR #3020 |
| GEN.640 | GEN.316 part (c): delete BinaryStarProxy, WideBinaryPair and the writers of the binary_* columns, once circumbinary and S-type planets come from the tree | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.641 | Research: the interior of a giant planet, ice giant and brown dwarf: the layers (molecular, liquid and metallic hydrogen and helium, helium rain, a dilute core), whether there is a rocky or icy core, and what the core is made of | none | done, PR #2800 |
| GEN.642 | Giants, ice giants and brown dwarfs get a full interior composition: the molecular envelope, the liquid and metallic hydrogen and helium layers, the dilute zone, and a rocky, iron or icy core with its own composition, drawn and described | none | done, PR #2912 |
| GEN.643 | Habitable means PHI-6 overall Blue or Green: one rule, one function, read by the sector counts, the markers, the lists, the search and the descriptions | none | done, PR #2886 |
| GEN.644 | Proposal: tie the PHI-6 into the planet classification (class letters, a habitability tier, or a suffix) and the rule for where a class and a PHI-6 colour must agree | none | done, PR #5500 |
| GEN.645 | Design: condition-based planet and moon classes: the rule table, the inputs, the legacy letters and what happens to GEN.28, GEN.90 and GEN.91 | none | done, PR #3080 |
| GEN.646 | Class designation leaves generation: planets and moons are drawn from their zone, mass, formation distance and composition recipes with no class letter | none | done, PR #3729 |
| GEN.647 | The class is assigned after the body is complete: classify(body) from the stored atmosphere, temperature, terrestrial composition and gas composition, for planets and moons | none | done, PR #5373 |
| GEN.648 | The generation request for a habitable world (+habitable_world) steers by conditions, not by a class list: redraw water, life, temperature and atmosphere inside their ranges until the PHI-6 overall is Blue or Green | none | dropped, superseded by GEN.1130 |
| GEN.649 | The four life scores: Microbial, Flora, Fauna and Sentient, each 0 (none) to 9 (abundant), from the evolutionary stage and the surface conditions; human operability is removed | none | done, PR #2930 |
| GEN.650 | Design: the planet mass law once the class no longer supplies the mass: the isolation mass at the formation distance, the snow line and the host, replacing the class mass ranges of decision 28 (design note, prerequisite of GEN.646) | none | done, PR #2947 |
| GEN.651 | Wire the star's [Fe/H] into the star evolution: birth [Fe/H] is drawn before the state and passed to the lifetime and the giant branch, and the composition function is read by more than the white-dwarf flag | none | done, PR #2952 |
| GEN.652 | The two main-sequence tables disagree: evolve_star reads mass-only piecewise laws and star_makeup reads MIST; one becomes the source of the other (bug) | none | done, PR #3304 |
| GEN.653 | Suitability's food rung reads the Flora and Fauna scores: Flora is always good food, both are better, Fauna includes all animal life | none | done, PR #2930 |
| GEN.654 | Aquifers: a world with a dry, frozen or too hot surface can hold liquid water underground, within reach of the 273 K level; the depth feeds the Water and Suitability rungs and the Microbial score only | none | done, PR #3221 |
| GEN.655 | Survival equipment: one physics/equipment.py returns the list of needs (required or recommended) for the four slots, and replaces habitability.equipment and protection.requirements | none | done, PR #2766 |
| GEN.656 | Regional temperatures (Polar, Northern, Equatorial, Southern; day side, terminator and night side for locked worlds) and the day and night swing, with the regional sentences of the detail text | none | done, PR #2844 |
| GEN.657 | Toxic-species rows in the equipment limits table, wired to the stored gases: required gas filter grade by IDLH, with every recalled limit checked against NIOSH and ACGIH | none | done, PR #3702 |
| GEN.658 | Dust loading and dust toxicity feed the dust filter and seals level of the equipment needs | none | done, PR #2970 |
| GEN.659 | The interstellar debris density stand-in of 1e12 per pc^3 is 700 to 1,800 times too low: the measured value is 7e14 to 1.8e15 per pc^3 (bug) | none | done, PR #2801 |
| GEN.660 | The complex_organics row of the materials table has a density of 1.5 g/cm3 while [R0776], used by the comet draw, has about 2 g/cm3 (bug) | none | done, PR #4310 |
| GEN.661 | Bright-star counts still use the reference-composition fraction (stand-in, bug) | none | done, PR #3920 |
| GEN.662 | Cluster and satellite stars draw a halo [Fe/H] for their lifetimes (stand-in, bug) | none | done, PR #3920 |
| GEN.663 | A chemical-evolution birth-epoch model for thorium and uranium: row o4 draws the formation time from 3 to 13 Gyr | none | done, PR #2822 |
| GEN.664 | The thin-disc offset rows disagree by 0.12 dex: Botelho solar twins (+0.08 dex) against the Hypatia thin-disc statistic (-0.044) | none | done, PR #2815 |
| GEN.665 | Two tuning targets are weaker than they look: the white-dwarf redox sample is 7 stars and the mass-radius cut barely filters | none | done, PR #2815 |
| GEN.666 | The life text on a planet page contradicts itself: one paragraph says life would evolve at a normal pace, the next says hyper-accelerated (bug) | none | done, PR #2799 |
| GEN.667 | Ozone reads the oxygen partial pressure through the mixture accessor once the child table lands | none | done, PR #3373 |
| GEN.668 | Atmosphere loss events (GEN.189) do not yet reduce the stored ozone column | none | done, PR #3307 |
| GEN.669 | Residuals of the generator laws after GEN.450 and GEN.270: the star-formation profile shares and the Algol rate against their observed windows | none | open |
| GEN.670 | Research for body rendering: band, storm and Rossby scale laws, vegetation tint by host spectrum, ring colour by composition | none | done, PR #4826 |
| GEN.671 | Where a hardened suit works against the radiation, the needs say "required hardened suit" and "recommended hardened habitat" | none | done, PR #2883 |
| GEN.672 | Two gas-equilibrium modules with two copies of the NASA thermo data are on main: merge them into one table and one solver | none | done, PR #3061 |
| GEN.673 | Every giant stores its photosphere pressure (about 0.1 bar on the day side) before draw_mixture, which the hot-Jupiter rows gate on | none | done, PR #3373 |
| GEN.674 | Atmosphere mixture recipe gaps: no perihelion gate on rows k, a near-zero row normalised to 1, rows j3 and j4 never drawn, no carbonate-silicate CO2 sink, no Pluto-like family, missing lava-vapour gases (bug) | none | done, PR #3072 |
| GEN.675 | Register the atmosphere mixture stand-ins in the gap plan registry: kind, evidence label, knobs, validity range and falsifier test for each | none | done, PR #3037 |
| GEN.676 | Check the NH3 photolysis activity factor (1.078) against the published Huebner photodissociation table and replace the Boss-supplied value | none | dropped (Boss, 11:53 PM EDT 2026-10-23: the gap cannot be filled, no source is reachable; the factor 1.078 stays as a labelled stand-in) |
| GEN.677 | The phenomena scatter places about 86,000 stellar black holes per shell pair and no ordinary neutron stars (only magnetars) (bug) | none | done, PR #2968 |
| GEN.678 | The bright-star units expected about 23,000 stars but placed 1,000 to 3,000, so the run placed 229,596 stars against 365,093 expected and took 20 minutes (bug) | none | done, PR #2997 |
| GEN.679 | classify(body) and planet_classes.json: the rule table as data and one pure function, with a total-partition test | none | done, PR #2781 |
| GEN.680 | Class shadow sweep: compare classify with the drawn class and fit the thresholds, and report the shares | none | done, PR #2781 |
| GEN.681 | The kind of a planet or moon comes from formation (mass against the snow line and the host) and replaces the class draw | none | done, PR #5500 |
| GEN.682 | Radius, density and gravity come from the bulk composition; delete radius_range, size_mode and density_range | none | done, PR #5500 |
| GEN.683 | Atmosphere recipe gates move from class to kind and regime; delete CLASS_MIXES, atm_density_range and atm_molar_density_range | none | done, PR #3311 |
| GEN.684 | Albedo and greenhouse come from the composition; delete the two class ranges | none | open |
| GEN.685 | Water comes from the composition and the origin; delete WATER_MASS_FRACTION[class] | none | done, PR #5373 |
| GEN.686 | Age needs come from the processes; delete age_ranges | none | done, PR #3080 |
| GEN.687 | Rogue planets get their class from classify; delete choose_rogue_planet_class | none | done, PR #5373 |
| GEN.688 | Generation requests name conditions, not class letters: slots and the admin class change take conditions, +habitable_world steers on the PHI-6, the directive counts is_habitable | none | open |
| GEN.689 | The class cut-over: classify at the end of generation, validation becomes total and derived, one generator epoch, a migration backfills the column | none | done, PR #5373 |
| GEN.690 | Delete PLANET_CLASSES generation fields, PLANET_CLASS_PROBABILITIES, LIFE_PLANET_CLASSES, PLANET_CLASS_MAX_LIFE_STAGE and MOON_BLACKLIST; update the golden outputs | none | done, PR #5373 |
| GEN.691 | The Suitability sentence says "no food readily available, but there is water and shelter available" while the Water row is Red and "undrinkable without heavy treatment" (bug) | none | done, PR #3162 |
| GEN.692 | The planet page Atmosphere table shows "Oxygen 100%" for a class B planet whose text says helium, sodium and oxygen, because it divides only the stored gases (bug) | none | done, PR #2799 |
| GEN.693 | Light-gas escape filter after outgassing: the mixture draw gives a small warm body hydrogen as its main gas | none | done, PR #2862 |
| GEN.694 | Oxygen caps in the atmosphere draw: biotic oxygen at most 35 percent, abiotic at most 95 percent with a nitrogen and argon floor, and no mixture shown as 100 percent | none | done, PR #2862 |
| GEN.695 | Class B keeps some hydrogen and helium in its atmosphere mix next to the sodium and oxygen of a molten world | none | dropped (Boss, 1:22 AM EDT 2026-10-24, card option 3: class B never has hydrogen or helium; a stripped core is at least 5 Earth masses) |
| GEN.696 | Research source: the leftover envelope mass fraction of a stripped giant core | none | dropped (Boss, 1:22 AM EDT 2026-10-24: class B never has hydrogen or helium) |
| GEN.697 | The generator records an origin quantity stripped_core for a small hot body that began as a giant | none | dropped (Boss, 1:22 AM EDT 2026-10-24: class B never has hydrogen or helium) |
| GEN.698 | Recipe rows for the stripped core: a hydrogen and helium envelope share for a small hot body, replacing the gating of rows e1 to e6 that stops at 1 Earth mass | none | dropped (Boss, 1:22 AM EDT 2026-10-24: class B never has hydrogen or helium; lane L's research note stays as reports/stripped-core-envelope-2026-10-24.md) |
| GEN.699 | Model formation (primordial) heat separately instead of dividing the radiogenic heat by a drawn Urey ratio of 0.1 to 0.9 | none | done, PR #3046 |
| GEN.700 | Tidal heating of moons counts in the energy term of the habitability score: keep the tidal flux on the moon and add it to the heat flow | none | done, PR #2989 |
| GEN.701 | Rogue planets get habitability scores: score columns on rogue_planets, a World built from the rogue surface regime, and the API fields | none | done, PR #3265 |
| GEN.702 | Some equipment items sit in the wrong habitability row: self-contained air under a Blue Air row on cold worlds, and a hardened pressure suit under Radiation while the Pressure row names no gear (bug) | none | done, PR #2920 |
| GEN.703 | The greenhouse optical depth (tau0) comes from the stored mixture and the band opacities, replacing the per-gas strengths | none | done, PR #2992 |
| GEN.704 | Moons of a moved planet keep the dose, solar particle exposure, UV and habitability of their old distance from the star (bug) | none | done, PR #2989 |
| GEN.705 | The metallicity ([Fe/H]) factor on close companions no longer reaches the fill since the tree draw replaced the old companion draw (bug) | none | done, PR #4385 |
| GEN.706 | Low-mass M dwarfs get fewer companions than the star-count table, forced pairs around M8 primaries come back unmet, and compact companions of living stars are cut from fill trees (bug) | none | done, PR #4385 |
| GEN.707 | Register the white dwarf binary stand-ins in the gap plan registry: kind, evidence label, knobs, validity range and falsifier test for each | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.708 | White dwarf merger products draw their 0.8 to 1.1 solar mass bump: the star model gives the white dwarf its mass before the member tree, so the tree only flags 10 percent as merger products | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.709 | Stored close-pair star positions disagree with the orbit_nodes tree after the multi-star work: a circular pair keeps a random arg_periapsis, and deeper trees are far off (bug) | none | done, PR #3017 |
| GEN.710 | A pre-placed row with a stored tree can have a member heavier than the row star at stars[0], so the nebula it lights and the star page disagree with the built sector (bug) | none | done, PR #3033 |
| GEN.711 | Register the planet mass law stand-ins in the gap plan registry: kind, evidence label, knobs, validity range and falsifier test for each | none | done, PR #3596 |
| GEN.712 | The materials row complex_organics has a density of 1.5 g/cm3 but [R0776] gives about 2 g/cm3 (bug) | none | done, PR #2995 |
| GEN.713 | Research the size law and the cut for long-period and interstellar comets (blocks GEN.559) | none | done, report reports/gen713-comet-size-law-2026-10-24.md (Lane K, about 2:30 PM EDT 2026-10-24 as the lane reported) |
| GEN.714 | Moon inclination is drawn from 0 to 25 degrees, so captured moons (retrograde, high inclination) are unreachable (bug) | none | done, PR #3084 |
| GEN.715 | Real infrared absorption tables (k-tables or line lists) for the greenhouse opacity, replacing the labelled band-strength stand-ins of GEN.703 | none | done, PR #3507 |
| GEN.716 | add_star_hosted_nebulae lights a nebula from stars[0], which for a pre-placed row with a stored tree is the structural primary and not the row star, so the built nebula can differ from the predicted one (bug) | none | done, PR #3033 |
| GEN.717 | The greenhouse opacity has no water-vapour vertical profile, so the 15 micron CO2 band is not masked by water and a CO2 doubling warms 0.3 to 0.6 K instead of about 1.1 K | none | done, PR #3507 |
| GEN.718 | Cold haze worlds like Titan come out about twice too warm in the spectral greenhouse opacity | none | done, PR #3507 |
| GEN.719 | A white dwarf primary makes draw_member_tree ignore n_stars=1, so a binary_system prevalence of -100 still yields a wide double white dwarf (bug) | none | done, PR #3162 |
| GEN.720 | star.age is adjusted after the planets are generated (adjust_age_for_planets), so any age-dependent planet value goes stale (bug) | none | done, PR #4313 |
| GEN.721 | A tectonic-mode switch (mobile lid or stagnant lid) for the planetary heat model | none | done, PR #3510 |
| GEN.722 | Radius valley follow-up to GEN.509: the mechanism choice, the stellar-mass slope (e-link) and the width stand-ins | none | done, built with GEN.822 (radius_valley.py, rows RV1 to RV4) |
| GEN.723 | Refresh the hot-Jupiter recipe rows h1 to h3: their edge points were computed with the deleted gas-equilibrium module and sit up to 16 K (0.6 percent) above the surviving solver | none | done, PR #3493 |
| GEN.724 | Register the GEN.272 stand-ins in the gap plan registry and correct the registry row millisecond-pulsar-companion (5 percent) to the 0.2 percent the code keeps | none | done, PR #3808 |
| GEN.725 | Stand-in values carry a source tier and a tweak level: two new columns in the gap plan registry and one document in docs listing every stand-in, where it came from, its tier and how far it was tuned for outcome | none | done, PR #3163 |
| GEN.726 | Surface pressure supply law: atmosphere mass from delivered volatiles, degassing, escape and sinks, then pressure from mass and gravity | none | done, PR #3111 |
| GEN.727 | Eccentricity and inclination for planets and moons, with the seasons, eccentric insolation and tidal heating that follow | none | done, PR #3380 |
| GEN.728 | Planet count from the observed multiplicity and occurrence distributions by star mass and metallicity | none | done, PR #4105 |
| GEN.729 | Planet spacing from the observed period-ratio and size-uniformity statistics, with stability checked | none | done, PR #4105 |
| GEN.730 | Formation-era dynamics: giant impacts, scattering and instability instead of one survival constant | none | done, PR #4105 |
| GEN.731 | Planet spin: day length from accretion angular momentum, tidal despinning with per-body Q and k2, and spin-orbit resonances | none | done, PR #3380 |
| GEN.732 | Planetary rings: existence, mass, extent and composition from the Roche limit and a disrupted moon or captured body | none | done, PR #3348 |
| GEN.733 | Hydrogen-helium equation-of-state tables for giant interiors: download job and use in the interior model | none | done, PR #4436 |
| GEN.734 | Open weight tables of the atmosphere and bulk recipes: planet-minus-star Fe/Mg scatter, core light elements, rogue-planet stripping, moon composition against distance | none | done, PR #3208 |
| GEN.735 | Interior heat beyond the stagnant lid: mobile-lid cooling, a separate core, a pressure-dependent liquidus and coupling to climate | none | done, PR #3510 |
| GEN.736 | Magnetic field from a dynamo: the core's heat flow and rotation (buoyancy-flux scaling), reading the interior heat model | none | done, PR #4436 |
| GEN.737 | Tidal heating from the orbit's real eccentricity for rocky bodies and planets, with the random 1 to 50 boost removed | none | done, PR #3380 |
| GEN.738 | Atmospheric escape: a thermosphere model, hydrodynamic escape and time-integrated XUV loss | none | done, PR #3260 |
| GEN.739 | Impact erosion and late delivery of atmospheres, with history | none | done, PR #3246 |
| GEN.740 | Life and the air: a coupling between the life stage and the gases (oxygen from a biosphere) | none | done, PR #3862 |
| GEN.741 | Post-main-sequence stellar tracks: subgiant, red giant, horizontal branch, asymptotic giant and supergiant from mass and age instead of random draws | none | dropped (revoked by the full-build sweep 8:16 PM EDT 10-29: superseded by GEN.935, which reads the MIST post-main-sequence rows; its synthetic-cluster test moved to GEN.935) |
| GEN.742 | White dwarf cooling sequences by mass and atmosphere, including crystallisation and spectral type against temperature | none | done, PR #3493 |
| GEN.743 | Neutron star equation of state: integrate the tables for radius and structure, and add helium-core and oxygen-neon white dwarfs | none | done, PR #5509 |
| GEN.744 | Alpha-enhanced stellar tracks and an age-metallicity relation from the galaxy's own history | none | done, PR #5500 |
| GEN.745 | Stellar spectra by temperature, gravity and activity (model atmospheres) instead of a blackbody with a seeded UV share | none | done, PR #5500 |
| GEN.746 | Cosmic-ray dose below 100 g/cm2 of air from shower simulations instead of a straight stand-in between the Moon and Mars | none | done, PR #3920 |
| GEN.747 | Solar energetic particle events: the full event set and the Weibull parameters | none | done, PR #3920 |
| GEN.748 | Ozone: temperature-dependent Chappuis cross sections and a spread no wider than the paper's | none | done, PR #3920 |
| GEN.749 | Trapped radiation belts and the magnetosphere's shielding beyond a dipole size | none | done, PR #3410 |
| GEN.750 | Evolutionary timeline: a model of the time to each life stage from conditions (Boss ruled: model it from physics) | none | done, PR #3663 |
| GEN.751 | Add the lava-vapour gases Al, K2, KO, K2O and Na2O to the gas table, from the research parts, so the lava-world air has its full species list | none | done, PR #3222 |
| GEN.752 | Climate feedback on the surface temperature fixed point: ice-albedo, water vapour and cloud albedo | none | done, PR #5540 |
| GEN.753 | Validation sweep for each physics area: compare generated populations with published statistics | none | done, PR #5441 |
| GEN.754 | Wiring guard: the stand-in registry says what the generator reads, and a test fails for a table or module nothing reads | none | done, PR #3808 |
| GEN.755 | Check whether the downloaded MIST grid holds post-main-sequence phases; if not, add a setup fetch under GEN.741 | none | done, absorbed by GEN.935 (the MIST grid holds the post-main-sequence rows; datasets/isochrones.py keeps only the main sequence) |
| GEN.756 | Piece of GEN.411: the body-to-mixture-subject builder (physics/mixture_subject.py) | none | done, PR #3129 |
| GEN.757 | Piece of GEN.411: the ocean water-vapour cap and the sulfur uptake functions (physics/mixture_sinks.py) | none | done, PR #3129 |
| GEN.758 | Piece of GEN.411: mechanical test fixes for the deleted class ranges | none | done, PR #3311 |
| GEN.759 | Wire the r-process Th/U enrichment (rprocess_enrichment, GEN.663) into the radiogenic heat module | none | done, PR #3510 |
| GEN.760 | Wire the brown dwarf spectral-type map (brown_dwarf_types, GEN.517) into the brown dwarf draw | none | done, PR #3317 |
| GEN.761 | Wire the satellite hosting gate (hosting_gate, GEN.579) into the moon draw | none | done, PR #3258 |
| GEN.762 | Wire the clathrate and eutectic brine limits (clathrate_brine, GEN.471) into the icy body atmosphere and ocean draw | none | done, PR #3128 |
| GEN.763 | The Urey ratio can exceed 1 for small cold-start bodies (a 0.0004 Earth-mass moon gives 3.02) and the docs table covers only Earth-size bodies (bug) | none | done, PR #3510 |
| GEN.764 | Bring a galaxy to the current generator epoch without a full regeneration: record the epoch each stored result was made under and redo only what an epoch bump changed | none | done, PR #3439 |
| GEN.765 | A world with Flora 5, Fauna 5 and Sentient 5 scores Suitability Red with "no food readily available": the food rung ignores the life the scores say is there (bug) | none | done, PR #3203 |
| GEN.766 | Generated life text states what is detected, in the present tense: no "speculative", "could", "would" or "boasts" (bug) | none | done, PR #3203 |
| GEN.767 | Day and night time shares for every object that has a day or night, with the extra night when the parent planet blocks the sun | none | done, PR #3510 |
| GEN.768 | Hours a person can be outside in a day: daylight hours limited by heat, cold, pressure, air supply and radiation dose, computed and stored per planet and moon | none | done, PR #4321 |
| GEN.769 | Small lengths read in a sensible unit: an ice shell of 0.00109 km shows as 1.09 m, not in km (bug) | none | done, PR #3478 |
| GEN.770 | Water rows state their unit: share of the mass, surface under ocean, surface above sea level, water activity, ocean pH (bug) | none | done, PR #3478 |
| GEN.771 | Property sheet: the 40 ratio and 7 index rows state a unit or a scale (shares in percent or ppm, scores as "n of 9", ratios by what they divide) (bug) | none | done, PR #3478 |
| GEN.772 | Number-display guard: every displayed quantity goes through the unit registry formatter, and a test fails on a bare number in a page, an API document or a command output (bug) | none | done, PR #3478 |
| GEN.773 | A temperature difference is never converted as a temperature: the day and night swing of 9.07 K shows as 9.07 K (or 9.07 C degrees), not -264 C (bug) | none | done, PR #3478 |
| GEN.774 | Settlement draw streams: the named draw.py streams for nation count, dominance, city sizes, city names, city positions and the city to nation assignment, and their stand-in registry rows | none | open |
| GEN.775 | Replace the planet-minus-star Fe/Mg scatter and super-Mercury tail (registry row BC8) with a larger sample of rocky planets with precise masses and stellar Fe/Mg | none | done, PR #3846 |
| GEN.776 | Replace the rogue-planet volatile loss at ejection (registry row BC11) with a measured atmosphere or free-floating-planet volatile survey | none | closed, no measurement of a rocky free-floating planet's volatiles exists (Sources 1 searched) |
| GEN.777 | Replace the core light-element split (registry row BC18) with a second body that has seismic or core-density data | none | done, Mars check made; the wider core light-element range is filed as a wiring item |
| GEN.778 | Fill tidal_flux_w_m2 for planets and moons: tidal heating flux at the surface from eccentricity, spin and the body's interior (never filled in the sample) | none | done, PR #4323 |
| GEN.779 | Fill induced_moment_a_m2: the induced magnetic dipole moment of conducting oceans and cores in a varying field (never filled; every planet empty) | none | done, PR #3796 |
| GEN.780 | Fill porosity for rocky and icy bodies: the surface and crust porosity from composition and gravity (never filled) | none | done, PR #4327 |
| GEN.781 | Fill hp_ice_km: the thickness of the high-pressure ice layer under an ocean (never filled) | none | done, PR #4327 |
| GEN.782 | Fill ice_shell_km for every world with a surface ice shell, and state in the sheet rule which worlds have none | none | done, PR #3629 |
| GEN.783 | Fill shelter_column_g_cm2: the column mass of rock or ice that shields a shelter from radiation, for every world where it applies | none | done, PR #3629 |
| GEN.784 | Fill energy_flux_w_m2 and flux_variation for giant planets: internal and absorbed energy flux and its variation (never filled for classes I, J, T) | none | done, PR #4331 |
| GEN.785 | Fill star decay_age_yr and lethal_event_rate_per_gyr (never filled for any star) | none | done, PR #4105 |
| GEN.786 | Fill star state (never filled for any star): the evolutionary state of each star | none | done, PR #4105 |
| GEN.787 | Fill star disk_kind, disk_mass_solar, disk_inner_au and disk_outer_au for the stars that have a disk (never filled except for one G star) | none | done, PR #3984 |
| GEN.788 | Fill star flare_alpha, uv_c_share, log_lx_lbol and lifespan_gy for stars of classes A to F and the G and K stars where they are empty | none | done, PR #3824 |
| GEN.789 | Write the sheet rule for wide_binary_a_crit_km: not applicable to a single star, filled for a binary (348 of 522 stars empty) | none | done, PR #4317 |
| GEN.790 | Write the sheet rule for the comet columns mean_anomaly_deg, orbital_period_years and period_class (54 of 234 comets empty) | none | done, PR #4317 |
| GEN.791 | Generator switch that forces a planet or moon class so a sample can hold at least 30 of every class (random generation gives under 30 of classes O, P, T, V, E, K, L, N, F, G) | none | done, PR #3592 |
| GEN.792 | File the GEN.725 registry rows from the second-hand citations report: first-hand sources, second-hand fallbacks and the final open list | none | done, PR #3212 |
| GEN.793 | Settle two source flags in the registry: CFC-12 forcing coefficient 0.32 (IPCC TAR) against 0.33 (gap plan), and the NH3 1.078 factor against [R2098] | none | done, PR #3212 |
| GEN.794 | Replace the NH3 photolysis activity factor 1.078 (GEN.501, registry stand-in 1.05 to 1.10) with the [R2040] quiet and active NH3 rates, or a computation from the [R0767] cross section and measured solar spectra | none | done, PR #4069 |
| GEN.795 | The day and night temperature swing reads as a range: "±9.07 K" (or "±9.07 C degrees") or the full low to high temperatures, never a bare difference (bug) | none | done, PR #3487 |
| GEN.796 | Each regional temperature (polar, northern, equatorial, southern, mean and the rest) shows its actual range: the low and the high with the stated value at the middle | none | done, PR #3487 |
| GEN.797 | Register the GEN.327 young group stand-ins in the GEN.725 registry: member count weights, group radius, 2.5 km/s velocity dispersion, 300 AU remnant cap, with tier and tweak level | none | done, PR #3384 |
| GEN.798 | Design: resource locations (what counts as a valuable resource, how a belt, field, giant or icy body is scored, the sources and the stand-in tiers) | none | open |
| GEN.799 | Resource scan: compute the grade, mass and score of every resource for belts, fields, giants and icy bodies from their stored composition, as its own command and galaxy stage | none | open |
| GEN.800 | Wire the stored magnetosphere and stellar activity outputs into escape, dose and habitability (G2) | none | done, PR #4105 |
| GEN.801 | Wire the giant-planet interior outputs into the field, the heat and the description (G3) | none | done, PR #5385 |
| GEN.802 | Wire the formation-distance water law into the atmosphere recipes b1 to b4 and reconcile it with the GEN.510 mass law (GEN.481b) | none | done, PR #3278 |
| GEN.803 | Wire the magma-ocean redox findings: the a1 width and its extension above 1 Earth mass, link a2 to a1, split a3 by building-block type (GEN.482b) | none | done, PR #3240 |
| GEN.804 | Atmosphere escape and retention read the stored XUV exposure, flare irradiation and magnetopause (G2, step 1) | none | done, commit e8a437072 with WF1 to WF6 |
| GEN.805 | The surface dose and the habitability radiation component read the stored flare irradiation index and magnetopause (G2, step 2) | none | open |
| GEN.806 | Delete the duplicate XUV recomputation in physics/mixture_subject.py and read xuv_exposure_index (G2, step 3) | none | done, PR #5500 |
| GEN.807 | Stellar activity (flare rate, XUV saturation) follows the star's rotation: rotation_period_hours, flare_alpha and xuv_saturated get readers (G2, step 4) | none | done, PR #5439 |
| GEN.808 | The ozone-loss flag feeds the UV limit on life and the surface look (G2, step 5) | none | done, PR #5500 |
| GEN.809 | A giant's dipole moment and class come from the metallic-hydrogen shell and the dilute core (G3, step 1) | none | done, PR #4436 |
| GEN.810 | A giant's internal heat reads the interior layers and the helium shell (G3, step 2) | none | done, PR #4436 |
| GEN.811 | The description of a giant says what its interior is (G3, step 3) | none | done, PR #3952 |
| GEN.812 | Greenhouse module: a water-vapour profile that dries with height, and pressure broadening checked against Venus and Earth, so an Earth twin at its own fixed point comes out near 288 K (finding 1) | none | done, PR #3551 |
| GEN.813 | Volatile inventory brackets recalibrated against the totals of the Earth, Venus, Mars and Titan, not only the ratios (finding 2) | none | done, PR #3254 |
| GEN.814 | A water-rich world (class O, 10 to 50 wt% water) gets a carbon sink: seafloor weathering and the high-pressure ice that seals the mantle (finding 3) | none | done, PR #3286 |
| GEN.815 | Sulfur sink: a sulfate and sulfide balance replaces the stand-in SULFUR_SURFACE_KEPT (finding 4) | none | done, PR #3373 |
| GEN.816 | A giant's temperature at 1 bar includes its internal heat, not only the greenhouse of the absorbed starlight (finding 5) | none | done, PR #3920 |
| GEN.817 | Rogue and starless bodies: their air goes through the same fixed point (finding 7) | none | folded into GEN.557 |
| GEN.818 | Aluminium in the melt model: an Al2O3 activity (with a tier) so a lava draw can make aluminium vapour (GEN.751 follow-up) | none | done, PR #3264 |
| GEN.819 | Wire impact_inventory (GEN.739) into the pressure supply law: late delivery and impact erosion enter the air of a rocky planet | none | done, PR #4655 |
| GEN.820 | Residuals of the bulk iron branch table (GEN.512): the coreless branch, a slope other than 1, the 0.05 dex scatter stand-in and a larger tuning sample | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.821 | Ice-moon nitrogen inventory: ammonia ice as the nitrogen source for Titan-like moons, so the titan family derives its air instead of taking its pressure | none | done, PR #4655 |
| GEN.822 | Wire hydro_based_mass_loss_g_s (GEN.738) into the sub-Neptune envelope rows (radius_valley, runaway_history): escape loss changes the stored radii | none | done, PR #3354 |
| GEN.823 | Wire the water-world carbon sink (GEN.814, waterworld_carbon) into the air solve and show the water-world temperatures sit inside the published range | none | done, PR #3504 |
| GEN.824 | The class O CO2 and H2O inventory bracket stops at 0.1 of the water mass, not 0.2 | none | done, PR #4655 |
| GEN.825 | Region names: region_name() for the codec kind region, the anchor and sphere geometry of every 9-block, and a measurement of the squeezed blocks (regions chain, step 1) | none | done, PR #3375 |
| GEN.826 | Random-start and Generate "around a place" fill one anchor sphere, so a normal fill charts a whole region (regions chain, step 1c) | none | done, PR #3490 |
| GEN.827 | Region extent: the bounding sphere of a cell's generated sectors (never under the 12 pc fill sphere) and the measurement of two far-apart clumps (regions chain, step 1d) | none | done, PR #3375 |
| GEN.828 | Giant planet occurrence falls with host mass and rises with metallicity, and hot Jupiters are rare: giants per M dwarf are about 0.48 today against 0.03 to 0.06 observed, hot Jupiters 0.117 per M dwarf and 0.026 per FGK star against under 0.002 and 0.005 to 0.01 | none | done, PR #4105 |
| GEN.829 | A 2 to 20 Earth-mass population exists: sub-Neptunes with a hydrogen envelope, 0.5 to 1 planets per FGK star inside 1 AU against 0.195 today, and the mass function falls steadily above about 10 Earth masses | none | done, PR #4105 |
| GEN.830 | A class O (ocean) planet in zone e reaches a surface pressure of 9.05e9 Pa (about 90,000 bar) with the solved air: unphysical for an air above a liquid ocean (bug) | none | done, PR #3504 |
| GEN.831 | The Wolf-Rayet class W has no kind in stellar_composition, so a W star has no composition record (bug) | none | done, PR #3479 |
| GEN.832 | tests/test_gen_compact_orbit_laws.py fails 4 tests on main: a compact object with a star yields no periods (bug) | none | done, PR #3433 |
| GEN.833 | Cold icy moons get sparse ice cover because the hydrosphere's toy ocean_fraction feeds the ground draw (bug) | none | done, PR #3973 |
| GEN.834 | Non-water ice species (CO2, CH4, N2 and others) are drawn into the ground but not stored per species | none | done, PR #3973 |
| GEN.835 | The tidal heat flux (tidal_flux_w_m2) is wired into the ground draw's sulfur rule | none | done (PR 7277, Lane 07, Train 50, PR 7294, merged 1:38 PM EST 11-19: sulfur ground on 0 to 41 of 3,256 rocky bodies in 200 systems) |
| GEN.836 | Moon ring hooks and rogue planets use the ring fields: has_ring for moon origin in moon_composition, and rogue planets draw rings | none | done, PR #3523 |
| GEN.837 | Forced class M and class P planets in the habitable zone carry far too much steam: about a third of 300 draws sit above 400 K because the wet volatile inventories give hundreds of bar (bug) | none | done, PR #3504 |
| GEN.838 | A separate core temperature: the interior heat model keeps one mantle temperature, so the core heat flow, inner-core growth and the dynamo cannot follow their own cooling | none | done, PR #4436 |
| GEN.839 | The hydrosphere ice shell and the surface composition volcanism gate still read the provisional-age heat, so they disagree with the final-age heat GEN.763 stores (bug) | none | done, PR #4313 |
| GEN.840 | The atmosphere recipe tables still gate each mixture row on class letters: change the gate to kind plus conditions and drop the letter from the mixture subject (the recipe-gate half of GEN.683) | none | done, PR #3729 |
| GEN.841 | thermosphere.exobase can loop for over 20 minutes in the planet atmosphere draw: a planet whose exobase never closes steps through a huge range (bug) | none | done, PR #3405 |
| GEN.842 | Follow-ups to elliptical orbits, tidal heating and planet spin: the approximations GEN.727, GEN.737 and GEN.731 left | none | done, PR #5500 |
| GEN.843 | The stored magnetopause_rp is in Earth radii but is labelled planet radii: wrong for Jupiter and every non-Earth-sized world (bug) | none | done, PR #3783 |
| GEN.844 | A random planet's colour crashes generation: 'the spectrum has no light between 380 and 780 nm' (bug) | none | done, PR #3443 |
| GEN.845 | Redraw a stale scatter inside the bring-to-epoch run instead of refusing it (follow-up to GEN.764) | none | done, PR #3910 |
| GEN.846 | Store a rotation period for every star (stars have none, so MAP.328 leaves them standing still) | none | done, PR #3984 |
| GEN.847 | radiation.ground_dose_msv_yr passes a float rock_ppm to radiogenic.surface_content, which fails with "float object is not iterable" and turns 17 tests red on main (bug) | none | done, PR #3467 |
| GEN.848 | Store a day and night swing for every temperature the sheet shows (only the equator has one) (bug) | none | done, PR #3973 |
| GEN.849 | Re-fit the delivered-water rows b2/b3 against the bodies bulk water (the rows deliver 0.1 to 0.2 percent of mass against 0.01 to 0.03 percent of body water) | none | done, PR #3973 |
| GEN.850 | Wire radiative_convective.warming into generation behind a lookup table of the model answers, and delete the infrared_opacity.py plateau code | none | done, PR #4105 |
| GEN.851 | Wire haze into the air from aerosols.tau_haze (haze share and pressure are caller inputs today) | none | done, PR #4105 |
| GEN.852 | Infrared opacity leftovers: Venus clouds and wings (the IR3 far wing is a labelled stand-in), more gas tables, tropopause quantisation, and species without data in the cp over R path (OCS and others) | none | done, PR #5282 |
| GEN.853 | No generated system reaches a technological civilization any more: tests/test_population.py cannot build one after 200 tries (bug) | none | done, PR #3663 |
| GEN.854 | Most class M planets do not look habitable: only a tiny share are, and most need a hardened pressure suit (bug) | none | done, PR #5543 |
| GEN.855 | Biogenic oxygen: photosynthesis releases free oxygen into the air as the life timeline passes it, so habitable worlds can reach multicellular life (bug) | none | done, PR #3663 |
| GEN.856 | interior_heat._flux_w_m2 raises ZeroDivisionError and fails the albedo and tidal migration tests on clean main (bug) | none | done, PR #3665 |
| GEN.857 | Biogenic gases for non-oxygenic worlds: methane and haze from anoxygenic and chemoautotroph communities, donor drawdown, and registry entries for each stand-in | none | done, PR #3783 |
| GEN.858 | Stage-aware air: the atmosphere follows the world's life stage from the timeline (pre-life, microbial anoxic, oxygenation, ozone shield and its UV effect on the surface), so every planet carries the air its life type and stage would make | none | done, PR #3783 |
| GEN.859 | Microbial worlds without O2 keep a capped CO2 and CH4 air: the limit on how much CO2 and CH4 anoxic microbial life leaves in the air | none | done, PR #3783 |
| GEN.860 | Melanin radiotrophs weighted by radiation dose: the star weight times a dose factor from 0.1 at Earth dose to 1.0 at about 1,000 times Earth dose | none | dropped, absorbed by GEN.881 (Lane 11, no melanin table exists in code) |
| GEN.861 | Chemoautotroph carbon base for retinal and melanin worlds: a primary producer that fixes the carbon those light-only chemistries need | none | dropped, absorbed by GEN.881 and the class store (Lane 11) |
| GEN.862 | Design: the life class system, merged as docs/design/habitability/life-classes.md (nine classes, the stage ladder, the ledger, scoring and storage) | none | done, PR #5373 |
| GEN.863 | Life class scores: every world stores its habitability per life class, shown on the object page, the API and the map filters | none | done, PR #5373 |
| GEN.864 | Sentient life per life class: sentient species and civilizations draw from the life class scores of a world | none | open |
| GEN.865 | Sentient life draws from the life classes, so every sentient world is rated for the kind of life that built it | none | open |
| GEN.866 | A planet draw around an F5V star at an ecosphere orbit never returns when a large tidally forced moon is generated: the interior heat step size collapses (bug) | none | done, PR #3578 |
| GEN.867 | The star lists and the chemistry weights agree, and a carbon and water chemistry is never drawn on a non-water solvent | none | done, PR #3702 |
| GEN.868 | A world has a life chemistry only after abiogenesis has happened: the map icons, search facet and population code read life_stage, not life_chemical | none | done, PR #3702 |
| GEN.869 | Life descriptions and labels say what the chemistry does: Chlorophyll a builds the oxygen, Retinal is a supplement, Zinc-Bacteriochlorophyll is an aerobic acidophile, Melanin is not a pigment, and hosts without a life row are stated | none | done, PR #3702 |
| GEN.870 | Every life constant has a stand-in registry row with its tier and tweak level (LIFE_CHEMICALS gates and star weights, STAR_EVOLUTION, timelines, score thresholds, solvent factors, toxicity limits, O2 band, energy flux and shares) | none | done, PR #3581 |
| GEN.871 | Sub-ice microbial mats are scored as Flora and as edible plant food, and described with coastlines and light they do not have (bug) | none | done, PR #3702 |
| GEN.872 | The life pass draws from a per-body sub-stream, so a life-model change no longer re-rolls the names and flavour text of every later body in the system | none | done, PR #3702 |
| GEN.873 | Standing life chemistry tests: star weights match the star lists, every pace can reach complex cells inside the age of the universe, no life chemistry without a stage, no Flora under ice, no chemistry on a non-water solvent, every life constant is registered, an oxygenic world past photosynthesis has more O2 | none | done, PR #3918 |
| GEN.874 | Non-carbon and non-water life classes (silicon, hydrocarbon, sulfuric acid and ammonia solvents) in the life class system | none | folded into GEN.894 (strange-solvent life classes 5 to 9; Boss 9:11 and 9:20 PM EDT 2026-10-28) |
| GEN.875 | Design: adaptation traits drawn from a world's own stress (radiation, UV, sulfide, acid, brine, heat or cold, high CO2, low O2, toxins), each moving one named habitability threshold | none | done, PR #3583 |
| GEN.876 | Adaptation traits built: drawn in the life pass, stored in a text column, listed on the object page (adapted to: radiation, sulfide) and read by the habitability scores | none | done, PR #5540 |
| GEN.877 | Animal oxygen floor by grade: route R1 replaces the human 8 to 50 kPa window, with a floor of about 0.1 to 0.8 kPa for sponge-grade animals rising with body size | none | done, PR #3702 |
| GEN.878 | Chemistry-specific energy: the pigment's absorption band times the star's spectrum is the multiplier on LIGHT_SHARE, instead of one bolometric curve for every metabolism | none | done (PR 7577, Train 67, 2026-11-29; remainder GEN.1916, GEN.1917, GEN.1922) |
| GEN.879 | A far-red oxygenic chemistry (chlorophyll d and f) that K and M stars can draw, so the most common stars can have oxygenic life and animals | none | done, PR #5379 |
| GEN.880 | Chemolithoautotroph producers (H2 methanogens and acetogens, sulfur and iron oxidisers, radiolytic H2) replace Melanin as the producer under ice and in aquifers, with an oxidant budget that caps aphotic animals | none | done, PR #5379 |
| GEN.881 | Retinal becomes a photoheterotroph supplement that needs a carbon fixer, and Melanin becomes the radiotolerance adaptation with dose in its draw, not a radiation food | none | dropped, folded into GEN.876 |
| GEN.882 | Route R2, chemosymbiotic animals: tubeworm, clam, mussel and cave-molly style communities on sulfide, methane or H2 with an oxidant, no light needed | none | done, PR #3702 |
| GEN.883 | Route R3, low-oxygen sessile animals: sponge-grade animals with Fauna capped low, on air above 0.5 percent of today's O2 or a CO2 or iron-rich ocean | none | done, PR #3702 |
| GEN.884 | Route R4, rare anoxic animals: a few percent of anoxic sulfidic worlds get animals that have lost aerobic respiration, Fauna capped low | none | done, PR #3702 |
| GEN.885 | Route R5, alternate-oxidant airs (nitrate-rich water, nitrous oxide, chlorate and perchlorate brines) for non-oxygen breathers | none | folded into GEN.887 and GEN.889 (classes 4b and 4c are Class 4 rows of the life class system; Boss 9:11 PM EDT 2026-10-28) |
| GEN.886 | The life class rule file and classifier: physics/data/life_classes.json, physics/life_classes.py, a shadow sweep that scores every body with no stored change, and a generated docs page | none | done, PR #3590 |
| GEN.887 | Life supply quantities: h2_supply, donor_supply, oxidant_supply, co2_phase and nh3_inventory, with stand-in rows and units registry entries | none | done, PR #3702 |
| GEN.888 | The acid medium model: a sulfuric acid cloud layer and acid pools from the temperature profile and the SO2 and water shares, filling the dead solvent() sulfuric branch | none | done, PR #5379 |
| GEN.889 | The class switch: life_class, life_class_variant, life_class_best, the life_class_scores table and migration, life_chemical and the star weights and lists dropped, dominant class by net primary production | none | done, PR #3702 |
| GEN.890 | The complexity index and animal grades per class (sessile, small mobile, large active), and the Fauna rule for chemosymbiotic life (fauna never exceeds its class's producer base) | none | done, PR #3702 |
| GEN.891 | The class ledger and the class-keyed stage-aware air for Classes 2 to 9 (O2 rows come from GEN.855; the gas rows of GEN.857/GEN.858 carry class numbers from the start) | none | done, PR #3783 |
| GEN.892 | Class text: stage names and descriptions per class, and the eats-drinks-breathes-gives-off lines, replacing the chemistry text | none | done, PR #3595 |
| GEN.893 | Stand-in registry rows for every class window, supply and complexity threshold, with tier and tweak level | none | done, PR #3593 |
| GEN.894 | Strange-solvent life classes 5 to 9 (acid-world, dense CO2, cold hydrocarbon sea, ammonia-water, silicon-bearing in acid): windows, supplies, texts, stand-ins and tiers | none | done, PR #3973 |
| GEN.895 | A system draw crashes with ZeroDivisionError in interior_heat._flux_w_m2 (viscosity 0), reached through validation.reconcile_moved_planet for a moon of a moved planet (bug) | none | done, PR #3578 |
| GEN.896 | Since 4c (epoch 106) hot-zone planets and moons almost never score Yellow: the Yellow share fell to 0 for M2V, G2V and F5V (bug) | none | done, PR #3700 |
| GEN.897 | K dwarfs are 19.4% of stars against 11.6% to 12.9% observed (G 3.1% against 4.1% to 5.0%): the K class range reaches down to 3700 K (bug) | none | done, PR #3920 |
| GEN.898 | A and B stars are far too rare at the reference position: A is 0.11% of stars against 0.6% to 1.1% observed, B 0.01% against 0.04% (bug) | none | done, PR #3920 |
| GEN.899 | An M2V primary has a companion star in 15.8% of systems; the star-count table says 27% and [R1175] give 26% +/- 3% (bug) | none | done, PR #3920 |
| GEN.900 | Supernova remnants: the reference galaxy gets 260 while 294 are already catalogued [R1675] and the design target in tuning.py is 400 to 3000 (bug) | none | done, PR #3920 |
| GEN.901 | Magnetars: the reference galaxy gets 22 while 26 are known (McGill catalog) and tuning.py (GEN.278) aims at about 100 active (30 to 600) (bug) | none | done, PR #3920 |
| GEN.902 | Wolf-Rayet stars: the reference galaxy gets about 590 while [R3821] estimate 1200 (+300, -100) (bug) | none | done, PR #3920 |
| GEN.903 | Atmosphere possibility table e: rows e1 and e2 (bare rock, retained H/He envelope) are never reached for class I because group b has only row b4 for class I (low priority) (bug) | none | done, PR #3729 |
| GEN.904 | Daylight columns stay stale or empty after an orbit move: re-run daylight after generate_spin in the reconcile (bug) | none | done, PR #3920 |
| GEN.905 | Mantle redox and delta-IW are empty on class V ocean worlds (bug) | none | done, PR #3920 |
| GEN.906 | Icy-moon tide is stored as 0.0 where it should be NULL (bug) | none | done, PR #3783 |
| GEN.907 | Life census: only 0.08% of life worlds reach animals against the 15 to 35% band, because almost all life worlds are Melanin or Retinal and few ordinary worlds are oxygenic (bug) | none | done, diagnosed and decided (Boss 6:04 AM EDT 10-29: both in order, restate the bands first, then re-baseline after GEN.867); the work is TEST.435 |
| GEN.908 | Worlds labelled surface ocean are mostly frozen: at least half have a mean surface temperature below 273 K (bug) | none | done, PR #3920 |
| GEN.909 | Temperate liquid-water worlds (273 to 323 K, 10 kPa to 1 MPa, ocean) are rare: 10 in 120 systems at G2V, 6 at K5V, 0 at M2V (bug) | none | done, diagnosis only (cold by the physics, no code change; report gen909-cold-ecosphere-diagnosis-2026-10-29.md) |
| GEN.910 | K5V worlds are also cold in the inner third of the habitable zone (9 of 13 under 273 K): split the cold share by flux and by CO2 to find out why (bug) | none | done, diagnosis only (no K5V-specific fault; report gen910-k5v-cold-share-2026-10-29.md) |
| GEN.911 | Habitable-world requests and the habitable zone: the zone mostly holds frozen worlds, so decide where habitable requests aim (inner half of the zone or a temperate band from the solved climate) | none | done, PR #3973 |
| GEN.912 | The planet albedo draw does not follow the star's colour, so planets of cool stars come out a little too cold (stand-in) | none | done, PR #4385 |
| GEN.913 | A civilization is never forced: the intelligent_life request and the prevalence setting only tweak probabilities; remove forced placement, redraws and squeezed timelines (bug) | none | dropped (withdrawn: Boss never wants a civilization forced) |
| GEN.914 | G dwarfs are 3.1% of stars against 4.1% to 5.0% observed: the mass function from 0.5 to 1 solar mass (Kroupa slope 2.3) gives too few stars of 0.86 to 1.1 solar masses (bug) | none | superseded by GEN.922 (the whole star mass function chain, Boss 5:24 PM EDT 2026-10-29) |
| GEN.915 | Life depends only on the conditions, never on the planet class letter: every combination of conditions that can host life can evolve it on any class | none | done, PR #5500 |
| GEN.916 | The habitable-world guarantee is judged on the conditions (a world that can hold life), not on the class letter M | none | done, PR #3973 |
| GEN.917 | The dominant surface material and the aerosol draw are chosen from the conditions, not from the class letter | none | done, PR #3920 |
| GEN.918 | The galaxy's star count follows its own star-formation history: the density model counts systems per parsec cubed while the history counts stars formed, so the galaxy holds 0.46 of the stars its history implies (root of GEN.900, GEN.901, GEN.902) | none | done, PR #5500 |
| GEN.919 | White dwarfs are 8.1% of stars against 4.5% to 7% expected once the low-mass slope is 1.1; their share follows the old-population age spread, not the slope (bug) | none | absorbed by GEN.925 (white dwarfs fall out of the present-day populations) |
| GEN.920 | Giants around F, G and K stars are too rare after the class cut-over: 0.03 cold and 0.07 in all per star against 0.05 to 0.25 and 0.08 to 0.35 observed; retune the mass-law gas share (bug) | none | done, PR #4105 |
| GEN.921 | Moons per planet rose after the class cut-over (G2V 1.90 against 1.25): find out why and whether it is right (bug) | none | done (diagnosed by Lane 04, no defect: the planet mix and the 1e20 kg moon floor; report /mnt/project-files/reports/bug1/moons-per-planet-gen921-2026-10-30.md; the rocky-planet rate is GEN.962) |
| GEN.922 | The star mass function is built right: initial mass function and present-day populations match the observed curve segment by segment, for every mass range and every star-like object type (parent, replaces the one-number GEN.914 tweak) | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.923 | Observed star-population targets, with sources, for every mass segment and star-like object type (the table the star mass function must match) | none | dropped, replaced by TEST.454 and GEN.926 to GEN.932 (Lane 04 plan) |
| GEN.924 | A segmented initial mass function with sourced breakpoints and slopes replaces the single low-mass slope, for the whole mass range down to the brown dwarfs and up to the most massive stars | none | dropped, replaced by GEN.927 and GEN.928 (Lane 04 plan) |
| GEN.925 | Present-day star populations follow from the initial mass function, the star-formation history, main-sequence lifetimes and remnant masses: white dwarfs, neutron stars and black holes fall out, not tuned | none | dropped, replaced by GEN.929 and GEN.930 (Lane 04 plan) |
| GEN.926 | One initial mass function module (physics/imf.py) replaces the six copies of the power-law code, with no change of output | none | done, PR #3760 |
| GEN.927 | Single-star mass function rows: a bell below 1 solar mass, the field slope from 1 to 8, the sub-stellar tail and the massive end, with stand-in tiers and tweak levels and a design note | none | done, PR #3984 |
| GEN.928 | System primaries follow from the single-star curve plus multiplicity (a top-down solve), with brown dwarf companions and the brown dwarf desert; the star-count table agrees | none | done, PR #3984 |
| GEN.929 | Systems per stellar mass and the galaxy's star count come from the same construction (the mean system mass of item 4); supersedes GEN.918 | none | done, PR #3984 |
| GEN.930 | Remnants (white dwarfs, neutron stars, black holes) and giants follow from the curve and are checked against it; the pinned derived-density tests are re-derived, not loosened | none | done, PR #3984 |
| GEN.931 | The spiral-arm contrast at the Sun's place is set per stellar population (young arm populations strong, A stars weak), not by the single inter-arm minimum (the A-star lever of GEN.898) | none | done, PR #4105 |
| GEN.932 | The star mass function epoch: golden, design docs, census targets and tags, retire the old tags; items 3 to 7 land as one merge in one lock turn | none | done, PR #5500 |
| GEN.933 | One mass-boundary table (brown dwarf/star, planet/brown dwarf, spectral-class mass edges, Chandrasekhar, neutron star/black hole) with sources and tiers, read by the mass function, companions, rogue bodies and the display ladders | none | done, PR #3777 |
| GEN.934 | Replace the hand-written mass conversions in about 47 modules with the unit registry helper (do not rename _sol/_solar) | none | done, PR #4281 |
| GEN.935 | Evolved stars from the real post-main-sequence tracks: read the MIST post-main-sequence rows at setup for subgiant, giant, core-helium-burning, asymptotic giant and supergiant luminosity, temperature, radius and duration; red supergiants stop at about 300,000 Lsun; a Cepheid and yellow-star flag | none | done, PR #3984 |
| GEN.936 | The 0.08 to 0.1 solar mass main sequence comes from the [R0254] table instead of an extrapolation, and the star/brown-dwarf boundary depends on [Fe/H] (no gap and no overlap) | none | done, PR #4105 |
| GEN.937 | Neutron star masses from the sourced Gaussians in tuning (two populations) and black hole masses from a progenitor-mass and metallicity law | none | absorbed by GEN.930 (remnant masses, Lane 04 triage 5:47 PM EDT 2026-10-29) |
| GEN.938 | One white dwarf initial-final mass relation, read by the star model, the multi-star roster, the disk history and mass_loss | none | absorbed by GEN.930 (one white dwarf initial-final relation, Lane 04 triage) |
| GEN.939 | Wolf-Rayet luminosity follows the present mass by the helium-star mass-luminosity relation (low priority) | none | done, PR #3984 |
| GEN.940 | Present mass for giants, horizontal-branch, asymptotic and massive stars: a Reimers-type loss for the red giant and asymptotic branches and a wind loss for massive stars | none | done, PR #3984 |
| GEN.941 | Forced star types draw their star from the model; the legacy letter tables and the dead random branch are removed; the class reference pages read the new ranges | none | done, PR #3984 |
| GEN.942 | Supported life paces come from the star's actual lifespan; the per-letter lifespan table (tuning.STAR_EVOLUTION) is removed | none | done, PR #4321 |
| GEN.943 | Spectral subclasses from a letter-and-subclass temperature lookup table (Pecaut and Mamajek style), the K/M boundary at about 3,900 K, and a decision on Yerkes class VI (subdwarf) | none | done, PR #3984 |
| GEN.944 | Later: an age-metallicity relation inside each population and a 10 to 13 Gy thick-disk window; variable-star flags (Cepheids, Mira and long-period variables, carbon and S stars) | none | done (PR 6967, Lane 05, merged 9:11 PM EST 11-16: red-giant-branch semiregular variables on the star sheet, stand-in VR4; the rest was built by GEN.1024 to GEN.1027) |
| GEN.945 | Audit every numeric constant the generator uses against the data we already download or hold: which are registered stand-ins, which come from a table, and which are unregistered hand-tuned numbers; ranked findings with a data source named for each | none | done, report reports/gen945-constants-audit-2026-11-11.md, items TEST.715 and GEN.1524 to GEN.1526 |
| GEN.946 | Burn down the hand-tuned constants: replace each L3 or L4 registry row and each unregistered constant the audit ranks high with the data we hold, or record why no data exists | none | done, PRs #4319 and #4320; rest kept as no data |
| GEN.947 | Pre-main-sequence contraction times are calibrated to MIST (about 2 times too short at 1.5 solar masses and up and at 0.2 solar masses) (low priority) | none | done, PR #3984 |
| GEN.948 | Brown dwarf radius from an age-dependent table [R0254] instead of nine hard-coded points | none | done, PR #4105 |
| GEN.949 | Wire the held methane absorption tables (AD1 Karkoschka k-tables, PDS, NMSU) into the visible colour of giant planets | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.950 | Water share of solids by distance from [R2726: Table 11] and its condensation temperatures, replacing the fixed 170 K snow line (low priority) | none | done, PR #4105 |
| GEN.951 | Companion mass ratio depends on the primary mass and the orbital period, with the twin excess ([R3108: Table 13]) instead of a flat 0.1 to 1 (low priority) | none | done, PR #5500 |
| GEN.952 | Store each scatter member's radius (scatter_members.radius_au) so a page can show the X-ray luminosity of an accreting pair without guessing | none | done, PR #3984 |
| GEN.953 | Birth spin retune: a scale on the rocky planet birth rotation so free days fall in the Solar System range | none | done, PR #3973 |
| GEN.954 | Tides stage 1a (lock-free): a rheology module giving k2 and Q from temperature, melt fraction and tide frequency | none | done, PR #3799 |
| GEN.955 | Tides stage 1b: wire the rheology into tidal_heating, interior_heat and circularisation | none | done, PR #4321 |
| GEN.956 | Tides stage 2a (lock-free): a torque-sum module for planet spin: star, moon and atmospheric thermal torques with floors and an attractor | none | done, PR #3801 |
| GEN.957 | Tides stage 2b: wire the torque sum into planet spin, with the moon-on-planet tide after the moons exist | none | done, PR #4321 |
| GEN.958 | Tides stage 3a (lock-free): a moon orbit evolution module: outward drift, spiral-in and the Roche fall | none | done, PR #3807 |
| GEN.959 | Tides stage 3b: wire moon orbit history, rings from fallen moons and the moons' tide into the planet's heat | none | done, PR #4321 |
| GEN.960 | Tides side thread: ice rheology for the hydrosphere ice shell and the icy branch of tidal_heating (c-ice) | none | done, PR #4321 |
| GEN.961 | Settle giants: after the star's age is final, recompute each giant's radius and redraw its interior, at the mean light of its real orbit (eccentricity-first folded in) | none | done, PR #3984 |
| GEN.962 | Rocky planets hold 1.5 to 2.0 moons of 1e20 kg and over each (the Solar System has 1 for 4 rocky planets): ground the moon rate in giant-impact and capture frequency | none | done, PR #5282 |
| GEN.963 | The envelope-survival rule and the Hycean flag on the existing sub-Neptune classes (the part of GEN.350 that stays; no new class letter) | none | done, PR #4156 |
| GEN.964 | H-He equation of state tables (a): a setup catalogue entry and a reader with tests on Jupiter, Saturn, Uranus and Neptune | none | done, PR #4436 |
| GEN.965 | H-He equation of state tables (b): replace the n=1 polytrope in the giant interior solver with the tables | none | done, PR #4436 |
| GEN.966 | Dynamo field (a): a pure module giving field strength and lifetime from core heat flow and spin, with tests on Earth, Mercury, Ganymede, Jupiter and Mars (dead) | none | done, PR #3802 |
| GEN.967 | Dynamo field (b): the stored field strength, moment and lifetime come from the dynamo module and feed the radiation shielding | none | done, PR #4436 |
| GEN.968 | Neutron star structure (a): a TOV integration over the equation-of-state tables held on disk, tested against NICER radii | none | done, PR #5385 |
| GEN.969 | Neutron star structure (b): wire the integrated radius and layers into the neutron star model, and add helium-core and oxygen-neon white dwarf layers | none | done, PR #3984 |
| GEN.970 | Stellar spectra (a): a spectral library entry (BT-Settl, MUSCLES for M dwarfs) and a lookup by temperature, gravity and activity, with tests on the Sun and an M dwarf | none | done, PR #5385 |
| GEN.971 | Stellar spectra (b): the UV band shares and the map colour of a star come from the library spectrum, not from a blackbody with a seeded UV-C share | none | done, PR #4105 |
| GEN.972 | Climate feedback 1: ice-albedo on the surface temperature fixed point (ice cover grows as the planet cools and raises the albedo) | none | done, PR #4881 |
| GEN.973 | Climate feedback 2: water vapour on the fixed point (a warmer ocean world holds more vapour and warms further, up to the runaway limit of GEN.639) | none | done, PR #4370 |
| GEN.974 | Climate feedback 3: cloud albedo on the fixed point (cloud cover changes the reflected share) | none | done, PR #5540 |
| GEN.975 | Climate sensitivity sweep test: the fixed point converges on a cooling and a warming sweep and stays inside the published range of Earth's climate sensitivity | none | done, PR #3895 |
| GEN.976 | A giant's radius is read at the star's age before the age is moved: 28 percent of table-sized giants have a stored radius over 1 percent too large, up to 9.3 percent (bug) | none | done, PR #3984 |
| GEN.977 | Guard test: a seeded sweep fails if the generator ever makes a table-sized giant with light over 300 times Earth's and eccentricity over 0.3 | none | done, PR #3803 |
| GEN.978 | Birth spin derivation (a): a module for the last-impact mass ratio gamma by planet mass, from the N-body impact statistics | none | done, PR #3809 |
| GEN.979 | Birth spin derivation (b): the birth rotation of a rocky planet follows Kokubo and Genda eq. 4 with the gamma law, replacing the scale factor of GEN.953 | none | done, PR #4321 |
| GEN.980 | The stored class of 4 to 8 bodies differs from the class their final body gives (stored Q, conditions give D; stored P or K, derived D or P): the class is derived before the air is final (bug) | none | done, PR #3973 |
| GEN.981 | Induced magnetic moment part (b): conducting cores and planets in the star's field (the part of GEN.779 that remains) | none | done, PR #4436 |
| GEN.982 | Wire the photolysis lifetimes (physics/photolysis.py and photolysis_lifetimes.json) into the atmosphere chemistry | none | done, PR #4881 |
| GEN.983 | Wire the radiation belts (physics/radiation_belts.py) into the surface dose and the habitability radiation score | none | done, PR #4436 |
| GEN.984 | Make the star's composition draw independent of its age so every planet reads the final composition (bug) | none | done, PR #3984 |
| GEN.985 | Circularise a close-in planet's eccentricity again at the final star age | none | done, PR #3984 |
| GEN.986 | Measure how far the rocky planets' dose, surface ages and magnetism move when read at the final star age | none | done, measured in reports/gen986-final-age-rocky-planets-2026-10-30.md |
| GEN.987 | Read a moon's tidal heat from the settled giant's radius | none | done, PR #3984 |
| GEN.988 | Give Ca, S and Ar a star-to-star scatter like the other generated [X/Fe] abundances (bug) | none | done, PR #3984 |
| GEN.989 | Lower generated [Mg/Fe] by 0.05 to 0.07 dex for [Fe/H] above -0.2 to match [R0535] (bug) | none | done, PR #3984 |
| GEN.990 | Raise the C, O and Si abundance scatter, now about half the [R0535] scatter (bug) | none | done, PR #3984 |
| GEN.991 | Raise generated [O/Fe] by 0.03 to 0.09 dex to the [R0535] table in every [Fe/H] bin | none | done, PR #3984 |
| GEN.992 | Re-finish every rocky planet and moon after the star's age is final, then re-judge the forced requests with the retry round | none | done, PR #4105 |
| GEN.993 | Widen the core light-element total in bulk_draw to 0.02 to 0.25 (0.25 dex) instead of the uniform 0.03 to 0.12 | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.994 | Wire the hot-giant regime edges (equilibrium_edges) into the atmosphere row for hot giants | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.995 | Draw the binary-stripped Wolf-Rayet channel so the Galaxy Wolf-Rayet count reaches the observed range (bug) | none | done, PR #5282 |
| GEN.996 | Draw binary-made low-mass white dwarfs so the white dwarf mean mass reaches the accepted range (bug) | none | done, PR #4655 |
| GEN.997 | A moon of a planet around a very young star (under 0.06 Gy) holds a life class: test_planets_respect_their_stars_age_and_history is red on main (bug) | none | done, PR #3887 |
| GEN.998 | The default galaxy disc gas depletion time is 0.85 Gy against the 4.2 Gy the Galaxy measures: check the value and its source (bug) | none | done, PR #5500 |
| GEN.999 | Give the disc gas law a low-density threshold so a Milky Way mass disc depletes its gas in about 4.2 Gy, not 1.46 Gy | none | done, PR #4549 |
| GEN.1000 | Draw the largest body of every belt from the small body size law (replaces the stand-in largest-body size in the GEN.477 belt mass) | none | done, PR #4880 |
| GEN.1001 | A world whose star is younger than the first step of its life schedule is stored with a life class but no life stage, so the map markers, the object page line and the class filters show life that has not started (bug) | none | done, PR #3984 |
| GEN.1002 | Registered table rows that rest on a Solar System body are flagged stand-in with a replacement item, or re-sourced | none | done, PR #4038 |
| GEN.1003 | The gas equilibrium solver can stall with no convergence on a hot hydrogen-oxygen mixture (EquilibriumError at 725.97 K and 1.0 bar) (bug) | none | done, PR #4105 |
| GEN.1004 | A triple system whose third star cannot be found: it may sit inside another star or on an orbit that is not drawn (bug) | none | done, not reproducible on main; fixed by #4026 and MAP.255 (Aux 7) |
| GEN.1005 | Replace the Solar System-anchored redox, dry carbon and comet species rows with models that carry the physics (replaces the Solar System-resting rows of GEN.1002 that GEN.474 does not cover) | none | done, PR #4436 |
| GEN.1006 | Stars and bodies in one system never overlap by design: every member knows the others when any is rebuilt, then fit and adjust afterwards | none | open |
| GEN.1007 | Overlap-free stars, part a: pass the primary's [Fe/H] into the star tree (the tree evolves companions at [Fe/H] 0 while the build uses the real value) | none | dropped (folded into GEN.1006 P3 (MemberRecord), design 10:56 AM EDT 2026-10-30) |
| GEN.1008 | Overlap-free stars, part b: store a giant's radius draw on the member and read it at build, so the radius is drawn once | none | dropped (folded into GEN.1006 P3 (MemberRecord), design 10:56 AM EDT 2026-10-30) |
| GEN.1009 | Overlap-free stars P3: evolve each star once into a frozen MemberRecord that the tree, the build and the planets all read (replaces GEN.1007 and GEN.1008) | none | done, PR #4321 |
| GEN.1010 | Overlap-free stars P4: one keep-out rule at every depth of the star tree, replacing the Roche-or-extent split | none | done, PR #4321 |
| GEN.1011 | Overlap-free stars P5: truncated sampling of period and eccentricity, deleting the 60-try loop and the tree restart loop | none | done, PR #4321 |
| GEN.1012 | Overlap-free stars P6: a general history rule replacing the white-dwarf-only engulfment test in classify_pair | none | done, PR #4385 |
| GEN.1013 | Overlap-free stars P7: keep compact members and brown dwarfs in the tree for the orbit draw | none | done, PR #4385 |
| GEN.1014 | Overlap-free stars P8: a clearance ledger and planet, moon and belt sampling from it | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1015 | Overlap-free stars P9: delete the GEN.1004 quick fix (built_tree_clears, the clearance branch of _companions_fit, _built_stars_clear), no shim | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1016 | Overlap-free stars P10: per-level hierarchical stability margin and the 2+2 quadruple fit, if the verifier shows it is needed | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1017 | Overlap-free stars P0: give the star tree the primary's [Fe/H] (and the build's age and mass) so the tree and the build evolve each companion the same way (replaces the dropped GEN.1007) | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1018 | Overlap-free stars research part: port a 3+1 quadruple stability criterion and verify the sources from the papers (GEN.1006) | none | done, PR #4043 |
| GEN.1019 | Venus clouds and the CO2 far-wing line shape in the infrared model (the IR3 far wing is a labelled stand-in) | none | done, PR #6217 (no refit needed: the shipped greenhouse table already includes the CO2 far wing, Venus 92 bar table 532.0 K vs model 531.6 K; co2_far_wing and cloud_infrared by design) |
| GEN.1020 | Infrared opacity of the acid cloud and the SO2, CO and H2O line wings, so a Venus-like air reaches its published surface temperature once the sourced CO2 far wing replaces IR3 | none | done, PR #4061 |
| GEN.1021 | Replace the 67P calibration of the comet species factors with a second comet or a laboratory trapping table | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1022 | One latent ice formation temperature per comet drives its CO/H2O, N2 and Ar together (option B of the comet species model) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1023 | Two planets of a close pair in triple seed 208 sit 9.93 mutual Hill radii apart where the generator promises 10 (bug) | none | done, PR #5368 |
| GEN.1024 | GEN.744 part B: the alpha-enhanced track shift through evolve_star and the scatter tables | none | done, PR #4436 |
| GEN.1025 | GEN.944 part 1b: the 10 to 13 Gyr thick-disc window in the galaxy density and age-law tables | none | done, PR #4436 |
| GEN.1026 | Carbon star and S star flags on the star sheet from the thermal-pulse and dredge-up count of the post-main-sequence track | none | done, PR #4399 |
| GEN.1027 | Ap and Am stars: a chemically peculiar branch of the A-star draw with rotation and magnetic field | none | done, PR #4436 |
| GEN.1028 | The [R2868] stability criterion holds only for an outer mass ratio q_out of 5 or less and the code does not enforce it (bug) | none | done, PR #4276 |
| GEN.1029 | Research: port a 3+1 quadruple stability criterion without a machine-learning dependency ([R4575] model files) | none | done, PR #4098 |
| GEN.1030 | Methane pseudo-adiabat in the giant planet column, so Uranus-like and Neptune-like one-bar temperatures match Voyager (GEN.852 tropopause and condensables family) | none | done, PR #4436 |
| GEN.1031 | Port the 2+2 quadruple stability network of [R4575] the same way as the 3+1 one (about 8,300 numbers, plain numpy forward pass, no machine-learning dependency) | none | done, PR #4129 |
| GEN.1032 | Refit the greenhouse table on the far-wing and acid-cloud model that GEN.1019 and GEN.1020 landed, and move the tropopause-jump sweep (GEN.852 family) | none | done, PR #4436 |
| GEN.1033 | Ice-giant internal heat: the law goes through Jupiter and Neptune, so a Uranus-mass giant gets Neptune's 0.33 W/m2 instead of Uranus's 0.04 (the Uranus anomaly), and giants draw their Bond albedo from the rock range 0.12 to 0.35 | none | done, PR #5096 |
| GEN.1034 | Ocean tide data: the open-ocean equilibrium tide height and range at a world's surface from each moon and the star, for worlds with a surface ocean | none | done, PR #4385 |
| GEN.1035 | Surface liquid inventory: which liquid a cold or hot world holds as a sea (methane-ethane-nitrogen, liquid nitrogen, liquid CO2, ammonia-water, sulfur) from its temperature, pressure, ice and air, so non-water oceans can have tides | none | done, PR #4321 |
| GEN.1036 | Oddity table and loader: physics/oddities.py, physics/data/oddities.json, the row schema (requires, rate with source, tier and tweak, named input effect, limits, text) and the GEN.725 registry rows, no wiring | none | done, PR #4126 |
| GEN.1037 | Confirm the oddity rates and thresholds marked [R] (W3, W4, W5, W10, W14, W15, W20 first) against papers, write the literature table with sources, register the stand-ins | none | done, PR #4145 |
| GEN.1038 | W2 module: the Venus-type retrograde slow rotator, the spin equilibrium of a thick-air planet from the thermal tide against core-mantle friction ([R0896], 2003), pure function | none | done, PR #4133 |
| GEN.1039 | W1 module: a seasonal temperature swing from the stored obliquity in the regional temperature (tilt-driven climate), polar summer hotter than the equator, ice and wet-bulb limits by season | none | done, PR #4141 |
| GEN.1040 | W10 module: collisional mantle stripping to an iron-rich (Mercury type) core fraction, pure function ([R0351, R2866] scaling) | none | done, PR #4152 |
| GEN.1041 | W14 module: mass loss and lifetime of a disintegrating rocky planet [R3487], pure function | none | done, PR #4128 |
| GEN.1042 | W15 module: super-puff radius and its fade with age [R2609, R3079], pure function | none | done, PR #4143 |
| GEN.1043 | W5 module: detect resonant chains from the stored periods and compute the forced eccentricity and the resulting tidal heating (Goldreich and Soter, Murray and Dermott), pure function | none | done, PR #4144 |
| GEN.1044 | W19 module: the nightside collapse threshold of a thin-air locked planet [R2605, R4772], pure function | none | done, PR #4131 |
| GEN.1045 | W16 audit: does envelope_escape fractionate helium (hydrogen escapes first, leaving a helium-dominated air; Hu 2015, [R2840])? Add the fractionation if not | none | done, PR #4146 |
| GEN.1046 | W20 design: the two-branch climate output (snowball or warm, runaway or temperate) from the ice-albedo feedback and the CO2 exit rule, as a history draw between branches | none | done, PR #4290 |
| GEN.1047 | Wire the oddity table and the weirdness dial: epoch, stored oddities text column and numeric columns (db/column_units.py), the "Odd: ..." line with its cause sentence on the object page, the API field, an admin force-oddity like FORCE_CLASS, the dial in settings (default 1, 0 turns all off) | none | done, release 3627 (commits c74a2aa7a, aea76738b) |
| GEN.1048 | Wire W1 (tilt-driven seasonal climate), W2 (Venus-type spin) and W10 (iron-rich cores) into the bulk, spin and climate inputs | none | done, PR #5620 |
| GEN.1049 | Wire W5 resonance heating and the W3 high-eccentricity and W4 misaligned-orbit tails in planet_architecture | none | done, PR #5620 |
| GEN.1050 | Wire W14 (the dying-planet flag) and W9 (rings from decayed moons) | none | done, PR #5620 |
| GEN.1051 | Wire the W19 nightside collapse and the W20 bistable branches (the history draw between branches) | none | done, PR #5620 |
| GEN.1052 | Heavy-liquid layers and mercury (from GEN.1034): the deep global heavy-liquid path with the fluid Love number, the thin-layer refusal, and mercury and other liquid metals as rows of the surface liquid table | none | done, PR #5096 |
| GEN.1053 | G1 module: the giant-impact tilt of an ice giant (Uranus 98 degrees), a tail row on the spin lever with its ring and moon plane following the equator [R2300, R3149, R4118], pure function | none | done, PR #4149 |
| GEN.1054 | Ring origin from history: a ring comes from a moon decayed inside the Roche limit (R1, [R0637, R1927]) or a comet passing inside it (R2, [R1140]), pure function; the always-a-ring rule for giants is what it replaces | none | done, PR #4124 |
| GEN.1055 | Ring age and pollution darkening: a ring stores its age and its ice share and darkness follow from pollution over time (R6); ring shadow climate hook (R8) | none | done, R6 56c3c8b5a and R8 287cab938 |
| GEN.1056 | Resonance rings of small bodies: rings beyond the Roche limit held by a spin-orbit resonance with a satellite or fast spin (Quaoar 7.4 radii, Haumea, Chariklo, Chiron; R4), pure function, plus R9 (no ring inside about 0.1 AU) | none | done, PR #4127 |
| GEN.1057 | Wire conditional rings: a ring follows from moon decay or comet passage and a giant with neither has none, so Saturn-like broad rings are the tail (epoch, replaces the BC20 draw), plus ring age, R4 and R9 | none | done, PR #4385 |
| GEN.1058 | Wire the G1 giant-impact tilt and the ring plane following the equator | none | done, commit 3957ac92f with GEN.1051 |
| GEN.1059 | The GEN.412 inversion of a stored giant row ignores the giant's own heat, so its stored albedo and greenhouse factor no longer reproduce its temperature from starlight alone (bug) | none | done, PR #5385 |
| GEN.1060 | Belt research read: open the nine sources of design section 8 ([R0484, R4727] and 1982, Moons and Morbidelli 1995, [R3681, R4603], [R4213, R4214], [R4159], [R2871, R2874], [R1031, R1585, R2074, R2324, R2415, R4918]), one register row per number used | none | done, PR #4180 |
| GEN.1061 | physics/belt_ledger.py: the size-law top-end order statistic, the individual-object draw by the cut rule with mass conserved, and the Dc iteration with belt_mass | none | done, PR #4180 |
| GEN.1062 | physics/resonance_gaps.py: the resonance and chaotic-zone map from the giants' orbits and the size-dependent Yarkovsky cut | none | done, PR #4217 |
| GEN.1063 | physics/body_status.py: roundness mass by composition, Soter mu, Stern-Levison Lambda, Margot Pi, and the status words (planet, dwarf planet, minor body, moon), both words and numbers stored | none | done, PR #4193 |
| GEN.1064 | physics/belt_history.py: early-depletion survival, instability sweep, and the star events (engulf partly, mass-loss destabilise share, companion truncation, white dwarf pollution link) | none | done, PR #4224 |
| GEN.1065 | Belt member designation: a pure function designation(belt_id, rank) printing the belt ID plus the rank in hex (no name, no salad name, no codec name), and its round trip through parse_id | none | done, PR #4161 |
| GEN.1066 | Design the system body table or view (system_bodies: id, parent, kind, mass, radius, density, a, e, i, status, tier) and the barycentre that includes the belts; decide view versus table | none | done, PR #4754 |
| GEN.1067 | Per-member composition from the finished taxon kernel at the body's own a, differentiated bodies only if the 26Al ratio says so, density from the compaction taper | none | done, PR #4220 |
| GEN.1068 | Belt birth from the architecture: a belt is a gap or an unfinished tail in the planet chain, not a 10 percent slot roll, and sees the giants (GEN.728 slot loop, system.py) | none | done, found built (Lane 06 check 11-16: generation/belt_birth.py with physics/belt_origin.py, the slot roll is gone; tests test_belt_birth, test_belt_origin) |
| GEN.1069 | Store the belt mass, Dc, age history text and formation snow line (DB.70 column, migration) and wire belt_mass into AsteroidBelt, replacing the three density words | none | done, found built (Lane 06 check 11-16: migration 0204_belt_origin stores largest_body_km, formation_snow_line_au, history and mass; AsteroidBelt reads belt_ledger.belt_state; tests test_belt_history_page, test_belt_origin_stored) |
| GEN.1070 | Store the individual belt members (rows with parent link and rank), the designation display, the system map drawing them as dots at true orbits, and a body page per member; API version bump | none | done, built on main (Lane 13 audit /mnt/project-files/reports/gen1070-audit-2026-11-13.md: stored members, designation, 3D view, member page, API route; no API bump needed); unread helpers move to GEN.1141 |
| GEN.1071 | Outer (Kuiper-type) disc built as a belt from the same chain, linked to the debris descriptor so the descriptor and the belt are one thing | none | done, PR #5282 |
| GEN.1072 | White dwarf and giant-branch belt events wired into remnant_orbits and the engulfment step, replacing the uniform expansion factor of belts | none | done, found built (Lane 06 check 11-16: remnant_orbits.engulf_belt and widen_for_mass_loss, physics/belt_history.py, thrown_inward_kg, PRs 6778 and 6811; tests test_remnant_belts, test_white_dwarf_pollution_rate) |
| GEN.1073 | Bring-to-epoch for belts: grinding recomputed from the stored age, members above the grinding scale kept | none | closed, superseded (Lane 06 check 11-16: the fields half merged in PRs 5568 and 5591; for belts the star age is fixed at birth since GEN.1546 and the belt settles to it, so there is no later age change to bring a belt to) |
| GEN.1074 | Captured asteroid moons: a giant near a belt captures bodies from it as irregular moons; research the capture mechanisms and rates, then plan the build | none | dropped (research done in the captured asteroid moons draft; the build items are GEN.1075 to GEN.1087) |
| GEN.1075 | Captured moons read list and register rows: [R3263] and 2007, [R0037, R0483, R1771, R4054] and 2005, [R1666, R3814] | none | done, PR #4175 |
| GEN.1076 | physics/irregular_zone.py: Hill radius, stable limits (prograde and retrograde), the inner edge from the outermost regular moon, the Kozai exclusion | none | done, PR #4155 |
| GEN.1077 | physics/irregular_population.py: capture windows, the cumulative count N0(>R), grinding, and the order-statistic draw into individual, on-demand and population tiers | none | done, PR #4239 |
| GEN.1078 | physics/irregular_orbits.py: a/r_H, e, i, survival and families (parent breakup with a velocity spread) | none | done, PR #4164 |
| GEN.1079 | Collisional-saturation check for the irregular zone: reuse belt_mass_earth and show the invariance across the four giants, or replace the guess with a fitted scalar per planet registered at L3 | none | done, PR #4245 |
| GEN.1080 | Composition of captured bodies from the reservoir (the GEN.473 taxon kernel at the source belt or disc) and a heterogeneous parent | none | done, PR #4248 |
| GEN.1081 | Captured-origin weight depends on moon mass: the ORIGIN_TABLE row `captured` becomes a function of mass so a 1e20 kg or heavier moon is rarely captured, as a pure helper | none | done, PR #4184 |
| GEN.1082 | The architecture records its capture windows (the instability event, the number of giant-giant close encounters, the gas-disc lifetime already kept in DiskSystem) as a field on the system | none | done, PR #5334 |
| GEN.1083 | Wire irregular moons into generate_moons as a second tier above the regular moons (MOON_MIN_MASS_KG left alone for the regular list) with the captured-origin weight | none | done, PR #5334 |
| GEN.1084 | Store the individual irregular moons and the new moon columns (migration, API version), and call the stability test for irregulars in drop_unstable_moons and in bring-to-epoch when a planet moves | none | done, PR #5334 |
| GEN.1085 | Belt ledger link: a captured member leaves its belt's mass total; until then captured bodies come from the outer-disc reservoir only | none | done, PR #5540 |
| GEN.1086 | System map and pages for irregular moons (eccentric, inclined, retrograde orbits on the moon-orbit view, a body page per irregular) and the clearance ledger taking the irregular zone as occupied space | none | open |
| GEN.1087 | Census of Class D and dwarf-size bodies, moons of 50 to 500 km, and belts per system from the current generator, per star type | none | done, PR #4185 |
| GEN.1088 | physics/belt_origin.py: the cause table (gap, unfinished tail, snow-line bump, giant stirring, instability depletion, collisional debris, destroyed planet), the survival factors, the origin and formation record and the one-sentence text | none | done, PR #4168 |
| GEN.1089 | physics/scatter.py: the scatter step as pure functions of the giants and the disc (a rule over the architecture's events with stored mass shares, no N-body run) | none | done, PR #4160 |
| GEN.1090 | physics/dwarf_population.py: N(>D) from belt mass and size law, the order-statistic top body, the dwarf-planet line and Class D tagging | none | done, PR #4196 |
| GEN.1091 | Rewrite the Class D wording in tuning.PLANET_CLASSES["D"] and the docs to match the conditions rule plus the ledger scope (docs only) | none | done, PR #4188 |
| GEN.1092 | Wire the scatter phase and the belt origin: scatter tag on stored members, the outer disc fed from the scatter step, origin and formation shown on the belt page | none | done, Train 25 PR 6204 (part B, belt gaps from the resonance model; Lane 22 confirms complete) |
| GEN.1093 | physics/belt_density.py: the belt density factor (objects per square AU above a stated diameter, plus mass per square AU) from the size law, the belt annulus and the ledger | none | done, PR #4166 |
| GEN.1094 | Read [R1605] for the librating share of near-resonant pairs (the share of pairs that are heating-capable, W5), and register the number | none | done, PR #4153 |
| GEN.1095 | Confirm the remaining [R] oddity rates (W6, W7, W9, W12, W16, W21 to W26, G1, G7) against papers and register the stand-ins | none | done, PR #4183 |
| GEN.1096 | planet_mass.gas_outcome returns max(runaway, core) and the core is capped at 0.01 of the star, not at the 13 Jupiter-mass edge: a 1.5 to 2 solar-mass host at twice solar metals draws 15 to 21 Jupiter masses (4 in 3,000 draws) (bug) | none | done, PR #4321 |
| GEN.1097 | Every object has a day-and-night state and counter: solar day length, day and night hours, and an explicit state for tidally locked, non-rotating, polar-day and no-solid-surface bodies, stored for planets, moons, belt bodies and (where meaningful) stars (bug) | none | done, PR #4385 |
| GEN.1098 | Interstellar fields research read: the sources of design section 10 (LS12 and the rest), one GEN.725 row per number used | none | done, PR #4194 |
| GEN.1099 | physics/rogue_collision.py: rogue-rogue collision rate (cross-section with focusing), Maxwellian speed window, Q_R against Q*_RD, shock pressure, unbound mass and ejecta dispersion | none | done, PR #4197 |
| GEN.1100 | physics/field_dispersal.py: expansion radius from age, age from radius, freeze-out radius per size, shear term, retirement age, and a body position from (seed, rank, age) | none | done, PR #4200 |
| GEN.1101 | physics/field_rates.py: the four source rates (collision, supernova-unbound belts, and the others), the hosted rule for unbound belts, the labelled floor dial keeping both figures | none | done, PR #4205 |
| GEN.1102 | Field composition from two differentiated parents (iron, silicate, ice shards) replacing draw_field("collisional") | none | done, PR #4209 |
| GEN.1103 | AsteroidField columns, radius derived from age, the field density leaving 0, registry text changed | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1104 | Supernova host rule: a young supernova remnant and its remnant core draw the unbound belt as a field, like NEBULA_HOST_RULES | none | done, PR #5540 |
| GEN.1105 | Field members (individual bodies by the belt cut rule) with `<field ID>.<rank hex>` designations, status flags, and the sector and field pages | none | open |
| GEN.1106 | Field render: a 3D view for the field page (today _NO_VIEW), the sector map drawing the cloud or annulus plus the individual points at v x age, the render seed from the uid not the database id | none | dropped, folded into GEN.361 |
| GEN.1107 | Bring-to-epoch for fields: age advances, radius follows, retirement past 1 ly marks or deletes the row (Boss to pick; default retire) | none | dropped, folded into GEN.1073 |
| GEN.1108 | Climate by latitude band for every body in seven bands (the equator, three above, three below, the poles inside the outermost band each side), the temperature categories of regional_temperature.py extended to seven: day and night length and the temperature range by day and by night (bug) | none | done, PR #4436 |
| GEN.1109 | Review rogue planet generation so physics drives it: where the counts, masses and properties rest on stand-ins or flat rates, and what replaces each (ejection from the architecture, scattering, the mass function, the survival of moons and air) | none | done, PR #4176 |
| GEN.1110 | Average wind speeds by day and by night in each of the seven latitude bands: the day-to-night thermal wind from the pressure difference, zonal jets and trade winds from the equator-to-pole temperature difference and the Rossby number, faded out below about 1 kPa | none | open |
| GEN.1111 | Rogue rows created from the architecture's ejections: mass, composition, moons kept, ejection speed, age and the parent system, with the flat rate becoming a test target | none | done, PR #5207 |
| GEN.1112 | Replace the rogue-planet defaults one by one with their physical derivations (mass function from ejection, gas-giant threshold from the envelope fraction, age from the ejecting system, envelope and water share from formation, tidal flux from kept moons, radiogenic inputs from the parent star), each a small pure module | none | done, PR #4210 |
| GEN.1113 | Rogue ejection kick research (D1): read the full texts, extract ejection speed against perturber mass and orbit, direction statistics and moon survival, replace the kick stand-in, test against Sayed et al. | none | done, PR #4218 |
| GEN.1114 | physics/rogue_drift.py (D2): the closed-form drift of an ejected planet (the wrap rule and the velocity), checked against a direct orbit integration to 1 kpc and against hill_drift.py | none | done, PR #4178 |
| GEN.1115 | Smoothed star-density function for rogues (D3): ring average plus radial smoothing, shared by the sector draw and the low-zoom map | none | done, PR #4190 |
| GEN.1116 | Regenerate a rogue's donor on demand from its seed (D5): the history sentence and the parent record shown on the object page | none | dropped (replaced by the real donor link of GEN.1111) |
| GEN.1117 | Register the rogue drift and kick stand-ins in GEN.725 (D7): the rows of design section 8, each with tier and tweak level and a burn-down line where L3 or L4 | none | done, PR #4218 |
| GEN.1118 | Design study: one galaxy-wide object store generated in region work units (bands within the sphere), with sectors as a navigation table that flags whether each is charted and where its uncharted part lies | none | dropped (study done) |
| GEN.1119 | RP1: classify every architecture loss as ejected, collided or bound by the Safronov number and return an ejection record (mass, composition, kept moons, orbit at ejection, time), counting the small bodies the chain deletes today | none | done, PR #4389 |
| GEN.1120 | Rogue planet abundance option: a None, Few, Normal, Many dropdown in the galaxy and the sector generation options, with Normal the target and the physics-based spread tweaked to the low side of the observed range | none | done, PR #5207 |
| GEN.1121 | Designation history: an object may change its name and ID, keeps a stored history of its previous designations, and its current ID is always completely unique across the whole galaxy | none | done (split into GEN.1138 to GEN.1141 after the design note (#4234) and Boss answers) |
| GEN.1122 | Read [R0956, R3560] for the gas-drag capture window strength and register the number (CM14) | none | done, PR #4192 |
| GEN.1123 | Audit every table that carries sector_id and its ON DELETE rule, and every path that deletes or regenerates a sector, and report which objects would be lost when a sector is deleted though they drifted in | none | done, PR #report sector-delete-audit-gen1123-2026-10-30 |
| GEN.1124 | Resident-mass subtraction: a pure function giving a sector's remaining mass budget after what it already holds (arrived rogues, pre-placed bright stars, scattered phenomena, extended objects whose centre lies there) | none | done, PR #4207 |
| GEN.1125 | Rogue top-up planner: a pure module that, from a sector's mass shortfall and the Rogues level cap, says how many rogues to place, their masses by the existing mass bins (96 percent terrestrial, 4 percent gas giant), and gives each a placement inside the sector, a realistic velocity and an apparent origin marked "apparent" | none | done, PR #4204 |
| GEN.1126 | Top-up asteroid field kind: lighter interstellar asteroid fields made when the Rogues cap leaves sector mass unmatched, smaller bodies, lower density, a larger volume, no full body history, origin a registered stand-in "unbound remnant" | none | done, PR #4212 |
| GEN.1127 | chart_ledger table (tile, run, epoch, time, topped_up_at) with the charted state of a sector derived from it, written by the sector fill units and backfilled from sector_stats.filled_at; the ON DELETE CASCADE removed from position-owned objects (rogue_planets first) so deleting or regenerating a sector removes only objects whose birth tile it is | none | done, PR #5500 |
| GEN.1128 | Region run command: a sphere of a given radius from a start point becomes whole sectors, cut into units of a block of sectors by the galaxy's own (shell, band) arcs, nearest bands first, with `--grow-shells K`, all writing the chart ledger | none | open |
| GEN.1129 | Fingerprint split: a sector's digest (GEN.58) becomes "made here" and "arrived here" so rogues landing from other sectors do not change the sector's own digest | none | open |
| GEN.1130 | The +intelligent_life and +habitable_world request options become probability tweaks only: they raise the odds of such a world in the generated system and never force a placement, a ladder of adaptations or a civilization | none | done, PR #5500 |
| GEN.1131 | Class descriptions for N, K and Q agree with the bodies their rules select | none | done, PR #4213 |
| GEN.1132 | Assess retiring Class Q: what depends on it, which bodies it covers, and whether eccentricity belongs in a separate orbit or climate flag, with a recommendation | none | done (report core4-class-q-assessment-2026-10-30.md, Q retired by GEN.1135) |
| GEN.1133 | Rocky rogue planets of 10 to 16 Earth masses come out up to 17,600 km, past class S's 11,468 km top: apply Lane 14's recommendation so the size range and the class agree | none | done, PR #4385 |
| GEN.1134 | Rogue radiogenic inputs from the ejecting star's composition: the long-lived heat (Th, U, K) and 26Al of an ejected planet from the parent star's stored composition, replacing the sigma 0.22 dex offsets and ROGUE_ACTIVE_HEAT_FLUX_W_M2 | none | done, PR #4215 |
| GEN.1135 | Retire Class Q: remove the row from planet_classes.json, tuning.PLANET_CLASSES and HABITABLE_PLANET_CLASSES, and show the orbit swing as the stored flux_variation plus an "At a glance" flag when it is very high | none | done, PR #4385 |
| GEN.1136 | Move the Class V gravity line from 1.25 g to 2 g so Earth-sized and super-Earth temperate worlds can land in Class M, and register the line in GEN.725 | none | done, PR #4385 |
| GEN.1137 | cooling_track (GEN.948) jumps for a mass just under the lowest mass the table holds: 0.0699 solar masses at 5 Gy gives 1220 K, 0.07 gives 1627 K, so the temperature cap never binds below the limit mass (bug) | none | done, PR #4655 |
| GEN.1138 | Designation history part b: the designations table (retired IDs and names), galaxy/designations.py (rules, retire, renumber) and the three rename writers and _rank_chain writing history | none | done, PR #4880 |
| GEN.1139 | Designation history part c: a read of a retired ID redirects to the current object, a write against it answers 409, a deleted object answers 410 (api/ids.py and the page routes) | none | done, PR #4880 |
| GEN.1140 | Designation history part d: Formerly lines on the object page, the former_designations API field and search by a past name | none | done, PR #4880 |
| GEN.1141 | Designation history part e: bodies, belt members and captured bodies follow a parent ID change, and tombstones on delete | none | done, PR #6770 (10:01 PM EST 11-15) |
| GEN.1142 | Class lines patch for the train 6 epoch: T hydrogen-envelope test ahead of N, N Venus-like sentence and hot, not-hydrogen-dominated rule, K without the under 273 K condition and ordered after P | none | done, PR #4385 |
| GEN.1143 | Class count script: temperate-ocean bodies per class, hydrogen-rich N bodies under 15 Earth masses, and the E, H and L reach (prints only) | none | done, PR #4243 |
| GEN.1144 | Post-train-6 class re-sweep on the new main, then decide the E and F merge, the T versus N boundary and the H and L reach | none | retired, superseded by the class census (TEST.719, GEN.1549) and the condition-based classes |
| GEN.1145 | Ocean-fraction spread of temperate air-bearing bodies, printed before the train 6 epoch (decides whether the H line can fill) | none | done, PR #4247 |
| GEN.1146 | Upstream water inventory and land share: temperate bodies with air nearly always keep their water, so no desert world (Class H) exists; decide whether the generator should produce dry temperate planets (only if GEN.1145 shows H stays empty) | none | done, PR #report-ocean-fraction-physics-gen1146 |
| GEN.1147 | Ocean-fraction law: replace the sqrt cover law with a two-level hypsometry plus the mantle water cap by mass (2 to 8 oceans), in one epoch | none | done, PR #4655 |
| GEN.1148 | Asteroid belt share fell from 55 percent of systems to 3 percent and binary share rose from 24 percent to 31.5 percent between the census before trains 3 and 4 and current main (Bug 2 census); find out whether each is the intended change or a bug (bug) | none | done, report gen1148-belt-binary-shift-2026-10-31.md |
| GEN.1149 | Lagrange trojans T1: pure physics module physics/trojans.py: Gascheau-Routh stability test (host, secondary and trojan masses), libration period, tadpole and horseshoe limit, e and i screen, swarm mass from the scatter trojan share with leading and trailing split, plausibility harness against Jupiter, Neptune, Saturn moons and the exoplanet upper bound (WR10), GEN.725 registry rows, design note | none | done, PR #4273 |
| GEN.1150 | Lagrange trojans T2: the generator draws a trojan swarm at the L4 and L5 of each giant planet or brown dwarf from the scatter trojan share; new columns co_orbital_host_id, lagrange_point, libration amplitude and phase (db/column_units.py); orbit updater libration overlay; the object and sector pages and the designation rule "<host> L4 trojan region" | none | done (PR 7303, Lane 06, Train 52, PR 7368, merged 11:05 AM EST 11-21; migration 0271) |
| GEN.1151 | Lagrange trojans T3: whole planets and moons (Class M and Class J allowed by the mass rule) at L4 and L5 from the disc formation model only; no forced rate, the observed 5 percent upper bound (WR10) is a plausibility test only; folds in the weird-worlds W7 row | none | dropped, folded into GEN.2167 |
| GEN.1152 | Mass literals that differ from constants.py (changing them changes output): moon_composition JUPITER_MASS_KG 1.89813e27, ring_origin star_mass_kg 1.989e30, giant_interior 317.8 and EARTH_MASS_JUPITER 317.83, stellar_abundances JUPITER_MASS_SOL, tuning 317.8; use the constants.py values with an epoch | none | done, PR #6662 in Train 32, PR #6714 (2:39 PM EST 11-15) |
| GEN.1153 | Day and night state for stars and rogue planets (follow-up to GEN.1097, which covers planets and moons): a star stores the constant "no night"; a rogue planet gets the same state, night hours and solar days as an in-system planet from its own spin, with no star the answer is no solar day | none | done, PR #6160 |
| GEN.1154 | Halo mass of galaxies above 3e10 solar masses of stars is drawn too heavy by GEN.368 (0.17 dex at 6e10, 0.27 at 1e11, 0.34 at 2e11 against a [R4367] halo function): replace median_halo_mass plus the Gaussian with a precomputed Tinker-based conditional drawn by inverse CDF | none | done, PR #4385 |
| GEN.1155 | A REBOUND N-body sample of 2+2 quadruple systems to replace the 2+2 stability margin GM14 that has no N-body sample behind it (the 3+1 margin GM13 was tuned on the 331 systems of GEN.1029) | none | done, PR #4343 |
| GEN.1156 | Raise the belt share after the GEN.728 disc architecture (3 to 12 percent of systems) toward the documented 4 to 14 percent with a physics-driven change | none | done, PR #4880 |
| GEN.1157 | Earth-type moons around gas giants: how often a giant has a moon the size of a planet, and how big, from the physics of moon formation and capture | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1158 | Roundness engine: a pure module physics/roundness.py with yield strength from ice fraction, the round radius from density and strength by the Lineweaver and Norman law, the roundness ratio, the 10 percent sphericity rule and the binding energy of a sphere | none | done, PR #4338 |
| GEN.1159 | Store ice fraction, bulk density, roundness ratio, yield strength and binding energy on planets, moons, asteroids and belt or field members (columns, migration, API version) | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1160 | Class D and C rules read the roundness ratio and the 0.1 Earth mass line, and the Asteroid object type (no class letter, moon-capable) for bodies under roundness ratio 1 | none | done, PR #4880 |
| GEN.1161 | Asteroid field mass rule and a member ledger like the belts' (individual bodies above 1e19 kg stored, the rest drawn on demand) | none | dropped, duplicate of GEN.1105 |
| GEN.1162 | Store bulk density and binding energy (and roundness ratio, yield strength and ice fraction where they apply) on stars, brown dwarfs, giant planets, white dwarfs, neutron stars and black holes; a black hole's binding energy is stored as -1, meaning infinite | none | done, PR #4880 |
| GEN.1163 | Stars hotter than about 6300 K all take the hot-star spin branch (a median 180 km/s whatever the mass), so F stars rotate in under a day where the real Kraft break rises gradually (about 20 to 70 km/s) (bug) | none | done, PR #4385 |
| GEN.1164 | About 3 percent of moons (70 of 2,273) sit in a 3:2 or 2:1 spin-orbit state, all captured moons with eccentricity 0.2 to 0.5, where real moons have none apart from chaotic Hyperion: find out whether the tide damps the eccentricity before the spin settles | none | done, answered by Lane 23 (GEN.1172) |
| GEN.1165 | Giant planet obliquity never exceeds 60 degrees (312 giants) and locked planets have exactly 0 degrees tilt: draw a wider, physically derived obliquity and a small non-zero tilt for locked bodies | none | done, PR #4385 |
| GEN.1166 | A forced F5V star gets 1.24 to 1.69 solar masses at a fixed 6500 K: the forced-type temperature override overrules the mass, as GEN.365 found for hot types (bug) | none | dropped (withdrawn by Aux 7: a forced F5V is an exact model star; the 6500 K was rounding and the mass spread is main-sequence evolution) |
| GEN.1167 | The stellar-to-halo relation [R3181] has 0.3 to 0.4 dex more stars than [R0319] in halos of 1e10.75 to 1e11.5 and 0.06 to 0.26 dex fewer in halos of 1e12.5 to 1e14.5: compare the published fits and pick the best-supported relation | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1168 | No white dwarf is lighter than 0.56 solar masses in the generated population while field samples go down to 0.45: check whether the low-mass white dwarf channel is missing | none | done, report gen1168 (GEN.996 targets the shares) |
| GEN.1169 | Pre-main-sequence stars are 2.5 percent of living stars at the Sun's position (late M dwarfs, median age 0.45 Gy): check the share against the contraction times of the tracks and a published fraction | none | done, report gen1169 (GEN.1173, GEN.1174) |
| GEN.1170 | Spin of A and B stars follows mass: the fast-rotator mode rises from 160 km/s at 1.6 to 2 solar masses to 238 km/s at 3.15 to 3.85 (about 46 km/s per solar mass), where the generator keeps one 180 km/s median for every hot star from 1.8 solar masses up | none | done, PR #4385 |
| GEN.1171 | Ring lifetime by ring mass and planet instead of one fixed decay, because fallen-moon rings now persist on 13 percent of rocky planets | GEN.1057 | done, PR #5500 |
| GEN.1172 | Spin-orbit resonance capture is a draw, not a certainty: 3:2 and 2:1 capture inside the window with a probability inside the published 0.07 to 0.55 bracket | none | done, PR #4385 |
| GEN.1173 | Time to the main sequence for 0.1 to 0.3 solar-mass stars has an unphysical step between 0.105 and 0.11 solar masses (718 to 1358 Myr) from the isochrone arrival grid | none | done, PR #4436 |
| GEN.1174 | Decide the pre-main-sequence time definition: the generator's time to the main sequence is 3 to 4 times BHAC15 for 0.1 to 0.3 solar masses and 1.5 to 2 times from 0.4 up | none | done, PR #5500 |
| GEN.1175 | Porosity weakening of body strength from a sourced law instead of the placeholder exponential | none | open |
| GEN.1176 | Rubble-pile branch for the rounding engine: friction plus a little cohesion and a shape-set temperature instead of a size threshold | none | done, PR #4347 |
| GEN.1177 | Strength rows for the ice phases, methane clathrate, solid CO2 and ammonia ices | none | done, PR #4352 |
| GEN.1178 | Strength of a body sampled from its range so the round boundary is fuzzy, as in the real Solar System | GEN.1159 | done, PR #5500 |
| GEN.1179 | Optional: Hoek-Brown geological strength index as a body parameter for rock | none | open |
| GEN.1180 | Follow-up strength research: peridotite and olivine, rock fracture toughness, solid N2 and CO ices, ices VII and X, methane hydrate constants at low temperature | none | done, report strength-followup-gen1180 (olivine flow constants read; no data exists for the rest and none is needed for rounding) |
| GEN.1181 | Set the molecular gas velocity dispersion to 7.0 km/s (range 5 to 9) from four read sources and record it in GEN.725 and the structure.py comment | none | dropped (Replaced by the item that keeps 6.5 km/s and records its sources: the young-star scale height sources (GEN.1182) put 66 pc inside the sourced Milky Way band and 73 pc (7.0 km/s) just outside it.) |
| GEN.1182 | Sourced scale height of young stars: the 'observed about 50 pc' figure has no source in anything read and no CO velocity dispersion reaches it | none | done, report gen1182 (sourced Milky Way band 35 to 70 pc; kept in GEN.1188) |
| GEN.1183 | Ice-type strength ratios (IT1 to IT3) become a ratio-by-temperature table from [R1190: Table 2] instead of constants | none | done, PR #4383 |
| GEN.1184 | Rock strength follows olivine creep in the roundness temperature rules, and the hot rubble strength RN9 is re-tiered to olivine creep at about 1300 K | none | done, PR #4359 |
| GEN.1185 | Interior activation energy range 260 to 390 kJ/mol instead of 200 to 300, with the reference viscosity retuned | none | done, PR #5347 |
| GEN.1186 | Small evidence updates to registered stand-ins from the strength papers review | none | done, PR #5347 |
| GEN.1187 | Strength constants still without a source: ammonia dihydrate 1993 constants, the melt factor, Andrade creep, ice grain-boundary-sliding laws and the ice phase boundary table | none | done, report gen1187 (GEN.1190) |
| GEN.1188 | Record the sources of the 6.5 km/s molecular gas dispersion and pin the Milky Way young-star scale height test to the sourced band of 35 to 70 pc | none | done, PR #4364 |
| GEN.1189 | Greenhouse refit method: the refit table is blind to the methane share of a hydrogen air and a dense carbon dioxide air is 2 to 8 percent warm, so find a better fit than one L-BFGS network | GEN.1032 | dropped, folded into GEN.1310 |
| GEN.1190 | Replace unsourced rheology constants with the sourced ones: partial-melt factor, Andrade exponent and ratio, ice grain-boundary sliding and the ice melting curves | none | done, PR #5508 |
| GEN.1191 | Satellite supernova remnants scale with the satellite's own star formation instead of the Milky Way's per-system rate | none | done, PR #4436 |
| GEN.1192 | Satellite gas: a gas disc longer than the stars and a longer depletion time at low density | none | done, PR #4436 |
| GEN.1193 | Stripping rule on a satellite's distance to its host so gas follows Grcevich and Putman | none | done, PR #4436 |
| GEN.1194 | Runaway greenhouse: the radiative-convective model has no plateau in outgoing flux, so water window opacity, continuum temperature dependence and wings must be reworked until it plateaus | none | done, PR #5426 |
| GEN.1195 | Cluster maximum mass of the central ring from the gas, and cloud-shock disruption of its clusters | none | done, PR #4436 |
| GEN.1196 | Disc cluster maximum mass per ring, replacing the flat 1e6 cap | none | done, PR #4436 |
| GEN.1197 | Faint gas-bearing dwarfs far from the host: the star formation threshold stops anything under 1e7 solar masses, so Leo T-like dwarfs are never made | none | done, research only, no change (gen1197-faint-gas-dwarfs-2026-10-31.md) |
| GEN.1198 | The sector profile's remnant factor in a Magellanic Cloud cell uses the gas factor, so scatter and fill disagree with the satellite remnant count | none | done, PR #4436 |
| GEN.1199 | A small moon of a giant carries a hydrogen air and is called class T: can a 0.1 Earth-mass moon keep a hydrogen air at all? | none | done, PR #4436 |
| GEN.1200 | The galactic-centre ring inflow of the generator is 0.044 solar masses per year against the measured 0.07 | none | done, PR #4549 |
| GEN.1201 | A per-body shape-setting temperature: the roundness engine uses the temperature a body took its shape at, but no body stores one, so strength is the cold strength today | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1202 | The generator's disc gas surface density at 8 kpc is 4.3 solar masses per pc2 against 13 measured, which holds the disc cluster maximum mass too low | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1203 | Polluted white dwarf census: 25 to 50 percent of white dwarf systems polluted once belt birth sees the giants | none | dropped, folded into GEN.1231 |
| GEN.1204 | Dark members of an orbit tree (brown dwarf, neutron star, black hole in dark_members) store density, binding energy and the shape values the stars, rogues and comets store | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1205 | Best-fit classes, step 1: every class gets its own full positive conditions (temperature, pressure, gravity, water, air chemistry) as new data, with shoulder widths registered in GEN.725 | none | done, PR #4469 |
| GEN.1206 | Best-fit classes, step 2: a read-only shadow scorer prints the confusion table (stored letter against best-fit letter), the share at 100 percent and the low-match list | none | done, PR #4473 |
| GEN.1207 | Best-fit classes, step 3: the classifier replaces the first-match tree, stores class_match and the runner-up letter and match, and the class pages show the percent match | none | done, PR #5334 |
| GEN.1208 | Best-fit classes, wording: drop the age and stage words from the class tier labels and the "Checked after" and "leftover" wording from the class pages | none | done, PR #5713 |
| GEN.1209 | Several life types coexist on one planet: a per-body list of living classes, each with its stage, animal grade, kinds (microbes, flora, fauna) and prevalence | none | done, PR #5379 |
| GEN.1210 | Life readings: abundance, trend and security for each kind of life (microbes, flora, fauna, sentient), as one pure function over stored values with no new column | none | done, PR #4481 |
| GEN.1211 | A new class for hot thin-air rocks (about 1.6 percent of bodies: 1.4 to 2 g, 340 to 1100 K, 1 to 10 kPa, no ocean) is Class Z of the class code system (Boss confirmed) | none | done, PR #5373 |
| GEN.1212 | Rewrite the stored system flavour lines (tuning.SYSTEM_FLAVOR, about 40 story lines) to the plain-words style guide, and stop storing text the pages can build | none | done, PR #5096 |
| GEN.1213 | Atmospheric composition accounts for the whole mix of living classes on a planet: each class changes the air in its own way, summed in timeline order | none | done, PR #5379 |
| GEN.1214 | Carbon dioxide and hydrocarbon (methane-ethane) seas are not being created: find out why on a census of the surface liquid and fix it (bug) | none | done, PR #4436 |
| GEN.1215 | Store the acid and ammonia fractions of the surface liquid, and let habitability read them (an acid or ammonia sea can make a world uninhabitable) | none | done, PR #4436 |
| GEN.1216 | Research: the composition of surface liquids from physics and from life: salts and brines, acids, ammonia-water, liquid CO2, methane-ethane-nitrogen mixes, sulfur and what life and chemistry do to each | none | done, research report written (reports/gen1216-surface-liquid-composition-2026-10-31.md) |
| GEN.1217 | Design: the surface liquid composition model: what is stored (fractions of water, salts, acid, ammonia, CO2, hydrocarbons), how it is derived, and how life changes it | none | done, PR #5500 |
| GEN.1218 | Build the surface liquid composition model: the composition columns, the derivation, the effect of life on it and of it on life, pages and API | none | done, PR #5099 |
| GEN.1219 | Body types: planet_type (terrestrial, transitional, gas) from the envelope share of the mass, with a shadow report first | none | done, PR #5096 |
| GEN.1220 | Class code system: a letter plus a digit (class_variant column, 0 not written), the digit meanings and the letters of the oxygen-water, anoxic-water, CO2, acid, methane-ethane, ammonia-water and hot thin-air families | none | done, PR #5096 |
| GEN.1221 | Class-by-domain matrix as data: six domains plus regional, day and night temperature and wet bulb, stored relative humidity and a groundwater flag, and a phase gate per solvent | none | done, PR #5282 |
| GEN.1222 | Tiny airless moons hold a water surface ocean at 20 to 33 K: 60 of 2,071 bodies in one sample (39 class D, 20 class C, 1 class T), all moons (bug) | none | done, PR #4838 |
| GEN.1223 | Research: the gas and Transitional class lists from sources (Sudarsky-style temperature classes, sub-Neptune, ice giant, sub-Saturn, water world) | none | done, research report written (reports/gen1223-giant-and-transitional-classes-2026-10-31.md) |
| GEN.1224 | Research: envelope share against mass and metallicity ([R4352] mass-metallicity relation) to replace the envelope-share guesses of the giant and transitional class rows | none | done, research report written (reports/gen1224-giant-heavy-element-and-envelope-share-2026-10-31.md) |
| GEN.1225 | Research: tune the ammonia life gate and the nitrogen ice amount from physics and chemistry (instead of guesses) | none | done, research report written (reports/gen1225-ammonia-gate-and-nitrogen-ice-2026-10-31.md) |
| GEN.1226 | Store the envelope share for EVERY body, so hydrogen-air dwarfs (about 400 class T bodies) are typed and classed correctly | none | done, PR #5096 |
| GEN.1227 | Store the coma class and the dominant volatiles of an interstellar comet, so the map can colour its coma | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1228 | Hematite (the oxidised ground type) reflects the same in all three bands, so a rusty world renders dark grey instead of red; give it a sourced spectrum or finer bands (bug) | none | open |
| GEN.1229 | Methane haze depth per unit of mass flux: the fall term in aerosols.haze_fall (eddy speed replacing fall speed) and the aggregate cross section give Titan its depth only through an oversized mass flux (bug) | none | done, PR #4881 |
| GEN.1230 | The disc star formation history should decline to the present for a Milky Way mass galaxy: the model gives 0.49 to 0.55 of the ten Gy mean, measured is 0.20 to 0.3 (bug) | none | done, PR #4886 |
| GEN.1231 | White dwarf pollution flag reads the belt's scattered rate (is_polluted, pollution_rate_g_s) and the census band 25 to 50 percent | none | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6778, migration 0267) |
| GEN.1232 | Belt history shown on the belt page: history_text and the giant event / companion limit (giant_event) | none | done, PR #5125 |
| GEN.1233 | Dust rings fed by small moons (Jupiter, Uranus, Neptune): a steady-state supply so giants with faint rings are not left ringless by the ring lifetime law | none | done, PR #5096 |
| GEN.1234 | Four stored ozone columns are below the least the oxygen allows because the oxygen changed after the column was drawn (bug) | none | done, PR #4699 |
| GEN.1235 | The sweep rule does not know the 2000 K surface temperature clamp: Icilat Aobaris I has 2000.0 where albedo and greenhouse give 2165 K (bug) | none | done, PR #4699 |
| GEN.1236 | Two class N planets sit at the 2000 K surface_air cap but keep the uncapped greenhouse factor, so stored temperature and greenhouse disagree (bug) | none | done, PR #5389 |
| GEN.1237 | An Earth-mass planet at 1 AU from a G2V star is temperate in only 1 of 40 draws, and the one that is holds about 70 times Earth's ocean (bug) | none | dropped (not a bug (Aux 3, 2026-11-04): the twin setup put the planet inside the inner edge of its star habitable zone; at Earth insolation 25 of 40 are temperate and the ocean mass follows the Bern water law of GEN.849) |
| GEN.1238 | A Venus twin (Venus mass at 0.72 AU, G2V) reaches 3,100 bar and 1,279 K against Venus's 92 bar and 737 K, with a tenth of the CO2 mass the pressure implies (bug) | none | done, PR #5389 |
| GEN.1239 | The dry-class carbon bracket gives a log middle of 153 ppm C against the bulk silicate Earth's 99 ppm (bug) | none | dropped (already settled (Aux 3, 2026-11-04): the red test read main before #4701; GEN.1005 replaced the Earth-tuned bracket with a source-derived one and the test holds the middle to the source range; all 8 tests pass on main) |
| GEN.1240 | The greenhouse table is held at 1000 bar, so steam airs of 1e4 to 1e5 bar show 700 to 1300 K, too cool (bug) | none | done, PR #5389 |
| GEN.1241 | Wire the system body view: the ledger and barycentre function read the typed tables for the system page | none | done, PR #5523 |
| GEN.1242 | The reference galaxy forms stars at 4.0 solar masses a year against the test's 1 to 3 (the Milky Way is about 1.7) (bug) | none | done, PR #4886 |
| GEN.1243 | The white dwarf share of the census reads 8.2 percent against 4.1 to 7.5 (RECONS 5.6) (bug) | none | done, PR #4767 |
| GEN.1244 | Regular moons of giant planets form 46 to 130 giant radii out where the regular moons of the Solar System giants sit at 6 to 26: derive the regular-moon zone of a giant from its circumplanetary disc (bug) | none | done, PR #5096 |
| GEN.1245 | Remeasure HABITABLE_COUNT_PMF (the habitable bodies per system that sizes the directive forced fill and the "impossible" check): it was measured before epoch 121 and is stale | none | done, PR #4790 |
| GEN.1246 | The thin disc infall time scale follows the disc scale length for every galaxy mass, so downsizing is weak (young share 1.4 times higher at 1e10 than at 5e10 solar masses where it was 3): give the time scale its mass dependence from a source | none | done, PR #5096 |
| GEN.1247 | Outer asteroid belts store about 4.5e25 kg (7 Earth masses) across 11 to 74 AU at 6 to 9 Gy, far above a Kuiper-belt-like 0.03 Earth masses, while inner belts hold 1e20 to 1e24 kg: check the belt mass law at large distance and old age (bug) | none | dropped, folded into GEN.1261 |
| GEN.1248 | The stored habitable-request answer (habitable_request_status) disagrees with the world count: answer from habitable_request.count and meets (bug) | none | done, PR #4842 |
| GEN.1249 | A sea labelled methane because ice supplies it can store a mix that is mostly ethane: make the label and the mix agree | none | done, PR #5572 |
| GEN.1250 | With HABITABLE_WORLD off, about 3 percent of sampled dwarf systems still hold a planet that meets the request's conditions (bug) | none | done, PR #5282 |
| GEN.1251 | Tides on seas of methane, ethane and other non-water liquids: fill ocean_liquid and the spring and neap ranges from the stored surface liquid | none | dropped (Aux 4, 2026-11-04: GEN.1052 already covers the non-water tide hook) |
| GEN.1252 | Methane fluxes of fuel-limited life classes are multiplied by their share of net primary production: sum fuel-limited rows once per fuel (bug) | none | done, PR #5500 |
| GEN.1253 | toxin_factor has no SO2 or H2S term, so worlds with an acid-eater air read as clean for animals (bug) | none | done, PR #5500 |
| GEN.1254 | Every scatter star and scattered phenomenon gets an Object ID (uid) when the scatter is made: uid column on bright_stars and phenomenon_scatter, serial = rank in the sector | none | done, PR #5282 |
| GEN.1255 | Local names from the Object ID: the serial and body number spelled alone as two words through a keyed bijective scramble, CODEC_VERSION 2 | none | done, PR #4906 |
| GEN.1256 | One uid-derived name scheme for every ID-named object: rogues, nebulae, remnants, quasars, comets, asteroid fields and black holes stop using the position ID as a name | none | done, PR #5508 |
| GEN.1257 | Charting keeps the old ID-derived name as the first Formerly line when a word-salad name replaces it | none | done, PR #5508 |
| GEN.1258 | Store an ammonia-water fraction for icy bodies so class X (ammonia-water) can join the class-by-domain fit table | none | done, PR #5282 |
| GEN.1259 | A planetless stretch becomes a belt only if enough leftover rocky mass could survive there: check the belt rule of GEN.1068 and GEN.1156 against the physics and the observed belt rates (about two thirds of systems have a belt now, from 4 percent before train 7) | none | done, PR #5458 |
| GEN.1260 | The latitude band table's Day/Night and Longest day/night rows are empty or wrong for slow spinners: rewrite them as a time-stepped spell calculation (bug) | none | done, PR #5282 |
| GEN.1261 | Cold belts are 3 to 4 times too common: add a physical loss step for solids that never formed planetesimals, and cap a gap belt by the isolation mass a planet would have taken | none | done, PR #5540 |
| GEN.1262 | Temperature coverage part 1: the shared illumination series (physics/surface_cycle.py): cosine of the zenith angle per latitude-longitude cell and time step, with GEN.1260's spell search moved onto it | none | done, PR #5282 |
| GEN.1263 | Temperature coverage part 2: the temperature series: one energy balance per cell, anchored so the area-and-time mean equals the stored mean | none | done, PR #5282 |
| GEN.1264 | Temperature coverage part 3: what is read off the series: Blue, Green, cold and hot shares, livable time, coldest and hottest hour, best site, longest spell out of the livable band | none | done, PR #5282 |
| GEN.1265 | Temperature coverage part 4 (lock): the temperature score from the coverage share, the new stored columns, and the migration | none | done, PR #5334 |
| GEN.1266 | Temperature coverage part 5 (lock): gear from the best site with a worst-conditions note, hours outside from the best site with a worst-to-best range, the text and the design doc | none | done, PR #5334 |
| GEN.1267 | A generated nebula's own shape follows the same model-density contour the map now draws: bounds, containment and the stars placed inside it | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1268 | Nebulae carry a real composition: gas and dust fractions by kind, metals from the place and age, ejecta from the progenitor | none | done, all parts on main except GEN.1272 |
| GEN.1269 | Nebula composition part a: one shared model for diffuse, emission, reflection, dark and field-cloud nebulae (mass fractions, gas phases, dust, metals from the place) | none | done, PR #5002 |
| GEN.1270 | Nebula composition part b: planetary nebulae with the progenitor's ejecta and dredge-up enrichment | none | done, PR #4986 |
| GEN.1271 | Nebula composition part c: supernova remnants as swept-up gas plus ejecta, checked against Cassiopeia A | none | done, PR #5500 |
| GEN.1272 | Nebula composition part d: the nebula page, the describe sheet and the Properties sheet show the composition with units and derived marks | none | done, PR #5984 |
| GEN.1273 | Nebula composition part e: the Magellanic Clouds' gas metallicity as a place value | none | done, PR #5540 |
| GEN.1274 | Nebula composition part f: read the sources marked recalled and replace their stand-ins | none | done, PR #5000 |
| GEN.1275 | The habitable_world option (and its prevalence setting) does not mean what the prevalence count measures: it bars only Earth-like ecosphere worlds, the count includes every body of a life-carrying class (bug) | none | done, PR #5334 |
| GEN.1276 | Nebula composition part g: store the composition of every nebula and supernova remnant (new columns, progenitor mass, epoch, migration, backfill, units and wiring register) | none | done, PR #5334 |
| GEN.1277 | Nebula composition part h: store the composition of the field clouds (nebula_field), including the progenitor mass where a cloud has one | none | done, PR #5334 |
| GEN.1278 | Outer-disc mass and width from a planetesimal-formation model, so A and F stars hold the debris disks surveys find (A stars have none against 24 percent, Sun-like 8 against 14) | none | done, PR #5540 |
| GEN.1279 | The generated sky holds only a fifth of the real stars from absolute magnitude -3 to 4 (A and F stars and giants) when counted against the HYG catalogue (bug) | none | done, PR #5122 |
| GEN.1280 | The generated sky has about 24 times too many stars brighter than absolute magnitude -6 when counted without dust (bug) | none | done, PR #5122 |
| GEN.1281 | Heavy worlds with a plain nitrogen air and no oxygen or methane (about 1.3 percent of bodies) fit no class: widen a class or add one | none | done, PR #5508 |
| GEN.1282 | Settle orbit spacing before any atmosphere is solved, so a planet pushed outward by space_orbits is built once, not twice (about 60 percent of the cost of a hot O star system) | none | done, PR #5508 |
| GEN.1283 | The habitability re-score gives a different first-band day length than generation stored (14.21 against 13.60 hours on a 'wide' system) (bug) | none | done, found fixed on main (Lane 21, 2026-11-11) |
| GEN.1284 | Generated systems hold less mass than the density profile expects: 78 percent in a solar-circle sample (bug) | none | done, PR #5334 |
| GEN.1285 | The smooth potential's stellar density differs from the galaxy density model: -15 percent at the solar circle and +19 percent in the bulge (stand-ins GP1 to GP3) | none | done, PR #5334 |
| GEN.1286 | Delete the unread rogue_volatiles and rogue_radiogenic modules (EV1, EV2, RY1), or wire them, since the starless-host planet chain probably supersedes them | none | done, PR #5207 |
| GEN.1287 | Wire rogue_mass_function into rogue_topup.draw_mass_earth in place of tuning.ROGUE_PLANET_MASS_BINS (RM1, RM2) | none | done, PR #5334 |
| GEN.1288 | cluster_unbinding feeds the ejection record: the share of planets a birth cluster has unbound is added to the rogues' ejections | none | done, PR #5508 |
| GEN.1289 | Decide rogue_density (RSM1 to RSM4): wire the smoothed star density into the virtual-donor sector draw, or delete it | none | done, PR #5261 |
| GEN.1290 | Gas and star metallicity depend on the galaxy's stellar mass (the mass-metallicity relation), so small galaxies are metal-poor and dustier-poor | none | dropped, folded into GEN.405 |
| GEN.1291 | The gas metallicity gradient scales with the galaxy: 0.088 dex per disk scale length in place of 0.034 dex per kpc (row NBC1) | none | dropped, folded into GEN.405 |
| GEN.1292 | The central molecular zone as a gas ring in the dust model: the ring of galaxy.core_gas (GEN.282) adds its extinction toward the galactic centre (later) | none | open |
| GEN.1293 | The orbital update runs registered steps: another domain (population, politics, trade) registers a step that receives the galaxy time step dt and a named draw stream, and the run calls them in a fixed order | none | open |
| GEN.1294 | A galaxy build died once with "SiO2(L): no thermodynamic fit at 6881 K (the fits cover 1996 to 6000 K)": some draw asks the magma-ocean fit for a temperature past its range (bug) | none | done, PR #5249 |
| GEN.1295 | Rogue ages and the rogue stand-ins read the ejection records: the delay (RG2), the closest approach (RK7, MO2, TU3) and the per-star rate (TU1) come from each loss in the architecture, not from drawn distributions | none | done, PR #5334 |
| GEN.1296 | The volatile-bearing branch (i6) of the lava vapor stage raises "no convergence" from gas_equilibrium.solve for carbon at held fO2 when hot and at low pressure (4000 K at 1 bar, 6000 K at 100 bar) (bug) | none | done, PR #5373 |
| GEN.1297 | values_from_body does not hand day_share_mean to the latitude bands: generation computes every rocky band for a point star while the re-score and API use the star's real angular size (bug) | none | done, PR #5383 |
| GEN.1298 | Life class 8 lives on a solvent it does not allow: test_life_standing::test_no_class_lives_on_a_solvent_it_does_not_allow fails on main (F5V / Ec11: class 8 needs ammonia_water_mass_fraction of 0.1 or more, the body has 0.023) (bug) | none | done, PR #5508 |
| GEN.1299 | The planet architecture ejects about 0.1 body per star where the observed free-floating yield is 8 to 42 per star (0.33 Earth masses and up) and 0.8 to 7.5 rocky bodies per star: decide where the yield should come from | none | done, PR #5508 |
| GEN.1300 | After the GEN.1284 fix, placed systems still hold 6 to 8 percent less mass than the density profile expects with the count right: find whether the mass draw or a leftover placement bias holds it | none | done, PR #5305 |
| GEN.1301 | tests/test_kind_tables.py::test_every_table_with_an_object_id_is_in_the_uid_group fails on main: bright_stars and phenomenon_scatter gained uid in GEN.1254 but are in neither the kind_tables uid group nor point_columns.NOT_BODIES (bug) | none | done, PR #5300 |
| GEN.1302 | tests/test_order_independence.py::test_a_sector_comes_out_the_same_whether_the_backfill_reached_it_first_or_not fails on main: sector 1 0 5 differs in 'structure' between the two orders (bug) | none | done, PR #5302 |
| GEN.1303 | Ten sweep bodies (classes T and E, G2V and F5V) have envelope_helium and envelope_z None with an envelope share of 1e-6 to 2e-5: the GEN.1226 fill leaves them out (bug) | none | done, PR #5508 |
| GEN.1304 | The greenhouse table under-warms a temperate wet air after the GEN.852 part 3 refit: the Earth twin sits at 276.0 K instead of 288 K (lock) | none | done, PR #5508 |
| GEN.1305 | The molecular fraction of a cold cloud (stand-in NBC11, KMT constants) is read when the nebula composition is written, or the row is removed | none | done, PR #5354 |
| GEN.1306 | Planet class matrix edges left after GEN.1281: cold air worlds, hot anoxic worlds, the 1 kPa and 10 kPa clamp edges, heavy oxygen ocean worlds, thin-air oxygen worlds | GEN.1281 | done, PR #5540 |
| GEN.1307 | Class 5a life (sulfuric-acid cloud layers) has no surface-temperature window, so a 2595 K vapor world stores animals aloft (bug) | none | done (PR 7134 merged 8:48 PM EST 11-17: class 5a has no animals aloft, cap from the class row on LF40 tier T9 tweak L0; its life clock reads the cloud layer; the life text says where it lives) |
| GEN.1308 | Hand the scatter step's swept shares on: the implanted-inner-belt share to the inner belt's mass, the captured_moons share to the irregular-moon pool, the ejected share to the rogue builders | GEN.1085 | done, PR #5620 |
| GEN.1309 | Free oxygen is rare: only 24 of 1446 worlds with air reach the 16 percent oxygen that classes M, H, L, O, P and R need, and those 24 sit outside the classes' pressure, gravity and temperature ranges (bug) | none | done, PR #5740 |
| GEN.1310 | Refit the greenhouse table for hazy airs and hot dense airs (300 to 500 K), where the fit still misses by a median 3.9 percent and a 90th percentile of 42 percent | GEN.1304 | done, PR #5572 |
| GEN.1311 | Fudge table part 1: a sensitivity harness that moves one stand-in at a time across its registered range and records how far each class quantity moves | none | done, PR #5745 |
| GEN.1312 | Fudge table part 2: run the sensitivity harness on a lane machine (150 systems from each of 3 seeds) to build the stand-in by end-result matrix | GEN.1311 | done, PR #5905 |
| GEN.1313 | Fudge table part 3: physics/data/fudge_table.json, its build script, its test and the registry rows for the widths | GEN.1312 | done (Train 22 or earlier, 2026-11-11) |
| GEN.1314 | Fudge table part 4: class_fit reads fudge_table.json for the edge shoulders, the hand-picked CF and DM rows are deleted, the miss budget and matches for former holes are stored | GEN.1313 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1315 | Fudge table part 5: outcomes read the match (habitable count by threshold, the barred-world loop, +habitable_world, search filters) | GEN.1314 | done, PR #6416 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1316 | Fudge table part 6: the stand-in ranking report gets a share-of-fudge column; condition-based-planet-classes.md and the /classes pages explain the fudge | GEN.1313 | done, PR #6068 (Lane 14, 2:48 AM EST 11-14) |
| GEN.1317 | Fudge table part 7: update checks the data against the epoch and regenerates the fudge table automatically when the epoch has changed | GEN.1313 | done (Lane 07, slice 2 PR 7369, 2026-11-21) |
| GEN.1318 | Fudge table revisit: rerun the sensitivity and minimal-fudge sweep after the oxygen fixes (GEN.1309, GEN.1306 parts 2 and 3) and re-derive the widths and cap tiers | GEN.1309, GEN.1312, GEN.1313, GEN.1320, GEN.1321 | done (Train 23, 2026-11-11) |
| GEN.1319 | Sealed-ocean chemistry: leached sodium and calcium with no chloride or sulfate to balance them give oceans of pH 11 to 14 that lock all carbon into calcite (bug) | none | done, PR #5572 |
| GEN.1320 | Fire limit by oxygen pressure: the 35 percent oxygen cap becomes a limit on oxygen pressure, so thin-air worlds no longer pile up at exactly 35 percent (bug) | none | done, PR #5540 |
| GEN.1321 | Oxygen classes judged by oxygen pressure, not share: classes M, H, L, O, P and R and the thick-air worlds that dilute oxygen under 10 percent | none | done, PR #5540 |
| GEN.1322 | Prevalence with +habitable_world 50 reads 0.62 to 0.66 against 0.876: prevalence.resolve still assumes a forced system gets the world, but GEN.1130 made the request raise odds only (bug) | none | done, PR #5466 |
| GEN.1323 | Close-in planets of 4 to 40 Earth masses carry no hydrogen envelope, so there are no sub-Neptunes and no radius valley: the envelope recipes of GEN.509 and GEN.722 are not read by the generator (bug) | none | done, PR #5572 |
| GEN.1324 | Ground gamma dose of an Earth-like body is 0.003 mSv/yr against 0.48 measured, because it uses the primitive mantle's uranium, thorium and potassium and not a crust (bug) | none | dropped, not a defect (Lane 15, 8:18 PM EST 11-06) |
| GEN.1325 | Giant planet eccentricity averages 0.08 against 0.22 published for the observed giants | none | done, PR #5572 |
| GEN.1326 | Measure the hot class N planets: at the 2,000 K cap they hold 1,000 to 17,000 bar of air with almost no water, against JWST bare-rock results | none | done, PR #5463 |
| GEN.1327 | Fewer life-capable bodies on the train 13 sweep than on main: letters holding a capable body fell from 12 to 9, with class C 21 to 16, E 35 to 29, N 1 to 0 of 22, Z 1 to 0 of 6 and F 1 to 0 of 1 while G, S, T and U rose; check whether the drop is intended (bug) | none | done, PR #5528 |
| GEN.1328 | Hot class N planets keep 600 to 3,600 bar of CO2, about 2 percent of the planet's mass and ten times Venus's, where the shoreline and the JWST hot rocky targets say bare or thin: trace the volatile inventory of class N and why the loss does not strip it (bug) | none | dropped, the premise did not hold (Lane 15 trace: 0.03 to 0.07 percent of planet mass, hot hosts keep thick CO2 airs as 55 Cnc e does) |
| GEN.1329 | Three of 20 hot rocky planets hold 1e5 bar steam airs of 3 to 7 percent of the planet's mass on K hosts: check whether the water inventory and the loss are right (bug) | none | done, PR #5572 |
| GEN.1330 | Life gates read oxygen pressure: life_classes.json and age_needs.json judge oxygen by partial pressure, not share | GEN.1321 | dropped, covered by GEN.1321 |
| GEN.1331 | Partial-pressure sweep: every value converted and every reader expects the new measure (oxygen and carbon dioxide) | GEN.1321, GEN.1330 | done, PR #5688 |
| GEN.1332 | A nebula's stored shape cannot be reproduced from its stored row: the shape seed includes the dominant-species text, which store_composition rewrites afterwards (TEST.672) | none | done, PR #5572 |
| GEN.1333 | A forced class G or P request is reachable in about 1 of 24 systems, and fails every time after the GEN.1323 envelopes: make the forced-class draw reach every class it offers | GEN.1323 | dropped, superseded by GEN.688 and GEN.1397 (the class-request draw path is deleted there) |
| GEN.1334 | A planet with a hydrogen-helium envelope has no ground: no surface dose, land fraction or rocky air solve beneath it; its air, moons and rings follow the envelope (GEN.1323 part B) | GEN.1323 | done, PR #5688 |
| GEN.1335 | Inner planets (inside 100 days) are 5 to 8 Earth masses against the 3.72 median of the Kepler survey, so the rocky peak of the radius valley sits at 1.5 to 1.75 Earth radii instead of 1.3 to 1.4: compare the generated inner mass function with the published masses | none | done, PR #5572 |
| GEN.1336 | Hot Jupiters round red dwarfs are about twice as common as the researched band (0.5 percent against 0.27): test_hot_jupiters_are_rare_and_rarer_round_a_red_dwarf passes only on a lucky seed | none | done, PR #5572 |
| GEN.1337 | A rocky planet's outgassing can fail with a MixtureError (0.00143 of the gas is Cl, F and F2, species the gas table lacks) and crash the whole StarSystem (bug) | none | done, PR #5572 |
| GEN.1338 | Census re-tag for train 14: re-tag the class, life and systems censuses after train 14 and report any new flag with its reason (GEN.1306 class W, GEN.1321 oxygen pressure, GEN.1261 and GEN.1278 belts, GEN.876 traits) | none | done, PR #5545 |
| GEN.1339 | Sea worlds are almost all global oceans: 55 of 59 worlds with a liquid sunlit sea are 95 to 100 percent ocean and only 3 are in the 20 to 80 percent range class M asks for; find why (delivered water against relief) | none | done, PR #5548 |
| GEN.1340 | A thin air that oxygen has risen in keeps its nitrogen: the steady-oxygen law puts 23 to 45 kPa airs at 75 to 95 percent oxygen, a near-pure oxygen air that fails the 50 kPa floor | none | done, PR #5620 |
| GEN.1341 | Cold belts past the outermost planet keep their whole disc mass: add a dynamical loss for the belt beyond the last planet from the Safronov number | none | done, PR #5620 |
| GEN.1342 | Class O takes any world with more than 80 percent surface water within the habitable range, 275 to 312 K (M's floor up to O's current ceiling), so a temperate global ocean with oxygen has a hard class (Boss, option 2: no new letter) | none | done, PR #5688 |
| GEN.1343 | Super-puff planets (W15): an envelope-bearing sub-Neptune branch through the air solver, class and radius, so the super_puff module has a body to inflate | none | done, Train 16, follow-ups GEN.1347 and GEN.1470 |
| GEN.1344 | An air that cannot settle in the 60 steps of the air fixed point (about 4 percent of airs: a haze or ocean switch makes the step jump down as it warms, so there is no exact fixed point) stores the last answer, up to 75 K off the switch point; store the knee value instead | none | done, PR #5620 |
| GEN.1345 | Sealed-ocean crust: find a published range for the altered-crust thickness (waterworld_carbon.ALTERED_CRUST_KM, row AM54) and change it only if a source supports it | none | done, PR #5563 |
| GEN.1346 | Steam-air energy-limited efficiency: set ENERGY_LIMITED_EFFICIENCY to 0.1 to 0.15 instead of 0.01, with the stand-in registered and the census re-measured | none | done, PR #5620 |
| GEN.1347 | Tidal inflation of super-puff radius (the tidal-inflation equation in the GEN.1343 report, which needs the planet's drawn obliquity) so super-puffs stay inflated past 1 Gyr | none | done, PR #5740 |
| GEN.1348 | Sealed-ocean anion supply: find the published chloride and sulfate that leached basalt gives up with its sodium, so sealed-ocean pH is no longer bimodal at 12 to 14 for two thirds of sealed oceans | none | done, PR #5565 |
| GEN.1349 | Sealed-ocean calcium: the model leaches all of the crust's 8.5 weight percent calcium to solution as a free cation, which sets lime-buffered pH 12 to 14 in 60 percent of sealed oceans; find what share a leached basalt gives up as free calcium against what stays in carbonate and silicate minerals | none | done, PR #5786 |
| GEN.1351 | A planet's tidal heating is kept for the whole age with no cap from the orbit's energy: a 0.0013 Earth-mass planet at 0.0134 AU round a 0.09 solar-mass star at e=0.068 spends 2.4e31 J over 1.8 Gyr against an orbital energy of 2.3e31 J (bug) | none | done, PR #5620 |
| GEN.1352 | Moons of a tipped giant: a moon's stored inclination is read by moon_history as against the parent's equator but placed in the system frame, so Uranus-type moons do not follow the tipped equator (bug) | none | done, PR #5620 |
| GEN.1350 | Store the magnetic dipole's orientation (tilt from the spin axis) for planets, moons, rogue planets and neutron stars, and a surface field strength for stars, from physics, so the Sensor view can draw field lines from stored values | none | done, PR #5688 |
| GEN.1353 | Class and life census re-tag after train 15 (epoch 137): re-measure the census shares and re-baseline the class and life ranges the train moved | none | done, PR #5777 |
| GEN.1354 | bring_to_epoch on a galaxy this size: the rogue planets a remade sector throws out land in sectors of their own, and remaking those fills each with stars whose rogues land in more cells; check that it ends, how many cells it touches, and what it costs | none | done, PR #5688 |
| GEN.1355 | Missing minerals the ground recipes and the norm already name, part 1, silicates and oxides: smectite, chlorite, talc, brucite, amphibole, epidote, nepheline, leucite, hypersthene, augite, pigeonite, hibonite and the oxides in the list | none | done, PR #5620 |
| GEN.1356 | Missing minerals, part 2, sulfides, nitrides and carbides: pyrite, pyrrhotite, pentlandite, chalcopyrite, oldhamite, niningerite, alabandite, daubreelite, osbornite, khamrabaevite, sinoite | none | done, PR #5620 |
| GEN.1357 | Missing minerals, part 3, carbonates and salts: magnesite, dolomite, siderite, aragonite, anhydrite, epsomite, kieserite, sylvite, carnallite, natrite, jarosite, perchlorates and the apatite family | none | done, PR #5620 |
| GEN.1358 | Neutron star crust nuclide table: the outer crust sequence (15 nuclei with densities), neutron drip and the inner-crust pasta cells, with one reader on the neutron star page | none | done, PR #5620 |
| GEN.1359 | Ice species and organics rows: tholin, H2S, CH3OH, C2H6, C2H2, O2, Ar/Kr/Xe, ammonium salts, ammonia and sulfuric-acid hydrates, ice Ic and further phases, and the lumped complex organics split | none | done, PR #5620 |
| GEN.1360 | Extend the star element set: Ti, V, Cr, Mn, Co, Cu, Zn, P and Li, with the solar values and fits of [X/Fe] against [Fe/H] by disc branch with their scatter (Ti as an alpha element) | none | done, PR #5688 |
| GEN.1361 | Volatility depletion law for the moderately volatile elements by 50 percent condensation temperature and formation distance | GEN.1360 | done, PR #5688 |
| GEN.1362 | Mantle oxides complete: Na2O, K2O, TiO2, Cr2O3, MnO, NiO and P2O5 in rock_oxides and the stored mantle, so the norm has albite, orthoclase, ilmenite, apatite and chromite and the alkali-silica bands use the alkalis (the blocker for GEN.474) | GEN.1360, GEN.1361, GEN.1355 | done, PR #5688 |
| GEN.1363 | Disc condensation with CO, CO2, N2, H2S, Ar/Kr/Xe clathrate and ammonium salts, and the carbon split between refractory, CO, CO2 and CH4, feeding ice shares and giant C/O | GEN.1359, GEN.1022 | done, PR #5697 |
| GEN.1364 | Core composition split: Fe-Ni, S, Si, O, C and H with a redox and pressure tie, eutectic melting, inner-core growth and the compositional dynamo input | GEN.1360, GEN.1361 | done, Train 18 (migration 0231, physics/core_composition.py) |
| GEN.1365 | Mantle water and carbon reservoirs: hydrous wadsleyite and ringwoodite, brucite, phase A, carbonates, and diamond or graphite by redox | GEN.1362, GEN.1355 | done, PR #5697 |
| GEN.1366 | Evaporite and salt sequence from the GEN.1319 brine: calcite, gypsum and anhydrite, halite, sylvite, carnallite, epsomite, kieserite, perchlorate and natrite, replacing the placeholder recipe | GEN.1357 | done, PR #5697 |
| GEN.1367 | Phosphorus budget: stellar P to crustal apatite, schreibersite and merrillite to ocean phosphate by weathering and redox, replacing the high, limited and starved label | GEN.1360, GEN.1362, GEN.1366 | done, PR #5697 |
| GEN.1368 | Accessory minerals in the asteroid taxon mixes: chromite, spinel, phosphates, CAI phases, Fe-Ni sulfides, carbonates, sulfates, phyllosilicates, nanodiamond and presolar grains, weights from the bulk | GEN.1362, GEN.1355 | done, PR #5697 |
| GEN.1369 | Vocabulary reconciliation: each of the 84 asteroid component names is drawable (a speciation step names its host mineral) or tagged vocabulary-only, and a test enforces it | GEN.1368, TEST.685 | done, PR #5630 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1370 | White dwarf core and pollutant: C/O ratio and 22Ne by progenitor, and the polluted white dwarf's element ratios from the belt body that fell in | GEN.1362, GEN.1368 | done, PR #6254 (Lane 11, 11:25 PM EST 11-13) |
| GEN.1371 | Heavy elements: the s- and r-process split from [Ba/Fe] and [Eu/Fe], REE, PGE, Au and Pb, and the highly siderophile partitioning between core and mantle | GEN.1360, GEN.1364 | done, PR #6138 |
| GEN.1372 | Giant planet heavy-element species: C, N, O, S, P and the noble gases enriched element by element, not one Z share | GEN.1360, GEN.1363 | done, PR #5697 |
| GEN.1373 | Ice giant materials: rock-heavy mixed interiors, diamond precipitation, MgO and SiO2 and water miscibility, ammonia in the superionic phase | GEN.1372 | open |
| GEN.1374 | Brown dwarf chemistry residuals: the lithium test, alkali wings, and the TiO and VO to hydride transition | GEN.1360 | done, PR #5697 |
| GEN.1375 | Hot-atmosphere condensates and trace gases: Zn, Cr, Mn, Rb and Cs host-scaled, and GeH4, AsH3, H2Se, MgH, CaH, NaH, LiCl, LiF, AlCl, PN and HCP | GEN.1360 | done, PR #5688 |
| GEN.1376 | Nebula and ISM dust species: amorphous silicates, graphite, amorphous carbon, PAHs, SiC, Fe and ice mantles | GEN.1359 | done, PR #5697 |
| GEN.1377 | Per-body isotope record, non-fictional part: D/H, 15N/14N, 13C/12C, 18O/16O, 36Ar/38Ar, xenon isotopes and the short-lived Fe-60, Mn-53, I-129 and Pu-244 | GEN.1363 | done, PR #5786 |
| GEN.1378 | Sedimentary and biogenic deposits: banded iron formation (needs the oxygen rise), phosphorites, limestone, chert, coal and kerogen | GEN.1366, GEN.1367 | done, PR #5697 |
| GEN.1379 | Design: ore-forming processes for rocky planet and moon crusts (magmatic, hydrothermal, sedimentary, weathering, pegmatite, carbonatite, kimberlite, unconformity uranium) and the deposit-level fields 8.1 stores for the 8.2 resource scan | none | done, PR #5603 |
| GEN.1380 | Ore processes build, magmatic deposits: chromite, PGE sulfides and Fe-Ti oxides, stored per body | GEN.1379, GEN.1362, GEN.1355 | done, PR #5697 |
| GEN.1381 | Ore processes build, hydrothermal and sedimentary-hosted deposits | GEN.1380, GEN.1378 | done, PR #5697 |
| GEN.1382 | Ore processes build, weathering and pegmatite deposits (bauxite and laterite, REE and Li pegmatites) | GEN.1380, GEN.1371 | open |
| GEN.1383 | Ore processes build, carbonatite, kimberlite and unconformity uranium deposits | GEN.1382, GEN.1365 | open |
| GEN.1384 | Reduced-body recipes read the sulfide, nitride and carbide rows: the metal ground and the reduced taxa name pyrite, pyrrhotite, pentlandite, chalcopyrite, oldhamite, niningerite, alabandite, daubreelite, osbornite and sinoite instead of troilite and kamacite stand-ins | none | open |
| GEN.1385 | test_surface_composition.py::test_every_generated_body_has_a_consistent_ground fails on main: a 408 K body carries ice cover (bug) | none | done, PR #5697 |
| GEN.1397 | Remove the life-bearing class list: life comes from conditions (bug) | none | done, PR #5697 |
| GEN.1398 | The final-age stream and the strength pass read the class letter: seed the final-age redraw without it, and make the strength pass use the classifier's own conditions (audit F1 and F2) | none | done, PR #5697 |
| GEN.1399 | The flavor-text draw list is chosen by class A: choose it by conditions (audit F6) | none | done, PR #5697 |
| GEN.1400 | Class-letter leftovers: m_count, the unused trojan_bodies and hycean_candidate letter code, the dead pass-throughs in bodylook and habitability_world, the stale tuning docstring (audit F7 and F8) | none | done, PR #5667 |
| GEN.1401 | Importing planetgen.physics.hydrosphere or bulk_draw alone fails with a circular import unless planet_type is imported first, and GEN codes show in describe/sheet.py and stellar_abundances.py text (bug) | none | done, PR #5697 |
| GEN.1402 | A rocky planet whose orbit eccentricity settled after its air was made keeps the air, temperature, dose and UV of the older light: remake its end stages when the eccentricity moved past a tolerance, even if the star's age did not (bug) | none | done (Train 23, 2026-11-11) |
| GEN.1403 | Water-limited weathering: the carbon dioxide drawdown scales with land times the share of that land that is wet, instead of land alone (the GEN.909 option 3 lever) | none | done (PR 7218, Train 47, PR 7235, merged 9:53 PM EST 11-18: water-limited weathering; stand-ins WW1, WW2 section 6.309) |
| GEN.1404 | Land fraction against the water inventory: read the Cowan and Abbot mantle-water land fraction paper and the mantle water cap work, and report whether the model's 95 to 100 percent ocean cover for most sea worlds is what the physics gives | none | done as research, no retune (reports/gen1404-land-fraction-water-inventory-2026-11-11.md) |
| GEN.1405 | Oxygen store delay: source the time an oxygen world takes to fill its stores before oxygen rises (EARTH_STORE_MOL, T9, L3, tuned to a 0.7 Gyr delay) from the geochemistry | none | done, PR #5783 |
| GEN.1406 | Inner-planet Earth-size share against the Kepler occurrence rate: the generator gives 3.3 percent of stars an Earth-size inner planet (0.8 to 1.5 Earth radii) against the 16.5 percent the survey implies | none | done, PR #5869 |
| GEN.1407 | K-dwarf zone edges against the greenhouse spectrum: the K5V ecosphere is cold in its inner third; split the probe by flux to see whether the edges or the greenhouse move with the star's light | none | closed, no fault found (Lane 14 probe, 2026-11-11) |
| GEN.1408 | Fictional materials part 1: the fiction table (the four fictional materials only: Kyber crystal, Solar crystal, Aurora crystal and Tritanium; each with its kind, default inclusion and default name) | none | open |
| GEN.1409 | Fictional materials part 2: name rules (a custom name per material, allowed characters, length, uniqueness, and the fallback to the default name) | GEN.1408 | open |
| GEN.1410 | Fictional materials part 3: the settings object and its config default (per-material include flag and custom name) | GEN.1409 | open |
| GEN.1411 | Fictional materials part 7: the biomass index (the gate for the three life-gated crystals) | none | open |
| GEN.1412 | Fictional materials part 8: the material label resolver (shows the custom name, or the default, or nothing when the material is off) | GEN.1410 | open |
| GEN.1413 | Fictional materials part 9: the crystal occurrence stage (draws where Kyber, Solar and Aurora crystal occur; takes the epoch) | GEN.1411, GEN.1412 | open |
| GEN.1414 | Fictional materials part 11: the crystal rows and their GEN.725 registry rows | GEN.1408 | open |
| GEN.1415 | Fictional materials part 12: Tritanium rows and the reduced-body ore law | GEN.1408 | open |
| GEN.1416 | Fictional materials part 13: the Dilithium row and the felsic-crust law | GEN.1408 | withdrawn: not built (Boss, 10:41 AM EST on 2026-11-08, answered the fiction questions) |
| GEN.1417 | Fictional materials part 14: aliases for Pergium, Topaline and Kelbonite over existing rows | GEN.1412 | withdrawn: not built (Boss, 10:41 AM EST on 2026-11-08, answered the fiction questions) |
| GEN.1418 | Fictional materials part 16: Neutronium as neutron-star interior matter (only if a neutron-star interior description exists) | GEN.1408 | withdrawn: not built (Boss, 10:41 AM EST on 2026-11-08, answered the fiction questions) |
| GEN.1419 | Fictional materials part 18: add fictional materials to an existing galaxy  | GEN.1413 | withdrawn: not built (Boss, 10:41 AM EST on 2026-11-08, answered the fiction questions) |
| GEN.1420 | Major isotopes exist on every body: the per-body isotope record carries the natural isotope mix of every element the body holds (deuterium included), from the isotope table, with the measured anomalies of GEN.1377 on top | GEN.1363 | done, PR #5786 |
| GEN.1421 | Tritium and the cosmogenic trace isotopes exist: a steady-state inventory from production and decay for tritium, carbon-14, beryllium-10 and aluminium-26 on bodies and in air and water | GEN.1420 | done, PR #5786 |
| GEN.1422 | Superionic water and ammonia boundary table: the deep-layer boundary of ice giants and water worlds from the observed superionic phases, replacing the weird-worlds G4 text line | none | done, PR #5740 |
| GEN.1423 | Silicon carbide (moissanite) and cohenite (Fe3C) mineral rows for carbon-rich worlds | none | done, PR #5769 |
| GEN.1424 | The H2SO4-H2O vapour-pressure curve and the sulfuric acid cloud condensation window (the missing prerequisite of the Venus chemistry set) | none | done, PR #5728 |
| GEN.1425 | Venus chemistry set V1 to V10 as registered stand-ins and the chain gates that add them to any planet when the physics supports it | GEN.1424 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1426 | Super-Earth mantle density splits: the high-pressure mantle phase changes (post-perovskite and the deeper transitions) as density steps in the interior of massive rocky planets | none | done, PR #5788 |
| GEN.1427 | Neutron-star nuclear pasta: the inner crust layer between the outer crust and the core, in the neutron star interior and radius model | none | done, PR #5723 |
| GEN.1428 | GEN.725 evidence-status column: every stand-in row says whether the thing is observed in a planet, observed in a lab, predicted only, or disputed | none | done, PR #5739 |
| GEN.1429 | GEN.725 WATCH lines for the predicted-only and disputed materials of the unseen compounds report | GEN.1428 | done, PR #5741 |
| GEN.1440 | Per-planet cosmic dust and comet influx supply (the source V8 of the Venus chemistry set needs) | none | done, PR #5850 |
| GEN.1441 | The radiation field of a system: the time-averaged light, UV, X-ray, flare and particle dose that every radiating object puts on any body, from 3D positions, and its use for the mean starlight of planets and moons | none | done, PR #5786 |
| GEN.1442 | Every radiating object's UV, X-ray, flare and particle dose joins the dose and ozone calculation of planets and moons | GEN.1441 | done, PR #5786 |
| GEN.1443 | Every bright source in the sky and in the day and night text: second suns, white dwarfs, neutron stars and accretion disks as seen from a body | GEN.1441 | done (already built: daylight.py GEN.1461 and the sky text, PR 5889; checked by Lane 11 2026-11-12; page summary still says its star is up with two suns, not worth a stored column) |
| GEN.1444 | Belts, asteroids and comets get the same radiation field: temperature, ice survival and surface dose from all sources | GEN.1441 | done, PR #5869 |
| GEN.1445 | Radiation field census and sweep: how many bodies change class, dose and temperature once every source counts | GEN.1441 | done, report gen1445-radiation-field-census-2026-11-08.md |
| GEN.1446 | Tides between all bodies of a system: every star, planet and moon raises tides on every other by 3D position, joining ocean tides, tidal heating, locking and spin-down | none | done (Train 23, 2026-11-11) |
| GEN.1447 | Kozai and secular pumping between all bodies: a companion star, sibling planets and the host drive eccentricity and inclination of every planet and moon over the age of the system | none | done (moon case PR 5948, Train 23; planet case PR 6228 wired by GEN.1645; planet-planet exchange GEN.1450; Lane 07 check 9:20 AM EST 11-19) |
| GEN.1448 | Tides and secular census: how many planets, moons and belts change tide, locking, spin, heating and orbit once every body counts | none | done (Train 23, 2026-11-11) |
| GEN.1449 | Moon systems under every perturber: the Hill limit, stability, resonance and spin of moons count the star, the sibling planets, a companion and the other moons | none | done, Train 33 PR #6741 (5:25 PM EST 11-15), PRs #6700, #6710, #6730 |
| GEN.1450 | Planet chains under every body: mutual Hill spacing, resonance and Laplace-Lagrange secular exchange across all planets, with companion stars in the spacing | none | done, PR #5869 |
| GEN.1451 | Belts and disks under every body: companion truncation, resonance sweep and scattering by sibling planets in belt and disk edges | none | done, PR #5869 |
| GEN.1452 | Stellar wind, magnetopause and radiation belts from every star and from the planets for their moons | none | done, PR #5786 |
| GEN.1453 | Impact and comet flux from the whole system: giants shield or scatter, companions stir the cloud, belts feed the inner bodies | none | done, PR #5850 |
| GEN.1454 | Spin and obliquity under every body: the torques of sibling planets, a companion star and the moons on a planet's spin axis over time | none | done, already on main (obliquity_variation, settle_obliquity, settle_moon_tilts; Lane 07 confirmed 1:56 PM EST 11-15) |
| GEN.1455 | Trojan and Lagrange stability under every giant and companion star | none | done, PR #5869 |
| GEN.1456 | Ejection and scattering by every giant and companion: who is thrown out, to where, and what becomes of its moons | none | done, PR #5869 |
| GEN.1457 | Comet orbits under every planet and companion: scattering by giants and the companion's tide on the orbits themselves | none | done, PR #5869 |
| GEN.1458 | Seasons with every sun: a second sun's declination and phase in the seasonal swing, with a stored spin-axis azimuth | none | done, PR #5869 |
| GEN.1461 | Day and night share with every sun: the union of the lit arcs from the suns' angular separation | none | done, PR #5869 |
| GEN.1462 | Eclipses of a star by a body of the system: moons in a sibling's shadow, a sun crossed by a planet, mutual eclipses seen from a circumbinary planet | GEN.1458 | done, PR #5869 |
| GEN.1463 | Oxygen sink R falls with body age: heat flow and reductant supply were higher early, so the surplus S minus R is larger young | none | done (Train 23, 2026-11-11) |
| GEN.1464 | Belts, asteroids and comets as tiny gravity sources: counted in the secular and tide terms of the planets, and a large asteroid or dwarf planet raising tides on its own moons | GEN.1446 | closed (Boss 5:53 PM EST 11-19: too small to matter, a belt adds at most 0.46 percent to any tide; stand-in TS5 says so; no epoch) |
| GEN.1465 | The effect ledger: for every body and every effect (light, UV, tide, heating, Kozai and secular forcing, precession, eccentricity perturbation) the size of each source's contribution, stored as a fraction of the largest | none | done, light and far ultraviolet in migration 0240, gravity on demand |
| GEN.1466 | Galactic tide and passing stars on the outer edge of a system: the local galactic field sets the Oort-type cloud, the outer limit and the stability of very wide companions | none | open |
| GEN.1467 | Mutual tides, spin and apsidal precession between the stars of a binary or triple | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1468 | An N-body spot-check of the stability screens: a short integration of a sample of generated systems against the Hill spacing, Kozai and Laplace-Lagrange screens (report and test only) | GEN.1460 | done (PR 7128 merged 8:30 PM EST 11-17: 52 single-star systems for 200,000 inner orbits, 47 stable, 5 encounters all between class D dwarfs under 0.006 Earth masses; report reports/gen1468-2026-11-18/findings.md; cap finding filed as GEN.1792) |
| GEN.1469 | Companion truncation of the planet-forming disk: read how a companion star limits the disk and the planet masses and architecture the host's disk gives | none | done, closed as a finding (Lane 21 read, 2026-11-09) |
| GEN.1470 | Obliquity-tide inflation (GEN.1347) makes puffed planets of 8 to 10 Earth radii at 0.04 to 0.06 g/cc that the super-puff type check does not recognise (bug) | none | done, PR #5869 |
| GEN.1471 | Fix a gas giant's carbon-to-oxygen ratio centre (divide by the drawn f7 median) and add one stand-in, the share m of bulk heavy elements the envelope carries (m = 0.1 first) | GEN.1363, GEN.1406 | done, PR #5869 |
| GEN.1472 | Design note for the drift and evaporation of water in the disc: how ice-rich solids drift in, evaporate at the snow line, and change the gas carbon-to-oxygen ratio by place and age | GEN.1471, GEN.1396 | done, PR #5807 |
| GEN.1473 | Build the drift and evaporation model of water in the disc and let the giant's envelope carbon-to-oxygen ratio follow it, so the over-0.8 tail of the giants falls toward the retrieved 4 to 9 percent | GEN.1472 | done (Train 22 or earlier, 2026-11-11) |
| GEN.1474 | Multi-planet eccentricity draw (orbit_elements.MULTI_SIGMA 0.083) is hotter than the planet spacing holds: re-derive it from the observed multi-planet eccentricities | GEN.1450 | done, closed as a finding (Lane 21 read, 2026-11-09) |
| GEN.1475 | Disk lifetime of close companions: a companion within a few tens of AU shortens the planet-forming disk, which would change planet counts (needs a source first) | none | done (Train 23, 2026-11-11) |
| GEN.1476 | Running block totals kept in the database as objects are scattered, at every level (sector, system, region), so no second pass over the galaxy and no block-light rebuild | none | done, PR #5869 |
| GEN.1459 | Settled eccentricity under every body: the pumping of siblings, moons and a companion against the tidal wearing-down | none | done, Train 34 PR #6754 (7:43 PM EST 11-15), PR #6720 |
| GEN.1460 | Orbit spacing and Hill checks against every neighbour: the Hill radius at periapsis, all neighbours not the last only, and the other star's planets | none | done, PR #5792 |
| GEN.1430 | Flavor text tree: the data file, the walk, the draw, the line ids and slots, and the tests (replaces the four tuning lists and the index key) | GEN.1399 | done (Train 22 or earlier, 2026-11-11) |
| GEN.1431 | Flavor text life subtree: lines for all nine life classes at rungs 2 to 5, gated on the life's solvent medium, energy source, rung and animal grade (replaces the multicellular-only trigger) | GEN.1430 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1432 | Planet class one-liner and page sentence reconciled into one row: a phrase, and a number-free sentence with the numbers read from planet_class_fit.json through unit-aware formatting | none | done, PR #5729 |
| GEN.1433 | Flavor text for rogue planets, belts, comets, stars and phenomena: one root of the tree for each scope | GEN.1430 | done, PR #6129 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1434 | Derived sky and clock fields from physics: gravitational time dilation, the host's sky size, the eclipse calendar and the solar-lens focus distance | none | open |
| GEN.1435 | Ancient works setting: tag the derelict, wreck, megastructure and signal lines (57 of 82) and a per-galaxy on/off choice at galaxy planning, on the same screen and storage as the fictional materials setting | GEN.1430, ADM.143 | open |
| GEN.1436 | Natural signal resolution: sensor readings for unknown-origin signals that resolve to a cause (pulsars, giants with volcanic moons, masers) | GEN.1430 | open |
| GEN.1437 | Design notes for the chaotic triple-star zone and the dimming star (debris stream or disintegrating planet with irregular transits) | none | done earlier (PR 5978 (both research notes merged); found in Lane 07's stale sweep, 11-16) |
| GEN.1438 | Flavor tree tests: classless gates, quantities exist, every line reachable, coverage per life class and scope, order independence, plain words, settings pruning | GEN.1430 | open |
| GEN.1395 | Tune a gas giant's carbon-to-oxygen ratio to observed Sun-like giants and to what physics expects | GEN.1363 | open |
| GEN.1396 | The snow-line jump in solid density (2.17): move it from the old table to the disc's solids if that is the sounder physics | GEN.1363 | done, PR #5740 |
| GEN.1393 | A giant whose radius stays keeps the younger-age energy flux after the star's age rises (bug) | none | done, PR #5688 |
| GEN.1394 | A body under a deep envelope (GEN.1334) is solved for haze at the 1 bar level and stores half the haze it was solved with (bug) | none | done, PR #5697 |
| GEN.1391 | Minor core elements: Cr, Mn, P and Cu partition between the core and the mantle, read from the star element set (GEN.1360) and the core split (GEN.1364) | GEN.1364, GEN.1360 | open |
| GEN.1392 | Reduced cores and the dynamo energy scale: let rock FeO reach below IW-3.3 so Mercury-like Si-rich cores occur, and re-tune the compositional dynamo energy that stopped most small-body dynamos | GEN.1364 | open |
| TEST.688 | src/tests/test_stellar_bulk.py::test_a_terrestrial_rogue_planet_is_round_and_has_a_strength fails on main: rogue planets of 0.5 to 3 Earth masses come out class T with roundness None (bug) | none | done, PR #5688 |
| TEST.689 | src/tests/test_property_sheet.py fails on main: the oddities column is not on the sheet (bug) | none | done, PR #5700 |
| TEST.690 | src/tests/test_pulsar_planets.py fails on main: a pulsar disk planet comes out class T (bug) | none | done, PR #5688 |
| TEST.691 | The ozone-loss radiation test fails on main (bug) | none | done, green on main (Lane 04 check, 2026-11-08) |
| TEST.692 | src/tests/test_planet_classes.py::test_the_class_sweep_finds_every_stored_letter_is_the_derived_one fails on main (bug) | none | done, green on main (Lane 04 check, 2026-11-08) |
| GEN.1386 | np.bool_ in the irregular population breaks the JSON dump of Yerkes II and III systems (bug) | none | done, PR #5688 |
| PERF.249 | A hypergiant system takes 5 to 11 minutes and 8.4 GB and ends with 0 planets (bug) | none | done, PR #5822 |
| MAP.406 | The sector page and /sector/<id>/gravity answer 404 or 502 when the galaxy has no shape yet (bug) | none | done, PR #5688 |
| TEST.693 | One failing browser test leaves an asyncio loop and about 1,500 browser tests skip silently while the phase prints a pass; Playwright is pinned to 1.56.0 but the image has chromium 1243 (bug) | none | done, PR #5688 |
| OPS.119 | The setup script dataset fetch fails (python -I ignores PYTHONPATH) yet exits 0; the test preflight fetches only white_dwarf_models (bug) | none | done, PR #5688 |
| TEST.694 | scripts/test.py: full --check refuses on main; --resume reuses nothing after UTC midnight; .pytest-deps.json is partial after a resume; xdist stops replacing OOM-killed workers; tests rewrite tracked .test-reports/*-latest.md (bug) | none | done, PR #5688 |
| OPS.120 | deploy-common.sh uses bash-4 ${var^^} and test_install_python_deps dies on log_info: command not found (bug) | none | done, PR #5688 |
| OPS.121 | The automatic warm-up ran during generation and logged failed warm-up requests: it now waits for a live generation run to end (bug) | none | done, PR #5666 |
| OPS.122 | Job model: a job record with declared dependencies, subjob spawning and a per-job memory claim, replacing the stage barrier | none | done (delivered as OPS.215 and OPS.216; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.123 | Stage opening (the cut), conclude and finish hooks become single-purpose commands of their own instead of running inside the last unit's horse | none | done (delivered as OPS.218; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.124 | Memory broker: a per-job memory claim, measured and adjusted by load (PERF.254 step 1 becomes its first form) | none | folded into OPS.231 (dispatch and tokens built as OPS.227 and OPS.232; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.125 | DROPPED (revive only if Boss asks): optional Dask distributed engine behind a switch for the generation stages (PERF.254 step 2) | none | retired (dropped by Boss's job design; revive only if Boss asks) |
| OPS.126 | Sector generation as single-sector jobs fed by a spawner | none | folded into OPS.240 (Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.127 | Migrate the run stage by stage to the job model, each stage compared byte for byte with today | none | folded into OPS.225 (Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.128 | Run planner: every task is planned first as a stored sequence of single-purpose commands for every start path, then executed (takes over the job spec of PERF.203) | none | folded into OPS.239 (other half built as OPS.238; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.129 | Split the bundled commands into single-purpose commands: the phenomena finish (about five), run-population (about four) and every other prepare, expand, finish and conclude hook | none | folded into OPS.239 (other half built as OPS.218; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| OPS.130 | Fair-share task scheduler for the job system: every job that can run gets a turn, site-serving work goes first, no starvation, and no command (the warm-up included) blocks the site | none | done, PR #5763 |
| OPS.131 | Independence harness for overlapping jobs: each command declares its reads and writes, a SQL tap test fails any command that touches an undeclared table, and a pair overlaps only after a test proves it | none | done earlier (built as OPS.241 (PRs 6766, 6771, 6775, 6777, 6792, 6794, 6823); found in Lane 07's stale sweep, 11-16) |
| OPS.132 | Overlap rollout: per-pair overlap PRs (first the commands that need only the skeleton: sectors, mass scatter, phenomena) and narrower edges (link and settle per sector, backfill per cell) | none | done (delivered as OPS.242; Lane 15 audit 4:29 AM EST 11-17, reports/lane15-ops-audit-db75-db109-2026-11-17.md) |
| UX.288 | planetgen system --output <bad path> prints a Python traceback (bug) | none | done, PR #5688 |
| UX.289 | Any step that takes more than 5 seconds shows a progress bar from the 5-second mark: one shared mechanism for generation stages, the uncharted-sector index, the upper-level roll-up and every long step | none | done, PR #5701 |
| UX.290 | The System Map loses the selected body's info panel (#sysmap-info h3) after the time buttons (play, faster, now) (bug) | none | done, PR #5688 |
| UX.291 | Phone width: the star-system map card is 338 px high against the half-window limit of 329 px because its three rows wrap (bug) | none | done, PR #5693 |
| UX.292 | At phone width an expanded star-system card with long rows scrolls itself instead of its rest region: the first view alone fills the card's maximum height (bug) | none | done, PR #5696 |
| UX.293 | Fictional materials part 15: pages, body JSON and the search filter show the included materials with their chosen names | GEN.1412, DB.117 | open |
| GEN.1387 | Barred world redraw rate is 22.75 per system against a ceiling of 0.0183; barred_world_limit is 1 and 2 in test_barred_world[104] and [160] (bug) | none | done (Lane 07 check 7:20 AM EST 11-16: already built; test_barred_world passes on main 39a57ab341, 12 passed) |
| GEN.1388 | RoguePlanet has no temp_livable_share (test_rogue_habitability fails) (bug) | none | done, PR #5688 |
| GEN.1389 | Determinism-rule violations: math.dist in db/sky_tier_ledger.py line 52 and generation/sky_charting.py lines 316 and 324; the @ operator in galaxy/stellar_table.py lines 177, 191, 192 and 194 (bug) | none | done, PR #5688 |
| TEST.695 | Stale or failing tests, group one: point_columns (sky_tier_draws), column round trip (irregular_moons), materials table, command docs (link-neighbors), TODO codes shown, JS unit and raw formatting, web_formulas, multistar registry MS4 and MS6, sql portability, db boundary values, update_database_step, literal insert, old_urls belt_ref, parent_link, container_plan, nebula_shape, object_rows, outline_reach, describe_render, property_sheet, api_link_ids (bug) | none | done, PR #6782 (11:26 PM EST 11-15; 16 rows green on main, nebula_shape file gone, test_db_column_round_trip not confirmed) |
| GEN.1390 | Generation sanity reds: moon history, class_sample P, daylight, prevalence habitable_world, climate sweep, atmosphere_state, biogenic oxygen, orbit_elements, life_schedule, population_streams, moon_disk_zone, sweep_bulk, forced_star (a subdwarf comes out V), invalid slot type (bug) | none | folded into GEN.1785 (Lane 14 sweep done 12:36 PM EST 11-17: every sanity red green or fixed in PR 7051 except the three census tests, whose ranges predate generation changes) |
| TEST.696 | Browser test failures: Help menu expectation (9 of 10), plane view and side strip clicks 'not visible', edit menu dialog never opens, fixture maps (9 of 227), generate flow phone-light, map card, density, hover, key, galaxy closed (bug) | none | done (Lane 14 run on main, 11-19: help, plane view, side strip and edit menu tests pass; controls fixed by PR 7278; the fixture-map extent fail became MAP.432, PR 7279) |
| TEST.697 | test_sweep_life.test_an_index_that_reads_the_letter_is_reported fails on main: the class-blind score check no longer reports an index that reads the letter (bug) | none | done, PR #5700 |
| TEST.698 | test_systems position-in-plane check stale since GEN.1352: moons are set in the system frame, their inclination and node stay in the equator frame (bug) | none | done, PR #5703 |
| TEST.699 | Fictional materials part 19: the toggle invariance and off-equals-absent suite (a galaxy with a material off is identical to one made without it) | GEN.1413 | open |
| TEST.700 | test_species_limits needs 66 minutes alone because its fixture hunts a civilized system (about 23 s a system, about 1 in 12 qualifies), so the train gate's 25 minute cap always cuts it; pin a system or speed the fixture (bug) | none | done, PR #5736 |
| ADM.141 | Starting a sector fill on a planned galaxy times out after 120 s and the web server answers with truncated headers (bug) | none | done, PR #5688 |
| PERF.250 | The generator battery digest grew from about 5 s to about 30 s and is paid by every real sectors run and by every queue unit process that calls running_digest (bug) | none | done, PR #5688 |
| PERF.251 | The block light totals bar sits at 100% while the upper-level roll-up and the uncharted-sector index run with no bar or live log; check whether the backfill leaves stale glow sums (bug) | none | done, PR #5740 |
| PERF.252 | A full-galaxy run was killed by SIGKILL (out of memory) 45 minutes after the block light totals, with no log line and a stage label that does not match (bug) | none | done, PR #5740 |
| PERF.253 | test_each_tristate_flag_forced[B2V-True-MOONS] runs past the 900 s timeout in habitability_world.world_from (temperature_coverage.series_of_values) (bug) | none | done, PR #5787 |
| PERF.254 | Memory governor for the generation run: admit and shed workers from the live free memory, learn each stage's worker size, and measure the cut of a stage as its own step | PERF.226 | closed into OPS.231 (Lane 06, 9:47 PM EST 11-15: live-memory admit and shed is OPS.231, worker size is splitprofile mb_per_item, the cut step is OPS.243, the 16 GB check OPS.247) |
| ADM.142 | planetgen sectors --around X Y Z --estimate-only ignores --estimate-only and runs the stage (bug) | none | done, PR #5688 |
| ADM.143 | Fictional materials part 5: the Generate page fields, the CLI flags and the docs table for the per-material setting and custom names | GEN.1410 | open |
| ADM.144 | Fictional materials part 17: edit custom names after generation | DB.116, GEN.1412, ADM.145 | open |
| ADM.145 | Fictional materials admin page A: list the four materials with default state and name from config.json and the galaxy's stored state | GEN.1410, DB.116, API.42 | open |
| ADM.146 | Fictional materials admin page B: set the config.json defaults (on or off and default name per material) through the settings writer, with backup and audit | ADM.145, GEN.1410 | open |
| ADM.147 | Fictional materials admin page C: show how many bodies hold each material | ADM.145, DB.117 | open |
| ADM.148 | Remove the admin Compact density checkbox: it does nothing, so remove its code, css and tests | none | done, PR #5795 |
| ADM.149 | Remove the Show on Galaxy Map button on the generate job pages and the dead chain behind it (made_url, /api/galaxy/made, the galaxy ?made= view and the map JS) | none | done, PR #5795 |
| ADM.150 | The data side of the admin view of a run in progress: a job on the new task system that returns the sectors and systems made so far (admin may wait for it) | none | done, PR #5795 |
| ADM.151 | A special admin search page to view the sectors, systems, planets and moons generated so far in the run in progress | ADM.150 | done, PR #5795 |
| ADM.153 | The wiki settings section in config.json: switch, base and API addresses, write-only API key, link label, timeouts and cache lives, with the request-forgery guard; fix the stale doc line | none | open |
| ADM.154 | (bug) Admin plans page text read "comes laterrearranger" | none | done, PR #6454 (11:25 PM EST 11-13) |
| ADM.155 | Default recipe as a JSON file with a "Set as default" button, a reset-or-hot-update prompt when the shipped default changes, and every recipe stored as a named JSON file with its creator | none | open |
| ADM.152 | An Owner-only Integration keys screen: make, name, show once, rotate and revoke a key for a linked site, with its last use and audit | SEC.47 | open |
| ADM.156 | (bug) _generation_since | none | open (unassigned, was bug hunt) |
| ADM.157 | (bug) "Around a sector" reads a printed hex id | none | open (unassigned, was bug hunt) |
| ADM.158 | (bug) The editor's belt save writes 8 of about 31 columns and no members | none | done (release 8.0.5246, 2026-12-20) |
| ADM.159 | (bug) Restoring the oldest backup of a full folder deletes it and answers 500 | none | open (unassigned, was bug hunt) |
| ADM.160 | (bug) The backup download reads the whole archive into memory and may be cached | none | open (unassigned, was bug hunt) |
| ADM.161 | (bug) Settings float options accept infinity | none | done (PR 7814, 2026-12-10) |
| ADM.162 | (bug) planetgen config dies at import on a refused config.json | none | open (unassigned, was bug hunt) |
| ADM.163 | Admin database search that bypasses the job queue | none | open (unassigned) |
| ADM.164 | An Orbital update admin section | none | open (unassigned) |
| ADM.165 | A Downloaded data admin page | none | open (unassigned) |
| ADM.166 | An Idealize option on a planet's admin page, beside Regenerate | none | open (unassigned) |
| MAP.407 | A database with only migration bookkeeping answers 404 'no page at this address' on every page instead of saying there is no galaxy yet (bug, low) | none | done, PR #5688 |
| MAP.408 | The Galaxy Map key has no line for the globular cluster layer (bug) | none | done, PR #5688 |
| MAP.1 | Galaxy Map follow-ups (edge cases) | 11 (2026-09-30 16:44Z); 12 (2026-09-30 16:49Z to 18:09Z); 19 (2026-09-30 18:14Z to 2026-10-01 04:16Z) | done in 7.42.1, PR #168 |
| MAP.2 | Drill-down navigation (new parent) | none | done (all subitems shipped), PR #234 |
| MAP.3 | A bigger Galaxy Map with controls underneath | 63 (2026-10-01 01:44Z to 05:05Z) | done in 7.55.0, PR #178 |
| MAP.4 | System Map names never overlap | 62 (2026-09-30 20:01Z to 20:27Z); 49 (2026-09-30 20:08Z to 2026-10-01 04:37Z) | done in 7.21.1, PR #135 (see note 3) |
| MAP.5 | Rework the Galaxy Map | 9 (2026-09-24 01:32Z to 02:18Z); 6 (2026-09-24 01:57Z to 02:02Z); 4 (2026-09-24 02:25Z to 05:38Z); 3 (2026-09-24 02:53Z to 2026-09-30 17:58Z) | replaced on 2026-09-30 by MAP.31 to MAP.42 and MAP.1; bugs MAP.37 and MAP.43 fixed, PR #201 |
| MAP.6 | Unfilled-sector skeleton draws as a sphere | 5 (2026-09-24 01:32Z to 02:18Z); 2 (2026-09-24 01:57Z to 02:02Z) | done in 5.47.0, PR #72 (test added in 5.47.1, PR #73) |
| MAP.7 | Remove the large sphere marker for a star in a sector | 2 (2026-09-24 01:32Z to 02:18Z) | done in 5.47.1, PR #73 |
| MAP.8 | System Map orbital paths back, not over bodies | 3 (2026-09-24 01:32Z to 02:18Z) | done in 5.47.1, PR #73 |
| MAP.9 | Star glow renders as an opaque shell | 4 (2026-09-24 01:32Z to 02:18Z) | done in 5.47.1, PR #73 |
| MAP.10 | Draw the Measure distance path around obstacles | 7 (2026-09-24 01:32Z to 02:18Z); 4 (2026-09-24 01:57Z to 02:02Z); 2 (2026-09-24 02:25Z to 2026-09-30 18:09Z); 9 (2026-09-30 18:14Z to 23:48Z) | done in 7.22.0, PR #135 |
| MAP.11 | Every kind of phenomenon on the Sector Map, clickable | 8 (2026-09-24 01:32Z to 02:18Z); 5 (2026-09-24 01:57Z to 02:02Z); 3 (2026-09-24 02:25Z to 05:38Z) | done in 5.51.0, PR #81; bugs MAP.45 and MAP.46 fixed, PR #200 |
| MAP.12 | Arc-segment wireframe on the Sector Map | 60 (2026-09-30 20:01Z to 20:27Z); 47 (2026-09-30 20:08Z to 2026-10-01 00:34Z) | done in 7.29.1, PR #143 |
| MAP.13 | Sector Map star dots sized to giants and white dwarfs | 55 (2026-10-01 00:07Z to 00:34Z) | done in 7.29.2, PR #143 |
| MAP.14 | Bright stars on the Galaxy Map (new done item; never had a number) | none | done in 7.42.0, PR #160; bugs MAP.47, MAP.48 (PR #201) and MAP.51 (PR #214, #218) fixed |
| MAP.15 | Stars and glowing phenomena as points of light on the Sector Map | 108 (2026-10-01 05:44Z to 05:54Z) | done, PR #234 |
| MAP.16 | Drill-down stages | 66 (2026-10-01 02:24Z to 02:26Z); 72 (2026-10-01 02:27Z to 04:33Z) | done in 7.44.0, PR #171 (bug MAP.17 fixed, PR #208) |
| MAP.17 | No free camera: drill down from a top-down view by wedge, slice and block (bug) | 100 (2026-10-01 05:22Z to 05:29Z) | done, PR #208 |
| MAP.18 | The block under the pointer is too hard to see from above (bug) | 111 (2026-10-01 05:50Z to 05:56Z) | done, PR #208 |
| MAP.19 | Big wedge picks in the drill-down (bug) | none | done, PR #208 |
| MAP.20 | Generate from the sector level | 67 (2026-10-01 02:24Z to 02:26Z); 73 (2026-10-01 02:27Z to 05:29Z) | done: map buttons and radius dialog in 7.53.0 (PR #177), block and layer generate after 7.58.2 (PR #182, #183) |
| MAP.21 | Sector Map pick mode and Nav links | 68 (2026-10-01 02:24Z to 02:26Z); 74 (2026-10-01 02:27Z to 05:05Z) | done in 7.58.0, PR #178 |
| MAP.22 | NAV page picks on the map | 69 (2026-10-01 02:24Z to 02:26Z); 75 (2026-10-01 02:27Z to 05:29Z) | done, Bookmarks select on NAV, PR #234 |
| MAP.23 | Bookmarks | 70 (2026-10-01 02:24Z to 02:26Z); 76 (2026-10-01 02:27Z to 05:29Z) | done, per-browser bookmarks (static/bookmarks.js), PR #234 |
| MAP.24 | Address bar | 71 (2026-10-01 02:24Z to 02:26Z); 77 (2026-10-01 02:27Z to 04:41Z) | done in 7.50.0, PR #172 |
| MAP.25 | "Show on Galaxy Map" links | 72 (2026-10-01 02:24Z to 02:26Z); 78 (2026-10-01 02:27Z to 05:29Z) | done after 7.58.2, PR #188 (bug MAP.26 fixed, PR #208) |
| MAP.26 | "Show on Galaxy Map" opens at the sector; map Back and Forward (bug) | 101 (2026-10-01 05:24Z to 05:29Z) | done, PR #208 |
| MAP.27 | NAV course on the Galaxy Map | 73 (2026-10-01 02:24Z to 02:26Z); 79 (2026-10-01 02:27Z to 04:51Z) | done in 7.52.0, PR #176 |
| MAP.28 | Nested ladder geometry (drill-down section 3) | 64 (2026-10-01 02:24Z to 02:26Z); 70 (2026-10-01 02:27Z to 03:54Z) | done in 7.41.2, PR #160 |
| MAP.29 | Stage contents API (drill-down section 7) | 65 (2026-10-01 02:24Z to 02:26Z); 71 (2026-10-01 02:27Z to 03:54Z) | done in 7.41.3, PR #160 |
| MAP.30 | Slab list to the left of the map, and a 3:4 map | 109 (2026-10-01 05:50Z to 05:56Z) | done (slab slider to the right of a 4:3 map), PR #234 |
| MAP.31 | Spiral arms stand out in the density shading | 3 (2026-09-30 16:44Z to 18:09Z); 10 (2026-09-30 18:14Z to 22:03Z) | done in 7.9.0, PR #120 |
| MAP.32 | Scale readout in sectors, pc and ly | 4 (2026-09-30 16:44Z to 18:09Z); 11 (2026-09-30 18:14Z to 22:03Z) | done in 7.9.0, PR #120 |
| MAP.33 | Hybrid master-wedge slot rule (schema v35) | 5 (2026-09-30 16:44Z to 18:09Z); 12 (2026-09-30 18:14Z to 22:42Z) | done in 7.13.0, PR #129 |
| MAP.34 | Mega-blocks sized from the pixel scale | 6 (2026-09-30 16:44Z to 18:09Z); 13 (2026-09-30 18:14Z to 23:14Z) | done in 7.17.0, PR #134 |
| MAP.35 | Continuous blocks and a Slice control | 7 (2026-09-30 16:44Z to 18:09Z); 14 (2026-09-30 18:14Z to 22:03Z) | done in 7.9.0, PR #120 |
| MAP.36 | One solid of blocks for filled and unfilled sectors | 8 (2026-09-30 16:49Z to 18:09Z); 15 (2026-09-30 18:14Z to 2026-10-01 00:35Z) | done in 7.25.0, PR #142 |
| MAP.37 | Generated systems are hard to find on the map (bug) | 99 (2026-10-01 05:15Z to 05:29Z) | done, PR #201 |
| MAP.38 | Block info on click | 8 (2026-09-30 16:44Z); 9 (2026-09-30 16:49Z to 18:09Z); 16 (2026-09-30 18:14Z to 2026-10-01 00:35Z) | done in 7.25.0, PR #142 |
| MAP.39 | Smooth zooming | 9 (2026-09-30 16:44Z); 10 (2026-09-30 16:49Z to 18:09Z); 17 (2026-09-30 18:14Z to 2026-10-01 01:44Z) | done in 7.32.0, PR #147 |
| MAP.40 | Keep three.js; record why | 10 (2026-09-30 16:44Z); 11 (2026-09-30 16:49Z to 18:09Z); 18 (2026-09-30 18:14Z to 2026-10-01 02:31Z) | done, PR #153 (docs only, shipped with 7.36.0) |
| MAP.41 | Remove the server's leftover density sampling | 12 (2026-09-30 16:44Z); 13 (2026-09-30 16:49Z to 18:09Z); 20 (2026-09-30 18:14Z to 22:03Z) | done in 7.9.0, PR #120 |
| MAP.42 | Wedge lines from the center | 21 (2026-09-30 18:14Z to 22:03Z) | done in 7.9.0, PR #120 |
| MAP.43 | Wedge lines run past the galaxy's edge (bug) | 96 (2026-10-01 05:15Z to 05:29Z) | done, PR #201 |
| MAP.44 | Wedge lines and ring circles run far past a zoomed-in block (bug) | 110 (2026-10-01 05:50Z to 05:56Z) | done, PR #208 |
| MAP.45 | Rogue planets (and maybe other objects) drawn outside the sector's wireframe (bug) | 104 (2026-10-01 05:40Z to 05:54Z) | done, PR #200 |
| MAP.46 | Rogue planets are hard to find on the Sector Map (bug) | 107 (2026-10-01 05:44Z to 05:54Z) | done, PR #200 |
| MAP.47 | Bright stars vanish when zoomed out (bug) | 97 (2026-10-01 05:15Z to 05:29Z) | done, PR #201 |
| MAP.48 | Stars take a while to appear after a zoom (bug) | 98 (2026-10-01 05:15Z to 05:29Z) | done, PR #201 |
| MAP.49 | The System Map shows planet orbits inside an asteroid belt (bug) | none | done, PR #204 |
| MAP.50 | Names run off the edge of the map (bug) | none | done, PR #204 |
| MAP.51 | No stars drawn in filled sectors past certain zoom levels (bug, under MAP.14) | none | done, PR #214 and #218 |
| MAP.52 | Galaxy Map highlights the wrong area; pick a 40-degree wedge around the cursor (bug) | none | done, PR #369 |
| MAP.53 | Rotate a zoomed-in wedge, and zoom it to fit the window (bug) | none | done, PR #410 |
| MAP.54 | Slab leader lines instead of the slab slider (bug) | none | done, PR #410 |
| MAP.55 | Galaxy Map buttons: a menu, with only back, forward, up, reset and bookmark showing | none | done, PR #369 |
| MAP.56 | Drop the 3x3 block pick: select a slab, zoom in, select a segment (bug) | none | done, PR #408 |
| MAP.57 | The System Map writes NaN or infinite positions into its SVG (bug) | none | done, PR #405 |
| MAP.58 | Galaxy Map zoom limits: a short manual range on the galaxy wedge, locked below it | none | superseded by MAP.125 (Boss, 2026-10-09) |
| MAP.59 | Make it plain that a zoomed-in slab is a slab, not a wedge | none | dropped (Boss, 2026-10-16, 3:00 PM EDT; superseded: a picked region is a shell, band or wedge outline now) |
| MAP.60 | Galaxy Map scale readout: one scale line | none | done, PR #369 |
| MAP.61 | One map engine and control set for the Galaxy Map and the Sector Map | none | done, PR #629 |
| MAP.62 | A full 3D star system view with a free camera | none | done, PR #673 |
| MAP.63 | Shared map helpers in one module | none | done, PR #351 |
| MAP.64 | One camera and input controller | none | done, PR #351 |
| MAP.65 | One picking, hover and info-panel layer | none | done, PR #521 |
| MAP.66 | The sector as the drill-down's last stage, on the same page | none | done, PR #548 |
| MAP.67 | One URL and history scheme for every level | none | done, PR #673 |
| MAP.68 | Remove the old Sector Map code | none | done, PR #573 |
| MAP.69 | A system scene endpoint with 3D orbits | none | done, PR #668 |
| MAP.70 | Positions at any time | none | done, PR #670 |
| MAP.71 | Scale modes that keep everything visible | none | done, PR #673 |
| MAP.72 | Rendering at system scale | none | done, PR #673 |
| MAP.73 | Free camera on the shared engine | none | done, PR #673 |
| MAP.74 | The 3D view on the system page, the flat diagram kept | none | done, PR #673 |
| MAP.75 | The mini map as a second engine view | none | done (PR 7599, 2026-11-29) |
| MAP.76 | Leader-line layout | none | done, PR #410 |
| MAP.77 | Galaxy Map draws block divisions inside a picked slab before zooming to it (bug) | none | done, PR #410 |
| MAP.78 | Zooming into a wedge must show the whole wedge at every drill-down level (bug) | none | done, PR #410 |
| MAP.79 | Rogue planets clog the Sector Map: dim them, and a show/hide button per kind of object (bug) | none | done, PR #577 |
| MAP.80 | Sector-level zoom on the Galaxy Map should show almost every star in the sector (bug) | none | done, PR #429 |
| MAP.81 | Ctrl+1 to Ctrl+9 bookmark keys clash with the browser's tab switching (bug) | none | done, PR #351 |
| MAP.82 | Unmarked rogue planets barely visible (bug) | none | done, PR #351 |
| MAP.83 | The "Mark rogue planets" button shows when it is on (bug) | none | done, PR #351 |
| MAP.84 | Marked rogue planets grow and become clickable; unmarked ones stay small (bug) | none | done, PR #351 |
| MAP.85 | The galaxy pick is an arc, on a 3D galaxy with no sector lines | none | done, PR #369 |
| MAP.86 | Sector and block colors from what is in them: filled sectors translucent (bug) | none | done, PR #432 |
| MAP.87 | Stars on the Sector Map and Galaxy Map need to be brighter, most of all the dim ones (bug) | none | done, PR #351 |
| MAP.88 | Parts of a star system run off the edge of the System Map (bug) | none | done, PR #405 |
| MAP.89 | System Map: space orbits with a fitted scale and a minimum ring gap instead of plain log | none | closed as done (Boss, 2026-10-09) |
| MAP.90 | The tile-level helper crashes on a subnormal view radius (bug) | none | done, PR #365 |
| MAP.91 | Hovering the map while picking a slab highlights the whole slab, not one cube | none | done, PR #395 |
| MAP.92 | The System Map's side panel leaves out a planet's or moon's radius and mass (bug) | none | done, PR #405 |
| MAP.93 | The Galaxy Map breadcrumb wraps onto several lines instead of collapsing its middle steps into a "…" menu (bug) | none | done, PR #399 |
| MAP.94 | On a phone the breadcrumb should give way to a round menu button between Back and Forward (bug) | none | done, PR #399 |
| MAP.95 | A "Forward to current" button next to the map's Back and Forward | none | done, PR #562 |
| MAP.96 | The Galaxy Map can't be turned freely: the tilt stops at straight down and at 80 degrees (bug) | none | done, PR #413 (open: keep the rotation in the URL and bookmarks? Not stored today) |
| MAP.97 | The Galaxy Map camera should go top-down for the galaxy and a slab, isometric for a block, at every zoom step (bug) | none | done, PR #413 (defaults: a manual turn does not carry to the next step; Reset view returns to the step's preset) |
| MAP.98 | Slab button lines should end at the nearest edge of their slab (bug) | none | done, PR #422 |
| MAP.99 | Slab buttons that don't fit the window split across both sides of the map, shrink, or give way to map picking (bug) | none | done, PR #422 |
| MAP.100 | Slab button labels on one line: "#N" and how much is charted (bug) | none | done, PR #422 |
| MAP.101 | Stars on the Galaxy Map take the click, so a dense sector can't be picked (bug) | none | done, PR #431 |
| MAP.102 | Galaxy Map streaming with a BVH and 3D tiles, and camera-relative rendering | none | done, PR #574 |
| MAP.103 | Nebulae don't show on the Galaxy Map or any other map (bug) | none | done, PR #592 |
| MAP.104 | Nebula shading is missing on unfilled sectors (bug) | none | done, PR #592 |
| MAP.105 | The nebula view should show its whole shape with the dimmed galaxy around it (bug) | none | done, PR #590 |
| MAP.106 | The breadcrumb trail falls out of sync with the map (bug) | none | done, PR #586 |
| MAP.107 | Selecting an empty slab near the core says "There is no layer x here" (bug) | none | done, PR #537 |
| MAP.108 | Empty slabs and wedges near the core can't be selected, and the side buttons block clicks (bug) | none | closed, not reproducible; covered by tests (#537, #541, #521) |
| MAP.109 | Zooming in and out loads slowly (bug) | none | done, PR #603 |
| MAP.110 | Slab button lines come out of numerical order (bug) | none | done, PR #520 |
| MAP.111 | "Generated only" should be "Charted only" and dim the stars too (bug) | none | done, PR #531 |
| MAP.112 | Nothing can be selected while "Generated only" is on (bug) | none | done, PR #541 |
| MAP.113 | A nebula covering the whole sector can't be unselected, and nebulae need a show/hide toggle (bug) | none | done, PR #584 |
| MAP.114 | The Sector Map's Reset view leaves the picture unchanged (bug) | none | done, PR #442 |
| MAP.115 | Comets, rogue planets and asteroid fields show above the sector level (bug) | none | merged into MAP.116; done, PR #601 |
| MAP.116 | Dense generated sectors crowd the Galaxy Map when zoomed out (bug) | none | done, PR #601 |
| MAP.127 | See into and step to the neighbouring blocks and slabs on the Galaxy Map | none | merged into MAP.121 (2026-10-07) |
| MAP.128 | Decide what the Sector Map tints by star age, density and luminosity, and test it | none | closed, decided: sector space is not tinted (Boss 2026-10-08 13:35Z); the Galaxy Map half was done in #556 |
| MAP.129 | Blocks colored from their sectors' statistics, weighted by star count | none | done, PR #556 |
| MAP.130 | Retire the average-star-color rule in the docs and tests | none | done, PR #556 |
| MAP.131 | A Color by switch on the Galaxy Map, with a legend | none | done, PR #692 |
| MAP.132 | Overlay markers for black holes, nebulae and habitable worlds | none | done, PR #5500 |
| MAP.133 | The Galaxy Map shows no bright stars in the bulge, and only layers -121 to 121 (bug) | none | done, PR #722 |
| MAP.134 | Build the Galaxy Map's opening view ahead of time on every update | none | done, PR #764 |
| MAP.117 | Surface pressure missing from the planet and moon side panel (bug) | none | done, PR #457 |
| MAP.118 | The Galaxy Map shows an unfilled sector above the galaxy that can't be filled (bug) | none | done, PR #457 |
| MAP.119 | Expected star density editable by admins on the Galaxy Map | none | dropped, folded into MAP.218 |
| MAP.120 | Bright-star backfill from the Galaxy Map's block, slab and wedge menus | none | open |
| MAP.121 | Every map shows and steps to its neighbouring regions, on one map engine | none | done, PR #3430 |
| MAP.122 | A Select mode on every galaxy view: Galaxy (blocks and sectors) or Star | none | done, PR #3553 |
| MAP.123 | Show or hide star types and phenomena, and set the luminosity floor, on the Galaxy and Sector Maps | none | done, PR #753 |
| MAP.124 | The Galaxy Map opens zoomed to fit all charted space | none | done, PR #696 |
| MAP.125 | Infinite zoom: one 3D interface from the galaxy down to a moon | none | done, PR #683 |
| MAP.126 | Show the orbital trajectories of selected objects in their frame of reference | none | done, PR #686 |
| MAP.135 | Selecting the first slab or wedge shows its bounds (bug) | none | done, PR #788 |
| MAP.136 | Binary stars pick as one system and their 3D orbits are drawn clearly (bug) | none | done, PR #797 |
| MAP.137 | Rogue planets are easy to see, with the right default filters (bug) | none | done, PR #797 |
| MAP.138 | Recenter the camera in every 3D view (bug) | none | done, PR #797 |
| MAP.139 | The Galaxy View uses its spare space: an info box with a Details link, and menu items | none | done, PR #2468 |
| MAP.140 | Double-click on a selected object goes there and opens its information | none | done (retired in the TODO docs pass of 2026-11-29) |
| MAP.141 | Context around the selection: faint neighbours, and the sectors above and below | none | open |
| MAP.142 | Nebulae have fuzzy, fading boundaries | none | done, PR #5030 |
| MAP.143 | Color sectors by their number of habitable locations | none | done, PR #2742 |
| MAP.144 | Replace `THREE.Clock` with `THREE.Timer` in `phenomenonrender.js` (bug) | none | done, PR #865 |
| MAP.145 | A sky and Galaxy Map drawing rule for neighbour galaxies | none | open |
| MAP.146 | Fly through the galaxy: scroll-zoom, double-click flight, distance-based visibility and a see-through near field | none | done, PR #2103 |
| MAP.147 | The Galaxy Map wire format: the investigation (done) and the record of what was built from it | none | done, PR #1849 |
| MAP.148 | The star visibility law: apparent-magnitude opacity, flux-based brightness and an on-screen limit from a histogram | none | done, PR #1160 |
| MAP.149 | The near field: depth fade, a see-through focus tube, drawing from inside a container, and picking that matches what is drawn | none | done, PR #1141 |
| MAP.150 | The free camera: wheel zoom to the cursor, double-click flight, and the observer inside, with the container named from position | none | done, PR #1382 |
| MAP.151 | The region data layer: exact-centred frame, aligned cells, per-level aggregates and slot-wrap ranges | none | done, PR #1539 |
| MAP.152 | Scale hand-offs: galaxy, sector and system cross-fade with hysteresis, and per-tile camera-relative origins | none | done, PR #1832 and #1838 |
| MAP.153 | Stars fade in with the zoom: a birth radius from each star's rank in its tile list (first client stage) | none | done, PR #998 |
| MAP.154 | Nested bright-star lists on the server, so every parent list is a subset of its child's | none | done, PR #1303 |
| MAP.155 | Other objects fade in too: point objects from level 8, a size ramp for cloud sprites, and stars that grow from a faint dot | none | done, PR #1253 |
| MAP.156 | View one layer or a range of layers top-down from the galaxy view, as a secondary option | none | open |
| MAP.157 | Trim the Galaxy Map tile JSON and serve it from prebuilt, precompressed bytes | none | done, PR #1112 |
| MAP.158 | A gentler tile prefetch and an IndexedDB tile cache instead of localStorage | none | done, PR #1123 |
| MAP.159 | Packed binary Galaxy Map tiles (quantised planes) with the nested tile lists, on one cache stamp bump | none | done, PR #1305 |
| MAP.160 | Quantise the Galaxy Map GPU buffers (deferred) | none | open |
| MAP.161 | Load the Galaxy Map faster on a first visit: bundle or preload its scripts | none | done, PR #1129 |
| MAP.162 | A sector holding scattered objects but never generated can still be opened, marked uncharted | none | done, PR #1085 |
| MAP.163 | Galaxy Map brightness scale: floor 2,500 L_sun at full zoom, then min/max scaling per zoom | none | done, PR #1029 |
| MAP.164 | Galaxy Map shows phenomena: black holes purple, neutron stars dark blue, sized by mass, dark colors out-shine brighter stars | none | done, PR #1029 |
| MAP.165 | Scattered phenomena store a mass so the Galaxy Map sizes them exactly | none | done, PR #1110 |
| MAP.166 | Galaxy Map "Dimmest star shown" says "every star" only when the view is complete | none | done, PR #1070 |
| MAP.167 | Gravity map: a heat map of the gravitational field inside a sector (the seminal feature of 9.0) | none | open |
| MAP.168 | The Sector Map gravity layer: coloured zones for pull, well depth and tidal strength | none | done, PR #5267 |
| MAP.169 | The System Map gravity layer: the orbital plane as a heat map with Lagrange points and Hill spheres | none | done, PR #5274 |
| MAP.170 | The Galaxy Map gravity layer: the galaxy potential and region aggregates, coarse and optional | none | open |
| MAP.171 | The Galaxy Map keys a massive phenomenon's visibility to its map luminosity (replaces "always lit") | none | done, PR #5500 |
| MAP.172 | Nebula cell aggregates in the region pyramid | none | done, PR #2431 |
| MAP.173 | The Galaxy Map tile carries a nebula layer: regions and singles, nested like the star lists | none | done, PR #3609 |
| MAP.174 | Nebula cover in the stage-view cell statistics, for filled and unfilled cells | none | done, PR #2694 |
| MAP.175 | The dark-family nebula fill is invisible on the dark theme (bug) | none | done, PR #1203 |
| MAP.176 | Nebula regions on the Galaxy Map: grouped soft sprites in the dominant family colour | none | done, PR #3623 |
| MAP.177 | Color by "Nebula cover" on the Galaxy Map | none | done, PR #4994 |
| MAP.178 | Field nebula clouds drawn one by one from the nebula table | none | done, PR #5021 |
| MAP.179 | Scattered nebulae as markers from level 8 | none | done, PR #5027 |
| MAP.180 | Picking, hover and fly-to for nebula regions and cover | none | done, PR #5022 |
| MAP.181 | Dust colour for the dark nebula family on both themes | none | done, PR #4998 |
| MAP.182 | Optional, default do not build: hosted H II and reflection nebulae for pre-placed O and B stars, drawn before their sector exists | none | merged into GEN.241 (Boss, 2026-10-15) |
| MAP.183 | Optional, default not built for the first release: near-view P and Q nebulae from the seeded field below about 250 pc | none | open |
| MAP.184 | "Mark rogue planets" on the Sector Map is redundant (bug) | none | done, PR #1282 |
| MAP.185 | Black holes vanish in the Sector Map (bug) | none | done, PR #1279 |
| MAP.186 | A binary pair is drawn in different places on the Galaxy Map and the Sector Map (bug) | none | done, PR #1283 |
| MAP.187 | The see-through "tunnel" in front of the camera leaves a visible halo and hides stars (bug) | none | done, PR #1288 |
| MAP.188 | Sector and slab borders add up to a near-opaque cube grid when zooming in (bug) | none | done, PR #1289 |
| MAP.189 | The Galaxy Map opens flown in to the created sectors | none | done (retired in the TODO docs pass of 2026-11-29) |
| MAP.190 | Several separate regions of created sectors: which one the Galaxy Map opens on | none | done, PR #3445 |
| MAP.191 | Galaxy Map default view: no density shading, only nebulae shade the stars behind them | none | done, PR #4856 |
| MAP.192 | See the objects whose positions changed in the last orbital update | none | dropped, folded into MAP.216 |
| MAP.193 | Show every object's axis of rotation, direction of rotation and axial tilt | none | open |
| MAP.194 | Nebulae and globular clusters open their own zoom window from the Galaxy Map | none | done, PR #5500 |
| MAP.195 | Galaxy Map finer tiles leave out the stars a coarser tile already sent | none | closed, measured and not built (reports/map195-finer-tile-overlap-2026-11-05.md) |
| MAP.196 | galaxystages.js reads the system= and object= parts of a sector link as digits only, so object links may fail (bug) | none | done, PR #1331 |
| MAP.197 | Remove the obsolete drill container code left by the map flip | none | done, PR #1455 |
| MAP.198 | The Galaxy Map outlines and shades the whole block a click would zoom into (bug) | none | done, PR #1470 |
| MAP.199 | Galaxy Map zoom and rotation share one centre, and the user can choose a new one (bug) | none | done, PR #1513 |
| MAP.200 | Galaxy Map on-map controls: a zoom slider, a direction star and a centre indicator (bug) | none | done, PR #1556 |
| MAP.201 | A selected sector that is not filled stays highlighted on the map until something else is selected (bug) | none | done, PR #1494 |
| MAP.202 | Galaxy Map sector and slab borders are nearly invisible unless a block is being selected (bug) | none | done, PR #1490 |
| MAP.203 | Stars in the sector view look too big next to the Galaxy Map, and the sector map should match (bug) | none | done, PR #1519 |
| MAP.204 | Regions under the galactic plane are hard to highlight and select on the Galaxy Map (bug) | none | done, PR #1692 |
| MAP.205 | Galaxy Map block ladder for shells | none | done, PR #1612 |
| MAP.206 | Galaxy Map drawing on shells | none | done, PR #1612 |
| MAP.207 | The Galaxy Map draws satellites, clusters and wanderers as points beyond the disk outline | none | open |
| MAP.208 | Stars and all phenomena on the three maps draw as points of light until near sector level, phenomena as bright as a star of similar mass | none | done, PR #1774 |
| MAP.209 | Opening a sector from the Galaxy Map flashes one view, reloads into another, and leaves the details panel empty (bug) | none | done, PR #FOLDED |
| MAP.210 | Nothing on the map can be selected, even in sector view (bug) | none | done, PR #FOLDED |
| MAP.211 | Hypervelocity stars show no accessible information: show their type, and a button to the phenomenon or the star system (bug) | none | done, PR #1787 |
| MAP.212 | A region selection tool on the Galaxy Map and the Sector Map, for admin actions | none | open |
| MAP.213 | Scene, maps and the JavaScript twin for trees: per-node zoom, log-radial overview and positions_at in JavaScript | none | done, PR #4107 |
| MAP.214 | Galaxy Map default view: no density, age or luminosity shading, only stars and markers for known space | none | done, PR #3284 |
| MAP.215 | Nebulae tint the stars seen through them, with soft translucent boundaries | none | done, PR #4848 |
| MAP.216 | Admin page of the objects that moved in the last update, with the movement vector and a map ghost of the old position | none | open |
| MAP.217 | Map layer interface: one registry the Galaxy stage view, the Sector Map and the System Map share for a toggled layer (menu entry, modes, URL key, legend, picker layer, fade rule) | none | done, PR #2006 |
| MAP.218 | Galaxy Map density control: a readout for everyone, an editor for admins over any region, with preview, confirm and undo | none | open |
| MAP.219 | Galaxy Map marker layer: a kind registry with per-kind toggles, the zoom budget and picking, shipping the black-hole kind | none | done, PR #2860 |
| MAP.220 | Markers for habitable worlds and chosen classes, optional per kind | none | done, PR #3547 |
| MAP.221 | Station and vessel icons on the Galaxy Map | none | dropped, folded into USR.30 |
| MAP.222 | Nebula zoom window: choosing a nebula on the Galaxy Map flies into a view of that nebula alone | none | done, PR #4856 |
| MAP.223 | Globular cluster zoom window: choosing a cluster flies into a view of its own stars | none | done, PR #5344 |
| MAP.224 | Cluster pages and the Galaxy Map use the parent link | none | done, PR #5340 |
| MAP.225 | The wheel zooms toward the point under the cursor, with clearance | none | done, PR #2031 |
| MAP.226 | Double-click flight on the Galaxy Map: fly to the thing clicked, or half way toward empty space | none | done, PR #1859 |
| MAP.227 | The camera names its container: the header and the breadcrumb come from its position | none | done, PR #2032 |
| MAP.228 | The camera in the address: the URL and bookmarks hold the camera's target, distance and orientation | none | done, PR #2032 |
| MAP.229 | Map label engine: names placed by priority, with no overlaps, shown and hidden by zoom | none | done, PR #2980 |
| MAP.230 | Names of stars, systems and sectors on the Galaxy Map | none | done, PR #2980 |
| MAP.231 | The Sector Map and the System Map use the label engine | none | done, PR #3001 |
| MAP.232 | Names for the big features: spiral arms, bar, bulge, halo, satellites and clusters | none | open |
| MAP.233 | Names for nebulae on the Galaxy Map | none | done, PR #2980 |
| MAP.234 | Galaxy Map key: a Key section in the help dialog and an on-map key that names everything the map draws | none | done, PR #3978 |
| MAP.235 | Superbubbles as a registered Galaxy Map layer: a toggle, a hover name and radius, and a key row | none | open |
| MAP.236 | Superbubbles need clearer bounds and slightly more transparency on the Galaxy Map | none | done, PR #3739 |
| MAP.237 | The Galaxy Map's "Charted only" view is invisible again, and charted regions are shown by colour and opacity, not outlined blocks (bug) | none | done, PR #FOLDED |
| MAP.238 | Charted regions shown by colour and opacity, not outlined blocks: drop the outlines everywhere charted space is marked | none | merged into MAP.237 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| MAP.239 | Raise the Galaxy Map tile root to the 262 kpc reach: `TILE_ROOT` in `galaxy/viewport.py` and `galaxymap3d.js` | none | done, PR #2152 |
| MAP.240 | Browser buffers hold camera-relative coordinates: territory dots, superbubbles, made rings, block prisms, stage views, system view dots and belts | none | done, PR #3605 |
| MAP.241 | Stars on the star maps should glow brighter, not grow bigger: size stays small, glow and colour carry luminosity and temperature (bug) | none | done, PR #3412 |
| MAP.242 | The Galaxy Map and its key draw what the family has: arms and bar only where they exist, a spheroid shell, a lens or a clumpy body | none | open |
| MAP.243 | The Galaxy Map cannot select or enter anything in the halo: the halo's scatter objects are not pickable at galaxy scale and a zoom toward one stops without opening a view (bug) | none | done, PR #2199 |
| MAP.244 | The maps and pages use the atmosphere colour where they showed the planet colour | none | done, PR #2805 |
| MAP.245 | The wheel zoom's remaining parts: the column-density ray fallback, the clearance from the nearest pickable thing and the half-way double click | none | done, PR #2103 |
| MAP.246 | A loose group of stars far above the disc on a fresh galaxy cannot be reached by zoom or navigation and cannot be selected (bug) | none | folded into MAP.243 (Bug Hunt reproduced it on Boss's seed, 2026-10-17, 4:30 PM EDT as the lane reported) |
| MAP.247 | The wheel zoom's column-density ray fallback: where the cursor ray hits nothing pickable, the point is the first sample where the integrated column density passes a threshold | none | done, PR #2229 |
| MAP.248 | The maps and pages follow the plan configuration: with the halo or the satellite galaxies off, nothing is drawn, picked or offered beyond the configured boundaries | none | open |
| MAP.249 | The Galaxy Map is laggy and slow, and changing zoom level slogs the whole page (bug) | none | done, PR #3420 |
| MAP.250 | When a map chooses which stars to show, halo and satellite-galaxy stars are the lowest priority and are always cut first, before anything else | none | done, PR #2155 |
| MAP.251 | When a map has to drop stars or objects, drop them evenly across the viewing space and keep the most massive and brightest of the galaxy last (bug) | none | done, PR #2375 |
| MAP.252 | Viewing only the filled sectors does not dim the phenomena (bug) | none | done, PR #2252 |
| MAP.253 | Map and scene read the parent chain: systemscene, body_positions, the browser twin orbitpositions.js and the systemmap branches drop the three origin conventions | none | open |
| MAP.254 | One shared info box: selecting anything on any view opens the same box, with a View button that opens the item's own page | none | done, PR #2514 |
| MAP.255 | The browser twin orbitpositions.js draws a wide pair as a circle: move it onto the stored orbit tree (bug) | none | done, PR #4015 |
| MAP.256 | The map shows the information box twice when an object is selected: once in the window and once to its right (bug) | none | done, PR #2852 |
| MAP.257 | Infinite zoom is still clunky: the zoom zones and segments other than sectors get in the way (bug) | none | done (retired in the TODO docs pass of 2026-11-29) |
| MAP.258 | N1: the sector-block ladder above 243 sectors and drillChildren in JavaScript | none | done, PR #2896 |
| MAP.259 | N2: node aggregates for the pre-placed bright stars and scattered phenomena | none | done, PR #2937 |
| MAP.260 | N3: node read and cache: GET /galaxy/nodes, the node cache, the change feed and the warm-up | none | done, PR #2937 |
| MAP.261 | N4: the node cut on the page: galaxynodecut.js replaces the tile cut | none | done, PR #3070 |
| MAP.262 | N5: retire the cube tiles | none | done, PR #3070 |
| MAP.263 | S1: the camera is the only state: stages follow the camera, with no gesture gate, preset flights, per-stage zoom range or pan clamp | none | done, PR #2888 |
| MAP.264 | S2: nothing is clipped when you zoom: drop setWedgeClip and markClippedStars | none | done, PR #2903 |
| MAP.265 | S3: cells are a tool, not a display stage: the hover and selected sector outline, an optional grid tool and a closed-form pick | none | done, PR #2941 |
| MAP.266 | S4: the unresolved glow: a soft light drawn from the node aggregates, switchable in the layers menu | none | done, PR #3088 |
| MAP.267 | S5: one star buffer in relative-to-eye pairs, filled node by node (MAP.240 folded in) | none | done, PR #3114 |
| MAP.268 | S6: labels and selection on the cut: MAP.229 to MAP.233 on the projected-size query, selection by object ID across scales | none | done, PR #2980 |
| MAP.269 | Stars on the maps do not glow: a star further than about 3 sectors is a 1.5 px point with no halo and a mostly white core (bug) | none | done, PR #5500 |
| MAP.270 | Far stars on the maps: use the blackbody colour and a luminosity halo (bug) | none | done, PR #2838 |
| MAP.271 | The bodylook record: the server builds one data-look record per body from stored columns | none | done, PR #2789 |
| MAP.272 | Shared body painter module: seeded noise, texture cache, paint queue and size tiers | none | done, PR #2789 |
| MAP.273 | Ocean, land and ice painter on stored data: sea level from the ocean fraction, caps from temperature, land hues from temperature and class family, with an estimate line in the info panel | none | done, PR #2789 |
| MAP.274 | Land colour from the bulk composition: oxidation and rock type | none | done, PR #4543 |
| MAP.275 | Gas and ice giant painter: bands, storms and thermal glow from rotation, temperature and the atmosphere colour, rings with resonance gaps from the moons | none | done, PR #4892 |
| MAP.276 | Star painter: blackbody colour shared with star_spectrum, class texture, spots and glow | none | done, PR #2793 |
| MAP.277 | Atmosphere glow from pressure and composition, and the day and night terminator | none | done, PR #4515 |
| MAP.278 | Phenomena painted from classes: nebula tints, remnant shells by age, asteroid field grains, black hole and pulsar geometry, rogue planet and comet with today's data | none | done, PR #2798 |
| MAP.279 | Small bodies: lumpy meshes for moons and asteroids under about 400 km, from the stored shape | none | done, PR #4572 |
| MAP.280 | Cloud layer, terminator and cover on solid worlds; cloud-deck worlds paint the deck as the surface | none | open |
| MAP.281 | Giant chemistry bands once the band strengths exist | none | open |
| MAP.282 | Life tint: the pigment colour of the life chemistry, faint, on worlds rated Yellow or better; life that is not green mixes in the colour of its own evolutionary chemistry | none | open |
| MAP.283 | Comet colour from the coma species | none | open |
| MAP.284 | Night-side thermal glow on hot worlds, with no city lights until 9.2 | none | open |
| MAP.285 | Close-up tier: fragment-shader detail over about 500 px, shared with the sky view | none | open |
| MAP.286 | Supernova remnant shells drawn by age on the maps | none | done, PR #3746 |
| MAP.287 | The 3D system view takes the body look record: systemscene.py still colours by class_color | none | done, PR #3130 |
| MAP.288 | Do away with the info panel at the side of the galaxy and sector views: the popup alone, in a map window that takes the full width | none | done, PR #2875 |
| MAP.289 | The warm-up count of warm sectors always reads one answer built, because /galaxy/profile is answered fresh on each warm run for addressed sectors (bug) | none | done, PR #3743 |
| MAP.290 | The System Map draws only the close pair of a triple or larger system, not a scene for each extra star | none | done, PR #3054 |
| MAP.291 | Galaxy view map window does not use the full page width or the page height (bug) | none | done, PR #3132 |
| MAP.292 | Galaxy Map scroll zoom gets stuck and never reaches a sector, a system or a star (bug) | none | done, PR #3104 |
| MAP.293 | Colour by Habitable worlds no longer fills any sector since MAP.267: the legend shows but the sectors keep their normal colour (bug) | none | done, PR #3167 |
| MAP.294 | The sector page map fails to compile its vertex shader at phone width: camHigh, starLow, camLow and viewRotation are undeclared (bug) | none | done, PR #3167 |
| MAP.295 | The system infobox on the map does not scale to the size of the map window (bug) | none | done, PR #3299 |
| MAP.296 | The system infobox on the map lists the nearest systems under the location, each name a link (bug) | none | done, PR #3299 |
| MAP.297 | Remove the sector boxes from the maps: clicking goes to a location, never to a sector block (bug) | none | done, PR #3284 |
| MAP.298 | Every visible item that has room for a name gets a name, and the name is clickable to fly to that location (bug) | none | done, PR #3316 |
| MAP.299 | In a dense area no name overlaps another and each keeps a buffer; when names must be cut, the lower mass or brightness goes (bug) | none | done, PR #3754 |
| MAP.300 | Zoom reaches far enough in to single out one item in even a dense cluster (bug) | none | done, PR #3751 |
| MAP.301 | Scroll zoom heads for the most populated layer in front of the zoom direction so it does not fly past it (bug) | none | done, PR #3756 |
| MAP.302 | At sector-level zoom every kind of item appears: comets, rogue planets and the rest, not only stars (bug) | none | done, PR #3945 |
| MAP.303 | Stars with a habitable world (Yellow and above) are labelled with an icon on the map (bug) | none | done, PR #3496 |
| MAP.304 | Any object or icon on the map can be clicked: a single click selects it and shows its infobox in the map window, a double-click flies to it (bug) | none | done, PR #3284 |
| MAP.305 | Systems of possible interest carry one generic point-of-interest mark; a click lists what the points of interest are, and in dense areas one mark stands for many (bug) | none | done, PR #3494 |
| MAP.306 | The map menu filters points of interest by kind, so habitable worlds, gas giants and other kinds can be pulled forward (bug) | none | done, PR #3501 |
| MAP.307 | Stations and facilities become points of interest: interest reasons for the map mark and its menu filter | none | open |
| MAP.308 | A planet with moons has its own system map: the lunar orbits, the planet drawn from its rendered look at the moons' scale, and the atmosphere glow in the viewing space (bug) | none | done, PR #3327 |
| MAP.309 | Star map filter for trade routes: draw the routes (all, or by polity, length or hop count) as paths on the Galaxy Map | none | open |
| MAP.310 | Routes away from a selected object: select a system, spaceport or world on the star map and show only the trade routes leaving it | none | open |
| MAP.311 | Map markers and a menu filter for worlds with life, with sentient life and with a civilization, beside the habitable-world markers | none | done, PR #3562 |
| MAP.312 | Resource locations become points of interest: interest reasons for valuable asteroid belts and fields, icy bodies and giants, each with its own row in the map menu filter | none | open |
| MAP.313 | Galaxy Map resource richness layer: a heat map of the resource score by sector, by resource kind, with the richest sectors listed | none | open |
| MAP.314 | Galaxy Map labels the charted regions by zoom: the family word with Reach at 81 and 243, the Region name at 27 and 9, the corner or infobox below that (regions chain, step 3) | none | done, PR #3432 |
| MAP.315 | The map infobox shows the region and its parent: "Region: Vang Zarh (in Vang Reach)", each a link that flies the camera to the block (regions chain, step 4) | none | done, PR #3403 |
| MAP.316 | Regions are the nodes of the galactic-level map: a soft sphere with its name, coloured by share charted, replacing the sector boxes there, and a sortable charted-regions list (regions chain, step 3a) | none | done, PR #3445 |
| MAP.317 | Domain-sliced label budget: a share for inhabited places, uninhabited bodies, stars, nebulae and regions, and only drawn markers are labelled (regions chain, step 3c) | none | done, PR #3395 |
| MAP.318 | Population is a metric slot: the inhabited slice and the charted-regions list read a body's population once it is stored, and rank habitable worlds by habitability score until then (regions chain, step 3d) | none | done, PR #3483 |
| MAP.319 | flyToFit: flying to a region, star system, planet system of moons or nebula places the camera so the target fills the window, with no sector boxes drawn (regions chain, step 3b) | none | done, PR #3406 |
| MAP.320 | Distinct vector point-of-interest icons: habitable world, uninhabitable world (brown or grey, not red), inhabited world (coloured by habitability score), gas giant, asteroid field, sector and region | none | done, PR #3415 |
| MAP.321 | Point-of-interest markers by level: a star carries its best world marker in the star views, the planet or moon carries its own marker at the system level, and regions show inhabited tokens | none | done, PR #3482 |
| MAP.322 | Inside the lowest-level region, the sectors shown and labelled are the most densely filled ones by total mass (regions chain, step 3e) | none | done, PR #3513 |
| MAP.323 | The legend on the Galaxy Map covers the scale text: stack them so the legend sits above the scale and they never overlap (bug) | none | done, PR #3331 |
| MAP.324 | The soft glow around stars on the Galaxy Map floods the view: at sector and sector-block zoom it makes big white blobs and haze that hide the stars, the black holes and the selection, so finding anything is nearly impossible (bug) | none | done, PR #3359 |
| MAP.325 | The Galaxy Map infobox is too dense for a readable font: a block card lists ten rows plus a help paragraph in tiny text, and it sits over the zoom controls (bug) | none | done, PR #3331 |
| MAP.326 | Zooming in from the Galaxy Map does not carry smoothly into the star system map: on no system could Boss zoom from the galaxy into the system view as one continuous move (bug) | none | done, PR #3345 |
| MAP.327 | Galactic view draws a locked wireframe round the current region with no dimming (the sector part, dimming and wall icons, is done in #3422) | none | done, PR #3445 |
| MAP.328 | Rendered objects slowly rotate on their axis in every view, and every star does the same wherever stars can be seen (not in the galactic views) | none | done, PR #3573 |
| MAP.329 | System Map stepping reaches systems across a sector's edge | none | done, PR #3789 |
| MAP.330 | Star glow halos grow huge when stars are blurred and cover most of the screen: fade the glow out strongly with halo size and cut it to zero long before that (bug) | none | done, PR #3454 |
| MAP.331 | The purple wireframe cube on the Galaxy Map has no legend entry or label, so nothing says it outlines the charted region (bug) | none | done, PR #3535 |
| MAP.332 | The Galaxy Map info card (Block 10 1 63 and similar) is cut off at the bottom, so its region line and buttons are hidden below the More row (bug) | none | done, PR #3533 |
| MAP.333 | Zoom redesign Z0: fly-tos are no longer clamped to the zone and do not snap back after a region flight; the slider shows absolute log distance over one global range and works in flights; plus, minus, slider and pinch cross levels like the wheel; the wheel never dead-ends (bug) | none | done, PR #3556 |
| MAP.334 | Zoom redesign Z1: one global zoom policy, with pace and clearance taken from the distance to the nearest thing; zoom floor 1e-10 pc (1e-12 pc after Z5) | none | done, PR #3569 |
| MAP.335 | Zoom redesign Z2: sector and system scenes are chosen from the camera position, with one new server read (generated sectors near a point); the window fetch stops being a display source | none | done, PR #3647 |
| MAP.336 | Zoom redesign Z3: one goTo(target) for every fly with the verb Go to, a find-a-place box, a vertical log ruler with named clickable stops, crumbs as Go to, and Up one level | none | done, PR #3778 |
| MAP.337 | Zoom redesign Z4: delete the stage code and stage URLs and rewrite the stage browser tests | none | done, PR #4423 |
| MAP.338 | Zoom redesign Z5: planet and moon frames, the camera as frame plus offset, automatic near and far planes, and the MAP.240 leftovers | none | done, PR #4444 |
| MAP.339 | Black holes: 237 of 240 drawn at a 10 pc zoom are far from the view; show them by a near-field rule (bug) | none | done, PR #3636 |
| MAP.340 | Black hole crowd badges: crowded black hole marks merge into one mark with a count badge and a click list (bug) | none | done, PR #3640 |
| MAP.341 | Markers outside an opened sector do not dim like the stars do (a MAP.327 gap) (bug) | none | done, PR #3652 |
| MAP.342 | Server stops listing the stellar black holes in nodes over 27 sectors (optional, low priority) | none | dropped (measured by Lane 13, 2026-10-29: saves under 15 KB gzipped once per view) |
| MAP.343 | Sector Map and System Map signs for the reasons to look (life, sentient life, civilization) and the chosen-class markers: body-level markers know only inhabited, gas giant, habitable, uninhabitable and belt | none | done, PR #3576 |
| MAP.344 | The civilization marker gains a technology band: filter and mark worlds by the technology level of their species | none | done, PR #3659 |
| MAP.345 | Map and search filters: a world filter for 'supports Class N' and 'has Class N' with a minimum score, from the life_class_scores index | none | done, PR #3829 |
| MAP.346 | Map browser tests fail on main since MAP.240 (#3605): the wheel moves the target off its line of sight, the window does not fill the page, the info popup does not scroll (bug) | none | done, PR #3639 |
| MAP.347 | Galaxy Map info popup redesign: it is hard to read and scrolls off the screen even on a maximized 1080p display (bug) | none | done, PR #3940 |
| MAP.348 | Galaxy Map hover preview: pointing at a place shows a small preview before the click | none | done, PR #3990 |
| MAP.349 | Galaxy Map panels: a Go to button on every container line (the region, the parent, each listed place)  | none | done, PR #4006 |
| MAP.350 | The Galaxy Map window fills the screen with only about 20 pixels of buffer at the top and bottom, so the whole window shows with no page scrolling (bug) | none | done, PR #3905 |
| MAP.351 | Galaxy Map reason per life class: a point-of-interest reason for each of the 15 life classes with map menu entries, backfilled for stored worlds | none | done, PR #3897 |
| MAP.352 | Back to a system in a different sector fails when pressed before the first Back has finished (bug) | none | done, PR #3946 |
| MAP.353 | Galaxy Map is always 95 percent of the window height, recomputed on every resize (follow-up to MAP.350) | none | done, PR #4139 |
| MAP.354 | Lagrange trojans T4: System Map icon at the centre of each Lagrange point that has objects, labelled with the host and point (for example Jupiter-L4); shares the geometry of the MAP.169 gravity layer | none | done (PR 7303, Lane 06, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| MAP.355 | The map on a sector page zooms out to the whole galaxy and pans into neighbouring sectors; limit it to the sector (zoom-out capped at 1.1 times the sector fit, pan kept inside the sector block) with the Show on Galaxy Map link at the top (bug) | none | done, PR #4279 |
| MAP.356 | The map legend covers too much of the map; make it a small corner of the map (bug) | none | done, PR #4393 |
| MAP.357 | Boss cannot reliably find and navigate from the galaxy down to filled and charted sectors and regions (bug) | none | done, PR #4393 |
| MAP.358 | The View system and Expand buttons of the sector info display cannot be seen or reached (bug) | none | done, PR #4393 |
| MAP.359 | The sector map and system map should match the size of the galaxy map for the browser window (bug) | none | done, PR #4393 |
| MAP.360 | Sector view highlights only the sector being viewed and zooms in as close as the window allows (bug) | none | done, PR #4393 |
| MAP.361 | Sector view shows every star system that fits when there is room, so it shows more of the sector than the galaxy view would | MAP.360 | done, PR #4393 |
| MAP.362 | Superbubbles are hidden on the map at load, with a Menu button to show them (bug) | none | done, PR #4393 |
| MAP.363 | Object page: draw the lumpy silhouette of an unrounded small body, as the System Map and the 3D system view do (bodyview.js) | none | done, PR #4594 |
| MAP.364 | Progress bar for each map level while its tiles load (Z0 to Z5) | none | done, PR #4820 |
| MAP.365 | Galaxy Map nebulae drawn as irregular wispy shapes from the galaxy's gas and star-forming density, tinting the map regions they cover, merged additively | none | done, PR #4844 |
| MAP.366 | Galaxy Map stars vanish in square, tile-shaped chunks while a neighbouring chunk at the same distance stays (bug) | none | done, PR #5227 |
| MAP.367 | Halve the cap on stars and other objects drawn on the Galaxy Map, except in Sector view where everything is shown | none | done, PR #4878 |
| MAP.368 | Black holes off by default on the Galaxy Map, still drawn as purple dots when turned on | none | done, PR #4858 |
| MAP.369 | Region labels still do not show as clickable points of interest that zoom into the charted region (bug) | none | done, PR #5239 |
| MAP.370 | Black hole dots must always draw with the stars; only the black hole POI marks are off by default (bug) | none | done, PR #4865 |
| MAP.371 | Plane view with stems A: a tilt preset and a grid plane through the focus on the Galaxy Map (one click to the galaxy midplane instead) | none | done, PR #4982 |
| MAP.372 | Plane view with stems B: stems from labelled, selected and near-focus objects down to their shadow on the grid plane | none | done, PR #4985 |
| MAP.373 | Plane view with stems C: a Menu toggle, a height-stretch control, and labels that give an object's spherical coordinates as an ordered triple | none | done, PR #4991 |
| MAP.374 | Later: a brightness-versus-temperature chart (Hertzsprung-Russell style) linked to the Galaxy Map by selection | none | open |
| MAP.375 | A linked side strip for height on the Galaxy Map: an optional panel with height on one axis and distance across, linked to the map so a pick in one rings the star in the other | none | done, PR #4973 |
| MAP.376 | Clicking a region family name on the Galaxy Map flies to a default window, not to the block: an 81-block family ends in a 9-block window at 71.6 pc (bug) | none | done, PR #4929 |
| MAP.377 | Black hole labels still show on the Galaxy Map: hide them by default with the black hole POI marks, keep the dots at their mass magnitudes (bug) | none | done, PR #4921 |
| MAP.378 | The Galaxy Map no longer shows the fixture galaxy's charted sectors in the browser tests: 11 to 12 fixture-map tests are red alone on main (zoom stuck near 2.5e-8, no sector label, no Fixture Maw or Fixture Eden marker) (bug) | none | done, PR #4954 |
| MAP.379 | Five camera and geometry fixture-map browser tests are red on main: block build extent, block lines at rest, edge-on bounds, one-wheel scroll, wheel view over the disc (bug) | none | done, PR #4954 |
| MAP.380 | The wheel does not come close enough to tell two stars under a tenth of a parsec apart (test red on main) (bug) | none | done, PR #4997 |
| MAP.381 | Sector Map: draw the globular clusters and label them by name or designation | none | done, PR #5344 |
| MAP.382 | The field cloud sprite on the Galaxy Map is on screen only 1 to 2 frames, about 3.7 s after the window opens, instead of staying while the clouds are in view (bug) | none | done, PR #5111 |
| MAP.383 | Decide first: the smooth galactic potential (GEN.115) already contains the mass of the stars that are generated as members, so the sector gravity grid must not add both | none | done, PR #5187 |
| MAP.384 | Gravity grid kernel (numba, parallel): pull, potential and the six tidal components for P points against M point masses, with Plummer softening | none | done, PR #5207 |
| MAP.385 | Gravity grid interaction lists and the 0.5 pc hierarchy: cell mass and centre of mass per level, opening angle chosen to a pair budget | none | done, PR #5207 |
| MAP.386 | Gravity grid point mass per system: barycentre and total mass, planets and moons folded in, while the System Map keeps the bodies | none | done, PR #5227 |
| MAP.387 | Gravity grid cache and stamps: a grid cache keyed by the source stamp in the near region and per-cell stamps in the far field | none | done, PR #5227 |
| MAP.388 | Headline of 8.8: deep sky objects, shown on the maps and reachable by flight: clusters, satellites, nebula windows and every rare star and phenomenon | none | open |
| MAP.389 | Borders on the maps: hard lines on the Sector and System Maps where two owners meet, a soft haze on the Galaxy Map, and a reserved hatch style for contested systems, drawn from the stored owners and cached by the territory epoch | none | open |
| MAP.390 | Past borders: the Territories layer gets a time control that shows the borders at any stored epoch, from the history rows the step writes | none | open |
| MAP.391 | The ship page shows the territories crossed: a read of the owners along a vessel's track (borders block nothing) | none | open |
| MAP.392 | Weird spheres and circle markers still drawn for nebulae (bug) | none | done, PR #5245 |
| MAP.393 | Chart View fixes: steady coordinate labels, fixed isometric tilt, wedge focus buttons, one Chart View menu group, Charted regions on by default | none | done, PR #5223 |
| MAP.394 | Map info panel: selecting an object on the Galaxy, Sector or System Map opens its Sensor view in the info panel | none | open |
| MAP.395 | Sensor pictures for the kinds with none: belt as a grain field, comet nucleus with coma and tail, rogue planet as a cold world with internal heat | none | open |
| MAP.396 | Sensor pictures for systems and for sectors, regions, galaxies and clusters: a top-down orrery plate and a star-field and gas patch from stored counts | none | open |
| MAP.397 | Some View menu options show only the word "Forward" and cannot be clicked (bug) | none | done, PR #5260 |
| MAP.398 | test_a_charted_region_with_an_inhabited_world_carries_an_inhabited_token_that_opens_its_card fails on main: an extra marker-region token for Zarh Region (bug) | none | done, PR #5256 |
| MAP.399 | Uncharted placeholder sectors in the Sectors list are named from their Object ID, say they are uncharted and name their region, and show no density (bug) | none | done, PR #5379 |
| MAP.400 | The Object index reads only per-sector tables, so the nebula field (109,811 clouds) and the scattered black holes, remnants, magnetars and hypervelocity stars (9.7 million rows) are missing from search, lists, Nearby and the kind table (bug) | none | done, PR #5383 |
| MAP.401 | An uncharted sector has an info page showing what is placed in it, with a link to each object's page | MAP.399 | done, PR #5400 |
| NAV.1 | Courses in "bearing mark mark" on nested frames | 28 (2026-09-30 18:14Z); 33 (2026-09-30 18:39Z to 2026-10-01 02:57Z) | done in 7.14.0, PR #130 (see note 4) |
| NAV.2 | Warp and fold speeds | 29 (2026-09-30 18:14Z); 34 (2026-09-30 18:39Z to 21:54Z) | done in 7.8.0, PR #121 |
| NAV.3 | One shared picker for the Galaxy, Sector and System displays | none | done, PR #724 |
| NAV.4 | Save a course | none | done earlier (PR 5084 (save a course); found in Lane 07's stale sweep, 11-16) |
| NAV.5 | Show a course on the Galaxy Map | none | done, PR #5182 |
| NAV.6 | Courses that steer clear of gravity wells | none | done, PR #5500 |
| NAV.7 | One reference for every object, with its parents | none | done, PR #688 |
| NAV.8 | Pages and anchors for stars, planets, moons and belts | none | done, PR #1095 |
| NAV.9 | Search and locate return references for every kind | none | done, PR #1139 |
| NAV.10 | Routing that scales past a few thousand systems | none | done, PR #814 |
| NAV.11 | Travel times for the system-to-system route too | none | done, PR #1099 |
| NAV.12 | No maximum hop length: a route always reaches the nearest star it can, across any number of sectors | none | done, PR #841 |
| NAV.13 | A picker module: select, step out, step in, step sideways | none | done, PR #564 |
| NAV.14 | One breadcrumb for every level | none | done, PR #571 |
| NAV.15 | Pick mode everywhere | none | done, PR #566 |
| NAV.16 | NAV endpoints can be any object | none | done, PR #697 |
| NAV.17 | A saved course record with both forms | none | done, PR #2553 |
| NAV.18 | Saved courses list: open, rename, delete and the Direct/Route switch, over the saved-list store | none | done, PR #5084 |
| NAV.19 | Saved courses in the account (after USR.7) | none | open |
| NAV.20 | Draw the direct line and the route apart | none | done, PR #711 |
| NAV.21 | Fit the view to the whole course | none | done, PR #5091 |
| NAV.22 | Courses inside a sector and a system | none | done, PR #5182 |
| NAV.23 | Open a saved course on the map | none | done, PR #5091 |
| NAV.24 | A keep-out radius for every kind of object | none | done, PR #719 |
| NAV.25 | Find the obstacles along a path | none | done, PR #5144 |
| NAV.26 | Bend the path around keep-out spheres | none | done, PR #5143 |
| NAV.27 | Moving bodies inside a system | none | done, PR #5131 |
| NAV.28 | Show and save the adjusted course | none | done, PR #5082 |
| NAV.29 | Replace "Nav from here" and "Nav to here" with "Start Here" and "End Here" while picking (bug) | none | done, PR #615 |
| NAV.30 | Hide "View phenomenon" and "View system" links while picking a course (bug) | none | done, PR #351 |
| NAV.31 | Galaxy wedges don't highlight on the navigation screens (bug) | none | done, PR #399 |
| NAV.32 | Every Galaxy and Sector Map control works on the navigation screens (bug) | none | done, PR #631 |
| NAV.33 | After picking one end of a course, stay at that zoom level (bug) | none | done, PR #615 |
| NAV.34 | Courses between separately generated areas find no route: the route graph splits into islands (bug) | none | done, PR #427 |
| NAV.35 | Mark jumps through unknown space in the route | none | merged into NAV.12 (the per-hop flag), PR #346 |
| NAV.36 | Unknown-space jumps drawn red and glowing | none | done, PR #5018 |
| NAV.37 | An optional ship range for routes (open question) | none | dropped: conflicts with NAV.12 (a route always reaches the nearest star), PR #346 |
| NAV.38 | Every sector a straight line passes through | none | done, PR #357 |
| NAV.39 | Saved courses remember their unknown-space jumps and check them again | none | done, PR #5182 |
| NAV.40 | Bookmarks can't be used to find the start or destination once a course pick has begun (bug) | none | done, PR #399 |
| NAV.41 | The NAV page's course map is too small to read (bug) | none | done, PR #457 |
| NAV.42 | Each route stop shows the course and distance to the next stop | none | done, PR #1153 |
| NAV.43 | Find everything within a distance of a place: the query and the API | none | done, PR #804 |
| NAV.44 | A "What's nearby" page: pick a place, enter a distance in parsecs, list what is there | none | done, PR #804 |
| NAV.45 | "What's within N pc" from the Galaxy Map and Sector Map | none | done, PR #2001 |
| NAV.46 | The NAV picker can't click galaxy wedges to zoom in (bug) | none | closed, already fixed; covered by a browser test (#568) |
| NAV.47 | Unknown-space jumps stop at scattered stars, black holes, neutron stars and quasars | none | done, PR #1389 |
| NAV.48 | Offer to generate the uncharted sectors that block a course | none | done, PR #1195 |
| NAV.49 | Waypoints: pick objects in Star select mode and plot a course through them, kept on the map until cleared | none | done, PR #5109 |
| NAV.50 | Pick any object down to a moon as a NAV endpoint | none | done, PR #724 |
| NAV.51 | Courses route around asteroid fields | none | done, PR #5131 |
| NAV.52 | Port `join_islands` and the k-d tree to cKDTree | none | done, PR #1172 |
| NAV.53 | A `cells_touching_sphere` helper, and pad `store.sectors_reached_by` by one edge (bug) | none | done, PR #843 |
| NAV.54 | One keep-out table for every kind of object: fields, supermassive holes and quasars, moons, stars in their own system, nebulae and remnants | none | done, PR #5066 |
| NAV.55 | A tuning block for the keep-out knobs | none | merged into NAV.54 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| NAV.56 | Census of overlapping keep-out spheres in a generated galaxy | none | done earlier (PR 5068 (census_keep_out_overlap.py); found in Lane 07's stale sweep, 11-16) |
| NAV.57 | The Intergalactic Frame in navigation-frames.md and `navigation.py` | none | open |
| NAV.58 | Edit a course: add, remove, reorder and drag its waypoints, then save the edit | none | done, PR #5118 |
| NAV.59 | Headline of 8.5: courses that bend around gravity wells, with waypoints, editable and saved courses | none | open |
| NAV.60 | What is nearby reads by the cell key: one statement for every kind, including objects with no sector and unbuilt scatter rows | none | done, PR #1977 |
| NAV.61 | Nearest-first by a radius ladder, and a dense-core guard with an early-stop count | none | done, PR #3685 |
| NAV.62 | Gravity of the stars and objects a cell leaves out: work out how a course and the orbital update account for the unresolved mass, derived from the density model | none | done, PR #5137 |
| NAV.63 | Find the nearest trade route: by spaceport, and by where someone could put themselves in the path of a route | none | open |
| NAV.64 | Find the nearest resource location from a position or along a course, by resource kind and minimum score | none | open |
| NAV.65 | Schematic route map part 1: the graph around a route: route.graph in nav_between and /api/nav, with each stop's neighbours up to a cap | none | done, PR #4995 |
| NAV.66 | Schematic route map part 2: the ribbon layout module: hops and branches to positions, log-compressed spacing, wrapping for narrow panels | none | done, PR #4996 |
| NAV.67 | Schematic route map part 3: the course diagram on the NAV page: an SVG ribbon with a glyph per stop kind, hop length and course labels, red unknown-space hops | none | done, PR #5006 |
| NAV.68 | Schematic route map part 4: neighbour branches around each stop: faint capped stubs by the relative neighbourhood rule, with 'and N more' | none | done, PR #5013 |
| NAV.69 | Schematic route map part 5: linked selection between the course diagram and the Galaxy Map | none | done, PR #5015 |
| NAV.70 | Schematic route map part 6 (optional): a distance-keeping layout (layout L2) for the neighbourhood, if the ribbon is judged too plain | none | open |
| NAV.71 | Schematic route map part 7: many routes as lines through hubs (trade routes), with the octilinear look (layout L3) | none | open |
| NAV.72 | Schematic route map part 8: hops that cross a keep-out sphere drawn bent or flagged | none | done, PR #5076 |
| NAV.73 | Galaxy-scope route positions are not in the galaxy frame: a routed system sits up to 4.5 light-years from where it is stored (bug) | none | done, PR #5009 |
| NAV.74 | A pure function for the expected number of unresolved stars a course segment crosses, with a cheap miss test outside the capped core | none | done, PR #5142 |
| NAV.75 | The adjusted course says how many unresolved stars it passes through: the course, the API and the Navigation page | none | done, PR #5142 |
| NAV.76 | A dense-core scale test for course avoidance: a course through the capped core stays within its time budget | none | done, PR #5142 |
| NAV.77 | vessel_position(vessel, t): the position of a vessel at any galaxy time from its stored course, departure time and speed, agreeing with the course planner's travel times to the second | none | open |
| NAV.78 | (bug) Adjusted-course test fields | none | done (PR 7423) |
| NAV.79 | (bug) The nearby list raised KeyError on trojan regions | none | done (PR 7488) |
| NAV.80 | (bug) resolve_object KeyError on trojan regions | none | done (PR 7493) |
| NAV.81 | (bug) Unplaced remnant cores had no page | none | done (PR 7516) |
| NAV.82 | (bug) The course diagram's warnings and legend | none | open (unassigned, was bug hunt) |
| NAV.83 | (bug) The NAV page takes a phenomenon's printed id | none | open (unassigned, was bug hunt) |
| NAV.84 | (bug) The children tree omits node-parented planets and belts and planet-parented trojan regions | none | open (unassigned, was bug hunt) |
| OPS.1 | Build the version number from the category counters (item 80's version-scheme questions) | none (split from 80 by the renumbering) | done in the version-from-todo-counters PR |
| OPS.2 | Apache OOM-killed on the production server | 1 (2026-09-24 01:32Z to 02:02Z) | done in 5.47.0, PR #72 |
| OPS.3 | PowerShell installers and macOS-safe bash scripts | 50 (2026-09-30 20:43Z to 2026-10-01 02:57Z) | done in 7.16.0, PR #125 (see note 4) |
| OPS.4 | Generate page jobs on native Windows | 54 (2026-09-30 20:48Z); 55 (2026-09-30 20:48Z to 22:12Z) | done in 7.9.2, PR #124 |
| OPS.5 | Install and update check the log locations and say how to fix them | none | done, PR #288 |
| OPS.6 | Admin scripts accept impossible `--mysql-port` values (bug) | none | done, PR #457 |
| OPS.7 | Update asks to fill a wiped database with population data (bug) | none | done, PR #457 |
| OPS.8 | Update reloads Apache itself when run as root | none | done, PR #808 |
| OPS.9 | Multi-line messages lose their prefix in the debug log (bug) | none | done, PR #448 |
| OPS.10 | The galaxy seed and version at the top of every generation log | none | done, PR #391 |
| OPS.11 | Define "the same galaxy" and which versions stay reproducible | none | done, PR #362 (docs/design/generation/reproducible-galaxies.md) |
| OPS.12 | `generate.py reproduce`: a version and a seed rebuild a galaxy and check it | none | dropped (Boss, 2026-10-09 20:42Z) |
| OPS.13 | Every update records the version key, keeping the last 10 | none | done, PR #810 |
| OPS.14 | A warning when the running version key differs from the galaxy's | none | done, PR #876 |
| OPS.15 | Each update says whether it changes generated output | none | done, PR #3015 |
| OPS.16 | A daily maintenance script for Linux and macOS, with its lock helper | none | open (8.9, with the OPS.55 backup chain; restored to TODO.md 2026-12-23) |
| OPS.17 | Install and update set up the daily maintenance schedule | none | open (8.9, with the OPS.55 backup chain; restored to TODO.md 2026-12-23) |
| OPS.18 | Settings JSON backups kept in 18 slots: 7 daily, 4 weekly, 6 monthly, 1 yearly | none | dropped (Boss, 2026-10-09 20:42Z) |
| OPS.19 | The Generate jobs folder is /var/lib/planetgen while the checkout is /var/lib/planetGen (bug) | none | done, PR #525 |
| OPS.20 | Move the code base from zero dependencies to third-party open-source libraries | none | done, PR #767 |
| OPS.21 | Pinned third-party dependencies and a Redis server in install, update and CI | none | done, PR #437 |
| OPS.22 | Reorganize the code into importable Python packages with shared utility libraries | none | done, PR #473 |
| OPS.23 | A package layout plan for the reorganization | none | done, PR #435 |
| OPS.24 | Move the code into the new package layout, one package per PR | none | done, PR #473 |
| OPS.25 | Update tries to drop bright_star_blocks, a table that no longer exists (bug) | none | done, PR #442 |
| OPS.26 | Installer mixes apt's NumPy-1 builds (astropy, erfa, scikit-image) with pip's NumPy 2, so the requirements probe fails (bug) | none | done, PR #467 |
| OPS.27 | The Windows installer and docs point at Redis in WSL, not Memurai | none | done, PR #475 |
| OPS.28 | Generator epoch and battery digest: say whether two checkouts generate the same galaxy | none | done, PR #2654 |
| OPS.29 | Update reload: cover the gunicorn units and non-Apache hosts, and say what a reload aborts | none | done, PR #3192 |
| OPS.30 | A lock helper for the maintenance run | none | merged into OPS.16 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| OPS.31 | Lint every example plist, XML and service file in CI | none | done, PR #1715 |
| OPS.32 | `examples/macos/org.planetgen.update.plist` is not well-formed XML, so the update daemon silently fails to install (bug) | none | done, PR #865 |
| OPS.33 | `.gitattributes` has no LF pins for the lock files and word list, so hashes differ between a Windows and a Linux checkout (bug) | none | done, PR #843 |
| OPS.34 | Windows Redis in WSL: fix the keep-alive advice and add a Start-RedisInWsl remedy | none | done, PR #981 |
| OPS.35 | A vendored-version lock file for the static libraries | none | done, PR #2990 |
| OPS.36 | Space and size checks measure the boot drive, not the drive holding the database (bug) | none | done, PR #868 |
| OPS.37 | A Generator version number: one sequential integer, shown in admin and the API | none | done, PR #2950 |
| OPS.38 | Two Redis dump files (dump.rdb and src/dump.rdb) are committed to main and should be removed and git-ignored (bug) | none | done, PR #967 |
| OPS.39 | Remove Windows support; keep only a simple docs/deployment/WINDOWS.md | none | done, PR #981 |
| OPS.40 | update.sh step 8 fails: setup-debug-log.sh loads the deleted util/appconfig.py (bug) | none | done, PR #989 |
| OPS.41 | Put the site in an "updating" state while update.sh runs long database migrations | none | done, PR #1780 |
| OPS.42 | Install numba: Python 3.12 minimum, numba required, and the web app never imports its compiled code | none | done, PR #1291 |
| OPS.43 | A fresh install gets markdown 3.11.1, which removes a pattern the page renderer names, and 74 tests fail (bug) | none | done, PR #1307 |
| OPS.44 | The docs site build (GitHub Pages, Jekyll) fails on every release commit and nothing in our tests would have caught it (bug) | none | done, PR #1307 |
| OPS.45 | Install planetGen into its own virtual environment and clear the packages out of the system Python | none | done, PR #1333 |
| OPS.46 | Make the installer check the Apache mod_wsgi venv rules: venv root, process group, Apache user access, matching Python | none | done, PR #1359 |
| OPS.47 | update.sh stops at the database migrate step in the venv: cryptography is missing from the requirements (bug) | none | done, PR #1346 |
| OPS.48 | Redis server settings: a documented example config and an update.sh warning (append-only file, noeviction, memory limit, loopback) | none | done, PR #1395 |
| OPS.49 | update.sh stops at the database migrate step with 'NoneType' object has no attribute 'is_auth_switch_request' (bug) | none | done, PR #1387 |
| OPS.50 | Keep the pymysql login workaround and make it compatible with the upstream fix | none | done, PR #1425 |
| OPS.51 | The maintenance-mode flag file cannot be written by the web user on the server, so maintenance mode fails with a PermissionError (bug) | none | done, PR #1741 |
| OPS.52 | Everything under the planetGen install is owned by www-data:www-data, and the example Apache2 config restricts directories | none | done, PR #1711 |
| OPS.53 | Before it changes anything, update.sh lists running and queued work and stops unless the operator agrees to cancel it, then nothing else can start until the update ends | none | done, PR #1781 |
| OPS.54 | The orbital update refuses to run while an update is running, with tests | none | done, PR #1782 |
| OPS.55 | Nightly full backup: a backup step in the daily maintenance run that takes every part into one archive, with a schedule setting and a nightly retention setting | none | open |
| OPS.56 | The generator epoch counter and the PR rule that enforces it | none | done, PR #1877 |
| OPS.57 | generator_battery_digest(): a database-free digest over 6 to 8 canned cases | none | done, PR #2628 |
| OPS.58 | The version history row and the galaxy's internal record carry the epoch, the battery digest and the environment | none | done, PR #2654 |
| OPS.59 | `generate galaxy --shell 0` does not stop on SIGTERM: the busy `worker --burst` child keeps running and the parent is left a zombie (bug) | none | done, PR #2124 |
| OPS.60 | The admin commands that did two things by flag: `lockouts` lists or lifts, `version_history --list` repeats `planetgen versions` | none | done, PR #2227 |
| OPS.61 | Remove the one-off tools `cli.render_parity` and `cli.dedupe`: they check and fix a schema and a naming rule that migrated long ago | none | done, PR #2227 |
| OPS.62 | The cloud environment setup script fails at its verify step because it imports `markdown`, which nothing uses (bug) | none | done, PR #3094 |
| OPS.63 | The setup script works on Ubuntu 24.04 and 26.04 LTS | none | done, PR #2712 |
| OPS.64 | The version code carries the database schema, generator epoch and API versions as well | none | done (PR 7315, Lane 13, merged 9:45 PM EST 11-19, early from 8.2: the stamp writes 8.0.4653+db268.gen150.api14) |
| OPS.65 | Debug mode wrote almost nothing to stdout: planetgen system --debug printed 3 lines because the generation runs in queue workers whose stdout is /dev/null (bug) | none | done, PR #2723 |
| OPS.66 | Remove the unused older executor in src/planetgen/queue/work.py: RQExecutor, _rq_task and the --debug FILE worker plumbing | none | done, PR #3093 |
| OPS.67 | Detached helpers (the background planetgen warm a run starts, an auto-started worker's own lifecycle) write the debug log file only: decide whether they relay to stdout | none | done, PR #3093 |
| OPS.68 | update.sh looked hung on a big data set download: no progress and no stall check (bug) | none | done, PR #2786 |
| OPS.69 | Remove all wiki functionality: the upload and download code, the wikitext renderer, the wiki routes, UI, settings and columns; the export to Markdown stays | none | done, PR #2963 |
| OPS.70 | Gate resumes after a restart, and a lane-start health check runs before every gate | none | done, PR #3192 |
| OPS.71 | Epoch and migration numbers are allocated by a script during the merge rebase, never renumbered by hand | none | done, PR #3695 |
| OPS.72 | Delete the dead tuning knobs and uncalled helpers the unused-values audit found (G7) | none | done, PR #3938 |
| OPS.73 | Delete the dead tuning knobs (HABITABLE_ZONE_BUFFER_AU, ROUND_RADIUS_KM, RADIUS_KM_SCIENTIFIC_NOTATION_THRESHOLD, STELLAR_PROTO_HELIUM_OFFSET_DEX, MAX_FLAVOR_PLANET, NAV_COURSE_DECIMAL_PLACES, STELLAR_U_TH_UNCERTAINTY) (G7, step 1) | none | done, PR #3938 |
| OPS.74 | Delete the uncalled helpers (class_allowed_in_zone, build_sector_configs, shell_chunks, draw_mass, mantle_mass_kg, build_nodes, get_galaxy_phenomena, register_card_renderer, read_config, settings_hash, mass_limit_argv) (G7, step 2) | none | done, PR #3938 |
| OPS.75 | update.sh ends with "the update failed at step 9/9, checking that the web app imports" when the import check passed and the real failure is the health check after the Apache reload; the site stays closed with a wrong reason (bug) | none | done, PR #3363 |
| OPS.76 | update.sh warns "uncommitted local changes in /var/lib/planetGen -- these will be overwritten: ?? state/" on every update although state/ is expected (bug) | none | done, PR #3363 |
| OPS.77 | update.sh ends with the site closed because its final /api/health check gets a 403 (a reemergence of OPS.75) (bug) | none | done, PR #3525 |
| OPS.78 | update.sh leaves the migrated site closed when the /api/health probe fails after a clean reload (127.0.0.1 answers 403, the site address answers HTTP 000) (bug) | none | done, PR #4256 |
| OPS.79 | Web app stops booting when a downloaded dataset is missing: update.sh took 52 minutes in stage 3 with the new code already serving and every page returned 500 (DataMissing mamajek_dwarf_sequence) (bug) | none | done, PR #4258 |
| OPS.80 | Every page of the live site hung (even a 404): the page freshness check built the whole galaxy shape, which takes minutes per web process and passes the 60 second daemon limit, so the daemon was killed in a loop (same hal incident as OPS.78 and OPS.79) (bug) | none | done, PR #4284 |
| OPS.81 | The Galaxy Map first load after a restart is slow: the web process works out the mean system mass of every stored cluster age on its first request (follow-up to OPS.80); update.sh should work it out once and store it for the web app (bug) | none | done, PR #4287 |
| OPS.82 | update.sh reloads the site and probes /api/health before the caches are warm, so the first requests after an update are slow or fail; run the cache warm-up in the foreground before the reload and let the probe wait after it (bug) | none | done, PR #4297 |
| OPS.83 | update.sh waits on the whole cache warm-up before the reload; start it in the background once the code, database, permissions and Redis are ready, wait only for its opening phase (at most 20 minutes), then reload Apache, wait 10 seconds and check health (bug) | none | done, PR #4300 |
| OPS.84 | update.sh says what every wait is for and for how long, the cluster-mass step shows a progress bar, and there are pauses of 5 seconds before and 10 seconds after the reload | none | done, PR #4303 |
| OPS.85 | update.sh is silent while it records the version key after the migration, so it looks hung (bug) | none | done, PR #4658 |
| OPS.86 | The update uses the API address from config.json and never tries localhost unless that is the configured address (bug) | none | done, PR #4664 |
| OPS.87 | The update shows a progress bar while it records the version key | none | done, PR #4660 |
| OPS.88 | The update splits the cache warm-up around the Apache reload: the opening phase before it, the rest after it with the site up | none | done, PR #4669 |
| OPS.89 | The health API returns the reason for maintenance mode (bug) | none | done, PR #4670 |
| OPS.90 | The update warm-up fails on the Galaxy Map page with 302 while the site is held in maintenance mode (bug) | none | done, PR #4683 |
| OPS.91 | The site sets and keeps its own secret key when none is configured | none | done, PR #4685 |
| OPS.92 | The warm-up shows which chunk of how many it is on, with a timed progress bar on a terminal | none | done, PR #4687 |
| OPS.93 | Recording the version key is faster: the bright-star scatter case skips table bounds it never reads | none | done, PR #4688 |
| OPS.94 | update.sh's health check gave up after 20 s with HTTP 000 right after a reload on a real server: widen the window, say what curl saw, and ask again once workers are up (bug) | none | done, PR #4923 |
| OPS.95 | update.sh ends its full warm-up with timeout 1800 (30 minutes), which a first warm-up after a new epoch overruns: the run dies with a KeyboardInterrupt traceback at chunk 414 of 458 and nothing says why (bug) | none | done, PR #4934 |
| OPS.96 | warmup.log in the log folder, written by planetgen warm itself, local time with zone | none | done, PR #5207 |
| OPS.97 | Local time with its zone in every log form (the standard changes from UTC), including the activity log and its fail2ban filter | none | done, PR #5207 |
| OPS.98 | A time on every line of every script and command | none | done, PR #5322 |
| OPS.99 | Compact warm-up progress by time, and the progress bars back inside update.sh | none | done, PR #5324 |
| OPS.100 | A closing summary for update.sh and install.sh, with warnings repeated | none | done, PR #5322 |
| OPS.101 | Named logs for the unattended long jobs: tiles.log, orbits.log and update.log | none | done, PR #5326 |
| OPS.102 | Debug log: an area column in, the dead logger-name column out | none | done, PR #5328 |
| OPS.103 | One vocabulary (Stage, Part, Phase), one level and component table, enforced by a test | none | done, PR #5330 |
| OPS.104 | One logging module, part a: util/log.py is the only place a log line is made and written, with one record and one formatter set in local time with zone | none | done, PR #5202 |
| OPS.105 | One logging module, part b: the stragglers move onto it: the activity log, the queue run log, the direct logging.getLogger users and the log-line print calls | none | done, PR #5306 |
| OPS.106 | update.sh output no longer says how long a step takes: the "a few seconds", "5 seconds to a minute" and "a few minutes on a big galaxy" texts are removed | none | done, PR #5249 |
| OPS.107 | The warm-up progress bar and time left are accurate: units report progress inside a unit, so a sector, system or phenomenon unit moves the bar while it runs | none | done, PR #5249 |
| OPS.108 | A keypress skips the warm-up step of update.sh: the key is shown on screen, works on a terminal only, and without a terminal the warm-up is unchanged | none | done, PR #5249 |
| OPS.109 | The update.sh data set step lists the kept files by download URL (one "kept URL (n files)" line per URL) and says the folder they are stored in | none | done, PR #5249 |
| OPS.110 | install.sh and update.sh render every systemd unit from the checkout location and venv and install the maintenance timers automatically; the gunicorn unit stays manual | none | done, PR #5471 |
| OPS.111 | update.sh crashes with KeyError 'stages' in the update guard when Redis holds a run record with no stages (bug) | none | done, PR #5474 |
| OPS.112 | New galaxy jobs fail at stages 3 to 14 with numba "cannot cache function bright_ranges: no locator available" because the code tree is read-only to the service user since SEC.37 (bug) | none | done, PR #5477 |
| OPS.113 | update.sh fails when started by systemd (the Update button and the monthly timer) while warm-up or other jobs run: a systemd-started update cancels everything except generation and refuses only while generation runs (bug) | none | done, PR #5485 |
| OPS.114 | Warm-ups (update.sh, on-change, the nightly whole-map tiles build) exit cleanly with success and "galaxy is empty, nothing to warm up" when the database holds no galaxy, and update.sh says skipped, not failed (bug) | none | done, PR #5492 |
| OPS.115 | update.sh and set-permissions.sh warn about files that already exist on every update (config.json in both the checkout and the state folder): existing files are normal, so they are an info note, not a warning (bug) | none | done, PR #5562 and #5566 |
| OPS.116 | One error.log in the log folder that records every error and crash from everything (every logger, subprocess, killed worker, update.sh and warm-up stage, web and API error, uncaught exception), while each error still goes to its own log too | none | done, PR #5579 |
| OPS.117 | update.sh's warm-up part 2 failed with "run ... is running" because the epoch's warm-up had started the moment the update ended, and the phase lines gave the workers' seconds added up (5338 s for 9:39), a wrong chunk size and an out-of-memory guess for a SIGTERM (bug) | none | done, PR #5584 |
| OPS.118 | Find what sent SIGTERM to the work horse on unit 11 of Boss's warm-up (status 15): no code path in the program sends it, so it is outside the program or a manual stop (bug) | none | superseded (Lane 13, 5:14 AM EST 11-19: no RQ work horse remains; the engine records every killed attempt as lost with its signal and unit, launcher._outcome; memory kills covered by OPS.231 and OPS.249) |
| OPS.133 | scripts/train.py stamps each train epoch with the union of the stages its items declared, plus a fifth stage 'derived' for refills, and takes the epoch out of the map node-cache key (audit C7) | none | done (part 1 and the golden check with OPS.147 PR 7133; part 2 PR 7157 merged 10:27 PM EST 11-17: a fifth stage derived; the refill job and the map cache key are OPS.272 and MAP.431) |
| OPS.134 | Heartbeat part 1: the sky unit reports real progress and gets its own expected time (the bug behind the 11-08 full-galaxy failure) | none | done (Train 22 or earlier, 2026-11-11) |
| OPS.135 | Heartbeat part 2: each command records the longest gap between counter changes, so the stuck rule can use history | OPS.134 | done (Train 22 or earlier, 2026-11-11) |
| OPS.136 | Heartbeat part 3: the beat record, written from the horse every 10 s with the server clock, the work counter, the phase and a waiting_on tag | OPS.134 | done (Train 22 or earlier, 2026-11-11) |
| OPS.137 | Heartbeat part 4: the judge, one pure function from the beat record, history and a clock to a state (working, slow, waiting, quiet, looping, dead) | none | done (Train 22 or earlier, 2026-11-11) |
| OPS.138 | Heartbeat part 5: the stage follower runs the judge each poll, logs each state change once, and exposes the state to the admin API | OPS.136, OPS.137 | done (Train 22 or earlier, 2026-11-11) |
| OPS.139 | Heartbeat part 6: the admin Queue page shows each live unit's last beat age, counter, phase, rate and state badge | OPS.138 | done, PR #5967 (11-11) |
| OPS.140 | Heartbeat part 7: the stuck action: dump the stack, stop the unit, requeue once, then fail with the dump; the time limit becomes a backstop only | OPS.136, OPS.137, OPS.138 | done (Train 22 or earlier, 2026-11-11) |
| OPS.141 | Heartbeat part 8: the run-level stale rule is rebuilt on the unit states | OPS.137, OPS.138 | done (Train 22 or earlier, 2026-11-11) |
| OPS.142 | Heartbeat part 9: the same beat wrapper for the web job runner, the API jobs and the tile prefetch | OPS.136, OPS.137 | done (Train 22 or earlier, 2026-11-11) |
| OPS.143 | Heartbeat part 10: tests for every rule with a fake clock, and a full-galaxy trial on the lane machine | OPS.137, OPS.140, OPS.141 | superseded (Lane 13, 5:14 AM EST 11-19: fake-clock rule tests on main, test_heartbeat_rules, test_beat_judge, test_unit_beat, test_job_beat; the full-galaxy trial is OPS.247) |
| OPS.144 | Admin Queue page: a Resume run button, and a stored killed flag on the run record so the page knows when to show it | none | done (Train 22 or earlier, 2026-11-11) |
| OPS.145 | Heartbeat part 11: after a unit is restarted, the other tasks pause and the restarted unit runs alone until it completes | OPS.140 | done (Train 22 or earlier, 2026-11-11) |
| OPS.146 | Heartbeat part 12: a config setting runs any restarted job in debug mode with its own dedicated debug log file | OPS.140 | superseded (built as OPS.223, PR 6621; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.147 | Per-stage golden digests so a train's declared stages can be checked against what its golden moved | OPS.133 | done (PR 7133 merged 8:46 PM EST 11-17: the golden build writes one digest per stage; scripts/train.py stages compares them) |
| OPS.148 | Adaptive bulk worker limit: lower the workers when a job waits over 30 s for memory, raise them when memory is free, never below 1, log each change | none | done, PR #6147 |
| OPS.149 | Apply the adaptive worker limit to the maintenance lane (warm-ups) | OPS.148 | superseded (built as OPS.231, PR 7088; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.150 | Status page and admin line for the adaptive worker limit and its recent changes (Redis list planetgen:gate:adaptive:recent) | OPS.148 | superseded (built as OPS.233, PR 7064; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.151 | Tune the adaptive worker limit edges (30 s wait, 120 s, 75 percent memory) from Boss's full run log | OPS.148 | superseded (carried by OPS.249; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.152 | (bug) Galaxy job 20261111-223907-a86a goes quiet at Stage 17 of 19, 'Make the block light totals' | none | done, PRs #6261 (live logging) and #6262 (recount removed); the uncharted index is OPS.153 |
| OPS.153 | Uncharted-sector index of Stage 17 as per-shell-range units across all workers (it runs at about 10k rows/s in one process: about 40 h at 1.5 billion sectors) | OPS.152 | done, PR #6266 (one roll-up unit plus one index unit per run of about 300,000 cells) |
| OPS.154 | Stop writing placeholder rows for uncharted sectors: derive an empty cell from its address and the block-light parts table, so Stage 17 takes minutes instead of hours and the sectors table does not grow to about 600 GB | OPS.153 | done (PR 6402 with migration 0254; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.155 | Self-tuning step 1: job_profiles table in the control database and writers that record time, memory and CPU (peak and average) for every stage and part of every job, plus peak MB, seconds, items, MB per item and seconds per item for every finished unit of every job kind and size bucket (no readers; nothing changes in a run) | none | done, Ops train 1 PR #6305 (7:44 PM EST 11-12) |
| OPS.156 | Self-tuning step 2: the gate claim reads the job profile (95th percentile times a margin that shrinks with samples), with the typed figures as fallback | OPS.155 | done, Ops train 1 PR #6305 (7:44 PM EST 11-12) |
| OPS.157 | Self-tuning step 3: stage worker caps and the adaptive starting limit read the job profile | OPS.156 | done, Ops train 1 PR #6305 (7:44 PM EST 11-12) |
| OPS.158 | Self-tuning step 4: Queue page and admin display of typed and learned figures per job kind, with pin and clear | OPS.155 | done, Ops train 1 PR #6305 (7:44 PM EST 11-12) |
| PERF.260 | Per-stage cut-neutral golden test: a stage's output is byte-identical at two unit sizes, and only then may its split be tuned | none | done, PR #6317 (Lane 06, 6:55 PM EST 11-13) |
| PERF.261 | Self-tuning step 5: split targets from the job profile, one stage at a time behind PERF.260, starting with the Stage 17 uncharted index | PERF.260, OPS.161 | closed as obsolete (Lane 06, 11:45 PM EST 11-14): OPS.154 already removed the Stage 17 uncharted index from main, so there is nothing left to cut |
| PERF.262 | (bug) Warm lists stops the warm-up: /lists answers 504 because the uncharted class filter's COALESCE(subtype, '') makes the hypervelocity list walk the whole phenomenon_scatter table | none | done, PR #6360 |
| PERF.263 | The logged-in page polls /api/auth/me every 3 seconds; poll far less often or only on focus and on a 401 | none | done, PR #6632 (OPS.219, 60 s idle poll; closed 3:46 PM EST 11-15) |
| PERF.264 | The mass and luminosity scatter passes share the component sector addresses in their planning step | none | done, PR #6413 (11-13) |
| PERF.265 | The workers' table warm-up starts while the parent plans each scatter pass | PERF.264 | closed as finding (Lane 15): measured 270 s vs 277 s on a 4-core box, within noise; the memory gate lets only one warm-up run beside the cut; patch kept at /mnt/project-files/reports/gen1683-perf265-prewarm-attempt.patch |
| PERF.266 | (bug) planetgen system got about 55 s slower in a day: the no-database system page test took 88 s on main 75ef1017e and 142 s on 92855b9c7, past its 120 s limit | none | done, PR #6477 (Lane 15, 12:51 AM EST 11-14) |
| PERF.267 | Stage 5 (the neighborhood) took 21,919 s for 109 sectors on Boss's New galaxy run, about 200 s a sector at 0.0 per s | none | done as analysis (Lane 06, 12:55 AM EST 11-15, report /mnt/project-files/reports/perf267-stage5-time-2026-11-15.md); the fixes are PERF.268 to PERF.272 |
| PERF.268 | Stage 5 progress and ETA weighed by expected systems per sector, not one per sector | none | done, PR #6739 (4:58 PM EST 11-15) |
| PERF.269 | Supervisor heartbeat reuses one control DB connection instead of opening one every 0.3 s | OPS.207 | done, PR #6671 (9:23 AM EST 11-15) |
| PERF.270 | A per-sector timing line in the job log for the neighborhood stage | none | done, PR #6618 (2:47 AM EST 11-15) |
| PERF.271 | Build each planet's air once per system, not twice (surface_air.solve is 52 percent of a system) | none | done, Train 35 PR #6763 (9:35 PM EST 11-15), PR #6743 |
| PERF.272 | Promote belt members only when they are read (15 percent of a system's time) | none | rejected (Boss, 11-15) |
| PERF.273 | (bug) One body's seasonal solve stalls 4 to 6.6 s inside a single call (seasonal_swing.temperature_series from refresh_at_final_age of a pre-placed system's moon) on 4 of 7 runs, where its mean is 66 ms; the three sector commands keep 12 s rows in RECORDED_SILENCE for it | done (PR 6820, Lane 16, merged 9:06 AM EST 11-16: the bright-star sampling table builds report per cell; the three 12 s silence rows are gone; Gate PASS) |
| PERF.274 | (bug) Warming the galaxy lists and stats every tile-cache file once per warm chunk (tilecache.cache_is_full from web/warmup.py line 854): the warm-galaxy-deep-nodes case stood 58 s walking 181,000 files on a cold file cache | done (PR 6866, Lane 16, merged 10:33 AM EST 11-16: the tile-cache size walk reports each folder to the unit beat, and a walk of 1 s or more is reused for ten times its length, so the 58 s silence on a cold disk is gone) |
| PERF.275 | (high) A Stage 9 sky share takes about 5 hours: profile and cut | done (PR 6999, 19 percent less per sky share; the rest is the draw itself) |
| PERF.276 | The air solve is 59 percent of a full system build: cut repeat solves | done (Lanes 16 and 07, 3:43 AM EST 11-17: PRs 6993, 7004, 7016, 7024, 7028, all output identical; exobase step is PERF.278, cooling step PERF.277) |
| PERF.277 | Interior cooling of old belt-sized bodies takes up to 770,000 steps: stop the step collapse | done (Train 43, PR 7084, 11-17) |
| PERF.278 | The exobase search takes 15 percent of a build: a fixed 0.25 scale-height step (lock) | closed, not worth it as speed (Lane 07, 3:50 AM EST 11-17: 2.6 percent of a build after the cache); accuracy fault is GEN.1784 |
| PERF.279 | Habitability seasonal solve per pre-placed system (sectors fixture over 30 minutes) | TEST.788 | done (Train 44, PR 7149) |
| PERF.280 | Stage 9 skip or batch near-empty sky cells (design and measure first) | OPS.270 | done (fix A PR 7101; fix B PR 7162, Train 45, PR 7202, merged 4:36 AM EST 11-18) |
| PERF.281 | Stage 9 sampling tables: cache keyed by their inputs, built once before the shares | PERF.280 | done (PR 7129) |
| PERF.282 | Stage 9 stellar-evolution tables as flat numpy arrays shared by workers | OPS.247, OPS.279 | open (unassigned, was Lane 13, gated on OPS.247) |
| PERF.283 | The engine's warm app took about 18 s to start cold: the class catalog built two forced-star tables | none | done (PR 7314, Lane 13, merged 9:25 PM EST 11-19: the tables kept in band_table_cache, 14.3 s to 1.4 s) |
| OPS.159 | Self-tuning step 6: expected unit seconds and the heartbeat judge read the job profile before roughtime | OPS.155 | done, Ops train 2 PR 6398 (PR 6307), 5:02 AM EST 11-13 |
| OPS.160 | Self-tuning step 7: retire the typed tables as primary figures where the profile has run a full galaxy on Boss's server (constants stay as default and clamp) | OPS.157 | superseded (built as OPS.250, PR 7143; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.161 | Dynamic queue chain: every job entering the queue declares suggested break points (with a flag saying whether a dynamic split is byte identical or the suggested split must be used, and its dependencies) (item boundaries it may be cut at, and spans that must stay whole), and the queue engine picks the split from the job profiles and the machine's free resources | OPS.155, PERF.260 | done, PR #6336 (11:34 PM EST 11-14) |
| OPS.162 | Failed units reach error.log with run id, stage, unit, kind and traceback (unit_failed) | none | done, PR #6276 |
| OPS.163 | Run-failure line names the cause and stage; a cancel logs as notice, not error (wrapper.py) | none | done, PR #6277 |
| OPS.164 | After-commit callback failures logged with traceback and the callback's name (store.py) | none | done, PR #6278 |
| OPS.165 | log.degraded helper (rate-limited warning) used at every silent Redis fallback | none | done, PR #6284 |
| OPS.166 | update.sh keeps the reason: Apache config test, systemctl restart and reload, Redis install and enable output shown under the warning | none | done, PR #6282 |
| OPS.167 | Warnings at the right level: the eight 'Warning:' INFO lines, lost connection, retry and final-retry levels | none | done, PR #6279 |
| OPS.168 | log.swallowed helper used in every broad except, with a TEST.183 scan for broad handlers | none | done, PR #6285 |
| OPS.169 | One progress ticker (PROGRESS_LOG_SECONDS) replacing the four copied constants and the hand stamp | none | done, PR #6296 |
| OPS.170 | Bars and phase lines for the 11 units that never report, where OPS.155 profiles show them running longer than PROGRESS_BAR_SECONDS | OPS.169, OPS.155 | done, PR 6300, 3:58 PM EST 11-13 |
| OPS.171 | connection_loss.explain on every lost-connection retry | none | done, PR #6280 |
| OPS.172 | Per-sector saved line moves to debug, with a roll-up through the progress ticker | OPS.169 | done (built; Lane 13 sweep 4:22 AM EST 11-19) |
| OPS.173 | Log reformat part 1: a Message text section in the logging standard, logrecord.duration_text, and a TEST.183 message-text scan with an allow list of what is not yet converted | none | done, PR #6281 |
| OPS.174 | Log reformat part 2: queue/ and generation/run_* lines converted to the style, with ids as fields | OPS.173 | done, PR 6327, 4:44 PM EST 11-13 |
| OPS.175 | Log reformat part 3: generation/ (other), physics/, galaxy/ and db/ lines, plus the debug efficiency fix (log.choice, % arguments) | OPS.173 | done, PR 6328 via 6329, 4:45 PM EST 11-13 |
| OPS.176 | Log reformat part 4: cli/, web/, api/ and admin/ lines, and the TEST.183 allow list emptied | OPS.173 | done, PR 6329, 4:45 PM EST 11-13 |
| OPS.177 | A top-level legacy/ folder with one script that, only when a user runs it on purpose, converts data from the last version before 8.0 to 8.0 and does nothing else | none | done (PR 7263, Lane 13, merged 7:10 AM EST 11-19: legacy/ with bump_database_to_8_0.py and the frozen revisions 0061 to 0130, run only on purpose) |
| OPS.178 | CLI validate_sectors_args: the forty pairwise option exclusions become a mode table | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| OPS.179 | cli/worker.worker_class: the eight stacked hooks become an ordered JobGate list | none | not planned (moot: OPS.235 removed cli/worker.py and RQ, PR 7180) |
| OPS.180 | (bug) Galaxy at a glance says no sectors are charted when sectors are charted | none | done, Ops train 2 PR 6398 (PR 6322, migration 0253), 5:02 AM EST 11-13 |
| OPS.181 | Fold the queue, settings and command-line duplicates: the run percent, the empty-stage end, the settings loader and two /proc walkers | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.182 | (bug) queue/progress_file.set_stage left its temp file behind on error | none | done, PR #6454 (11:25 PM EST 11-13) |
| OPS.183 | Nearby Gaia stars download: a fallback chain of four sources past the anonymous 2,000-row cap | none | done, PR #6408 (Lane 05, 7:04 PM EST 11-13) |
| OPS.184 | (bug) New galaxy run fails at Stage 3: the skeleton unit is stopped as quiet while it waits for the generator battery's digest (regression of OPS.170) | none | done, PR #6421 (7:12 PM EST 11-13) |
| OPS.185 | Audit the OPS.170 unit phases: list each _UnitPhases unit whose single phase can run past the 300 s quiet floor on a slow host, and give each a fine counter | OPS.184 | done, PR #6440 (11-13) |
| OPS.186 | (bug) A finished stage can fail to advance: if the horse running units._end_stage is killed with a retry left, or enqueue_open raises, the retry skips, unit_failed says the run goes on and no opening is queued, so the starter waits for ever | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.187 | (bug) open_failed has no already-done guard, so an RQ housekeeping failure after a finished cut fails the run | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.188 | (bug) UnitWatch, worker top-up and the run's alive key live only in the process that started the run | none | done (proved fixed by the job engine, PR 7251, Lane 13, merged 4:25 AM EST 11-19) |
| OPS.189 | (bug) A worker killed between pop and start loses its job: the maintenance lane's RoundRobinWorker serves three queues and RQ pops several queues with plain BLPOP | none | done (closed by OPS.229, PR 7082, 11-17) |
| OPS.190 | (bug) A stopped unit's retry can overlap the old attempt; nothing fences a late commit | none | done (proved fixed by the job engine, PR 7251, Lane 13, merged 4:25 AM EST 11-19) |
| OPS.191 | Job engine stage 1: the engine owns the loop (CommandSpec pieces and do; units._do_unit counts pieces into the beat and checks pause and stop between pieces) | none | done, PR #6478 (4:29 PM EST 11-14) |
| OPS.192 | Job engine stage 1: second-level counts (ctx.step and ctx.advance; a second bar with real numbers and rate on the Queue and Generate pages) | none | done, PR #6482 (4:56 PM EST 11-14) |
| OPS.193 | Job engine stage 1: evidence in the beat (processor seconds, bytes read and written, and the running SQL statement label every 10 s) | none | done, PR #6432 (Lane 05, 8:00 PM EST 11-13) |
| OPS.194 | Job engine stage 1: beatjudge gains busy (no count moved but work did); busy is never stopped, only warned with a stack dump past the learned time | none | done, PR #6434 (8:05 PM EST 11-13) |
| OPS.195 | Job engine stage 1: ctx.sql long-statement helper with label and start time in the beat (MySQL stage events behind a check, off as installed) | none | done, PR #6435 (8:08 PM EST 11-13) |
| OPS.196 | Job engine stage 1: guard test that no command goes silent (longest stretch with no movement under a budget; every command has pieces or a written single reason); whole flag deleted with the last family | none | done, PRs #6688 (11:33 AM EST) and #6707 (1:39 PM EST 11-15); the all-commands silence run split out as OPS.262 |
| OPS.197 | Job engine stage 1: guard test that no command sleeps or polls outside the listed blocking primitives | none | done, PR #6431 (Lane 05, 8:00 PM EST 11-13) |
| OPS.198 | Job engine stage 1 family: scatters and fields move to pieces and do (scatter-mass, scatter-phenomena, scatter-luminosity, scatter-band, draw-nebula-field, fill-map-luminosity) | none | done, PR #6535 (7:24 PM EST 11-14) |
| OPS.199 | Job engine stage 1 family: skeleton and lights move to pieces and do (plan-skeleton, finish-phenomena, refresh-block-lights) | none | done, PR #6487 (4:58 PM EST 11-14) |
| OPS.200 | Job engine stage 1 family: clears and drops step per statement through ctx.sql (clean-nebula-field, clear-scatter, empty-phenomenon-scatter, drop-phenomenon-indexes, clear-bright-stars, empty-nebula-field) | none | done, PR #6439 (11-13) |
| OPS.201 | Job engine stage 1 family: stamped walkers move to pieces by id range (rescore-habitability, refill-effect-ledger) | none | done, PR #6525 (6:09 PM EST 11-14) |
| OPS.202 | Job engine stage 1 family: galaxy and sectors move to pieces and do (scatter-backfill, refresh-run-blocks, the generate-* sector commands, link-neighbors, settle-sector-paths, generate-system); split in two | none | done, PRs #6573 (9:02 PM EST) and #6587 (10:08 PM EST 11-14) |
| OPS.203 | Job engine stage 1 family: population (run-population, run-territories) | none | done, PR #6548 (7:38 PM EST 11-14) |
| OPS.204 | Job engine stage 1 family: checks (the eleven check-* commands, check-math, check-datasets) count tables or checks | none | done, PR #6528 (6:13 PM EST 11-14) |
| OPS.205 | Job engine stage 1 family: warm-up (the ten warm-* commands, end-map-rebuild-maintenance, warm-cluster-field); second level replaces warmphases free text | none | done, PR #6523 (5:12 PM EST 11-14) |
| OPS.206 | Job engine stage 1 family: reset-galaxy steps per table group through ctx.sql | none | done, PR #6450 (11-13) |
| OPS.207 | Job engine stage 2: supervisor process, one per host by flock, started on demand and idle-exiting; lives, logs its turns and publishes alive since | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.208 | Job engine stage 2: UnitWatch and Stuck move into the supervisor; wrapper.run and units.follow_stage lose their watch argument | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.209 | Job engine stage 2: only the supervisor starts, sheds and lends workers; web threads, CLI and enqueuers nudge it; host-wide deciding lock and starting counter deleted | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.210 | Job engine stage 2: reconciler each turn and on start (stage done with no next plan gets its opening; running unit with no process is queued again; run whose starter is gone carries on); calls the OPS.186 repair function; holder_is_dead takeover deleted | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.211 | Job engine stage 2: runs start through the supervisor (runline served by it; generate, Generate page and API submit and follow, no longer own); closes OPS.188 | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.212 | Job engine stage 2: supervisor simulator under fake clock and store with kill faults; invariants: a finished stage advances exactly once, a run ends or says why, nothing queued twice | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.213 | Job engine stage 2: kill tests with real Redis and MySQL on the small galaxy (kill starter, supervisor, last unit in conclusion); galaxy must match an undisturbed run | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.214 | Job engine stage 2: supervisor on the Queue page (alive since, last turn, recent actions with reasons in words) | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.215 | Job engine stage 3: ledger tables engine_runs, engine_jobs, engine_attempts (control database) and engine_items (galaxy database), written through a queue so the supervisor never waits on MySQL; absorbs OPS.122 with OPS.216 | none | done, PR #6516, migration 0261 (8:54 PM EST 11-14) |
| OPS.216 | Job engine stage 3: the plan is rows (the cut inserts its unit jobs and marks itself done in one transaction; the Redis plan string is no longer the truth) | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.217 | Job engine stage 3: the fenced done mark (attempt number raised at hand-out; ctx.commit updates WHERE attempt = mine; Redis done set and advanced flag stop being the truth); closes OPS.190 | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.218 | Job engine stage 3: open, conclude and finish become jobs with edges; units._end_stage and the prepare, conclude and finish hooks deleted; absorbs OPS.123 and the hook part of OPS.129; split per hook kind | none | done, job engine stage 2 stack, PR #6571 (4:23 AM EST 11-15; squash of PRs 6443 to 6571) |
| OPS.219 | Job engine stage 3: checkpoints (ctx.commit stores the last finished piece's cursor; a retry or resume starts after it) | none | done, PR #6632 (9:36 AM EST 11-15, migration 0263) |
| OPS.220 | Job engine stage 3: failure by kind (passing, killed, idle, lasting); passing failures retried with doubling waits 2 s to 5 min inside a run budget; Retry(max=1), hand-written deadlock retries and unit_failed ending the run deleted | none | done, PR #6647 (6:24 AM EST 11-15); deletions left as OPS.261 |
| OPS.221 | Job engine stage 3: held items and held runs (a lasting failure holds the item, the rest goes on; Retry held and Cancel on the Queue page, CLI and API) | none | done, PR #6646 (6:18 AM EST 11-15) |
| OPS.222 | Job engine stage 3: resume from rows (finish-run subtracts what the rows say is done; an update drains to held 'stopped for update'); REWIND_WITH deleted | none | done, part A PR #6657 (6:49 AM EST 11-15), part B PR #6703 (1:14 PM EST 11-15) |
| OPS.223 | Job engine stage 3: attempt history rows and debug retries (a setting runs any restarted job in debug mode with its own log file); absorbs OPS.146 | none | done, PR #6621 (4:38 AM EST 11-15) |
| OPS.224 | Job engine stage 3: Queue page from the ledger (jobs and history by query; a job shows its attempts and why it waits) | none | done, PRs #6622 (5:02 AM EST) and #6644 (5:44 AM EST 11-15) |
| OPS.225 | Job engine stage 3: proof (simulator: two attempts never both commit, a finished stage advances once, a held run resumes to the same result; real-MySQL kill tests per command family ending identical to an undisturbed run); absorbs OPS.127 as its method and the fake-clock half of OPS.143 | none | done (Lane 13 kill tests PRs 7220, 7221, 7222, 7224, 7242, 7243, 7245; merged 11-18 and 11-19 by 4:00 AM EST; no double write found) |
| OPS.226 | Job engine stage 4: template process and forked jobs (warm template, each job a fresh fork with a pipe to the supervisor; built and tested, not yet used); split template, job process, supervisor side | none | done (built and in use since OPS.228, Lane 06 check 1:27 AM EST 11-18; docstrings PR 7182; kill tests are OPS.236) |
| OPS.227 | Job engine stage 4: the dispatch rule over the whole backlog (site lanes first against kept places, then scheduler.judge; reservations last until used; each job's last reason stored); absorbs OPS.124 with OPS.231 and OPS.232 | none | done, PR #6652 (6:34 AM EST 11-15) |
| OPS.228 | Job engine stage 4: the bulk lane moves to forked jobs (WarmWorker, claim expiry and the gate wait deleted for this lane) | none | done (PRs 6995, 7011, 7027, 7040, 7062; 7:58 AM EST 11-17: every ledgered run's bulk lane runs as forked jobs; deleting the RQ unit path moves to OPS.271 then OPS.229) |
| OPS.229 | Job engine stage 4: the maintenance and check lanes move (RoundRobinWorker deleted); closes OPS.189 | none | done (PR 7082, 11-17; RQ deletion moved to OPS.271) |
| OPS.230 | Job engine stage 4: the site's lanes move as light jobs with deadlines (interactive and long RQ queues deleted) | none | done (slice A PR 7073, slice B PR 7076 merged 10:29 AM EST 11-17: API jobs, slow pages and node prefetch run as light jobs; interactive, long and nodes RQ queues deleted) |
| OPS.231 | Job engine stage 4: one memory controller in the supervisor (admit on pressure; ask the youngest bulk job to stop at its next piece); adaptive.py and workers.py caps and lend rule deleted; makes OPS.149 and OPS.151 moot | none | done (PR 7088 merged 11:49 AM EST 11-17: one memory controller in the supervisor; adaptive.py, shed_bulk, maintenance_share and reserved_places deleted) |
| OPS.232 | Job engine stage 4: named resources (tokens mysql_write, alone, one per warm set; pause.hold_solo stops being a special case) | none | done, PR #6653 (6:38 AM EST 11-15) |
| OPS.233 | Job engine stage 4: Queue page for the new engine (why each job waits, oldest job age per class, ready-to-start time, last controller action); replaces OPS.150 | none | done (PR 7064 merged 8:26 AM EST 11-17: Queue page 'Why jobs wait' panel and GET /api/admin/work/waiting) |
| OPS.234 | Job engine stage 4: pause, Stop All, cancel, clear and the update guard become requests to the supervisor | none | done (PRs 7098 and 7099, 11-17) |
| OPS.235 | Job engine stage 4: RQ removed (the rq dependency, cli/worker.py, redisqueue queue helpers, reset_jobs RQ parts); makes OPS.179 moot | none | done (slice 1 PR 7127, 1b 7138, 1c 7148, 1d 7151, slice 2 PR 7180 merged 1:26 AM EST 11-18: the rq library, cli/worker.py and every rq helper removed) |
| OPS.236 | Job engine stage 4: proof (simulator: a visitor's job starts within a second under any backlog, no job passed for ever, claims never over budget; kill tests for template, job, supervisor and kernel kill) | none | done (kill-retry fix PR 7192, real-process kill tests and dead-template fork fix PR 7193, dispatch sweep PR 7200 merged 2:41 AM EST 11-18; Lane 15) |
| OPS.237 | Job engine stage 4: warm star tables stored as packed arrays so a forked job does not copy them (stage 0: 120 MB copied after 416 stars, 464 MB after 8,336); every drawn star identical (golden), dropped if it cannot be | none | dropped (Lane 14 measured, 11:27 AM EST 11-14): the 391 tables are 6.9 MB as lists; the 1,540 MB figure was a cold build with no band-table cache, the warm template is 166 MB; evidence /mnt/project-files/engine/ops237/ |
| OPS.238 | Job engine stage 5: needs and makes on every command and a stored plan for every start path (generate, finish-run, maintenance, check, Generate page, API); absorbs OPS.128; split declarations, planner, start paths | none | done, PRs #6709, #6712, #6713, #6715, #6735 (last slice 4:28 PM EST 11-15) |
| OPS.239 | Job engine stage 5: single-purpose commands (phenomena finish about five, run-population about four, remaining multi-purpose expands); absorbs OPS.129; one item per bundle | none | done (part A PR 6740, part B PR 6752; Lane 16 scan 7:31 PM EST 11-17: no expand function does more than plan, build-phenomenon-indexes left as one job) |
| OPS.240 | Job engine stage 5: sectors one at a time from a spawner job with a queued window; absorbs OPS.126 | none | done (slices A to C PR 7171, slice D PR 7181 merged 1:26 AM EST 11-18; a launcher-kill-between-windows test goes to OPS.246) |
| OPS.241 | Job engine stage 5: independence harness (declared reads and writes; a SQL tap test fails undeclared tables); absorbs OPS.131 | none | done, PR #6766 (9:46 PM EST 11-15) |
| OPS.242 | Job engine stage 5: overlap pair by pair, each with its proof (skeleton-only commands first, then narrower edges); absorbs OPS.132; one item per pair | none | done (Lane 07: PRs 6771, 6777, 6792, 6794 and 6823, each overlap pair with its proof, merged 11-15 and 11-16; OPS.241's touches fix 6814) |
| OPS.243 | Job engine stage 5: the engine picks the split (OPS.161 break points become piece boundaries; split from job profiles and free resources); carries OPS.161 and PERF.261 | none | done, PRs #6757, #6767 (9:45 PM EST 11-15) |
| OPS.244 | Job engine stage 5: Generate page jobs join the ledger (job folder files, private queue and third cancel path deleted); finishes PERF.203 | none | done (slice A PR 7107, slice B PR 7163, slice C PR 7168 merged 11:47 PM EST 11-17: Generate page jobs are ledger runs; Lane 15 re-measures the cold one-off request after the Train 45 gate) |
| OPS.245 | Job engine stage 5: proof (simulator: random graphs with crashes anywhere; nothing runs before its needs or twice) | none | done (PR 7191, Lane 16, merged 2:04 AM EST 11-18: seeded random runs with windows, holds, kills; no engine bug found) |
| OPS.246 | Job engine stage 6: the full kill matrix and a soak in the gate (in full at the end-of-version hunt) | none | done (PRs 7244, 7246 and 7247, Lane 13, merged by 4:15 AM EST 11-19: launcher window kills, seeded chain kill test with seed and kill switches for the end-of-version hunt, TRANSITIONS table, cancel while killed) |
| OPS.247 | Job engine stage 6: full-galaxy trial on the lane machine under the new engine, with its report (PERF.254's 16 GB check answered from Boss's next full-run log, nothing asked of him); absorbs the trial half of OPS.143 | none | done (retired in the TODO docs pass of 2026-11-29) |
| OPS.248 | Job engine stage 6: MySQL as a signal (admission slows when statement latency says the database is the limit) | none | done (PR 7094 merged 12:41 PM EST 11-17: ledger-read latency is a second signal for the memory controller's hold) |
| OPS.249 | Job engine stage 6: controller pressure thresholds learned from recorded runs; answers OPS.151's question | none | done (PR 7308, Lane 13, merged 7:33 PM EST 11-19: a SIGKILL reaches the learner as killed_memory; pressure run reports/ops249-pressure-run-2026-11-20/REPORT.md moved the edges both ways; the 2.0 clamp kept) |
| OPS.250 | Job engine stage 6: typed tables retired as primary figures where the profile has run a full galaxy on Boss's server; absorbs OPS.160 | none | done (PR 7143 merged 9:19 PM EST 11-17: a kind with 30 finished units on this machine shape and epoch leads with its learned memory claim and unit seconds; the typed figure is the default and a 4x clamp) |
| OPS.251 | Job engine stage 6: remove the last typed timeouts a learned figure or kernel notice can replace | none | done (slice 1 PR 7097, slice 2 PR 7124 merged 8:14 PM EST 11-17; the RQ workers' 90 s counter goes with OPS.235) |
| OPS.252 | Job engine stage 6: one design note for the engine as built, replacing the queue parts of DOC.113, DOC.120 and the older queue notes | none | done (slice 1 PR 7108, rest PR 7187 merged 1:46 AM EST 11-18: docs/design/operations/job-engine.md covers stages 0 to 6 as built) |
| OPS.253 | (bug) A New galaxy run sat about 10 hours in Stage 8 at "Backfilling the bright stars out from the edge of the run" with no progress line and was never stopped or failed | none | done, part A PR #6538 (8:52 PM EST 11-14), part B PR #6591 in Train 30, PR #6615 (4:21 AM EST 11-15) |
| OPS.254 | (bug) A New galaxy run on an empty database still runs the clear steps: Stage 2 wipes 111 tables and Stage 7 "Clear the earlier bright stars" takes 129 s | none | done, PR #6508 (12:21 PM EST 11-14) |
| OPS.255 | (bug) An RQ job whose time limit runs out stops its starter silently: the Generate job's RQ limit is 10 times the earlier runs' time, so a longer galaxy run would lose its starter with no line in the log or on the Queue page | none | done, PR #6502 (11:05 AM EST 11-14) |
| OPS.256 | (bug) Adding a sector group by hand after a galaxy plan, without the scatter, crashes | none | done, PR #6511 (12:25 PM EST 11-14): with no star scatter after a plan-and-stop the sky is left out of the backfill |
| OPS.257 | A galaxy run that starts with a database wipe plans no scatter clear steps at all (bright-star, mass, luminosity, phenomena) | none | done, PRs #6543 and #6549 (7:00 PM EST 11-14) |
| OPS.258 | Trains stop renewing the golden files: renew them once at the 8.1 release; the pinned galaxy test stays as each train's smoke test | none | done, PR #6553 (7:26 PM EST 11-14) |
| OPS.259 | Train gate shards its file list across lanes from the start, and the gate's test durations come from real database runs | none | done, PR #6553 (7:26 PM EST 11-14) |
| OPS.260 | Job engine stage 2, OPS.218 slice 3: conclude and finish hooks become commands of their own, and the engine stops reading CommandSpec.conclude and finish | none | done, PR #6634 (4:48 AM EST 11-15) |
| OPS.261 | Job engine stage 3 follow-up to OPS.220: delete rq.Retry(max=1) on the killed path, the in-transaction db.contention retries, and the piece-0 restart, once their replacements are in | OPS.219 | done (PR 7117 merged 7:55 PM EST 11-17: the in-process deadlock retry loop is gone; run_once tries once, rolls back, explains and raises, and the engine retries from its cursor) |
| OPS.262 | Job engine guard: an all-commands silence run, each command on a small built galaxy, holding its longest stretch with no movement under the budget | OPS.196 | done, PR #6762 (9:30 PM EST 11-15) |
| OPS.263 | (bug) update.sh stops at Stage 4 (math check): "Table 'planetgen_control.engine_runs' doesn't exist" from planrows.record_plan | none | done, PR #6726 (4:21 PM EST 11-15) |
| OPS.264 | (bug) Every per-piece writer is safe to re-run: scatter shells and scatter phenomena write their 10,000-row batches twice, and unplaced sectors and the system finish piece write a second row, when a piece runs again after its commit | none | done, PR #6769 (10:36 PM EST 11-15) |
| OPS.265 | (bug) plan-skeleton's outline piece (7.5 s) and generate-system's first system (8.5 s) go silent past the 5 s budget on a small galaxy: give each a count inside | none | done (PR 6789, Lane 16, merged 7:30 AM EST 11-16; Gate PASS) |
| OPS.266 | (bug) A sector is one piece with no count inside it: generate-start-sector, generate-neighborhood and generate-sectors go silent 18 to 42 s per sector even for one-system sectors; report systems and bodies done inside the sector | none | done (PR 6780, Lane 16, merged 7:03 AM EST 11-16: a sector reports systems and bodies done while it is generated; Gate PASS, galaxy unchanged) |
| OPS.267 | (bug) planetgen plan --reach-shells 3 ends with a TypeError in log_skeleton_summary: the dials line formats edge when args.edge is None | done (PR 6805, Lane 16, merged 3:00 AM EST 11-16) |
| OPS.268 | (bug, high) New galaxy neighborhood stage stalls: sectors run one at a time on 5 workers, last 3 of 106 never finish | done (PR 6936, Lane 13, merged 6:40 PM EST 11-16) |
| OPS.269 | (bug, high) Bright-star backfill: 1,088 of 7.00e8 sectors in 4.5 h, ETA 194 to 254 days | done (PR 6982, the bar counts the sky draw; Stage 7 label fixed by OPS.268) |
| OPS.270 | (high) Only 3 of 16 sky shares of Stage 9 run at once | closed (slices 1 and 2 merged 11-18; the rest waits on the OPS.247 trial, PERF.282) |
| OPS.271 | Ledgerless runs run their units without RQ, so the bulk RQ unit path can be deleted | OPS.228 | done (PR 7090, PR 7111) |
| OPS.272 | The refill job reads the derived stage | OPS.133 | done (PR 7206, Lane 13, merged 3:38 AM EST 11-18: bring-to-epoch refills the derived stage by the existing jobs) |
| OPS.273 | Rogue planet draws key on a seed-derived donor identity, not its Object ID | none | done (PR 7176, Train 46, PR 7215, merged 6:54 AM EST 11-18: rogue draws keyed on galaxy position, not the donor Object ID) |
| OPS.274 | Resume and finish tests follow the hold-and-continue rule | none | done (PR 7179, Lane 15, merged 1:03 AM EST 11-18) |
| OPS.275 | A held unit's error keeps its last traceback frames | none | done (PR 7185, Lane 15, merged 1:41 AM EST 11-18: last 3 frames, file:line in function, masked) |
| OPS.276 | A unit held with IndexError (sky charting, bright star scatter) | none | closed (not reproduced, 2026-12-09) |
| OPS.277 | Held-run reds in maintenance and finish-run tests | none | done (PR 7231, Lane 15, merged 8:30 PM EST 11-18: both test faults; the held-run outcome is right) |
| OPS.278 | Galaxy test database lacks engine_runs | none | done (PR 7233, Lane 07, merged 8:58 PM EST 11-18: shared control_config fixture builds the control schema in the test database) |
| OPS.279 | Template heap copied into each sky share | OPS.270 | done (measured, Lane 13, 4:20 AM EST 11-19: 341 MB copied per worker, 256 MB of it refcount only, mostly stellar-evolution tables; gc.freeze no help; report /mnt/project-files/engine/ops279/REPORT.md; follow-up PERF.282) |
| OPS.280 | New galaxy job stops at the luminosity scatter (stage 7 already stored it) | none | done (PR 7240, Lane 13, merged 2:58 AM EST 11-19: a prepared luminosity scatter no longer refuses after the backfill) |
| OPS.281 | Generation runs never show as running | none | done (PR 7239, Lane 16, merged 2:35 AM EST 11-19: runs record running and started_at, and done with finished_at) |
| OPS.282 | Stage 7 backfill shows no counts | none | done (PR 7239, Lane 16, merged 2:35 AM EST 11-19: backfill progress line with counts and HMS time left) |
| OPS.283 | Big unit arguments overflow the template socket; a unit that cannot start leaves its run waiting | none | done (PR 7248, Lane 15, merged 4:20 AM EST 11-19: arguments over 64 KB go by a file in the state folder; a start failure holds the run with its error) |
| OPS.284 | A run's record lives only in Redis: a restart or Redis loss leaves a run that cannot carry on | OPS.247 | done (PRs 7319, 7320, 7322, Lane 15, merged 11-20) |
| OPS.285 | A failed unit's error text names its own sector or id range | none | done (PR 7309, Lane 13, merged 7:33 PM EST 11-19) |
| OPS.286 | update.sh no longer runs the math check (about 49 s cold as an engine run); check-math, the admin button, web startup and the test gate keep it | none | done (PR 7312, Lane 13, merged 9:13 PM EST 11-19, Boss's complaint) |
| OPS.287 | A reset or data check ended by SIGTERM says who sent it | none | done (PR 7313, Lane 13, merged 9:13 PM EST 11-19, from Boss's 9:00 PM EST reset kill) |
| OPS.288 | A full disk holds a run instead of failing it | OPS.247 | done (Lane 15, PR 7399, 2026-11-22) |
| OPS.289 | Stage 13 counts its sectors on a real-count bar | PERF.284 | done (PR 7323, Lane 13, merged 11-20) |
| OPS.290 | (bug) A stopped-and-carried-on run gave a different digest from an uninterrupted one | OPS.247 | done (fixed by PR 7377, GEN.1827; Lane 13 rerun passed 2026-11-21) |
| OPS.291 | (bug) Nebula field slabs deadlocked when two ran at once | OPS.247 | done (Lane 15, PR 7382, 2026-11-21) |
| OPS.292 | A run spec can name its start sector | OPS.247 | done (Lane 15, PR 7398, 2026-11-22) |
| OPS.293 | (bug) A follower with no supervisor waits and then stops loudly | OPS.247 | done (Lane 13, PR 7402, 2026-11-22) |
| OPS.294 | (bug) A plain SIGKILL is recorded as lost, not as a memory kill | OPS.247 | done (Lane 13, PR 7401, 2026-11-22) |
| OPS.295 | (bug) A stopped reset logs its last line at a real level | OPS.247 | done (Lane 14, PR 7412, 2026-11-23) |
| OPS.296 | Find what removes a running job's row | OPS.247 | open (unassigned, was Lane 14) |
| OPS.297 | (bug) Galaxy-run timing test lacked the control schema | none | done (PR 7420) |
| OPS.298 | (bug) The update's supervisor stopped | none | done (PR 7425) |
| OPS.299 | (bug) After a reload the site health check reads HTTP 000 for about 60 s | none | open (unassigned, was Lane 13) |
| OPS.300 | (bug) The empty-galaxy warm-up takes about 64 s for each part | none | open (unassigned, was Lane 13) |
| OPS.301 | (bug) update.sh ran its stale copy | none | done (PR 7426) |
| OPS.302 | (bug) The backfill shows no ETA | none | done (PR 7592, 2026-11-29) |
| OPS.303 | (bug) The gate line shows 0 claims and memory has no owner in the log | none | done (PR 7594, 2026-11-29) |
| OPS.304 | (bug) refresh-block-lights needs run-blocks, which a New galaxy plan does not meet | none | done (PR 7614, 2026-11-30) |
| OPS.305 | (bug) Stage 5 counts double (106 of 106) and stages 6 to 8 show no counts | none | done (PR 7593, 2026-11-29) |
| OPS.306 | (bug) The Workers active tile reads 0 | none | done (PR 7597, 2026-11-29) |
| OPS.307 | (bug) A run's cancel route is not recorded | none | open (unassigned, was Lane 13) |
| OPS.308 | (bug) A supervisor restart does not carry a held run's live rows on | none | open (unassigned, was Lane 13) |
| OPS.309 | (bug) The run page shows made-so-far counts by stage | none | open (unassigned, was Lane 13) |
| OPS.310 | (bug) The update's Recording the version key step went from 14 s to 13 min | none | open (unassigned, was Lane 13) |
| OPS.311 | (bug) test_longest_silence is red on main | none | done (PR 7585, 2026-11-29) |
| OPS.312 | (bug) Cache warm-up stopped on one bad page | none | done (PR 7508) |
| OPS.313 | (bug) Run 60's page says the job process ended and nothing said how | none | open (unassigned, was Lane 13) |
| OPS.314 | (bug) A dead run shows Running with no worker | none | done (PR 7628, 2026-11-30) |
| OPS.315 | (bug) 372 jobs wait with 0 ready on dead parents and held runs | none | open (unassigned, was Lane 13) |
| OPS.316 | (bug) The queue listed dead job kinds | none | done (PR 7513) |
| OPS.317 | (bug) The engine's _hold_while_paused ignores a halt | none | open (unassigned, was Lane 13) |
| OPS.318 | (bug) Link.send reads EMSGSIZE on a big payload as SupervisorGone | none | open (unassigned, was Lane 13) |
| OPS.319 | (bug) The supervisor judges a stale claim by PID only | none | done (PR 7630, 2026-11-30) |
| OPS.320 | (bug) secrets_mask shows a short secret almost whole | none | done (PR 7591, 2026-11-29) |
| OPS.321 | (bug) Name search job had no claim | none | done (PR 7518) |
| OPS.322 | Unused imports in the queue code | none | done (PR 7591, 2026-11-29) |
| OPS.323 | (bug) see PR 7547 | none | done (PR 7547) |
| OPS.324 | (bug) A silent stage says what it waits on | none | done (PR 7628, 2026-11-30) |
| OPS.325 | (bug) Tile build projects from real sizes | none | done (PR 7627, 2026-11-30) |
| OPS.326 | (bug) Leftover tile build folders are swept | none | done (PR 7627, 2026-11-30) |
| OPS.327 | (bug) The disk controller watches caches and datasets | OPS.288 | done (PR 7629, 2026-11-30) |
| OPS.328 | (bug) Built-ahead tiles get a hard ceiling | OPS.325 | done (PR 7627, 2026-11-30) |
| OPS.329 | update.sh wipes the generated caches first | none | done (PR 7627, 7648) |
| OPS.330 | ./datasets.sh downloads the datasets | none | done (PR 7632, 2026-11-30) |
| OPS.331 | (bug) The missing-dataset list says how to fetch by hand | OPS.330 | done (PR 7636, 7637) |
| OPS.332 | (bug) The mass table build shows a count | PERF.300 | done (PR 7643, 2026-12-01) |
| OPS.333 | GitHub branch cleanup script | none | done (PR 7646, 2026-12-01) |
| OPS.334 | (bug) A New galaxy job validates before it resets | none | done (PR 7654, 2026-12-01) |
| OPS.335 | (bug) The launcher reads the oldest ready rows of every stage | none | done (PR 7653, 2026-12-02) |
| OPS.336 | (bug) end_stage's lease of a dead holder | none | done (PR 7763, 2026-12-10) |
| OPS.337 | (bug) Five small util bugs | none | done (PR 7763, 2026-12-10) |
| OPS.338 | The command line redo | none | open (unassigned) |
| OPS.339 | (bug) Holders report what their processes hold | none | done (PR 7655, 2026-12-02) |
| OPS.340 | (bug) settle_lost ends a restored run failed | none | done (PR 7763, 2026-12-10) |
| OPS.341 | (bug) dataset_problems exit 1 means missing | none | done (PR 7730, 2026-12-09) |
| OPS.342 | (bug) The masker turns "password: NO" into X's | none | done (PR 7730, 2026-12-09) |
| OPS.343 | (bug) The generate update refusal ends in a traceback | none | open (unassigned, was bug hunt) |
| OPS.346 | (bug) drain_run held fields after the durable copy | none | done (PR 7763, 2026-12-10) |
| OPS.347 | (bug) Two log messages start lowercase | none | done (PR 7653, 2026-12-02) |
| OPS.348 | (bug) A held run's ready units were canceled by the warm-up launcher | none | done (PR 7763, 2026-12-10) |
| OPS.349 | (bug) A killed unit with no retry is held | none | done (PR 7763, 2026-12-10) |
| OPS.350 | (bug) A running job reported its whole claim | none | closed (duplicate of OPS.339) |
| OPS.351 | (bug) Fair share is charged for engine jobs | none | open (unassigned, was bug hunt) |
| OPS.352 | (bug) A SIGKILL that is not a memory kill does not grow the claim | none | open (unassigned, was bug hunt) |
| OPS.353 | (bug) A script's memory gate claim is renewed | none | open (unassigned, was bug hunt) |
| OPS.354 | (bug) The database probe's wait does not restart | none | open (unassigned, was bug hunt) |
| OPS.355 | (bug) "the host has been calm" text | none | done (PR 7731, 2026-12-09) |
| OPS.356 | (bug) The launcher takes a fresh look every turn | none | done (PR 7763, 2026-12-10) |
| OPS.357 | (bug) A launcher that lost its connection reconnects | none | done (PR 7763, 2026-12-10) |
| OPS.358 | (bug) The Queue page shows the memory gate's sentence | none | open (unassigned, was bug hunt) |
| OPS.359 | (bug) PLANETGEN_MEMORY_GATE=0 switches nothing off | none | open (unassigned, was bug hunt) |
| OPS.360 | (bug) unitstuck says "stuck twice" once | none | done (PR 7731, 2026-12-09) |
| OPS.361 | (bug) The memory-kill floor reads what the launcher records | none | closed (copy of OPS.385, 2026-12-09) |
| OPS.362 | (bug) lightjobs.claim_of errors on a missing claim | none | open (unassigned, was bug hunt) |
| OPS.363 | (bug) _reap names the supervisor | none | open (unassigned, was bug hunt) |
| OPS.364 | (bug) runline keys under planetgen: | none | open (unassigned, was bug hunt) |
| OPS.365 | (bug) pressurelearn records the stop minute and purges | none | done (PR 7731, 2026-12-09) |
| OPS.366 | (bug) A kind learns its private memory | none | done (PR 7664, 2026-12-01) |
| OPS.367 | (bug) A canceled step is not sent SIGTERM every quarter second | none | open (unassigned, was bug hunt) |
| OPS.368 | (bug) A failed runner kills every process of the step | none | open (unassigned, was bug hunt) |
| OPS.369 | The dead warm= hooks are removed | none | done (PR 7677, 2026-12-02) |
| OPS.370 | The bright fraction is kept with the band tables | none | done (PR 7680, 2026-12-02) |
| OPS.371 | (bug) Stop everything works with Redis down | none | open (unassigned, was bug hunt) |
| OPS.372 | (bug) Stop everything reports a process it could not signal | none | open (unassigned, was bug hunt) |
| OPS.373 | (bug) controls.ask waits past the client's read timeout | none | open (unassigned, was bug hunt) |
| OPS.374 | (bug) A dead template's running job is not lost | none | open (unassigned, was bug hunt) |
| OPS.375 | (bug) Stop everything finds the template and supervisor | none | open (unassigned, was bug hunt) |
| OPS.376 | (bug) Light job tickets do not starve a visitor's job | none | open (unassigned, was bug hunt) |
| OPS.377 | (bug) Cancel checks a pid is ours before signalling | none | open (unassigned, was bug hunt) |
| OPS.378 | (bug) Joining the waiting line is one atomic step | none | open (unassigned, was bug hunt) |
| OPS.379 | (bug) pid_alive answers for damaged ids | none | open (unassigned, was bug hunt) |
| OPS.380 | (bug) pagerun.read counts STARTING_LIMIT from job creation | none | open (unassigned, was bug hunt) |
| OPS.381 | (bug) One failed Cancel look on a dead control connection stops a step | none | open (unassigned, was bug hunt) |
| OPS.382 | (bug) A non-object step-times.json fails every job | none | open (unassigned, was bug hunt) |
| OPS.383 | (bug) The release stamp must rebuild the API compatibility page | none | done (PR 7726, 2026-12-09) |
| OPS.384 | (bug) The disk gate holds a run only once per supervisor life | none | open (unassigned, was bug hunt) |
| OPS.385 | (bug) A memory kill no longer writes its killed_memory job_profiles row | none | open (unassigned, was bug hunt) |
| OPS.386 | (bug) resumed._earlier_rows wrote IN () for a stage with no units | none | done (PR 7727, 2026-12-09) |
| OPS.387 | (bug) resumed.settle counted carried units as zero-second work | none | done (PR 7727, 2026-12-09) |
| OPS.388 | (bug) beatjudge measures its wait from the last count change | none | open (unassigned, was bug hunt) |
| OPS.389 | (bug) Two messages read 'the run None before' | none | open (unassigned, was bug hunt) |
| OPS.390 | (bug) run_sector's planet counts disagree | none | done (PR 7756, 2026-12-09) |
| OPS.391 | (bug) The release stamp leaves the pages that print the version stale | none | done (PR 7769, 2026-12-09) |
| OPS.392 | Run the determinism files nightly on main | none | open (unassigned, was Train Manager) |
| OPS.393 | (bug) Warm-up paging spins forever when the listing total overcounts | none | open (unassigned, was bug hunt) |
| OPS.394 | (bug) The run admin page misses the newest lines of a long run | none | done (PR 7786, 2026-12-09) |
| OPS.395 | (bug) settle_references reset unties probables accepted by hand | none | done (PR 7789, 2026-12-09) |
| OPS.396 | (bug) The hung-run line prints decimal minutes | none | done (PR 7791, 2026-12-09) |
| OPS.397 | (bug) rewrite_citations reads // inside a JS string as a comment | none | done (PR 7790, 2026-12-09) |
| OPS.398 | (bug) --help empties or rewrites files in three scripts | none | done (PR 7788, 2026-12-09) |
| OPS.399 | (bug) 17 scripts read sys.argv without argparse | none | done (PR 7840, 2026-12-10) |
| OPS.400 | (bug) Two measuring scripts crash on empty or short input | none | done (PR 7801, 2026-12-10) |
| OPS.401 | (bug) The launcher counts reruns and yields as hand-outs | none | done (PR 7812, 2026-12-10) |
| OPS.402 | (bug) Queue pressure reads the host's memory pressure inside a container | none | open (unassigned, was bug hunt) |
| OPS.403 | (bug) The cloud setup script imports rq | none | open (unassigned, was bug hunt) |
| OPS.404 | datasets.sh logs a component the log record does not know | none | open (unassigned, was bug hunt) |
| OPS.405 | (bug) enable-swap.sh logs ERROR and exits 0 | none | done (PR 7809, 2026-12-10) |
| OPS.406 | (bug) set-permissions.sh defaults the state folder to the checkout's | none | done (PR 7809, 2026-12-10) |
| OPS.407 | (bug) A Unix socket Redis address makes every client raise TypeError | none | open (unassigned) |
| OPS.408 | (bug) Under cgroup v1 the memory gate sees no container limit | none | open (unassigned) |
| OPS.409 | (bug) The supervisor's reconnect check swallows its error without logging | none | done (PR 7829, 2026-12-10) |
| OPS.410 | (bug) check-steps with --steps-json fails with a Python error on text that is not a list | none | open (unassigned) |
| OPS.411 | (bug) The pressure report names its kills file from the last dot of the path | none | open (unassigned) |
| OPS.412 | (bug) check-db exits 1 for a usage error | none | open (unassigned) |
| OPS.413 | (bug) The stage number differs in three places and the description sticks at stage 4 | none | open (unassigned) |
| OPS.414 | (bug) The massive-stars stage opening hangs after the backfill, and Resume run prints nothing | none | open (unassigned) |
| OPS.415 | (bug) A cache warm-up must wait and retry while the galaxy is locked | none | open (unassigned) |
| OPS.416 | (bug) Only one held warm-up may exist | none | open (unassigned) |
| OPS.417 | The admin Clear button wipes errors, past job logs and all runs, and keeps timings | none | open (unassigned) |
| OPS.418 | A setting for days to keep old job data | none | open (unassigned) |
| OPS.419 | (bug) The backfill shows no progress bar in debug mode | none | open (unassigned) |
| OPS.420 | (bug) Stale waiting queue rows 28 to 32 days old never clear | none | open (unassigned) |
| OPS.421 | (bug) test_example_files_lint reports the runner image's own systemd units | none | open (unassigned) |
| OPS.422 | The package says its license as an SPDX expression | none | done (PR 7864, 2026-12-19) |
| OPS.423 | (bug) The pregate release-note step ignores the `no-release` label, so every `no-release` PR reads red in `pregate` | none | done (retired in the TODO docs pass of 2026-12-25, PR 7961) |
| OPS.424 | (bug) The self-tuning guess for a Neighborhood unit is 2,286 s while the real time is 13h 6m 42s | none | done (retired in the TODO docs pass of 2026-12-23, PR 7937) |
| OPS.425 | Generate always supersedes and cancels a warm-up, so it never waits on one | none | done (retired in the TODO docs pass of 2026-12-25, PR 7941) |
| OPS.426 | Only one held warm-up can exist at a time | none | open (unassigned) |
| OPS.427 | A warm-up retries when the /galaxy page answers 503 during a generation | none | open (unassigned) |
| OPS.428 | (bug) The memory gate counts the unused part of every held claim as still to be taken, so units wait for memory the host has | none | open (unassigned) |
| OPS.429 | (bug) A claim's held figure is about half the worker's real size, and the unused part is counted twice against the host | none | open (unassigned) |
| OPS.430 | (bug) Claims are too big and self-tuning never learned them: neighborhood claims 2.7 GB and ends at 1.6 to 1.7 GB, the starting sector claims 4 GB and ends at 2.73 GB | none | open (unassigned) |
| OPS.431 | (bug) A Redis BusyLoadingError stops a run instead of being retried | none | open (unassigned) |
| OPS.432 | (bug) The starting-sector estimate was 8m and the unit took 3h 47m 53s | none | open (unassigned) |
| OPS.433 | (bug) A run killed by a restart of the machine, Redis or MySQL is ended as failed and waits for `finish-run`; the supervisor should carry it on by itself | none | open (unassigned) |
| OPS.434 | The job engine is a systemd service that never idle-exits (engine service, stage 0), and the web app and CLI no longer start it | none | open (unassigned) |
| OPS.435 | Deploys drain and restart the engine, and a website-only change never touches it (engine service, stage 1) | OPS.434 | open (unassigned) |
| OPS.436 | The engine writes a capped Redis event stream and a server-sent events endpoint reads it (engine service, stage 2) | OPS.434 | open (unassigned) |
| OPS.437 | A separate planetgen-console service is the engine's live admin page behind Apache (engine service, stage 3) | OPS.436 | open (unassigned) |
| OPS.438 | Prove the engine service: kill and restart matrix and soak (engine service, stage 4) | OPS.434, OPS.435 | open (unassigned) |
| OPS.439 | Optional: per-job cgroups and jobs that survive an engine restart (engine service, stage 5) | OPS.434, OPS.438 | open (unassigned) |
| OPS.440 | The count cache refresh is an engine light job, not a thread in the web process | OPS.434, OPS.443 | open (unassigned) |
| OPS.441 | Back up now runs as an engine job (a ledger run of kind backup), not inside the web request | OPS.434 | open (unassigned) |
| OPS.442 | The orbit, tile and smoke timers become scheduled engine runs (a Schedule duty with a stored catch-up table); the update timer stays in systemd | OPS.434, OPS.437 | open (unassigned) |
| OPS.443 | Name the count kinds so a count refresh can run as a job (before OPS.440) | none | open (unassigned) |
| DOC.120 | Self-tuning jobs design note (docs/design/operations/self-tuning-jobs.md) | none | done, PR #6271 |
| PERF.1 | Generation at scale | none | done, PR #425 |
| PERF.2 | Cache so pages don't hit the database every request | 6 (2026-09-24 01:32Z to 02:18Z); 3 (2026-09-24 01:57Z to 02:02Z); 1 (2026-09-24 02:25Z to 2026-09-30 18:09Z); 8 (2026-09-30 18:14Z to 2026-10-01 05:05Z) | done in 7.56.0, PR #178 |
| PERF.3 | Estimate size and time before bulk generation | 86 (2026-10-01 03:15Z to 05:29Z) | done, PR #238 (stats in control schema v6) |
| PERF.4 | Second progress bar for slow plan layers | 88 (2026-10-01 03:26Z to 05:29Z) | done, PR #258 |
| PERF.5 | Scatter bright stars in stages | 89 (2026-10-01 03:36Z to 05:29Z) | done, PR #229 |
| PERF.6 | Rate-limit SQL calls, do more per call | 90 (2026-10-01 03:46Z to 05:29Z) | done: investigation, then PR #222, #223 and #225 (PERF.8 caps the writers) |
| PERF.7 | Parallelize sector and system generation | 91 (2026-10-01 03:46Z to 05:29Z) | done, PR #225 and #227 |
| PERF.8 | Parallel background work queue in the API | 92 (2026-10-01 03:46Z to 05:29Z) | done, PR #225 and #227 |
| PERF.9 | Weight the bright-star ETA by the shape of the galaxy | 93 (2026-10-01 04:50Z to 05:29Z) | done, PR #258 |
| PERF.10 | Record generation speed across a log scale of densities | 94 (2026-10-01 04:58Z to 05:29Z) | done, PR #238 |
| PERF.11 | Store each sector's expected and actual density | 95 (2026-10-01 04:58Z to 05:29Z) | done, PR #425 |
| PERF.12 | Check the schema once per process during generation | none | done, PR #222 |
| PERF.13 | Write each sector in batches | none | done, PR #222 |
| PERF.14 | Reserve a sector's names in bulk, safe with several writers at once | none | done, PR #222 |
| PERF.15 | Fewer queries per web page | none | done, PR #223 |
| PERF.16 | Search names without scanning every row | none | done, PR #223 |
| PERF.17 | A time limit on web database statements | none | done, PR #223 |
| PERF.18 | Run the GEN.30 bright-star backfill in parallel on the work queue | none | merged into PERF.108 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| PERF.19 | Everything the API or web site starts runs on the work queue (investigate) | none | done, PR #492 |
| PERF.20 | Short-term caching through the work queue and API | none | done, PR #2154 |
| PERF.21 | Generation works with any worker count: the parallel path is built, used and tested (bug) | none | done, PR #371 |
| PERF.22 | On Python 3.12 a run hangs forever when a worker process dies (bug) | none | done, PR #371 |
| PERF.23 | The bright-star progress bar can end at 101% (bug) | none | done, PR #371 |
| PERF.24 | The work queue and web jobs on Redis with RQ | none | done, PR #517 |
| PERF.25 | The page cache on cachetools; the tile cache stays | none | done, PR #478 |
| PERF.26 | Size estimates don't match what generation stores (bug) | none | done, PR #470 |
| PERF.27 | On Python 3.9, `--workers=--` comes back as a list and crashes generate.py's option checks (bug) | none | done, PR #442 |
| PERF.28 | The console's second progress bar (the bright-star backfill after a sector run) never updates its ETA (bug) | none | done, PR #454 |
| PERF.29 | Record which runs a partly filled sector still needs | none | dropped (Boss, 2026-10-16, 3:00 PM EDT; dropped with PERF.100: no automatic resume in the Redis plan) |
| PERF.30 | Finish an interrupted block or sector run on the next start | none | dropped (Boss, 2026-10-16, 3:00 PM EDT; dropped with PERF.100: no automatic resume in the Redis plan) |
| PERF.34 | The site stays responsive during heavy generation jobs (bug) | none | done, PR #811 |
| PERF.31 | Investigate: where generation spends its time, from the plan to a finished galaxy | none | done, PR #1179 |
| PERF.32 | Generation performance stats: rates recorded per run, deleted on every new version | none | done, PR #905 |
| PERF.33 | Progress bars and ETAs from measured performance | none | done, PR #1553 |
| PERF.35 | An interval or chunk ledger for untouched sectors once block-first backfill lands | none | open |
| PERF.36 | Memory and request guard: list at most about 50,000 candidate cells, stream the rest, and refuse enumerations above about 2 million cells in a web request | none | done, PR #2070 |
| PERF.37 | `DecayingRate` starts from the first single completion, so the ETA is up to twice too long early in a run (bug) | none | done, PR #865 |
| PERF.38 | Cache fixes for the Galaxy Map under a fill: single-flight tile builds, a busy rule for the page cache, a deletion epoch in place of COUNT(*) | none | done, PR #1144 |
| PERF.39 | Every API job costs 2.4 s and 195 MB: import lazily and cap the burst workers | none | done, PR #1151 |
| PERF.40 | Two shared queues, a reserved interactive worker and a real "cancel now" | none | done, PR #1506 |
| PERF.41 | Stamp the tile and page caches with a TILE_FORMAT constant instead of the version (optional) | none | done, PR #2316 |
| PERF.42 | Warm the RQ worker before the fork: pre-import generation modules and build the bright-star table once | none | done, PR #841 |
| PERF.43 | Lazy word-salad names for phenomena named by object ID | none | done, PR #861 |
| PERF.44 | Compute object uids in Python and write them with the row | none | done, PR #863 |
| PERF.45 | Nearest-system links and containment as one later pass | none | done, PR #863 |
| PERF.46 | Planets and moons: set the position once per body | none | done, PR #1186 |
| PERF.47 | The PERF.31 benchmark records the buffer pool, table sizes and worker start-up cost | none | done, PR #2050 |
| PERF.48 | Low priority: a numeric-only INSERT formatter or C driver for bright_stars and phenomenon_scatter | none | done, PR #2050 |
| PERF.49 | Batch system-name reservation: remove the quadratic scan and the long-held registry locks (re-measure first) | none | done, PR #870 |
| PERF.50 | A progress bar inside one sector's save: workers report their sub-steps to the main process | none | done, PR #922 |
| PERF.51 | One progress mechanism for every sub-step: a bar starts by itself when a step is predicted to take over 15 seconds | none | done, PR #919 |
| PERF.52 | Admin generation-stats table is wrong (bug) | none | done, PR #994 |
| PERF.53 | Timing stats are skewed by layers and sectors that generated nothing (bug) | none | done, PR #1015 |
| PERF.54 | Separate generation-stats rows for the mass pass and the luminosity pass of the star scatter | none | done, PR #1284 |
| PERF.55 | One global progress bar for generation jobs that run in phases, with an ETA across all phases | none | done, PR #1131 |
| PERF.56 | Record how long each stage of a staged job takes, with the settings it ran with | none | done, PR #1077 |
| PERF.57 | Skip empty stretches in a galactic scatter by combining layers into growing groups | none | done, PR #1101; removed by PERF.58 (PR #1108) |
| PERF.58 | Object-first star sampler for the mass and luminosity passes (top priority, replaces PERF.57) | none | done, PR #1108 |
| PERF.59 | Share the ring inputs between the phenomena pass and the backfill rings (top priority) | none | closed as superseded by PERF.58, PERF.61 and PERF.63 (no PR) |
| PERF.60 | Large-mean Poisson helper for per-layer counts (top priority) | none | done, PR #1106 |
| PERF.61 | Object-first sampler for the phenomena pass, own prototype first | none | done, PR #1113 (measured, no gain; not merged) |
| PERF.62 | Interim early stop in the current layer-walking scatters: 100 empty layers in a row (tuning.SCATTER_DRY_LAYERS) | none | done, PR #1087; removed by PERF.58 (PR #1108) |
| PERF.63 | Vectorise the candidate work of the phenomena scatter with numpy | none | done, PR #1174 |
| PERF.64 | The Galaxy Map and the Systems list stop with "Took too long" and the whole site is sluggish (bug) | none | done, PR #1161 |
| PERF.65 | The text output of a multi-step job counts its steps, not its tasks: "Step 1 of 4" when the job has 12 (bug) | none | done, PR #1197 |
| PERF.66 | The whole-job progress bar should track total elapsed time and estimate a stage with no performance data from the earlier stages (bug) | none | done, PR #1197 |
| PERF.67 | Record how long every operation takes, from each stage up to the whole job, and use the records for ETAs | none | done, PR #1249 |
| PERF.68 | Measure the Galaxy Map tile queries on a big galaxy and make them fit the time limit (bug) | none | done, PR #1193 |
| PERF.69 | Store the Planets, Moons and Phenomena table counts like the Systems and Sectors counts (bug) | none | done, PR #1206 |
| PERF.70 | Sorting the Systems list by Sector or Octant on millions of rows must not sort them all (bug) | none | done, PR #1193 (built as a group-by-group read: no stored sector-name column, exact and needs no upkeep) |
| PERF.71 | Research how to keep slow database calls on large data sets from timing out: queue, split, or answer in parts | none | done, PR #1175 |
| PERF.72 | Research the cost of a sector's gravity grid and where to cut between exact and aggregated sources | none | done, PR #5500 |
| PERF.73 | Cut the cost of writing the phenomenon rows to the database (now the biggest part of a scatter run) | none | done, PR #1209 |
| PERF.74 | Store a per-sector system count so the Sectors list does not count every system on each request | none | done, PR #1193 |
| PERF.75 | The jump-by-value box for the big data tables (keyset paging is done for the Systems, Uncharted stars and Phenomena tables) | none | done, PR #2154 |
| PERF.76 | Give each Galaxy Map tile piece its own time budget and serve an "incomplete" tile | none | done, PR #1199 |
| PERF.77 | Capped counts: "10,000 or more" where no stored count exists for a filter | none | done, PR #1199 |
| PERF.78 | A reserved warm worker for long admin operations, and the poll pattern for them | none | done, PR #1506 |
| PERF.79 | Two workers make the plan scatter about 12 times slower than one (bug) | none | done, PR #1206 |
| PERF.80 | "Save the sector paths" takes 24% of a small run and does not speed up with workers | none | done, PR #1251 |
| PERF.81 | Nearest-neighbour search in sector generation: a spatial grid instead of 1.8 million distance calls | none | done, PR #1236 |
| PERF.82 | Cut the cost of inserting a sector (about 17% of the fill) | none | done, PR #1352 |
| PERF.83 | The phenomena scatter takes about 5 minutes to start (bug) | none | done, PR #1259 |
| PERF.84 | Neighbour linking stalls on a large run (bug) | none | done, PR #1274 |
| PERF.85 | Generation stalls after the phenomena scatter and the layer count on the progress bar is wrong (bug) | none | done, PR #1265 |
| PERF.86 | Redo the work queue: drop the task and subtask logic and use Redis simply | none | done, PR #3656 |
| PERF.87 | Placement loop: test a new position against its neighbours as one array, not 919,000 distance calls | none | done, PR #1300 |
| PERF.88 | Sector-path integrator on numba: saving the sector paths takes 13 s instead of 34 s on the benchmark fill | none | done, PR #1873 |
| PERF.89 | Bright and massive star scatters: population densities as NumPy arrays (about 4 s of 15 to 20 s) | none | done, PR #1308 |
| PERF.90 | Memoise the ring and slot count functions (3.2 and 6.5 million calls in the fill) | none | done, PR #1300 |
| PERF.91 | Bulk random draws for the scatter layers (4 to 12 times on batches above 1,000 draws) | none | done, PR #2070 |
| PERF.92 | Save generation timing per object and per object type, as well as per operation, stage and job | none | done, PR #1371 |
| PERF.93 | api_jobs.ensure_workers counts dead workers as alive, so a killed API worker is never replaced (bug) | none | done, PR #1364 |
| PERF.94 | One Redis client module: timeouts, health checks and a cached pool, with JSON instead of pickle | none | done, PR #1383 |
| PERF.95 | Work queue step 1: the queue spine, two queues, on-demand workers with an idle timeout and the wanted-worker count | none | done, PR #1506 |
| PERF.96 | Work queue step 2: the run record, stage counters, event stream and the ETA function, as a library | none | done, PR #1553 |
| PERF.97 | Work queue step 3: the mass scatter end to end on the new queue | none | done, PR #1999 |
| PERF.98 | Work queue step 4: the remaining stages and the sector and backfill units on the new queue | none | done, PR #3654 |
| PERF.99 | Work queue step 5: the Generate page, Queue page and job log read Redis; cancel now through the stop command | none | done, PR #3030 |
| PERF.100 | Work queue step 6: delete the old machinery and the work_* tables (Alembic migration) | none | done, PR #3656 |
| PERF.101 | No progress is shown while the phenomena indexes are built, and a phase with no updates shows no time remaining (bug) | none | done, PR #1620 |
| PERF.102 | The migration progress display shows no estimated time remaining on either bar (bug) | none | done, PR #1626 |
| PERF.103 | A per-night cost ceiling on the orbital update: warn with the backlog size and move the rest the next night | none | done, PR #1769 |
| PERF.104 | Cache warm-up for the whole site: build every list, map, sector, system and search index cache after an update, then rebuild only what a change invalidates | none | done, PR #1826 |
| PERF.105 | Slow page requests queue a job that builds the answer into Redis, with a status route (the mechanism) | none | done, PR #2066 |
| PERF.106 | The plan command on the run record, with stage timing, the killed-worker handler and job timeouts | none | done, PR #2278 |
| PERF.107 | The sector units and the stages around them: start, neighborhood, sectors, link, population and settle | none | done, PR #2305 |
| PERF.108 | The backfill as queue units: chunks of at least 10,000 cells, one enumeration (folds in PERF.18) | none | done, PR #2305 |
| PERF.109 | Cache the Generate page estimate | none | done, PR #2050 |
| PERF.110 | XFetch refresh for costly entries that expire by age | none | done, PR #2050 |
| PERF.111 | `ResponseCache.put` without a database never trims the page cache: the cache grows past `max_entries`, and the thread test fails when its last put is one of those (bug) | none | done, PR #2974 |
| PERF.112 | The uncharted-star count runs a full COUNT(*) on every request: keep the count so the page and the API do not scan bright_stars each time (performance) | none | done, PR #2154 |
| PERF.113 | The neighbour link of a galaxy run: measure it, and split it into chunks of sectors if the time warrants | none | done, PR #2846 |
| PERF.114 | The population pass of a galaxy run: measure it, and split it into chunks of sectors if the time warrants | none | done, PR #2846 |
| PERF.115 | The settle stage of a galaxy run: measure it, and split it into chunks of sectors if the time warrants | none | done, PR #2794 |
| PERF.116 | The habitability re-score (`plan --habitability`): measure it, and split it into chunks of systems if the time warrants | none | done, PR #2794 |
| PERF.117 | The map-luminosity fill (`plan --map-luminosity`): measure it, and split it into id-range chunks if the time warrants | none | done, PR #2794 |
| PERF.118 | Generation as commands: every stage is its own command, and one wrapper builds the command list and queues each command as one queue item | none | done, PR #2159 |
| PERF.119 | The Generate page, the API and the one-off sector and system commands start their runs through the wrapper | none | done, PR #3664 |
| PERF.120 | Every command does one thing: the umbrella for reshaping every command and entry point | none | done, PR #3703 |
| PERF.121 | `plan` does only the skeleton, and the scatters become one `scatter` command with exactly one kind per run (mass, luminosity, phenomena, nebula field, band) | none | done, PR #2441 |
| PERF.122 | The map-luminosity fill and the habitability re-score are their own commands, not `plan` flags | none | done, PR #2441 |
| PERF.123 | `galaxy` stops being a bundle: sector generation, the neighbour link, the backfill, the population pass and the settle are each their own command, and `galaxy` is a step list the wrapper builds | none | done, PR #2865 |
| PERF.124 | `sector` and `phenomenon` only generate: the population pass leaves `sector` and the settle leaves `phenomenon` | none | done, PR #3194 |
| PERF.125 | The population pass and the territories pass are separate commands | none | done, PR #3199 |
| PERF.126 | `check-db`: each check is its own command and the report is the list the wrapper runs | none | done, PR #2211 |
| PERF.127 | `warm_map`: each cache family is its own command and `update.sh` builds the list | none | done, PR #2166 |
| PERF.128 | `benchmark` is a step list handed to the wrapper, not a sequence of its own | none | done, PR #3703 |
| PERF.129 | Robust tile caching: the first zoom levels built ahead, tiles stored compressed, built proactively around every visit, kept until the data changes | none | dropped, folded into PERF.134 |
| PERF.130 | Build the first several zoom levels of the Galaxy Map ahead of the first visitor: the opening view and every level down to a chosen depth | none | done, PR #2276 |
| PERF.131 | Store the tiles compressed and serve the stored bytes with their encoding, so a request does no compression | none | skipped (Boss, "Skip it", 11:27 AM EDT 2026-10-21) |
| PERF.132 | Build proactively on a visit: the surrounding tiles and the next zoom levels are built and cached in the background | none | done, PR #2298 |
| PERF.133 | Keep every tile until the data changes: invalidate by what changed, rebuild what a change touched, and never evict a valid tile for size | none | done, PR #2316 |
| PERF.134 | The admin page shows the tile cache and can clear it: tiles per level, bytes, built and visited counts, the build queue, and clear and build-now actions | none | open |
| PERF.135 | The Uncharted stars and Phenomena tables get a jump-by-value box for their numeric and scatter-id sorts | none | done, PR #2163 |
| PERF.136 | Measure the fill with wanderers and their moons, and decide whether the rogue cost is on by default | none | closed (re-measured; the default stays Few) |
| PERF.137 | Audit the remaining `LIMIT ? OFFSET ?` queries: say which serve a big table and move those to keyset paging | none | done, report limit-offset-final-audit-perf137-2026-10-31.md |
| PERF.138 | The nuclear cluster term made the extent majorant about 1000 times looser: the shell scatter takes over 250 s, not 5.6 s (bug) | none | done, PR #2297 |
| PERF.139 | One cache size setting, `cache.max_mb`, default 1024: tiles, stored lists and indexes share one disk budget | none | done, PR #2316 |
| PERF.140 | The index builder and its automatic refresh: each kind is rebuilt from what changed whenever generation, an orbital update or an edit changes it | none | done, PR #2370 |
| PERF.141 | The warm-up runs in phases after every generation, update or change, as deep as the budget allows | none | done, PR #2413 |
| PERF.142 | A stale job left in the database or the queue blocks every new run and Boss cannot proceed (bug) | none | done, PR #2345 |
| PERF.143 | A command resets all jobs and the queue: clears every run record, the active-run key, the waiting and started units and the old job tree | none | done, PR #2345 |
| PERF.144 | Every job queued to RQ gets a time limit from the best available estimate of how long it takes, never no limit, so a killed worker's entry expires | none | done, PR #2366 |
| PERF.145 | The run output repeats the stage: drop the stage-list line and the 'Stage 4 of 13: ...' line the engine logs under the wrapper's '=== Stage 4 of 13: ... ===' banner | none | done, PR #2416 |
| PERF.146 | A performance profile of every generation option and scatter, with a repeatable benchmark command, a report and a ranked optimization list: one of the last three 8.1 stages | none | done, PR #2559 |
| PERF.147 | A per-task progress bar with an ETA for any task expected to take, or taking, longer than 15 seconds | none | done (PR 7255, Lane 13, merged 5:08 AM EST 11-19: date-civilizations and refresh-technology show real counts) |
| PERF.148 | Boss's stalled-job fix: find why generation jobs stall and fix it, with units of equal expected work shown in the log line | none | done, PR #2397 |
| PERF.149 | A map visit queues the missing sector as a run instead of generating it in the web request, and the Galaxy View is closed while a galaxy generation runs | none | done, PR #3723 |
| PERF.150 | Maintenance lane: warm-up, tile prefetch and rebuild and the database check run on their own queue with its own worker cap, a guaranteed minimum and a lend rule (F1) | none | done, PR #2588 |
| PERF.151 | A reserved interactive worker outside `wanted` at nice 5, and a long-job lane (cap 1) for API jobs expected to run over 60 seconds (F2) | none | done, PR #2562 |
| PERF.152 | Pause and resume reach the worker queues: a Redis flag the workers honour, written by the Queue page (F3) | none | done, PR #2562 |
| PERF.153 | An API job that finds a live generation run waits (a bounded retry, shown as waiting for run X) instead of failing Busy, and a Generate stage waits for an API job holding the key (F4) | none | done, PR #2562 |
| PERF.154 | One waiting list for runs in Redis (up to 8 runs, a setting), replacing next.json, the file lock and Busy (F5) | none | done, PR #3727 |
| PERF.155 | A unit-length ceiling: no unit of a stage runs longer than a set time (default 5 minutes) unless the stage is one unit; longer stages are split (F6) | none | done, PR #2923 |
| PERF.156 | The warm-up counts the search check answering 202 (a queued job) as a failure, so planetgen warm stops after phase 4 on a large galaxy (bug) | none | done, PR #2731 |
| PERF.157 | The warm-up reads 95.9 million rows for 1,044 deep tiles, about 92,000 rows a tile | none | done, PR #2731 |
| PERF.158 | scatter --band writes 348,743 single-row UPDATE statements and 2.4 million rows in 5.2 minutes | none | done, PR #2731 |
| PERF.159 | scatter --mass and --luminosity expand 65,536 shells serially in the supervisor, so the machine runs at 1.3 to 1.7 of 4 cores | none | done, PR #2745 |
| PERF.160 | fill-map-luminosity issues 3.1 million single-row updates: 162 s server CPU against 45 s client | none | closed, no change (the fill is already one statement per id block; Performance lane, 7:34 PM EDT 2026-10-23) |
| PERF.161 | bright_stars._reach_spots still calls tier_at for every candidate: batch it like the component pass | none | done, PR #2763 |
| PERF.162 | Member-tree drawing is 53 percent of a band unit, and speeding it changes values, so it needs a generator epoch and Boss's word | none | open |
| PERF.163 | The Stage 4 plan takes 264 s against a 3.71 s skeleton: find where the other time goes (bug) | none | done, PR #2576 |
| PERF.164 | The generation performance report holds only the small size: measure medium and large after PERF.163 and re-rank | none | done, PR #2623 |
| PERF.165 | The plan stage still stores 22,267 components row by row and spends about 10 s outside its unit (plan_shape twice, math check, queue start-up) (bug) | none | done, PR #2636 |
| PERF.166 | The mean-system-mass lookup bisects per age (0.2 ms each); a faster form changes the last bits and needs an epoch and Boss's word (bug) | none | open |
| PERF.167 | The phenomenon scatter on a large galaxy runs over an hour and stores over 66 million rows without finishing | none | done, PR #2679 |
| PERF.168 | test_sql_portability fails on main: benchmark_suite.py runs SHOW DATABASES, a reserved word on MySQL 8.0 and 8.4 (bug) | none | done, PR #2632 |
| PERF.169 | The plan stage spends 3.5 s of a 12.4 s unit on its report lines | none | done, PR #2648 |
| PERF.170 | The math check (the TEST.68 gate) runs at every update and from the admin suite, and no longer before every generation | none | done, PR #2696 |
| PERF.171 | The bright-star scatter keeps its cell and due-time indexes on while its rows go in: drop and rebuild them as PERF.167 did for the phenomenon scatter | none | done, PR #2763 |
| PERF.172 | The galaxy as one wrapper run: the population pass and the phenomenon work are units of the step list (the D2 slice of PERF.123) | none | done, PR #3697 |
| PERF.173 | A new-galaxy Generate run dies in stage 5 with "Execution not found in Redis": the worker warm outlives the 90 s execution record (bug) | none | done, PR #3034 |
| PERF.174 | Every work unit's database connection runs the schema check again: skip it when the schema version is current | none | done, PR #3449 |
| PERF.175 | benchmark --suite accepts --keep but drops the scratch databases on success: make it honour --keep (bug) | none | done, PR #3449 |
| PERF.176 | Storing the galaxy shape takes 52 percent of the plan (20 s of 38.6 s): find why and speed it up | none | done, PR #2877 |
| PERF.177 | A galaxy run died at the phenomena stage (14 percent) on a Redis out-of-memory (maxmemory 512mb, noeviction), the later stages never ran, and the log is a 70-line double traceback (bug) | none | done, PR #2836 |
| PERF.178 | The plan estimate said 33 GB and 2 min 33 s but the neighbourhood took 4 min 28 s, and the line reads "Refused ... Going ahead" (bug) | none | done, PR #3766 |
| PERF.179 | Progress bars are cut off in the log: "elapsed 0:0... remaining 0:00:..." (bug) | none | done, PR #3766 |
| PERF.180 | Single-unit stages already past the unit ceiling on big galaxies: clearing the bright stars (211 s on the medium galaxy) and the cache-warm families (one unit each, minutes on a large galaxy) | none | done, PR #3773 |
| PERF.181 | CRITICAL (bug): MySQL is killed out of memory during New galaxy Stage 7 (scatter --mass), 65,536 shells and 19,795 components (bug) | none | done, PR #3031 |
| PERF.182 | Finish an incomplete run: resume a New galaxy run that died partway from the stage it stopped in | none | done, PR #3711 |
| PERF.183 | Nightly New galaxy smoke: stage times and peak memory per stage, fail above a budget | none | done, PR #3078 |
| PERF.184 | Time estimates break when the server has no benchmark run: estimate from what is known and update as the system records how long each star, layer or unit takes (bug) | none | done, PR #3176 |
| PERF.185 | A hard host-wide cap on the total number of planetgen worker processes, across every lane and command, as a second guard against memory exhaustion | none | done, PR #3040 |
| PERF.186 | CRITICAL (bug): Cancel does not cancel, python workers keep saturating the host; add a working Stop everything that cancels all runs, kills all workers and blocks any new start until the owner says so (bug) | none | done, PR #3078 |
| PERF.187 | The phenomena scatter holds 6.4 GB in its own process while every other generate step stays under 300 MB: find what it keeps and bound it (high priority) (bug) | none | done, PR #3125 |
| PERF.188 | The bright-star fraction table build (star_population._bright_windows) takes 60 to 130 seconds per test in pure Python | none | done, PR #4811 |
| PERF.189 | The block light rebuild at the end of every scatter reports its progress (Step bar, a log line, phase lines) (bug) | none | done, PR #3125 |
| PERF.190 | Measure the speed of block_lights.rebuild on a New galaxy with the scatter on, and speed it up if it dominates | none | done, PR #4028 |
| PERF.191 | The warm-up after an epoch change fails: "a stage queues at most 4000 units, not 4051" (bug) | none | done, PR #3120 |
| PERF.192 | The nebula field slab stage queues one unit per 50 pc slab with no cap handling, so a large galaxy can exceed the 4000-unit limit (bug) | none | done, PR #3731 |
| PERF.193 | The nebula block totals pass keeps the level-3 cover as Python dicts, about 2 GB on a 12 pc galaxy: hold it as numpy arrays (bug) | none | done, PR #3449 |
| PERF.194 | The phenomena stage progress line still says "186M to place": the weight is printed as a number of phenomena instead of work (bug) | none | done, PR #3726 |
| PERF.195 | Generation timing records are shown or no longer recorded: object_timing_stats and object_timing_samples (G5) | none | dropped, duplicate of PERF.197 |
| PERF.196 | Decide: show the object timing records or stop recording them (G5, step 1) | none | done, decided in reports/perf196-object-timing-decision-2026-10-31.md |
| PERF.197 | Carry out the object timing decision: show the records with a test, or delete the recording, the tables, the migration and the fingerprint entry (G5, step 2) | none | open |
| PERF.198 | Speed up util/detmath.matmul and cache equal gas_equilibrium.solve calls (finding 6) | none | done (Train 22 or earlier, 2026-11-11) |
| PERF.199 | The words "rough guess" are removed from every ETA, time left and time estimate display (bug) | none | done, PR #3271 |
| PERF.200 | Galaxy Map node cut bookkeeping: about half the busy time in the profile is string building, geometry recomputation and cache re-insertion | none | done (slice 1 PR 7317, slice 2 PR 7365, Lane 13, merged 10:24 AM EST 11-21; no slice 3) |
| PERF.201 | The neighborhood job test (test_api_job_runs, a_neighborhood_job_runs_its_sectors_through_the_wrapper) takes over 150 s because generation physics is slow on main: find the slow step and speed it up with identical values (bug) | none | done, PR #3633 |
| PERF.202 | Move each generating verb's starter handlers and start-time checks into the step units, so a verb is expressible as units in one run | none | done, PR #3857 |
| PERF.203 | The Generate page and job_runner follow one wrapper run: one command list, one run, with the page's progress, state and log files kept | none | done, PR #4100 |
| PERF.204 | An admin setting (off by default, never automatic) lets an admin's visit to an uncharted cell queue a one-sector generation run, and the page says queued (the later option 2 of PERF.149 rule 2) | none | open |
| PERF.205 | Keyset paging for the species list and the built phenomena list (slice 2 of the PERF.137 OFFSET audit) | none | done, PR #3916 |
| PERF.206 | Keyset walk for the octant and binary system group queries (slice 3 of the PERF.137 OFFSET audit) | none | done, PR #3929 |
| PERF.207 | planetgen planets and moons take --limit and --after (keyset), replacing OFFSET listing (slice 4 of the PERF.137 OFFSET audit) | none | done, PR #3935 |
| PERF.208 | A stored, indexed sector system count, density and quadrant so the remaining Sectors list sorts page by key (slice 5 of the PERF.137 OFFSET audit) | none | done, PR #3949 |
| PERF.209 | The generator battery digest costs about 30 s in every test process (its docstring says 3 to 5 s); the bright-star table build alone is 18 s | none | done, PR #4029 |
| PERF.210 | Cut the cost of GEN.992: re-finish only the bodies whose result can change after the star age is final | none | done, PR #4150 |
| PERF.211 | Phenomena and species list sorts that still sort the whole set per page: phenomena by type, descriptor, radius, sector and placed; species by homeworld and by system | none | done, PR #4009 |
| PERF.212 | The bright-star, phenomena and shell scatters take their params when their stage opens, not when the run is built | none | done, PR #4033 |
| PERF.213 | Link and settle take the started_at of the sectors stage when their stage opens | none | done, PR #3985 |
| PERF.214 | The sectors planner (_plan_sectors) runs in a worker inside the run, not in the starting process | none | done, PR #4013 |
| PERF.215 | An unfiltered planets or moons list pages by key: an index on planets (star_system_id, orbital_index) so the name-then-orbit order is served by the index | none | done, PR #3949 |
| PERF.216 | Find where the 50 pc spherical region count spends its time: the key statement is 3x to 10x slower than the research figure | none | done, PR #3992 |
| PERF.217 | The near list (near._systems_in_reach) reads the full row of every system in reach: list ids by the covering index and read names for the page only | none | done, PR #4019 |
| PERF.218 | run_plan._draw_sector_bands recomputes the bright-star band table for every capped cell: memoise it per (shell, luminosity floor) | none | done, PR #4075 |
| PERF.219 | The Systems list with a star type filter and the sector or octant sort pages with OFFSET only (a G filter matches about a tenth of the galaxy); move it to keyset paging, with a MySQL measurement at a full galaxy against the 50 ms target | none | done, PR #5214 |
| PERF.220 | Cap the workers of the bright-star and massive-star scatter stages by the memory available, so a run is not killed for running out of memory (bug) | none | done, PR #4560 (scatter workers capped at 60 percent of host memory at 600 MB each; Boss's kernel log confirmed the out of memory kill, 450 to 900 MB seen) |
| PERF.221 | A failed or killed unit names the wrong stage: the message says "unit 101 of stage 5" for a unit of stage 8 of 14 (bug) | none | done, PR #4576 |
| PERF.222 | Generation hosts: MySQL redo log is too small (InnoDB warns the checkpointer lags behind); setup recommends and checks innodb_redo_log_capacity (bug) | none | done, PR #4568 |
| PERF.223 | Protect MySQL (and Redis) from the kernel out of memory killer on a generation host: setup docs and update.sh recommend OOMScoreAdjust=-900 for mysql.service and a memory limit on the workers (bug) | none | done, PR #4570 |
| PERF.224 | Cheaper bright-table bound: fewer compositions per bin, so the star tables build about 1.7 times faster | none | dropped (Star 2 12:14 AM EDT as the lane reported: three compositions per bin is not a certified bound, the caches are not the lever, so as written it cannot be done) |
| PERF.225 | The galaxy shape's cluster field is built by a queued job in small saved chunks and kept between requests, so no web request rebuilds it (about 56 seconds) | none | done, PR #4641 |
| PERF.226 | Every generation stage has a measured worker memory, and the worker cap uses it, so no stage past the scatter can run the host out of memory | none | done, PR #5719 |
| PERF.227 | Starting a single scatter part from the Generate console on a fresh download kills the web daemon: five 'Truncated or oversized response headers' errors, an error 500, and the job reads 'stopped without finishing' (bug) | none | done, PR #5588 |
| PERF.228 | The rescore-habitability stage fails with a MySQL deadlock (error 1213) when four workers run its units at once (bug) | none | done, PR #5182 |
| PERF.229 | Every supergiant and bright-giant star type times out at 900 s in the fuzz test (bug) | none | done, PR #5096 |
| PERF.230 | Faster isochrone interpolation for the star tables: edge_point and end_state are about 60 percent of a table build, output identical | none | done, PR #4742 |
| PERF.231 | The class census hangs: a planet draw runs past the 45 s limit in 8 cells on main (bug) | none | done, PR #4880 |
| PERF.232 | test_galaxy_seed::test_a_new_seed_replaces_the_old_only_before_any_sector takes over 10 minutes in its sectors step: cold per-process evolved-track evaluation per cell (bug) | none | done, PR #5011 |
| PERF.233 | One command builds the entire Galaxy Map tile cache from scratch, for the nightly maintenance run after the orbital update | none | done, PR #4965 |
| PERF.234 | The warm-up's overall time left extrapolates the current step's speed over all remaining steps, so it reads hours when most steps are quick (bug) | none | done, PR #4942 |
| PERF.235 | A dropped terminal ends the warm-up's progress view: add planetgen warm --follow to watch a running warm-up from the run record, and survive a hangup | none | done, PR #5182 |
| PERF.236 | The prevalence draws with a forced habitable_world are too slow to finish: 600 systems did not finish in 5,000 s (about 0.9 s a system at baseline, several times that forced), and asteroid_belt +30 did not finish in 6,600 s (bug) | none | done, PR #5500 |
| PERF.237 | The warm-up's log line 'this chunk 64 nodes in 37 s' reads like a slowdown but is one worker's time for one chunk while about ten run side by side: say so in the line (bug) | none | done, PR #4942 |
| PERF.238 | Temperature coverage cost: the illumination and temperature series must stay about 20 ms a rocky body in bulk generation and in the bring-to-epoch recompute | none | done, PR #5282 |
| PERF.239 | A warm-up with nothing changed costs minutes: decide "already stored" from the cache keys, not by visiting every page | none | done, PR #4978 |
| PERF.240 | A system that bars habitable worlds costs about 12 s to draw against 3 s, because the late remakes and planet redraws that remove life-class bodies run again and again (bug) | none | retired, folded into GEN.1397 |
| PERF.241 | A system with every orbit flag forced on takes 15 to 96 seconds on main, so 19 tests time out at 900 s (bug) | none | done, PR #5447 |
| PERF.242 | Lower or short-circuit REQUEST_PLANET_DRAW_BUDGET for hot O and B stars: a forced habitable world makes the placement loop draw the whole system 8 times and spend the 60-planet request budget | none | done, PR #5273 |
| PERF.243 | Perf guard for the gravity grid: the densest place's sector grid under a set time on the reference machine, and a reference file for the lane machine's pair rate | none | done, PR #5227 |
| PERF.244 | A cheaper per-body air solve: surface_air.solve redraws the outgassed mixture about 8 times per body (14 gas-equilibrium solves per body); warm-start or cache the mixture across the fixed-point iterations | none | done, PR #5316 |
| PERF.245 | The warm-up takes every worker, so indexing, searches and sector lists cannot get one: share workers round robin between task types | none | done, PR #5408 |
| PERF.246 | A planet draw takes more than 45 seconds at A0V hot and K0III hot cells in the class census (machine speed or a slow draw) | none | done, PR #5439 |
| PERF.247 | Job queue: a job can declare that it requires another job, so the round robin never picks one that cannot run yet; jobs with no declared dependency still run together | PERF.245 | done, PR #5439 |
| PERF.248 | Queue page: show the jobs held by a declared requirement (held, since when, waiting on which job), from requires.held_jobs | PERF.247 | done, PR #5461 |
| POP.1 | Government ownership of systems | 12 (2026-09-24 01:32Z to 02:18Z); 9 (2026-09-24 01:57Z to 02:02Z); 7 (2026-09-24 02:25Z to 05:38Z); 6 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 15 (2026-09-30 16:44Z); 16 (2026-09-30 16:49Z); 17 (2026-09-30 16:51Z to 18:09Z); 34 (2026-09-30 18:14Z); 39 (2026-09-30 18:39Z to 18:41Z); 59 (2026-09-30 19:02Z to 19:17Z); 63 (2026-09-30 20:01Z to 20:27Z); 46 (2026-09-30 20:07Z); 50 (2026-09-30 20:08Z to 20:48Z); 51 (2026-09-30 20:43Z to 2026-10-01 04:37Z) | done in 7.49.0, PR #169 (optional since 7.58.2, PR #180) |
| POP.2 | Names for dominant species on living worlds | 13 (2026-09-24 01:32Z to 02:18Z); 10 (2026-09-24 01:57Z to 02:02Z); 8 (2026-09-24 02:25Z to 05:38Z); 7 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 16 (2026-09-30 16:44Z); 17 (2026-09-30 16:49Z); 18 (2026-09-30 16:51Z to 18:09Z); 35 (2026-09-30 18:14Z); 40 (2026-09-30 18:39Z to 18:41Z); 60 (2026-09-30 19:02Z to 19:17Z); 64 (2026-09-30 20:01Z to 20:27Z); 47 (2026-09-30 20:07Z); 51 (2026-09-30 20:08Z to 20:48Z); 52 (2026-09-30 20:43Z to 2026-10-01 04:37Z) | done in 7.49.0, PR #169 |
| POP.3 | Database of spacefaring species | 14 (2026-09-24 01:32Z to 02:18Z); 11 (2026-09-24 01:57Z to 02:02Z); 9 (2026-09-24 02:25Z to 05:38Z); 8 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 17 (2026-09-30 16:44Z); 18 (2026-09-30 16:49Z); 19 (2026-09-30 16:51Z to 18:09Z); 36 (2026-09-30 18:14Z); 41 (2026-09-30 18:39Z to 18:41Z); 61 (2026-09-30 19:02Z to 19:17Z); 65 (2026-09-30 20:01Z to 20:27Z); 48 (2026-09-30 20:07Z); 52 (2026-09-30 20:08Z to 20:48Z); 53 (2026-09-30 20:43Z to 2026-10-01 04:37Z) | done in 7.49.0, PR #169 |
| POP.4 | Younger and older civilizations | 15 (2026-09-24 01:32Z to 02:18Z); 12 (2026-09-24 01:57Z to 02:02Z); 10 (2026-09-24 02:25Z to 05:38Z); 9 (2026-09-24 02:53Z to 2026-09-30 17:58Z); 18 (2026-09-30 16:44Z); 19 (2026-09-30 16:49Z); 20 (2026-09-30 16:51Z to 18:09Z); 37 (2026-09-30 18:14Z); 42 (2026-09-30 18:39Z to 18:41Z); 62 (2026-09-30 19:02Z to 19:17Z); 66 (2026-09-30 20:01Z to 20:27Z); 49 (2026-09-30 20:07Z); 53 (2026-09-30 20:08Z to 20:48Z); 54 (2026-09-30 20:43Z to 2026-10-01 04:37Z) | done in 7.49.0, PR #169 |
| POP.5 | Population pages: species, polities, dominant species, territory (unnumbered in TODO.md) | none | done after 7.58.2, PR #184 |
| POP.6 | Territories overlay on the Galaxy Map (unnumbered in TODO.md) | none | done in 7.54.0 (PR #179) and 7.58.1 (PR #181) |
| POP.7 | Tech levels for technological species | none | done, PR #1461 |
| POP.8 | A tech-level design from the six domain indices | none | done, PR #1422 |
| POP.9 | A tech level generated for every technological species | none | done, PR #1461 |
| POP.10 | Facility types: programmable, picked from a dropdown, with affiliation and Green/Yellow/Red ratings | none | done, PR #1524 |
| POP.11 | Scatter space vessels and stations for the races in their territories | none | open |
| POP.12 | List every species that could live in a given environment, and give every species its environment limits | none | done, PR #1554 |
| POP.13 | A species editor: create and edit species and their environment limits | none | open |
| POP.14 | A race is only placed where it can survive: a placement check and a consistency check over the data | none | done, PR #2651 |
| POP.15 | A per-item technology level table for the species fit: which equipment item a species can field at which tech level | none | done, PR #2766 |
| POP.16 | Design: settlements and nation-states on a planet with a technological civilization (the tech gate, nation count and dominance laws, the city size law, the city to nation draw, space ports), with the sources and stand-in tiers | none | open |
| POP.17 | Which worlds get settlements: the tech gate and the planet inputs (habitable land area, carrying capacity) for a species whose civilization is dated | none | open |
| POP.18 | Nation-states on a planet: how many, their land shares, names, governments, power and which are dominant | none | open |
| POP.19 | Cities: the capital and the ten largest cities of a planet, their populations, names and positions on land | none | open |
| POP.20 | Cities belong to nation-states: a probability draw weighted by city size and nation dominance, with the capital in the dominant nation | none | open |
| POP.21 | Station and space port scatter: orbital stations, space ports and starbases placed for each nation and polity from the tech gate, as stored facilities | none | open |
| POP.22 | The settlements stage: its own command, its place in the galaxy run and the rescan rules | none | open |
| POP.23 | Pages and API for nations, cities and ports: the planet page sections, nation and city pages, species and polity links | none | open |
| POP.24 | Settlements become dynamic: nations and cities grow, borders and dominance shift and cities change hands over time | none | open |
| POP.25 | Option: how many space-faring governments the galaxy has (a number, or natural), on the Generate page, the CLI, the API and the stored plan | none | open |
| POP.26 | Generate toward the requested number of space-faring governments by tilting the odds that a species becomes space-faring (nothing forced, nothing cancelled), homeworlds spread apart, and report what came out | none | open |
| POP.27 | Territories of several worlds and sectors: every government's homeworld is inside its territory, a government that really reaches only its own system holds one system and the page says why, and the check is a test | none | open |
| POP.28 | Show the governments: the option and result on the Generate page and galaxy page, a government page with its worlds, systems and sectors, and the territories overlay legend | none | open |
| POP.29 | Design: the world population simulation from habitability scores and the trade routes between spaceports (partner selection, hop runs, the global route list, the map filters, the nearest-route query) | none | open |
| POP.30 | World population simulation from habitability scores: population, carrying capacity and growth state for every world with a civilization, as its own command and galaxy stage | none | open |
| POP.31 | Population on the pages and API: world population, capacity and share of capacity on the planet, species and polity pages | none | open |
| POP.32 | Trade partners: which spaceports trade with which, by the gravity model on population and distance, with a cap per port and hubs | none | dropped, folded into POP.33 |
| POP.33 | Generate the trade routes: a hop-based run on the navigation graph between each pair of spaceports, saved in the one global route list | none | open |
| POP.34 | The global trade route list: a page and an API every account can read, with filters by polity, route length, hop count and spaceport | none | open |
| POP.35 | Dynamic world populations: populations step forward with the nightly update from the stored growth state, so cities and capacity follow the habitability scores over time | none | open |
| POP.36 | Dynamic trade routes: routes grow, shift and close as populations, ports and territories change, using the same hop pathfinding | none | open |
| POP.37 | Facility ratings read Suitability, the food rung and the life scores: Health and Housing use only PHI-4 today | none | done, PR #3276 |
| POP.38 | Species traits and facility needs read the homeworld and host: dose, pressure, air, thermal range, day length and the equipment kit (G1) | none | dropped, superseded by POP.40, POP.41, POP.42, POP.43 |
| POP.39 | Facility constants are registered with a tier and tweak level, and a facility's richness reads the host's stored composition (G6) | none | dropped, superseded by POP.44, POP.45 |
| POP.40 | Species traits take radiation tolerance, pressure and air tolerance, thermal range and day length from the homeworld (G1, step 1) | none | open |
| POP.41 | Facility ratings (health, housing, maintenance, resources) read the host's dose, pressure, air and temperature (G1, step 2) | none | open |
| POP.42 | Facility need and upkeep read the equipment kit the host requires (eq_body_*, eq_rad_suit*, eq_gas_filter, eq_co2_scrub, eq_dust, eq_supply*, eq_shelter*, outside_hours) (G1, step 3) | none | open |
| POP.43 | Settlement and facility pages say why: the species traits and the host's dose, air and kit behind each rating (G1, step 4) | none | open |
| POP.44 | Register the facility constants (_WEIGHTS, FACILITY_HOST_RICHNESS, FACILITY_KIND_SIZE, FACILITY_RATING_*) in the GEN.725 registry with tier and tweak level (G6, step 1) | none | open |
| POP.45 | A facility's richness reads the host's stored composition and resource scores instead of a per-type constant (G6, step 2) | none | open |
| POP.46 | Politics constants as settings and registry rows: the reach cap (100 ly), the hysteresis margin, the contested ratio, the cohesion gain and loss, the split threshold and the city growth spread, each with tier and tweak level in GEN.725 | none | open |
| POP.47 | Station and vessel places are physics-checked: a station or ship is placed only in orbit inside the stable fraction of the body's Hill radius, at a Lagrange point, in a belt or at rest at a point in a frame, and an unstable orbit is refused | none | open |
| POP.48 | Claim strength and frontier ownership in the political step: strength is population times a tech factor times cohesion, a system goes to the polity with the largest strength over distance, and it changes hands only when a challenger beats the holder by the hysteresis margin | none | open |
| POP.49 | Contested systems and the derived war state: a system whose two best claims are within the contested ratio is marked contested, and two polities with a contested frontier are at war, which closes trade between them and changes nothing else | none | open |
| POP.50 | Cohesion and splits: a polity's cohesion rises on contested frontier systems and falls with the share of territory far from its capital, and below the split threshold the polity splits along its weakest line into polities of the same species | none | open |
| POP.51 | Planet level in the political step: nations drift in dominance by a slow power score, cities change nation by the same weighted draw as at generation re-run with current dominance (the dominant nation keeps its capital), city sizes grow by a proportional law with a spread capped by carrying capacity, and ports follow their city's owner | none | open |
| SEC.1 | Lock out an IP after failed logins | 61 (2026-10-01 01:15Z to 05:29Z) | done, PR #220 |
| SEC.2 | Security audit findings of 2026-09-30 (new parent) | none | done in 7.5.0, PR #112, except SEC.17 to SEC.19 |
| SEC.3 | Seeded admin/password login claimable | 39 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.4 | Web-user compromise can become root via the installer | 40 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.5 | HTML pages have no rate limit | 41 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.6 | /tmp fallback for jobs and tile cache can be hijacked | 42 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.7 | Debug log is mode 0666 | 43 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.8 | Login time reveals which usernames exist | 44 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.9 | Changing credentials leaves other sessions logged in | 45 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.10 | Sector wiki link accepts any scheme | 46 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.11 | /api/databases lists the control schema | 47 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.12 | Public endpoints return raw database errors | 48 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.13 | CSRF token not tied to the login session | 49 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.14 | New API key's value rides in the flash cookie | 50 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.15 | Nothing sets config.json's permissions | 51 (2026-09-30 19:02Z to 20:27Z) | done in 7.5.0, PR #112 |
| SEC.16 | Hardening (HSTS, lock file, login backoff, input bounds) | 52 (2026-09-30 19:02Z to 20:27Z); 39 (2026-09-30 20:07Z to 22:53Z) | done: HSTS in 7.5.0 (PR #112); rest as SEC.17 to SEC.19 |
| SEC.17 | Per-username login backoff (cited as "39a") | 39a (2026-09-30 22:33Z to 22:51Z) | done in 7.14.1, PR #131 (see note 8) |
| SEC.18 | Upper bounds on admin generation inputs (cited as "39b") | 39b (2026-09-30 21:37Z to 22:27Z) | done in 7.10.2, PR #118 (see note 8) |
| SEC.19 | Hashed lock file for pip dependencies (cited as "39c") | 39c (2026-09-30 21:39Z to 21:54Z) | done in 7.7.0, PR #119 (see note 8) |
| SEC.20 | Log every failed and locked login with its address | none | done, PR #217 |
| SEC.21 | Keep the per-username backoff in the control database | none | done, PR #220 |
| SEC.22 | Trusted-device cookie so lockouts can't shut out the real admin | none | done, PR #221 |
| SEC.23 | Wrong current passwords on /account aren't counted (bug) | none | done, PR #221 |
| SEC.24 | Refuse common and breached passwords | none | done, PR #221 |
| SEC.25 | Check the password hashing cost and re-hash on login | none | done, PR #221 |
| SEC.26 | Two-factor sign-in (TOTP) for admins | none | done, PR #221 |
| SEC.27 | A fail2ban filter and jail for login brute force (was: a fail2ban recipe in the deployment docs) | none | done, PR #221 |
| SEC.28 | An always-on log in the standard log location | none | done, PR #217 |
| SEC.29 | Two-step sign-in on pyotp, QR codes on segno | none | done, PR #612 |
| SEC.30 | Login and request rate limits on Flask-Limiter with Redis storage | none | done, PR #643 |
| SEC.31 | Signing in as admin works but shows a "form expired" error (bug) | none | done, PR #457 |
| SEC.32 | Argon2id password hashing, a 1,024-character password limit and the `__Host-` cookie prefix | none | done, PR #2667 |
| SEC.33 | Release gate: a full security code audit of the whole code base, done before every major or minor version change (8.1 first) | none | open |
| SEC.34 | Upgrade Pillow from 12.3.0 to 13.0.0 in both lock files (37 advisories fixed in 13.0.0) | none | done, PR #3141 |
| SEC.35 | The picture upload opens the file with every format Pillow knows before refusing all but PNG, JPEG and ICO: restrict the formats on open | none | done, PR #3141 |
| SEC.36 | Avatars may be GIFs, animated GIFs included: a new avatar picture kind with its own format list and decoder limits | none | done, PR #3192 |
| USR.1 | User accounts | none | open |
| USR.2 | Accounts with roles: user, moderator, admin and Owner | 64 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.3 | SMTP settings in the admin config | 65 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.4 | Invite-only sign-up by unique link | 66 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.5 | Email loop for setting and resetting passwords | 67 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.6 | Owner transfer | 68 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.7 | A user-level interface with bookmarks | 69 (2026-10-01 02:13Z to 05:29Z) | open |
| USR.8 | Every signed-in user can generate a one-off system | none | open |
| USR.9 | `seo.privacy_note` text, "download my data" and "delete my account" on the account page | none | open |
| USR.10 | Users add their own objects (ships and stations) and track their movement on the map | none | dropped, superseded by USR.29, USR.30 |
| USR.11 | A "home" field on user accounts: where the Galaxy Map zooms to when it opens | none | open |
| USR.12 | Permission catalogue and one `can()` check: user, moderator, admin and Owner as data | none | open |
| USR.13 | Moderator role: assign and remove it on the admin accounts page, with the audit entry | none | dropped, folded into USR.27 |
| USR.14 | Move every route, page and command from "is admin" checks to permission checks | none | open |
| USR.15 | Submit an edit request: a user proposes an edit and the plan engine computes what it would change | none | open |
| USR.16 | Request queue: who sees what | none | open |
| USR.17 | Approve, reject or send back a request, by role: moderators decide user requests, admins decide moderator requests | none | open |
| USR.18 | Approver screen: the requester's note, the plan preview and the decision buttons | none | open |
| USR.19 | Comments on a request between the requester and the approver | none | open |
| USR.20 | "My requests" in the user interface: state of each request and withdraw | none | dropped, folded into USR.16 |
| USR.21 | Request lifecycle: stale, withdrawn and expired requests | none | open |
| USR.22 | Request limits: a per-user cap on open requests, a rate limit, and blocking a user from requesting | none | open |
| USR.23 | Email notices: a request was submitted, decided or sent back | none | open |
| USR.24 | Audit view for roles and requests: who changed a role, who asked, who decided | none | dropped, folded into ADM.68 |
| USR.25 | Headline of 10.0: roles and permissions, user edit requests and moderators | none | open |
| USR.26 | Roles in sessions, API keys and route guards; the Owner rules; the accounts CLI | none | open |
| USR.27 | Admin Users page: list accounts, promote, demote, disable and delete | none | open |
| USR.28 | Account tokens: one issue-and-redeem library for invite, first-password, reset, email-change and owner-transfer links | none | open |
| USR.29 | Vessel and station objects: add, move along a course and list, with ownership | none | open |
| USR.30 | Add a ship or station from a page and see it and its track on the maps | none | open |
| USR.31 | The Owner account stub: one Owner row and a role check, enough for the Owner-tier settings of ADM.86 in 8.1 | none | done, PR #3083 |
| USR.32 | Optional account sync between PlanetGen and the wiki site (spakr): one sign-in for both, as a later feature | SEC.47, USR.28 | open |
| UX.0 | Bugs and small fixes (standing item) | none | open while it holds bugs |
| UX.1 | Class reference pages | 56 (2026-10-01 01:19Z to 04:37Z) | done in 7.46.0, PR #167 |
| UX.2 | Menus sized to what they hold (bug) | 62 (2026-10-01 01:44Z to 05:29Z) | done, PR #528 |
| UX.3 | Warn every visitor while a background job changes the galaxy | 87 (2026-10-01 03:26Z to 05:29Z) | done, PR #2086 |
| UX.4 | Phenomenon pages (new parent) | none | done (UX.17 and UX.18) |
| UX.5 | Place facilities from the web interface | 31 (2026-09-30 18:14Z); 36 (2026-09-30 18:39Z to 2026-10-01 04:37Z) | done in 7.47.0, PR #167 |
| UX.6 | Every distance in its most meaningful unit | 1 (2026-09-30 18:14Z to 22:15Z) | done in 7.10.0, PR #122 |
| UX.7 | Planet list: type chip, habitable-moon chip, belt distances | 2 (2026-09-30 18:14Z to 22:36Z) | done in 7.12.0, PR #126 |
| UX.8 | A less dense top bar (gear menu) | 3 (2026-09-30 18:14Z to 22:36Z) | done in 7.11.0, PR #126 |
| UX.9 | Tag search: collapsible groups and phenomena | 4 (2026-09-30 18:14Z to 2026-10-01 00:34Z) | done in 7.22.1, PR #135, and 7.29.0, PR #143 |
| UX.10 | Timestamps in the viewer's own time zone | 14 (2026-09-30 16:51Z to 18:09Z); 22 (2026-09-30 18:14Z to 23:48Z) | done in 7.21.0, PR #135 |
| UX.11 | Paginated list of every system | 59 (2026-09-30 20:01Z to 20:27Z); 46 (2026-09-30 20:08Z to 23:48Z) | done in 7.20.0, PR #135 |
| UX.12 | System page: one ordered list of everything in orbit | 61 (2026-09-30 20:01Z to 20:27Z); 48 (2026-09-30 20:08Z to 22:36Z) | done in 7.12.0, PR #126 |
| UX.13 | One meaningful-unit ladder for speeds | 102 (2026-10-01 05:27Z to 05:29Z) | done, PR #234 |
| UX.14 | One meaningful-unit ladder for time periods | 103 (2026-10-01 05:27Z to 05:29Z) | done, PR #234 |
| UX.15 | Put an object's data beside its 3D render when there's room (bug) | 105 (2026-10-01 05:43Z to 05:54Z) | done, PR #195 |
| UX.16 | Always leave space between buttons (bug) | none | done, PR #195 |
| UX.17 | A view that suits each phenomenon | 25 (2026-09-30 18:14Z to 2026-10-01 05:05Z) | done in 7.57.0, PR #178 |
| UX.18 | Show phenomena's octant and nearest systems | 26 (2026-09-30 18:14Z to 2026-10-01 04:37Z) | done: storage in 7.33.0 (PR #149), pages in 7.48.0 (PR #167) |
| UX.19 | Asteroid belt rows: density, range, top minerals; no Zone column (bug) | none | done, PR #213 |
| UX.20 | Scientific notation past 4 digits before the decimal point (bug) | none | done, PR #216 |
| UX.21 | Clean up the web interface: overlapping buttons and dead controls (bug) | none | done, PR #707 |
| UX.22 | Meaningful units for every measurement | none | done, PR #1504 |
| UX.23 | A shared unit-ladder module | none | done (shipped as src/planetgen/util/ladders.py; its entry left TODO.md earlier) |
| UX.24 | Sector contents: rogue planets after systems and phenomena, and expanded rows the full table width (bug) | none | done, PR #487 |
| UX.25 | Rogue planets: octant and a small map symbol beside each name (bug) | none | done, PR #490 |
| UX.26 | Edit and admin actions as a button that opens a menu (bug) | none | done, PR #558 |
| UX.27 | System page: the system and navigation buttons on one row that doesn't overlap (bug) | none | done, PR #539 |
| UX.28 | Investigate icons instead of words on buttons | none | done, PR #490 |
| UX.29 | Every comet in a system shows its type as a link (bug) | none | done, PR #487 |
| UX.30 | Planet information without the Markdown render | none | absorbed into UX.105 |
| UX.31 | Editing a star system: an edit button with a quick menu, not a long panel (bug) | none | done, PR #533 |
| UX.32 | Planet rows show the class only, without the type and moon labels | none | merged into UX.100 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| UX.33 | Filter phenomena by their classes and types (bug) | none | done, PR #606 |
| UX.34 | The sector summary calls white dwarfs "B-type" and "A-type" systems (bug) | none | done, PR #448 |
| UX.35 | The NAV page route shown horizontally, wrapping onto several lines on narrow screens | none | done, PR #879 |
| UX.36 | Scientific notation starts too early for whole numbers (bug) | none | done, PR #457 |
| UX.37 | A UX sweep: remove redundant and duplicate controls so the interface gets out of the way | none | done, PR #671 |
| UX.38 | The nebula and remnant diagrams' "-" button does nothing at the 1 ly limit (bug) | none | done, PR #590 |
| UX.39 | Markdown rendered by the markdown library | none | done, PR #759 |
| UX.40 | Buttons, menus and dialogs from Shoelace web components | none | done, PR #544 |
| UX.41 | Tables on TanStack Table and TanStack Virtual | none | done, PR #606 |
| UX.42 | In-universe wording across the interface | none | done, PR #1466 |
| UX.43 | A visual design built like a pilot's starmap and navigation console | none | open |
| UX.44 | Search: mutually exclusive tags should combine with OR, the rest with AND (bug) | none | done, PR #457 |
| UX.45 | Bookmark management | none | open |
| UX.46 | Wiping the galaxy wipes the bookmarks | none | open |
| UX.47 | A bookmark manager: list, rename, sort, group and delete | none | open |
| UX.48 | Charted regions as bookmarks that frame and outline the region | none | open |
| UX.49 | Form fields as Shoelace components (sl-input, sl-select, sl-checkbox) across the site | none | done, PR #3387 |
| UX.50 | One short hint per map, the rest behind a Help entry | none | done, PR #640 |
| UX.51 | Cards that repeat the page title | none | done, PR #663 |
| UX.52 | Sector name repeated on every Contents row | none | done, PR #654 |
| UX.53 | The same star shown three times on a system page | none | done, PR #654 |
| UX.54 | Search shows empty result groups and echoes the query | none | done, PR #671 |
| UX.55 | Home and Systems repeat other pages’ tables | none | done, PR #671 |
| UX.56 | Admin hub repeats the gear menu | none | done, PR #632 |
| UX.57 | Two controls both called Reset | none | done, PR #637 |
| UX.58 | Move Current into the Steps menu | none | done, PR #637 |
| UX.59 | One breadcrumb trail on map pages | none | done, PR #640 |
| UX.60 | The Slabs rail has nothing in it at the top level | none | done, PR #637 |
| UX.61 | System Map: Measure distance floats beside an empty gap | none | done, PR #640 |
| UX.62 | Map pages jump 64 px left | none | done, PR #637 |
| UX.63 | One action bar on every object page | none | done, PR #618 |
| UX.64 | Action buttons are all solid primary, with no hierarchy | none | done, PR #620 |
| UX.65 | Facts and links mixed in the Sector header chips | none | done, PR #635 |
| UX.66 | “Cube edge” on arc-shaped sectors | none | done, PR #617 |
| UX.67 | Wikitext and Markdown buttons | none | done, PR #648 |
| UX.68 | System Admin menu lists every planet and moon | none | done, PR #646 |
| UX.69 | Tables are cut off on phones with no cue | none | done, PR #659 |
| UX.70 | The result page repeats the route and puts the map last | none | done, PR #648 |
| UX.71 | NAV landing page | none | done, PR #648 |
| UX.72 | Gear menu mixes unrelated things; the admin hub is not the hub | none | done, PR #632 |
| UX.73 | Sector wiki link form on the Admin hub | none | done, PR #632 |
| UX.74 | Generate page shows an empty Current job card | none | done, PR #617 |
| UX.75 | Admin menus on the sector and phenomenon pages sit in the page body, not the action bar | none | done, PR #679 |
| UX.76 | Icons and highlights follow the light and dark theme (bug) | none | done, PR #800 |
| UX.77 | The class list is alphabetized (bug) | none | done, PR #797 |
| UX.78 | Unit preference: Automatic, Metric only or Customary | none | done, PR #1562 |
| UX.79 | Python and JS round half-way values differently (bug) | none | done, PR #843 |
| UX.80 | Negative values that round to zero print "-0" (bug) | none | done, PR #843 |
| UX.81 | Time symbols Gyr, Myr, kyr in place of Gy, My, ky; AU from 1,000,000 km; scientific text below mantissa 1e-3 | none | done, PR #1504 |
| UX.82 | Theme checks after PR #800: SVG currentColor, two Shoelace contrast failures, alpha in --bg-subtle | none | done, PR #4708 |
| UX.83 | Generation steps that run long show no progress bar of their own: linking new sectors to their neighbours, the phenomenon scatter and others (bug) | none | done, PR #895 |
| UX.84 | Every sub-step must show a progress bar that starts by itself when it is predicted to take over 15 seconds (bug) | none | done, PR #930 |
| UX.85 | Button menus open out of sight and make the user scroll to see them (bug) | none | done, PR #932 |
| UX.86 | The Galaxy Map controls take too much room: buttons too large and filters one character wide (bug) | none | done, PR #936 |
| UX.87 | The system list shows uncharted systems: every scattered star, with its location and a way to generate it | none | done, PR #1097 |
| UX.88 | Say "uncharted" instead of "unbuilt" or "not generated" in all user-facing text outside Generate and admin | none | done, PR #1049 |
| UX.89 | Staged jobs show wrong stage counts and numbers, and skipped stages are not listed (bug) | none | done, PR #1057 |
| UX.90 | Explain the habitability chips in the web interface: a visible legend with the equipment labels, colours, thresholds and scores | none | done, PR #1065 |
| UX.91 | Planet and moon description carries a full PHI-4 explanation, each colour factor and why | none | done, PR #1104 |
| UX.92 | A Bookmark button for planets, moons and belts | UX.45 | open |
| UX.93 | No TODO code (like PERF.67 or NAV.42) appears anywhere a user can see it, with a test that fails if one does | none | done, PR #1378 |
| UX.94 | Gravity map wording: the legend, the mode names and the Map help text | none | done, PR #5276 |
| UX.95 | Tables show their rows first and fill the filter-menu counts a moment later | none | done, PR #1299 |
| UX.96 | A table that hits the statement limit says the database is busy and retries, instead of failing with a 502 | none | done, PR #1267 |
| UX.97 | Search results: each panel runs under its own time limit and is fetched on its own | none | done, PR #1315 |
| UX.98 | The Generate log has odd wording and mixed section headers (bug) | none | done, PR #1369 |
| UX.99 | Rogue planets do not show their surface gravity (bug) | none | done, PR #1355 |
| UX.100 | Planet and moon lists show habitability as symbols, not notes | none | done, PR #2784 |
| UX.101 | The PHI-6 symbols as vector shapes in the icon library, both themes, coloured by rating | none | done, PR #2706 |
| UX.102 | One logging standard for every output the user or an admin reads: the same timestamps, format, dividers and step markers everywhere | none | done, PR #4450 |
| UX.103 | Design note for the description layer | none | done, PR #1496 |
| UX.104 | Build the document model for stars, pairs, planets, moons, belts, comets and the overview | none | done, PR #1509 |
| UX.105 | The system page builds every body's detail from the document model as HTML tables | none | done, PR #2206 |
| UX.106 | CLI output as plain text by default, Markdown and wikitext on request | none | done, PR #1533 |
| UX.107 | Units in the description go through the ladders | none | done, PR #2240 |
| UX.108 | Describe phenomena, sectors, galaxy and facilities in the same Document | none | done, PR #2206 |
| UX.109 | Remove the old per-class description text | none | done, PR #2234 |
| UX.110 | The phenomena count on the overview page is wrong (bug) | none | done, PR #2124 |
| UX.111 | Reads, API and web wording on shells | none | done, PR #1607 |
| UX.112 | Maintenance mode: the site is closed to everyone but admin while the maps are rebuilt | none | done, PR #1607 |
| UX.113 | The sector page shows the profile of any address in the reach, and heavy cells and far neighbourhoods warn before they run | none | done, PR #1919 |
| UX.114 | Scatter-row pages list the stored members and the map shows a system mass | none | done, PR #1989 |
| UX.115 | Interface update: every page and control works with the spherical grid, 96-bit IDs, the new phenomena and the region queries (stage after the sphere and generation stages) | none | open |
| UX.116 | Sliders for every scatter and fill limit: one limit_slider with a number box, in three new segments under the scatter-limits row of the Generate page | none | done, PR #1911 |
| UX.117 | The Apply filters button on the phenomena list disappears while the list loads (bug) | none | done, PR #1778 |
| UX.118 | Slow pages show a progress bar while their data loads: the search page and the phenomena list pages | none | done, PR #2089 |
| UX.119 | An HTML renderer for the Document: facts, rating and composition tables, with unit spans, in both themes | none | done, PR #2206 |
| UX.120 | The system page and the one-off system page use it: every body's detail from the Document | none | done, PR #2206 |
| UX.121 | The logging layer and the written standard | none | done, PR #3049 |
| UX.122 | The command line, the job log files and the downloadable log use the layer | none | done, PR #3600 |
| UX.123 | The Generate page log, the admin log pages and update.sh output use the layer | none | done, PR #3540 |
| UX.124 | One form-field look and error slot, piloted on the search, nearby and list-filter fields | none | done, PR #2716 |
| UX.125 | The Generate page and the one-off system page on the field macro | none | done, PR #3184 |
| UX.126 | The admin pages and the edit dialogs on the field macro | none | done, PR #3387 |
| UX.127 | The Galaxy Map block menu offers Generate again | none | done, PR #3567 |
| UX.128 | Map side panels and other browser call sites take Quantity | none | done, PR #2801 |
| UX.129 | Saved lists in the browser and in the account: one store with a local and an account backend | none | done, PR #2544 |
| UX.130 | Console design brief: colours, type, panel shapes and iconography, approved by Boss | none | open |
| UX.131 | Console tokens, type and base template in both themes | none | open |
| UX.132 | Console look for the shared components: buttons, tables, panels, status chips, icons and the maps' chrome | none | open |
| UX.133 | `GET /polities` and `GET /species` answer 404 before the population pass has run: show an empty page instead (bug) | none | done, PR #2124 |
| UX.134 | Generate page: the galaxy type shows what the seed drew and can be pinned | none | open |
| UX.135 | One simple vector outline per galaxy family in the icon library: spiral, barred spiral, lenticular, elliptical, irregular and dwarf spheroid | none | done, PR #4721 |
| UX.136 | The data tables' own row fetches (scroll and sort) wait on a page job when the answer is slow, like the pages do | none | done, PR #2999 |
| UX.137 | The Generate page, the settings and the command line set the halo and the satellite galaxies switches, each through its own command, and say what they are | none | open |
| UX.138 | Pages, symbols and descriptions for the new rows: moons of wanderers, free brown dwarfs as stars, unbound comets | none | open |
| UX.139 | Display reads the registry: ladder rungs take their symbol and factor from it, and the 21 format wrappers become one format_quantity entry | none | done, PR #2490 |
| UX.140 | Browser table: the registry generated to JS beside unitladders.js, and the repeated browser constants removed | none | done, PR #2571 |
| UX.141 | List pages for every kind: systems, stars, planets, moons, belts, comets and each phenomenon type, and the name search, read the object index with keyset paging | none | done, PR #2408 |
| UX.142 | The viewing windows scale to the browser window so the controls are always in view without scrolling the page | none | done, PR #4772 |
| UX.143 | A dedicated page for every kind of item: star, planet, moon, belt, comet, each phenomenon, nebula, cluster, system, sector and region, reached from its Object ID | none | open |
| UX.144 | Every item page says where the item is: links up the chain (galaxy, sector, system, parent star or planet) and the nebula or other region that contains it | none | done earlier (PR 2485 (every item page says where it is); found in Lane 07's stale sweep, 11-16) |
| UX.145 | The admin menu opens past the edge of the visible screen on the Sector Map (and possibly on other pages) (bug) | none | done, PR #2416 |
| UX.146 | The top menu bar: Lists moves into the gear menu, the header search becomes an icon-only button, Nearby goes under Nav as Plot Course then Nearby Search (bug) | none | done, PR #2610 |
| UX.147 | The Generate page has no clear way to generate only a galaxy plan, with no scatter, to see the sector layout on the galaxy screen and add sectors by hand (bug) | none | done, PR #2729 |
| UX.148 | Log output from Generate is no longer in a fixed-width font (bug) | none | done, PR #2838 |
| UX.149 | Chemical names and formulas in the HTML output use subscripts and superscripts, as water (H2O) with a subscript 2 (bug) | none | done, PR #2767 |
| UX.150 | Pages, lists, search, filters, the API and the map markers show and filter by the derived class and the PHI-6 colour; the class wording and the descriptions follow the rule table | none | done (retired in the TODO docs pass of 2026-11-29) |
| UX.151 | Icons for Microbial, Flora, Fauna and Sentient life, with a 0 to 9 digit, drawn as a small cluster next to the PHI-6 icons, both themes | none | done, PR #2733 |
| UX.152 | Planet and moon pages, lists, the system page and the API show the four life scores in the cluster; the old Microbial, Complex life and Human operability line goes | none | done, PR #3038 |
| UX.153 | Search offers a Needs tick per equipment item, the habitability levels help page and the describer sentences read the needs list, and no sentence says none | none | done, PR #3038 |
| UX.154 | Lists and the system page show the equipment lists as chips: solid for required, outlined for recommended | none | done, PR #2844 |
| UX.155 | The /lists planet and moon pages show the PHI-6 symbols in a Habitability column and the API fields carry them (UX.100 part 2) | none | done, PR #2784 |
| UX.156 | The planet and moon item pages show the PHI-6 symbols (UX.100 part 3) | none | done, PR #2784 |
| UX.157 | Every sprite icon draws as a solid black shape because the site's Content-Security-Policy refuses the sprite's own style element (bug) | none | done, PR #2890 |
| UX.158 | Info panel line: how this colour was worked out, which inputs and whether partial or full quality | none | done, PR #4511 |
| UX.159 | Remove the old /<name>.py CGI redirects (web/old_urls.py) and the old NAV from_id and to_id parameter translation, with their tests | none | done, PR #2873 |
| UX.160 | The search icon button opens a box over the page: it should go straight to the search page (bug) | none | done, PR #2884 |
| UX.161 | After a galaxy reset the counts on the main page do not change even though the database has been wiped (bug) | none | done, PR #2884 |
| UX.162 | The plan prints a "Where the plan's time went" table in every galaxy plan; it should show only in debug mode or with a --timing flag (bug) | none | done, PR #2877 |
| UX.163 | Every planet and moon page and the descriptions carry a Required line and a Recommended line for the equipment, on every run | none | done, PR #2883 |
| UX.164 | The wipe line reads "Wiped 75 tables (about 1 row)" (bug) | none | done, PR #5239 |
| UX.165 | Class pages and names come from the rule rows | none | done, PR #2781 |
| UX.166 | The habitability icons display as intended in Chrome but draw as solid black shapes with tiny coloured dots in Firefox, even with a fully cleared cache (bug) | none | done, PR #2890 |
| UX.167 | Rewrite the equipment category row sentences from the needs list instead of the 10-15 wording | none | done, PR #2902 |
| UX.168 | Property sheet registry and GET /api/objects/<ref>/sheet, with a completeness test against column_units.py | none | done, PR #3003 |
| UX.169 | Children API GET /api/objects/<ref>/children and the sector-level tree feed | none | done, PR #3003 |
| UX.170 | Rebuild item.html: header, Location chain with the Inside remainder, siblings, property sheet, description and children | none | done, PR #3003 |
| UX.171 | bodyview.js: the page rendered example from data-look, with the colour note and a browser test | none | done, PR #3003 |
| UX.172 | Tree component: partial, script, keyboard and screen-reader behaviour, no-script fallback and narrow-screen layout | none | done, PR #3003 |
| UX.173 | System page: stars table and body list become the tree; remove the dropdown rows and move species, facilities and the admin menu to the object page | none | done, PR #3011 |
| UX.174 | Sector page: Contents rows expand into the tree, keeping facets, sort, jump and paging at the top level | none | done, PR #3011 |
| UX.175 | The same page anatomy for phenomena, facilities, clusters and regions (absorbs the UX.143 remainder) | none | done, PR #3065 |
| UX.176 | Link sweep: object_url, search, lists, describer references and the map popup View button all open /object/<ref>; delete body_anchor, bodyanchor.js and the row-highlight styles | none | done, PR #3011 |
| UX.177 | Tests for the object pages: a page-walk for every kind, tree browser tests, accessibility, no-script, a huge sector, a moon of a moon-less planet and an unknown ID | none | done, PR #3011 |
| UX.178 | Docs for the object pages: docs/design/interface/object-pages.md, the route list, body-rendering.md and the sheet registry rules | none | done, PR #3011 |
| UX.179 | Sitemap entries and an Open Graph image for object pages (optional, can wait) | none | open |
| UX.180 | A Help menu in the top bar on the search-icon side that holds Classes and Habitability; the separate Habitability levels links go away | none | done, PR #2867 |
| UX.181 | Every habitability symbol, life score and equipment or Habitable chip links straight to its section of the habitability page | none | done, PR #2867 |
| UX.182 | The standalone Planet class, Spectral class and Luminosity class links go away and the class text itself links to its section | none | done, PR #2867 |
| UX.183 | Facility pages: add the facility kind to the object index and resolver so /object/facility:<ID> works | none | done, PR #3060 |
| UX.184 | Star cluster and region pages: stored cluster and region objects and their object pages | none | done, PR #3065 |
| UX.185 | Phenomenon pages: paragraph text and neighbour links from the stored row | none | done, PR #3045 |
| UX.186 | Pages show the X-ray luminosity, the microquasar flag and the spider millisecond pulsar kind of an accreting compact binary | none | done, PR #3775 |
| UX.187 | Pages, lists, the API and the help text show every physics rectification output | none | done, PR #5187 |
| UX.188 | Captain-first object pages, step C0: the GLANCE registry, the At a glance panel partial and its test (every key is in the sheet; the page renders the panel above the sheet) | none | done, PR #3116 |
| UX.189 | Captain-first object pages, step C1: planet and moon pages | none | done, PR #3116 |
| UX.190 | Captain-first object pages, step C2: star and star system pages | none | done, PR #3134 |
| UX.191 | Captain-first object pages, step C3: sector pages | none | done, PR #3134 |
| UX.192 | Captain-first object pages, step C4: phenomenon pages | none | done, PR #3134 |
| UX.193 | Captain-first object pages, step C5: belt, comet, facility, cluster and superbubble pages | none | done, PR #3134 |
| UX.194 | Captain-first object pages, step C6: galaxy page | none | done, PR #3134 |
| UX.195 | Every page has a proper heading outline: one h1 for the title, then h2 and below for each section and table, with no skipped level (bug) | none | done, PR #3196 |
| UX.196 | Every page gets an automatic table of contents built from its headings (bug) | none | done, PR #3196 |
| UX.197 | The habitability icons link to the habitability section of the planet information page, not to the help page (bug) | none | done, PR #3150 |
| UX.198 | The Atmosphere section of the planet property sheet shows 14 empty rows (bug) | none | done, PR #3196 |
| UX.199 | Pages show raw or placeholder values: "not stored" rows in At a glance, and a raw key such as Technological_civilization (bug) | none | done, PR #3196 |
| UX.200 | The Location block lists a system and its star separately when they share a name, shows "not inside any nebula" style lines, and links the Galaxy (bug) | none | done, PR #3188 |
| UX.201 | A Nav button on object pages opens one menu: navigate from here, navigate to here, nearby locations (bug) | none | done, PR #3188 |
| UX.202 | Remove the "How the composition was found" line from the object pages (bug) | none | done, PR #3188 |
| UX.203 | Pages state a missing thing in one sentence instead of a table of zeros: no life, no atmosphere (0 Pa), effectively no water | none | done, PR #3188 |
| UX.204 | Every collapsible section on an object page starts collapsed | none | done, PR #3188 |
| UX.205 | Object pages show the day and night time shares, moons with the extra night from their planet | none | done, PR #3755 |
| UX.206 | Link-preview (SEO and social) images for pages with a rendered image or map view are a cached snapshot of that view | none | open |
| UX.207 | Breadcrumb bar: the system link is labelled "System" and the star link carries the star(s) name (bug) | none | done, PR #3188 |
| UX.208 | Fill audit of the property sheet: sample bodies of every class, every sheet column filled or not applicable by a rule, no "not stored" for an applicable column | none | done, PR #3629 |
| UX.209 | Object pages order: At a glance, then About, then the Properties list, then the other details (bug) | none | done, PR #3196 |
| UX.210 | Map infoboxes and labels: the orbit infobox eccentricity and every other number on a map says what it is and its unit (scan) (bug) | none | done, PR #3347 |
| UX.211 | Pages, lists, search, Nearby and the admin pages: every number carries a unit, a noun or a label (scan) (bug) | none | done, PR #3210 |
| UX.212 | Admin pages show bare numbers: the statistics and queue tiles (stat-value 0, 18) and the admin settings values carry no unit or noun (bug) | none | done, PR #3423 |
| UX.213 | Generate page task option values show as bare numbers (1, 2, 4, 6): name what they count (bug) | none | done, PR #3725 |
| UX.214 | Search, object lists, Nearby and the API filter and sort by Suitability, the four life scores (Flora, Fauna, Sentient, food) and PHI-6: today they only draw the PHI-6 symbol column | none | done, PR #3518 |
| UX.215 | Object pages: the table of contents is a menu on the left side, one entry for each section heading, and the location links sit in a Location row of the at-a-glance table | none | done, PR #3573 |
| UX.216 | Object pages: the "Rendered example" panel gets an in-universe navigation title | none | done, PR #3573 |
| UX.217 | System and planet pages name the zones: "Ecosphere / Habitable Zone", "Hot Zone", "Cold Zone", each with its range in appropriate units, instead of "Zone E" | none | done, PR #3573 |
| UX.218 | The class letter on pages is a link to the page for that class (Class M and the rest) | none | done, PR #3573 |
| UX.219 | Planet pages: Atmosphere and Composition are each a heading followed by their table; the composition table is the planet's actual composition by mass | none | done, PR #3573 |
| UX.220 | Planet pages: a short summary paragraph generated from the data replaces "It is a temperate world"; it holds no details, class, surface conditions, safety equipment, PHI-6 summary, sustainability or life scores | none | done, PR #3573 |
| UX.221 | Planet pages: a Life paragraph (only when the world has life) and a Civilization / Political paragraph (only when it has a civilization), in paragraph form from the life scores and the polities | none | done, PR #3573 |
| UX.222 | Planet pages: the section order is About planet, Table, Summary, Life, Civ / Political, PHI-6 table and details with Radiation and Survival equipment, Atmosphere, Composition, each a heading in the TOC menu | none | done, PR #3573 |
| UX.223 | Resource pages: belts, fields, giants and icy bodies show their resources, and lists, search and the API filter and sort by resource and score | none | open |
| UX.224 | A planet's chips and description never show Habitable, Inhabited and Habitable class together: only the most specific one (bug) | none | done, PR #4452 |
| UX.225 | Search, object lists, Nearby and /api/search filter and sort on every stored physical number: gravity, temperature, pressure, orbit, day, star mass, dose, field, ocean depth, moon count and gases (G4) | none | done, PR #4806 |
| UX.226 | Numeric range filters and sort keys for the stored physical values: one engine in db/query.py and the /api/search parameters (G4, step 1) | none | done, PR #4523 |
| UX.227 | The search page shows range controls for the physical values, with units, and the active filters as chips (G4, step 2) | none | done, PR #4552 |
| UX.228 | The object lists and Nearby filter and sort by the same physical values (G4, step 3) | none | done, PR #4802 |
| UX.229 | Colour contrast of the habitability life scores and tree-leaf stats passes 4.5 to 1 in both themes (bug) | none | done, PR #3280 |
| UX.230 | The Generate system page options have a valid listbox parent so axe aria-required-parent passes (bug) | none | done, PR #3280 |
| UX.231 | Sector and object pages say "in Vang Zarh Region" in the at-a-glance block, hidden when the position is in no charted region (regions chain, step 5) | none | done, PR #3616 |
| UX.232 | Search results: the planet link in a result row goes to a bad link while the star system link in the same row works (bug) | none | done, PR #3518 |
| UX.233 | The Map symbols key on the object pages | none | done, PR #3611 |
| UX.234 | Searching for all M class planets with the search button says it is preparing the results, loops and never shows data (bug) | none | done, PR #3498 |
| UX.235 | Pages that already have a table of contents also show the automatic contents bar, so the contents appear twice (bug) | none | done, PR #3515 |
| UX.236 | User preferences: a screen and storage for per-user settings, starting with the Galaxy Map region landing (frame or densest) | none | done, PR #4448 |
| UX.237 | Planet page Life section: Supports Class N, also supports, Has Class N at the X stage with its animal grade, the eats-drinks-breathes-gives-off block, the Life and air chart and the adaptation traits; the class number on lists | none | done, PR #3951 |
| UX.238 | The "On this page" table of contents on object pages goes under the tab bar, not off to the left (bug) | none | done, PR #3900 |
| UX.239 | Search for star systems by how many stars they hold: single, binary, trinary, quaternary and more | none | done, PR #4569 |
| UX.240 | Belt page data builder: the designated individual bodies (designation, mass, size, status, composition), the size table of the rest of the belt mass (counts, mass share and typical composition by diameter bin), and the density factor, as one pure structure | none | done, PR #4259 |
| UX.241 | Asteroid belt information page: route, template and API field showing the individually tracked bodies (by designation, each linked to its member page), the contents and sizes of the rest of the belt mass, and the density factor with its unit; link from the system page and the belt row | none | done, PR #5182 |
| UX.242 | Systems tables: Stars, Objects and Habitable world columns replace the Binary column (All systems table and the search Systems panel) | none | done, PR #4216 |
| UX.243 | Day-and-night counter on every object page: a clock counting the object's own day at its real rate, with the state word, shown separately from the spin animation speed (spin.js compresses periods onto 20 s to 10 min per turn, stand-in SP1, L4) | none | done, PR #4729 |
| UX.244 | Slow and tidally locked bodies look frozen on screen: spin.js clamps every period over 1000 h to one turn per 600 s (stand-in SP1, L4), so Eakkar IV (class V, rotation 46.8 days, locked to its orbit) never visibly turns (bug) | none | done, PR #4254 |
| UX.245 | Tidally locked moon faces its planet in the System Map, and the locked label is drawn on the sensor view picture itself (follow-up to UX.244) (bug) | none | done, PR #4266 |
| UX.246 | Search page Star: Spectral Class and Star: Luminosity Class tags list only the types already stored, so a small database offered 2 types; list every class the generator produces with a count of 0 for a type no star holds yet (bug) | none | done, PR #4261 |
| UX.247 | The "On this page" menu on object pages is a single sideways-scrolling row (UX.238); restore the grouped list of sections and subsections (left column on wide windows, list under the title on narrow ones) (bug) | none | done, PR #4263 |
| UX.248 | Abralinar (triple star: close A/B pair plus distant C): Abralinar I is drawn circling the system barycenter instead of the A/B pair it orbits, and nothing says the system is a close pair orbited by a third star (bug) | none | done, PR #4268 |
| UX.249 | The "On this page" menu should sit in one row across the top when every link fits without scrolling, and be the grouped list otherwise (follow-up to UX.247) (bug) | none | done, PR #4274 |
| UX.250 | Planet render: the terminator between night and day should be more of a crescent, showing more of the day side, and the "to star" arrow overlaps the render (bug) | none | done, PR #4462 |
| UX.251 | Planet and moon pages: a Life summary paragraph in At a glance, from the life readings | none | done, PR #4488 |
| UX.252 | Readability rewrite of ALL planet, moon and belt text: summary sentences, descriptions, notes, labels, class pages | none | done, PR #4799 |
| UX.253 | Readability rewrite of ALL star, system and star-class text: summary sentences, descriptions, notes, labels, spectral class pages | none | done, PR #4496 |
| UX.254 | Show a star's chemistry on its page: thin or thick disc branch, alpha enhancement, metal fraction and the dredge-up shift, from stored values with stellar_composition.star_makeup | none | done, PR #4540 |
| UX.255 | Remove the light-theme branches in the map scripts that black map backgrounds left unused | none | done, PR #4751 |
| UX.256 | Cancelling a job from its job page returns to the page the visitor came from, or the jobs page (bug) | none | done, PR #4656 |
| UX.257 | Object page life text: the life readings table overflows a phone and the species link fails contrast (bug) | none | done, PR #4734 |
| UX.258 | The describer writes the hours outside in a day with a raw format (build.py line 516), failing the wording-agrees-with-the-index test (bug) | none | done, PR #4749 |
| UX.259 | Uncharted star and phenomenon pages, lists, infobox and map labels show the local name with its sector, not 'Uncharted G2V star <row id>' | none | done, PR #6132 |
| UX.260 | Later: an all-sky 'sky from this star' page: the whole sky seen from a chosen star, as a map of the celestial sphere | none | open |
| UX.261 | Explainer links read as talking down and repeat links the page already has: drop the repeats, reword the rest to "More information" | none | done, PR #4950 |
| UX.262 | Planet and moon page Life section: the adaptation traits of the living class (the last piece of UX.237) | none | dropped, folded into GEN.876 |
| UX.263 | The belt page reads the belt density module: wire planetgen.physics.belt_density into the belt page data builder, or delete it | none | done, PR #5187 |
| UX.264 | The planet page no longer shows the atmosphere (sky) colour row: the chip and word such as 'pale blue' vanished from the page (bug) | none | done, PR #5207 |
| UX.265 | Look and theme preference: a look (cockpit, chart, phosphor) times a theme (system, light, dark), stored on the account and in the browser, chosen in Preferences and the gear menu | none | open |
| UX.266 | Chart room look layer: the daylight-chart tokens of the mockup as a second look, in light and dark, with the shared components restyled by tokens only | none | open |
| UX.267 | Phosphor look layer: the single-hue phosphor tokens of the mockup as a third look, in light and dark, with the shared components restyled by tokens only | none | open |
| UX.268 | Console look on panels, dialogs and the one status chip (with its symbol or word), by tokens only | none | open |
| UX.269 | Console look on the icon sprite and the maps' chrome (Galaxy, Sector and System Map controls), by tokens only | none | open |
| UX.270 | Console look on the admin shell and admin pages, by tokens only | none | open |
| UX.271 | The polity history page: a timeline of its territory, cohesion, splits and trade totals, and the journal feed on the API | none | open |
| UX.272 | Replace the galaxy quadrants with the names of the charted regions: the galaxy page table, the sectors list, the sector page and /api/sectors show the regions where sectors are charted | none | done, PR #5227 |
| UX.273 | Sensor (Rendered) view for every item: a rendered picture of the selected item beside the chart views | none | open |
| UX.274 | Streamline the View menu further: fewer entries, grouped by task, the same on the Galaxy, Sector and System Maps | none | open |
| UX.275 | Sensor registry and API: one registry of kind, look builder and painter (web/lib/sensor.py, static/sensorview.js) and GET /api/objects/<ref>/sensor, with a test that fails for any kind in describe/sheet.py that has no entry | none | done, PR #5249 |
| UX.276 | Object page: the rendered example becomes the Sensor view, the first panel for every kind, with a Sensors show readout line and estimate labels | none | done, PR #5258 |
| UX.277 | Map layer registry fields for the View menu: heading, keywords, common flag and a settings hook, every existing layer given its heading, and a guard test that fails for a layer with none | none | done, PR #5239 |
| UX.278 | Shared View menu builder for the Galaxy, Sector and System Maps: DOM calls only, headings with counts, collapse state kept in the visitor preferences, and a mark where a setting differs from its default | none | done, PR #5252 |
| UX.279 | Search filter for the View menu: a function with tests that filters entries by name and keywords and opens the matching groups, behind no visible control yet | none | done, PR #5254 |
| UX.280 | Galaxy Map Menu rewired onto the shared builder: Chart View with its wedge, grid, stem and side strip controls tucked beneath it and greyed until it is on, Color by, Center, the steps and the charted-regions list | none | open |
| UX.281 | View menu search box, Reset to default row and the common row: find a setting, a reset that shows only when something has changed, the few common switches always visible | none | open |
| UX.282 | Named View presets (Simple, Habitable worlds, Civilizations) as a small drop-down at the top of the View menu | none | open |
| VIEW.1 | View from a planet | none | dropped, folded into VIEW.18 |
| VIEW.2 | A starmap seen from a planet. RESEARCH WITH BOSS FIRST | 83 (2026-10-01 02:55Z to 05:29Z) | dropped, split into VIEW.6 to VIEW.17 (2026-12-23) |
| VIEW.3 | Render the view as a PNG, with constellations | 84 (2026-10-01 02:55Z to 05:29Z) | dropped, split into VIEW.6 to VIEW.17 (2026-12-23) |
| VIEW.4 | Constellation names in the name generator | 85 (2026-10-01 02:55Z to 05:29Z) | open (8.2, sky foundations; restored to TODO.md 2026-12-23) |
| VIEW.5 | Light-travel positions: where an object appears to a distant observer | none | done, PR #719 |
| VIEW.6 | Settle the handedness of the generated galaxy before mapping real sky coordinates | none | open |
| VIEW.7 | Sky tiers and the backfill cost measurement | none | done, PR #5500 |
| VIEW.8 | A dust model for the sky: the galactic extinction law and `nebulae.extinction_av` | none | open |
| VIEW.9 | Replace the BC_V table with a published relation ([R1392] or [R4407]) | none | done, PR #4508 |
| VIEW.10 | A HYG calibration test: a generated sky has about 9,000 stars at V <= 6.5 | none | merged into VIEW.12 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| VIEW.11 | Photometry library: apparent magnitude, bolometric correction, blackbody colour and the extinction law | none | open |
| VIEW.12 | Sky catalogue: the stars an observer sees, with direction, brightness and light-time | none | open |
| VIEW.13 | Galactic band: the glow of the unresolved stars and dust along each line of sight | none | open |
| VIEW.14 | Orientation and horizon: the planet's own sky, time of day and twilight | none | open |
| VIEW.15 | Whole-sky PNG: Hammer-Aitoff projection, written with numpy and zlib, cached and served by the API | none | open |
| VIEW.16 | Constellations: the seeded partition over the brightest stars, stored per system, named by the codec, with Bayer labels | none | open |
| VIEW.17 | Constellation overlay: SVG lines and names over the sky chart, and the planet-sky card | none | open |
| VIEW.18 | Headline of 9.0: the view from a planet, with its starmap, its picture and its constellations | none | open |
| VIEW.19 | System sky S1: measure the backfill cost of a 6.5 and a 7.5 magnitude sky on a real galaxy, and settle the luminosity-versus-mass ledger question | none | done, PR #5500 |
| VIEW.20 | System sky S2: photometry for the sky on arrays: apparent magnitude, the galactic dust law and the cool-star rule | none | done, PR #4961 |
| VIEW.21 | System sky S3: sky vectors on arrays with light-travel time: advance to the sky's time, retarded position, age at the retarded time, remnant visibility | none | done, PR #4959 |
| VIEW.22 | System sky S4: sphere query by luminosity for charted stars, bright_stars, scattered phenomena and cluster members, on db/region.py | none | done, PR #4987 |
| VIEW.23 | System sky S5: the sky catalogue galaxy/sky.py from stored stars: sky_from(observer, limit), excluding the observer system, with a tiers-reached report | none | done, PR #4990 |
| VIEW.24 | System sky S6: the sky tier table: the floor against distance from the visibility physics, registered in GEN.725 | none | done, PR #4977 |
| VIEW.25 | System sky S7 (lock): charting builds the sky tiers: when a system is charted, the cells its sky needs are built with the existing backfill | none | done, PR #5334 |
| VIEW.26 | System sky S7b: a one-off command for sectors charted earlier: build the sky tiers on demand (Generate console and CLI) | none | open |
| VIEW.27 | System sky S9: the glow band of the unresolved stars, with galactic dust only, ray-marched and cached per 50 pc cell | none | done, PR #4964 |
| VIEW.28 | System sky S10: sprite data for nebulae and remnants: angular size, surface brightness, extinction | none | done, PR #4962 |
| VIEW.29 | System sky S11: the packed sky list format: a Python writer, a JavaScript reader and one test that holds both | none | done, PR #4979 |
| VIEW.30 | System sky S12: calibration test against the HYG catalogue on a developer machine: a generated sky has about 9,000 stars at 6.5 | none | done, PR #5334 |
| VIEW.31 | System sky S13: GET /system/<uid>/sky: builds and caches the packed list and reports the tier state and counts, and takes ?limit= | none | done, PR #5041 |
| VIEW.32 | System sky S14: skylight.js: magnitude to opacity, size and colour, the GLSL twins, with a node test | none | done, PR #4958 |
| VIEW.33 | System sky S15: skysphere.js: one points object centred on the camera, the vertex shader with the light-time passes driven by the orbit clock | none | done, PR #5034 |
| VIEW.34 | System sky S16: the band layer: a sphere shader sampling the glow image with dither and grain | none | done, PR #5047 |
| VIEW.35 | System sky S17: wire the sky into systempage3d.js and createSystemView: on and off in preferences, a filling-in note and poll, a fallback without WebGL | none | done, PR #5049 |
| VIEW.36 | System sky S18: sprites for nebulae and remnants, and luminous black holes, neutron stars and quasars as points | none | done, PR #5049 |
| VIEW.37 | System sky S19: picking and hover text for the sky ('seen as it was N years ago'), with links for charted stars | none | done, PR #5061 |
| VIEW.38 | System sky S20: design note, help text, citations and GEN.725 rows for the system sky | none | done, PR #5063 |
| VIEW.39 | System sky S21 (optional): aberration of the observer's motion, default off | none | open |
| VIEW.40 | System sky S22 (optional): cross-fade between the Galaxy Map's stars and the sky at the system, after the continuous zoom | none | open |
| VIEW.41 | System sky backfill is three orders slower than planned: a coarser block draw for the sparse bright bands, and a ring of faint stars near the observer | none | done, PR #5034 |
| VIEW.42 | The System sky route reports built_to_pc 0.0 after a full chart because it does not read the VIEW.25 ledger (bug) | none | done, PR #5334 |
| VIEW.43 | Dust model built from the galaxy's own gas: planetgen/physics/dust_model.py with the column and layer-thickness tables, and the stand-ins DU1 to DU5 | none | done, PR #5239 |
| VIEW.44 | The sky reads the gas-built dust model: galaxy/sky.py, galaxy/sky_band.py and generation/sky_tiers.py take the two tables through the dust dict, and the table hash is in their cache keys | none | done, PR #5239 |
| VIEW.45 | Re-baseline the HYG calibration test (VIEW.30) for the new dust, in dust-free and default-dust modes, in the small and the Milky Way sized galaxy | none | done, PR #5534 |
| VIEW.46 | The dust layer's thickness comes from the galaxy potential's vertical force (GEN.115) and the 40 pc floor goes | none | open |
| VIEW.47 | Sky charting runs by default: the Generate console, the API job and the setup call the sphere draws and the floor table of VIEW.25 (--sky-limit is opt-in today) | none | done, PR #5363 |
| VIEW.48 | dust_model.py raises a cosh overflow RuntimeWarning for stars far above the plane (the result is right, the warning is noise) | none | done, PR #5536 |
| VIEW.49 | (bug) stars_in_sphere misses the built black holes, neutron stars and quasars of generated sectors | none | open (unassigned, was bug hunt) |

## Tree IDs to flat IDs

The dotted IDs used from PR #189 (about 06:05Z on 2026-10-01) to the
flat-ID PR, and what they are now. Top-level tree IDs (`MAP.2`, `GEN.4`)
kept their numbers; every subitem got the next number in its category,
in tree order. The tree had a standing `UX.0` "Bugs and small fixes"
parent; it is gone, and its bugs are top-level items (UX.15, UX.16).

| Tree ID | Flat ID |
|---|---|
| ADM.1.1 | ADM.5 |
| ADM.1.2 | ADM.6 |
| ADM.1.3 | ADM.7 |
| ADM.1.4 | ADM.8 |
| GEN.4.1 | GEN.10 |
| GEN.4.2 | GEN.11 |
| GEN.4.3 | GEN.12 |
| GEN.4.4 | GEN.13 |
| GEN.4.5 | GEN.14 |
| GEN.5.1 | GEN.15 |
| GEN.5.2 | GEN.16 |
| GEN.5.3 | GEN.17 |
| GEN.5.4 | GEN.18 |
| GEN.5.5 | GEN.19 |
| GEN.5.6 | GEN.20 |
| GEN.7.1 | GEN.21 |
| GEN.7.2 | GEN.22 |
| GEN.1439 | A plan stores no container for each globular cluster | none | done, PR #5775 |
| GEN.1480 | XUV atmosphere loss uses the tide-inflated radius, not the uninflated one (follow-up of GEN.1470) | GEN.1470 | done, PR #5869 |
| GEN.1481 | Sky backfill and ring walks: cut the cell visits (8.3e9 at a 7.5 sky) by pruning mass rings by block or a recursive Poisson split (audit C11) | none | done, step 1 read found no Poisson split needed; step 2 filed as GEN.1485 and GEN.1486 (Lane 13, 2026-11-09) |
| GEN.1482 | Read link-neighbors and the other whole-run reads for rescans (audit S6, not read in detail), and fix what the read finds | GEN.1477 | done, closed as a finding (Lane 14 retime, 2026-11-09) |
| GEN.1483 | Nebula block sums left by the field slabs as they are drawn, the same pattern as GEN.1476 (audit C3) | GEN.1476 | done, closed as a finding (Lane 12 measured 2026-11-09: 1M nebulae 14 s and 314 MB, no change needed) |
| GEN.1484 | Circumbinary planets lose light to the mutual eclipses of their two stars: a per-planet factor in the stored light | GEN.1462 | done (Train 22 or earlier, 2026-11-11) |
| GEN.1485 | Cost the sparse mass rings by block in sky_tiers.build, so a ring that holds few stars is not walked cell by cell | none | done, PR #5898 |
| GEN.1486 | Finer ring edges for the sky backfill: measure, then try narrower rings so fewer stars are drawn than shown | GEN.1485 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1487 | Isotope record for comets, interstellar comets and belt members, from the ice fractionation law already built | none | done, PR #5842 |
| GEN.1488 | Isotope record for star surfaces | none | done, PR #5852 |
| GEN.1489 | Cosmic-ray production of cosmogenic isotopes on airless and ocean-covered surfaces, and beryllium-10 and aluminium-26 in air | none | done, PR #5869 |
| GEN.1490 | Mantle against ocean isotope split, and the xenon excess from iodine-129 and plutonium-244 | none | settled by the derive-not-store decision |
| GEN.1491 | Comet activity distance scales with the host's luminosity, not a fixed Sun-based constant | GEN.1444 | done (Train 22 or earlier, 2026-11-11) |
| GEN.1492 | A companion star's secular excitation of a belt: forced eccentricity and inclination of belt members from the other stars of the system | GEN.1451, GEN.1450 | done (eccentricity and periapsis forcing earlier; tilt functions PR 6940; tilt wired in Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6946) |
| GEN.1493 | The air reads the dust and comet influx: late accretion from the belts and giants of the system feeds the planet's atmosphere, which needs the planet and belt generation order changed | GEN.1440, GEN.1453 | open |
| GEN.1494 | Giant planet density read: is the generated giants' median density (1.4 to 1.8 g/cm3) too dense against observed giants | none | done, closed as a finding (Lane 21 read, 2026-11-09) |
| GEN.1495 | (bug) Giant air: the ice caps do not settle for some giants (MixtureError in mixture_giant.cap_ices, seed 533), one in 700 systems | none | done, PR #5867 |
| GEN.1496 | (bug) Rogue planets store a day and a daylight as if a star lit them: day share 0.5, daylight of half a rotation, latitude bands in 'polar day and night' | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1497 | The effect ledger's kind-4 per-body numbers: store the history numbers that cannot be recomputed | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1498 | The refill-effect-ledger job: fill ledger rows for systems drawn before the ledger existed, changing no result | GEN.1497 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1499 | Planets forced by a companion star: the companion's stellar term in the planets' secular exchange | GEN.1492 | done (slice 1 wired in Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6961) |
| GEN.1500 | Mutual inclination of the orbits of the stars in a binary or triple, so a companion can force inclination and Kozai pumping has an input | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1501 | Dark members of the orbit tree give light: neutron star cooling, black hole accretion disk, brown dwarf cooling, into the radiation field and the sky text | GEN.1443 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1502 | Tidal locking and spin-down torques from every body of a system, not only the host (GEN.1446 part 2) | GEN.1446 | done (Train 23, 2026-11-11) |
| GEN.1503 | Tidal heating from every body of a system (GEN.1446 part 3) | GEN.1446 | done (Train 23, 2026-11-11) |
| GEN.1504 | (bug) The secular exchange changes a planet's inclination and node but leaves its spin tilt and axis; test_spin red on main | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1505 | (bug) After the secular exchange moves an eccentricity, air and temperature are refreshed only above a 1e-4 change and a giant only when its radius moves; test_sweep_atmosphere red | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1506 | The Auto level of the Rogues dial means Few, not Normal | PERF.136 | done (Train 23, 2026-11-11) |
| GEN.1507 | The mantle's 136Xe/130Xe is a derived sheet line, like the 129Xe one (plutonium share scaled by birth 244Pu/238U) | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1508 | (bug) A system shows "Asteroid Belt 5" when it holds only one belt: belt numbers do not start at 1 | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1509 | Design: belt bodies at or above the smallest planet class floor get full planet status | GEN.1070 | done (already delivered: reports/belt-bodies-as-planets-2026-11-09.md, built by GEN.1510 in Train 25, belt-evolution.md section 13; confirmed 10:00 PM EST 11-17) |
| GEN.1510 | Build: belt bodies at or above the class floor run through the planet generator and are stored as planets | GEN.1509 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1511 | Promoted belt bodies appear as planets in names, pages, lists and maps, and in the census | GEN.1510 | done (PR 6852, Lane 06, merged 9:29 AM EST 11-16: belt page and API list the planets a belt made, the old belt designation leads to the planet, the planet sheet and scene API name the belt (made_from_belt), census report tests/audit/belt_promotion_census.py; names, maps and class census were already right) |
| GEN.1512 | Atomic phosphorus and the other phosphorus gases above 6000 K are missing from the gas table | none | done (Train 23, 2026-11-11) |
| GEN.1513 | (bug) EquilibriumError 'no convergence' on a very hot, very high-pressure giant in cap_ices / equilibrium_at | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1514 | Pebble flux decays smoothly after the first million years instead of a step at the pebble end (GEN.1473 stand-in DE3) | GEN.1473 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1515 | Pebble lag window scales with the disk's drift speed instead of a fixed 0.05 Myr per AU (GEN.1473 stand-in DE5) | GEN.1473 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1516 | Nitrogen, sulfur and noble gases follow the drifted ice weights in a giant's envelope enrichments (N2, NH3, H2S, Ar, Kr, Xe volatility lines) | GEN.1473 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1517 | (bug) The water drift model starts the gas inside each ice line as pure evaporated ice, so an early-gathering giant gets no argon, krypton, xenon or CO2 carbon | GEN.1473 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1518 | Giant gas-gathering age from a pebble accretion efficiency (stand-in DE9), so the drift model reaches Sun-like giants | GEN.1517 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1519 | Provenance of the planetesimals a giant accretes (where they formed), so noble gases reach the envelope through solids that froze them | GEN.1514 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1520 | The disk outer edge: research the observed gas and dust disk sizes by stellar mass and replace the 18 snow line multiplier (tuning.DISK_OUTER_RADIUS_SNOWLINE_MULTIPLIER) | GEN.1514 | done (PR 7118, Train 45, PR 7202, merged 4:36 AM EST 11-18: gas disk edge 100 au x (M/Msun)^0.5 with scatter 2; fixes 7164, 7172) |
| GEN.1521 | Chain-aware spacing test for tight chains of small planets (N-body screen follow-up) | GEN.1468 | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1522 | (bug) A giant next to a very hot star (27,560 K quoted air) crashes the build: the gas table ends at 20,000 K | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1523 | Wire the four built-but-unread physics modules: atmosphere_retention, helium_fractionation, hycean_candidate and small_body_composition.draw_ring | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1524 | Register the 15 ranked unregistered constants of the GEN.945 audit in the stand-in registry with a tier and tweak level | none | done, PR #5992 |
| GEN.1525 | Replace the shortlist constants that held data can check or derive: MIST ages, neutron star EOS maxima, Harris clusters, the mass function integral, the occurrence fit, pre-main-sequence tracks | GEN.1524 | done earlier (Lane 21, 11-11: registry rows AUD4 to AUD23 checked against held data, values unchanged, tests added; found stale by Lane 04, 4:56 AM EST 11-16) |
| GEN.1526 | One definition for repeated physical constants: ICE_DENSITY_KG_M3, BAND_COUNT, AVOGADRO, GAS_CONSTANT, LIQUID_WATER_DENSITY_KG_M3, WATER_MELTING_K | none | done, PR #5989 |
| GEN.1527 | Wire helium fractionation (W16): the envelope-loss history reaches the envelope mixture's helium budget at the capture step | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1528 | Effect-ledger storage of dark sources: store the member number and kind of a dark source (brown dwarf, neutron star, black hole) so a planet's ledger share for light includes them | GEN.1501 | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6958) |
| GEN.1529 | A standalone neutron star reads its surface temperature from dark_light.surface_temperature_k at the age since collapse, so a neutron star in a tree and a lone one agree | GEN.1501 | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6956) |
| GEN.1530 | Stripped helium star light: a luminosity from its mass (stellar-state tables) and an XUV share, in dark_light.source_of (stand-in row DL7 notes the gap) | GEN.1501 | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6962) |
| GEN.1531 | Roche-lobe overflow feeds a black hole: a companion that fills its lobe makes the hole a bright X-ray source (transfer rate from the companion's evolution state) | GEN.1501 | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6965) |
| GEN.1533 | Give the GEN.1497 body history table a reader: nothing in production code reads the stored history yet | GEN.1497 | done, PR #6747 (6:33 PM EST 11-15) |
| GEN.1534 | A Gaia nearby-stars sample fetched at setup replaces the stand-in separation distribution SEP1 (HYG is incomplete and mixes wide pairs) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1535 | Obliquity variation, part 3: wire the companion star's mode, store the range (two columns) for the seasonal swing, the Cassini state from the real precession constant, an oddity name for chaotic obliquity | GEN.1454 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1536 | The Cassini state of a planet's tilt from its real precession constant (needs the stored J2 or C22 figure), replacing the log-uniform stand-in | GEN.1535 | done earlier (commit 1137306dd6, merged 11-11, Release 8.0.4005: physics/cassini_state.py from J2 and C22; moon part GEN.1556; found stale by Lane 04, 4:53 AM EST 11-16) |
| GEN.1537 | Class and life census re-tag after trains 22 and 23 (epochs 144 to 146): re-measure the census shares and re-baseline the class and life ranges the trains moved | GEN.1501 | done, PR #6066 |
| GEN.1538 | Design check: settle the orbit before making the air (birth orbit, settle, air once) instead of making the air and remaking it after the settle | none | retired, superseded by GEN.1548 (air once on the settled orbit) |
| GEN.1539 | Scale the outer-disk belt start (tuning.PLANET_OUTER_GROWTH_AU, 11.36 au for every star) with the star's mass or disk size | GEN.1520 | done (PR 7214 with 7229 and 7232, Train 47, PR 7235, merged 9:53 PM EST 11-18: growth limit 11.36 au x (M/Msun)^0.7) |
| GEN.1540 | (bug) A rare captured moon's position radius is outside its allowed range (a wrong or stale frame), so test_orbital_motion fails by draw luck | none | done, Train 24 PR #6033 (b8a0163b7) |
| GEN.1541 | The tide a large asteroid or dwarf planet raises on its own moons (GEN.1464 part C) | GEN.1464 | done, covered by GEN.1510 (promoted belt planets carry moons and read tide_sources like any planet; PR 6824 pins it with tests, merged 6:24 AM EST 11-16; unpromoted asteroid binaries wait on a satellite size law source) |
| GEN.1542 | Per-planet dust supply for the Venus sulfur cloud set (the V8 species), so a planet's dust decides whether the V8 layer exists | GEN.1425 | done (slice 0 PR 7039, slice 1 PR 7049, 11-17) |
| GEN.1543 | (bug) The dust influx of physics/influx.py treats a system's belt and comet dust as an isotropic stream, so the Earth gets about 45 kg a year against 1e7 measured: fix the geometry and the scale, then rewire the V8 sulfur cloud dust to it | GEN.1542 | done (PR 7035, 3:52 AM EST 11-17: dust as a Poynting-Robertson disk, Earth 1.46e7 kg a year, was 45; V8 rewire waits on GEN.1542) |
| GEN.1544 | (bug) A planet's cosmogenic isotope rows (Al-26, Be-10) are first made before its magnetic field exists, so they use a field factor of 1.0 until the final-age pass remakes them | none | done, PR #6048 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1545 | (bug) A star whose age is raised for its planets is not evolved again, so its light, temperature, radius, type, X-rays, flares and spin stay at the first-guess age | none | retired, folded into GEN.1546 (no age raise, so no re-evolve) |
| GEN.1546 | Forward build, item 1: remove the age floor (age_needs, the age-raising code, the trim and belt rebuild after the bump, its retry reason) so the star is made once at its final age | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1547 | Forward build, item 2: key the dice of every end stage to the body (air, albedo, surface water, spin, giant interior), so a remake or a move never re-rolls | GEN.1546 | done, PR #6451 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1548 | Forward build, item 3: reorder the system build so each thing is made once (star, bare bodies, spacing, trims and belts, orbits settled, air, water and surface on the final orbit, class and life last) | GEN.1546, GEN.1547 | done, PR #6451 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1549 | Census re-tag after the forward build (items 1 to 3): re-measure the class, life, star and age census shares and re-baseline the ranges the new order moved | GEN.1548 | done (census, Lane 05, 11:14 PM EST 11-17: reports/gen1549-census-after-forward-build-2026-11-17; M-dwarf age pile gone, disk curve kept, life shift relayed to Boss and GEN.1791) |
| GEN.1550 | (bug) StarSystem._set_debris_disk clears a young star's class 0, I or II disk before its class check, so a young star that gets a belt loses its disk | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1551 | Each star gets its own disk dispersal time, drawn once from its own stream: a star holds a class 0, I or II disk only while younger than that time, and a close companion shortens it (GEN.1475 reads this time) | GEN.1546, GEN.1550 | done (slices 0 to 2; slice 2 in Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6975; the 10 Myr planet cut stays GEN.1552) |
| GEN.1552 | Bodies appear only once the star's own disk is gone: the fixed 10 Myr planet cut becomes the star's own dispersal time, with belts as the debris that follows | GEN.1551, GEN.1546 | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1553 | Census (add to GEN.1549): share of stars with a disk, with bodies, with neither, by age bin 0 to 1, 1 to 3, 3 to 6, 6 to 10 and 10 to 30 Myr, against the survey curve | GEN.1549, GEN.1551, GEN.1552 | retired, folded into GEN.1549 (the disk-age census row) |
| GEN.1554 | K and M dwarf zone edges against the greenhouse spectrum: K5V worlds are cold in the inner third of the zone | none | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1555 | (bug) The surface air solver has two stable answers near the moist limit and water's boiling point, and the fixed point flips or never settles (a hot CO2 air against a cool one, or a steam air against a frozen airless body) | none | done (PR 6800, Lane 03, 2:34 AM EST 11-16: solver work landed in GEN.1716, GEN.1718 and GEN.1646; start-dependent air bodies 2.5 percent, down from 15; 6800 adds start-independence tests; the 375 K pin is GEN.1579; PR 6103 closed as superseded) |
| GEN.1556 | The Cassini state of a moon's tilt from its real nodal regression (the planet's bulge and the star), part 2 of GEN.1536 | GEN.1536 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1557 | (bug) The class T and class I sentences describe a small core and mostly ices, but the stored bodies are rock-dominated (class T rock 50 to 70 percent, envelope 1 to 18 percent), and the day-counter line says "No solid surface" without saying the rock lies deep under the envelope | none | done, PR #6095 |
| GEN.1558 | Retire the stepped pressure caps (recipe row d6: d3 = 1 kPa and d4 = 10 kPa) so supply, sinks and escape set the air pressure, with the built energy-limited loss added to the escape subtraction in the same single pass | GEN.1546, GEN.1547 | done (PR 7203, Train 46, PR 7215, merged 6:54 AM EST 11-18: stepped 1 and 10 kPa pressure caps retired) |
| GEN.1559 | Rewire burn-down: every physics module, function, registry row, data file, dataset and column that the wiring guard lists as unread and not by design gets wired, retired or marked by design, class-moving ones first | none | open |
| GEN.1560 | Earth-mass planets in the temperate zone of FGK stars: the isolation-mass law gives a median 0.3 Earth masses at 0.7 to 2.5 AU, so add the merge of oligarchs (giant-impact stage) or fit the mass function to [R0572] | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1561 | Belt mass scale: belts hold a median 0.21 Earth masses, 25 percent hold over 1, and the largest member exceeds Earth's radius in 57 belts; decide whether planet-sized belts are intended and, if not, merge the tail into planets | GEN.1560 | done, PR #6370 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1562 | Sulfur dioxide airs are never made: classes A and Y are unreachable (1,391 of 1,392 airs hold under 3 percent SO2); decide whether volcanic bodies (Io-like, tidally heated, close super-Earths) get SO2 airs and wire the supply, otherwise mark A and Y reserved | none | closed as a finding (Lane 21, reports/gen1562/): class A occurs about 1 in 380 systems, Y none; surface redox already re-read each step, so no code change; a new item if Boss sets a target rate; sulfur package N1, N2, N4, N6 built as PR 6339 (Train 26) after Boss's card answer, speciation follow-up GEN.1670 |
| GEN.1563 | Ammonia-water fraction never reaches 0.1, so class X is unreachable (157 bodies pass every other condition); find where ammonia_water_mass_fraction is set and why it stays under 0.1 | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1564 | Freeze-out for every gas, sulfur (S2) included: add S2 to the saturation table and run the freeze-out for all gases, including hycean and ice worlds at low temperature (93 gas cases on 61 bodies are supersaturated, 36 bodies hold hot S2 at cold surfaces) | none | done, PR #6458 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1565 | Oxygen worlds keep too much carbon dioxide: all 9 temperate oxygen-rich worlds have CO2 over 1 kPa or a sea over 95 percent; reopen the GEN.1309 carbon draw-down question with this measurement | GEN.1403 | closed as a finding (Lane 14, /mnt/project-files/reports/gen1565-oxygen-worlds-slice0-2026-11-13.md): 27 of 29 temperate sea worlds have no land, so seafloor weathering sets their CO2 as published; a draw-down pass would be tuning to outcome; the lever is ocean cover (GEN.1566, GEN.1567, GEN.1570, GEN.1573), then re-run the census |
| GEN.1566 | Ocean cover is bimodal: 47 of 77 temperate sea worlds are 95 to 100 percent ocean and only 11 are 20 to 80 percent; research the water law (mantle cap, relief, delivered water) in the papers first, then fix the cover distribution (the biggest remaining physics lever after the pressure caps) | none | done as research (reports/water-land-split-h-m-o-2026-11-12.md section 9); builds are GEN.1567, GEN.1573, GEN.1574, GEN.1575 |
| GEN.1567 | Split ocean_fraction into liquid cover and a new ice_cover_fraction (land ice and sea ice apart), so the H, M and O gates read liquid cover only and ice worlds stop storing 1.0; land fraction for weathering is 1 minus liquid cover | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1568 | Temperature guards pile bodies up: the 2,000 K cap holds 131 bodies and the 375 K guard 32; list the classes they feed and check class N against the tier T5 note | none | done as a report (reports/guards-2000k-375k-2026-11-12.md); builds are GEN.1578 to GEN.1580 |
| GEN.1569 | One-off check of the class mix against Kepler: gas dwarfs are 30 percent of bodies and 37 percent of planets, T tripled while V and E fell; compare with the observed planet-radius mix | GEN.1549 | done (measured, Lane 05, 11:18 PM EST 11-17: T 11.3 percent of planets, FGK supply in the Kepler band; M-dwarf deficit filed as GEN.1793) |
| GEN.1570 | Class edges for H, M and O on liquid cover: O ocean_fraction 0.95 or more (was 0.8), M under 0.95 (was under 0.8), H unchanged (under 20 percent); no body changes letter today | GEN.1567 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1571 | Re-run the ocean cover histogram after the water-law decision and check that O is rarer than M | GEN.1566 | done (measured, Lane 05, 11:18 PM EST 11-17: ocean cover bimodal; O is not rarer than M only because M is 0, carried by GEN.1791) |
| GEN.1572 | Optional ice-capped flag when sea ice plus land ice exceeds 25 percent of the surface (not counted in liquid cover) | GEN.1567 | done (PR 7189, Lane 05, merged 1:58 AM EST 11-18: derived Ice-capped flag over 25 percent ice, registry row CC18, nothing stored) |
| GEN.1573 | Water-load basin deepening in hydrosphere.ocean_fraction: ocean-crust depth grows with the water load up to d_o^max = 11.4 km / (g / g_Earth), so a wet planet keeps some land ([R0914: Eq. 10]), with the Earth anchor kept | GEN.1567 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1574 | Mantle water partition as a seafloor-pressure feedback instead of the log-uniform 1 to 8 ocean mantle buffer (MANTLE_CAP_OCEANS), so the mantle takes up less when the seafloor pressure is high | GEN.1566 | done (release 8.0.5211, 2026-12-18) |
| GEN.1575 | Check the delivered-water high tail (GEN.849) against the formation papers: read [R2381] in full plus [R3193, R3683] for the spread of water delivered to terrestrial planets | none | done, report /mnt/project-files/reports/gen1575-delivered-water-tail-2026-11-13.md (Lane 15): high tail sourced as a range, shape is stand-in DW3; follow-up GEN.1678 (stellar-mass snow line) |
| GEN.1576 | (bug) A planet whose thermal and gravitational tides balance away from synchronism (body_spin kind asynchronous) can spin past the breakup limit, because the balance rate is not capped at spin.BREAKUP_FRACTION (0.85) of the breakup rate | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1577 | Upper-atmosphere temperature-pressure profile of a hot giant (1e-6 to 1e3 bar), so the cloud decks and trace-gas ceilings of GEN.994 (hot_condensates) have a profile to read | GEN.994 | done (PR 7295, Lane 07, Train 51, PR 7339, merged 11:26 PM EST 11-20; migration 0269 planets.cloud_decks) |
| GEN.1578 | Research the moist limit as a function of the air (replacing the fixed 375 K MOIST_LIMIT_K guard): the greenhouse state at which a wet or dense air runs away, fitted from the greenhouse table | none | done, research report /mnt/project-files/reports/moist-limit-method-2026-11-12.md (Lane 14): replace the 375 K guard with the stable root of the saturated outgoing-flux curve; build is GEN.1579 |
| GEN.1579 | Replace MOIST_LIMIT_K in surface_air with the moist limit as a function of the air, so 375 K stops pinning dense nitrogen and CO2 airs | GEN.1578 | done (Train 38, PR 6864, merged 10:07 AM EST 11-16; PR 6837, Lane 03: the 375 K guard is replaced by a moist limit read from the air; follow-up GEN.1763) |
| GEN.1580 | Raise the 2,000 K upper temperature cap to a sourced, very high physical ceiling (the ionization or plasma temperature of the air's main gas at its pressure, tens of thousands of K), after checking nothing assumes 2,000 K | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1581 | Research the lowest carbon dioxide at which oxygen-making (oxygenic) photosynthesis works, and replace the 5 Pa stand-in gate of life classes 1a, 1b and 1c with the sourced value | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1582 | Move the upper oxygen edge of classes M, O, H, P and R clear of the biotic oxygen cap (the edge is 35,500 Pa and the cap 35,463.75 Pa, so M passes by 36 Pa) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1583 | Research the nitrogen budget: nitrogen degasses at efficiency 1.0 with no sink, so an Earth analog holds a median 164 kPa and 37 percent hold over 300 kPa; find why the inventory is so wide and what retention and sinks the papers give | none | closed (Lane 04, 2:42 AM EST 11-19: research built as GEN.1584 and GEN.1646; Earth analog N2 quartiles 29, 81, 131 kPa; no Class M gain; NB1 sources R5317, R5318 in PR 7241) |
| GEN.1584 | Build the nitrogen degassing share and sink from the GEN.1583 research so Earth-mass air centres near 80 kPa of nitrogen instead of 164 | none | done, Train 25 PR 6236, 2:55 AM EST 11-13; piece B dropped by Boss |
| GEN.1585 | Re-check that classes H and P are reachable after GEN.1581 and GEN.1584 (0 in 4,800 Earth-analog trials today); if still 0, look at the brine-seep rule and P's oxygen need | GEN.1581, GEN.1584 | done (measured, Lane 05, 12:28 AM EST 11-18: 0 H and 0 P in 2,400 Earth-analog trials; both stop at oxygen, the 600 Pa plateau BO11 held until R < S/BO12; levers to GEN.1791) |
| GEN.1586 | Replace how the classes read wet-bulb temperature: today the daytime peak of the hottest band is read against M's 28 C edge, which is about 15 K over the band mean, so Earth itself sits on the edge (median 28.0 C at 288 K) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1587 | (bug) The class is judged before the latitude bands exist, so M, O, H, P and R never match at build: FORCE_CLASS M is unmet on 10 of 10 seeds and every slot request wastes its draws (the moon class is also applied before its water is remade) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1588 | (bug) The greenhouse table gives huge temperature swings for trace gases (1 Pa HCN adds 76 K, 0.001 Pa of ozone, N2O or ethane adds 10 K, 1 Pa helium adds 75 K, 0.1 Pa ammonia or hydrogen removes the greenhouse): refit or cut off each gas below the share the fit has data for | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1589 | (bug) Life changing the air stores a temperature that is not the solved one: store_air leaves out the haze share (the same air goes from 293 K to 372 K) and rebalance_co2 stops after 8 passes unconverged (562 K falling to 432 K, still falling) | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1590 | (bug) Life changing the air does not remake the water: the hydrosphere, vapour and ocean cover are left as they were (ocean stored at 432 K under 63 kPa, hycean at 112 K), and the thaw path skips apply_class so the class can read ice cover as ocean cover | GEN.1589 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1591 | (bug) The lid regime and surface temperature the air solve reads are left over from the previous pass: a remade body is solved under the earlier regime, and generate_lid redraws the regime on each remake so a world can flip regime after its air was solved | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1592 | (bug) A belt is tested for overlap by its centre, not its inner edge: a wide belt whose centre clears the planet inside it can still have its lower limit inside that planet's keep-out zone | none | done, PR #6125 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1593 | (bug) A NaN quantity passes the class fit as a perfect match (a body with NaN gravity came out class M at 100 percent): add the missing guard in physics/class_fit.py | none | done, PR #6165 |
| GEN.1594 | (bug) surface_air.solve: the carbon sink record (Air.co2_sink) is only written on steps that weather, so it can be from an earlier step; and if the no-escape fixed point first settles on the last allowed step, the escape pass never runs | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1595 | (bug) planets.remake_air (physics/planets.py lines 776-807) skips a body whose first air came out airless, so late accretion can never give it air | none | closed as checked, no fix (Lane 07 sweep 11-16: no airless rocky planet of 25 in 15 full systems gained air on a full replay; planets.remake_air notes it) |
| GEN.1596 | (bug) generation/system.py line 557: born_beyond_snow_line uses the present distance while the make-up of the body uses formation_distance_au (planets.formed_beyond_snow_line, lines 192-195), so a migrated planet can carry both 'born inside' and 'made outside'; no guard for a star with no snow line | none | done earlier (commit 2e8ebcea7d (bug-sweep fixes); found in Lane 07's stale sweep, 11-16) |
| GEN.1597 | (bug) validation.reconcile_moved_planet (lines 176-187) calls generate_spin without birth=, so a moved planet draws a new birth spin, and it updates planet.period after the air is solved so the solve sees the old period | none | done, Train 33 PR #6741 (5:25 PM EST 11-15), PR #6676 |
| GEN.1598 | (bug) habitability_world.inventories (about lines 315-321): 'C' is max(hydrogen, carbon...) and 'N' is max(hydrogen, nitrogen...), crediting carbon and nitrogen with the water inventory; looks like a copy slip, confirm intent first | none | done (not a bug, rule pinned by a test), PR #6167 |
| GEN.1599 | (bug) planets.generate_moons (about line 1557): disk-full rejections count against MOON_REJECTION_LIMIT while too-large rejections count against the passed rejection_limit | none | done, PR #6675 (10:11 AM EST 11-15) |
| GEN.1600 | (bug) system._secular_exchange (lines 2240-2242): problem tuples hold formatted distances, so an unchanged problem can read as new after a tiny move and keep the loop going | none | done earlier (commit 2e8ebcea7d (bug-sweep fixes); found in Lane 07's stale sweep, 11-16) |
| GEN.1601 | (bug) planet_type.planet_type (lines 37-45) never returns super-puff when given a mapping instead of a body | none | done, PR #6167 |
| GEN.1602 | (bug) mixture_subject.quantities_of_body line 125: runaway_ratio(insolation, star.temperature) is not guarded for a star with no temperature (a dark primary); the subject's teq_k uses the drawn ice-free albedo | none | closed as finding (Lane 15, 2026-11-12: first half unreachable, temperature_k is NOT NULL; second half by design, teq_k is the bare-rock temperature) |
| GEN.1603 | (bug) bulk_draw._draw_inverse skips iron_branch_ratios; moons with an origin get ice_shares=None | none | done earlier (commit 2e8ebcea7d (bug-sweep fixes); found in Lane 07's stale sweep, 11-16) |
| GEN.1604 | (bug) _drop_barred_bodies (system.py lines 2355-2380) runs after the tide pass, so tides and ledger rows of the remaining bodies still count a dropped planet or moon | none | done, Train 33 PR #6741 (5:25 PM EST 11-15), PR #6683 |
| GEN.1605 | (bug) A belt keeps the mass, largest body and density of the star's first age: settled once in generation/belt.py line 201, never redone after the age raise or a belt move, so 5 of 25 belts are 2 to 4.5 times off, and largest_body_km disagrees with the rank 1 member by 15 to 40 percent | none | done (Train 38, PR 6864, merged 10:07 AM EST 11-16; PR 6840, Lane 06: every belt with members reports its largest member as its largest body) |
| GEN.1606 | (bug) giant_draw._ice_shares uses a giant's present distance against the snow line, so a giant that migrated inward gets no ices in its interior (same theme as GEN.1596); and 'eclipses.light_factor_of(planet) or 1.0' in giant_draw.starlight_w_m2 and settle turns a factor of exactly 0 into 1 | none | done earlier (commit 2e8ebcea7d (bug-sweep fixes); found in Lane 07's stale sweep, 11-16) |
| GEN.1607 | (bug) radiation.generate_dose sets dose_helio_mult back to 1.0 on every call, so a body whose life or air is re-applied after the system was placed in a cloud loses the heliosphere multiplier | none | closed as finding (Lane 15, PR #6208: the multiplier is not lost on re-apply; a test now holds it) |
| GEN.1608 | (bug) A comet's period class is a label drawn before its orbit: where the star's orbit ceiling cuts the eccentricity (comet.py _draw_shape, low = min(low, high)) a 'long_period' comet can have a period of tens of years and gets the periodic 'P/' designation | none | done, PR #6127 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1609 | (bug) ocean_tides.compute gives a hycean ocean no tide (only 'surface ocean' and 'ice-covered ocean' count) while magnetism treats a hycean ocean as a global ocean; confirm intent first | none | done, PR #6677 (10:11 AM EST 11-15): reason kept, thin-layer tide law does not apply under a hydrogen envelope; pinned by a test |
| GEN.1610 | (bug) belt._STARS is a weak map from belt to star that is not stored or pickled, so a belt copied or sent between processes before its members are first read returns no members | none | done, PR #6126 (2:47 AM EST 11-15) |
| GEN.1611 | (bug) The formation snow line follows the star's present brightness: white dwarfs get 0.02 to 0.2 au and giants 13 to 22 au, so ice shares, giant ices, belt type and origins and the disk edge are wrong around evolved stars; and the snow-line scatter allows a factor of 4, putting it inside the habitable zone for 104 of 3,000 stars | none | done (slice 1 Train 25 PR 6188; scatter cap PR 6920, Lane 04, merged in Train 41, PR 6971, 9:38 PM EST 11-16) |
| GEN.1612 | (bug) About 40 percent of comets have an orbital period outside their family's period range, because the comet draw never reads the family's range | GEN.1608 | done (Train 39, PR 6909, merged 2:01 PM EST 11-16; item PR 6859, Lane 05) |
| GEN.1613 | (bug) The ideal-gas air equilibrium stops converging above about 3,900 bar and 3,980 K, so deep hot steam airs need a non-ideal gas equation of state | GEN.1580 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1614 | (bug) trace_air removes the equilibrium NO2 and N2O from hot airs instead of keeping them | GEN.1580 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1615 | (bug) A close (P-type) pair is judged stable at its drawn eccentricity, then the system build sets that eccentricity to zero, so the stored star tree differs from the judged one | GEN.1016 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1616 | (bug) Class T's terrestrial row (hydrogen 30 percent of air, under 10 Earth masses) has no envelope or pressure bound, so 120 of 1318 stored T bodies are thin hydrogen air, not the thick envelope the page describes | none | done, text fix (PR 6796, Lane 03, 2:00 AM EST 11-16: 851 terrestrial class T bodies hold thin cold hydrogen air and no other row fits them, so the shared T phrase now says thick on most instead of adding a bound) |
| GEN.1617 | (bug) Classes U, Y, A and X promise methane-ethane seas, liquid acid, volcanism and an ammonia ocean, but their conditions only check phase stability, 3 percent SO2, or a fraction no body stores | none | done, PR #6668 in Train 32, PR #6714 (2:39 PM EST 11-15) |
| GEN.1618 | (bug) No class covers bodies at 400 K and up with 10 kPa to 10 bar of air at 0.5 g or more, so classes G (7 of 26) and F (2 of 49) show bodies at match 0 up to 2,000 K | none | done, PR #6547 in Train 29 PR #6589 (10:14 PM EST 11-14) |
| GEN.1619 | tuning.PLANET_CLASSES composition strings are stale (C anthracite, V iridium and tungsten, B potassium) and nothing displays them | none | done, PR #6348 (11:23 AM EST 11-14) |
| GEN.1620 | Generator option to request a life class or class letter for a single system, with the fudge it took shown (for UX.302) | none | done, PR #6153 |
| GEN.1621 | (bug) The greenhouse table misses the trace-gas warming the model gives (N2O, O3, SO2, NH3, HCN, CO) | none | done (part b PR 7340, Lane 02, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1622 | (bug) The climate model gives Venus 586 K (real 735 K) and Titan 114 K (real 94 K): no cloud greenhouse and no haze cooling in thick airs | none | open |
| GEN.1623 | Star table: the Sun comes out at 1.107 Lsun and 5848 K (the raw MIST file agrees), so F, G and K dwarfs run 70 to 240 K hot | none | done, PR #6565 in Train 30, PR #6615 (4:21 AM EST 11-15) |
| GEN.1624 | (bug) Old brown dwarfs keep their young radius (13 Jupiter masses stays 1.50 Rjup, should be about 1.0) and their luminosity runs up to 2.4 times high (physics/brown_dwarf.py) | none | done (Train 39, PR 6909, merged 2:01 PM EST 11-16; item PR 6858, Lane 05) |
| GEN.1625 | (bug) The cool-dwarf wind law in generation/star.py (about lines 150-235) has no source: an M5 dwarf gets 2.8 times the Sun's mass loss, white dwarfs get a wind, and magnetism.wind_pressure_pa holds a second, different wind | none | done (PR 6921, Lane 05, merged in Train 41, PR 6971, 9:38 PM EST 11-16) |
| GEN.1626 | (bug) age_needs.json settling times have no source and drive the 13.8 Gyr age pile-up (sweep finding M6) | none | done, no code (Lane 07, 9:50 AM EST 11-16: age_needs.json and the age-raising code were removed by GEN.1546, commit 9fb3fd3c51; on main 862 stars from 600 seeds, oldest 9.95 Gyr, none at 13.8, against 36 of 270 systems at 13.8 before) |
| GEN.1627 | (bug) constants.py (about line 99) SOLAR_MASS_LOSS_RATE is wrong by a factor of 1e15 (nothing reads it) | none | closed, already gone (Lane 14, 12:18 AM EST 11-16: SOLAR_MASS_LOSS_RATE is no longer in constants.py or anywhere in code or tests) |
| GEN.1628 | (bug) The Sm-146 half-life of 68 Myr is a retracted value (now 92 to 103 Myr) | none | done (PR 6818, Lane 04, merged 4:56 AM EST 11-16: Sm-146 half-life 92.0 Myr [R5295]) |
| GEN.1629 | (bug) 52 of 124 gases have ir null, and the null is handled two different ways | none | done (Lane 05, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1630 | (bug) The HCl vapour-pressure curve runs 35 percent high above the triple point | none | done (PR 7204, Train 46, PR 7215, merged 6:54 AM EST 11-18: HCl condenses at its boiling point) |
| GEN.1631 | (bug) Earth's Th/U of 3.83 sits above the 95th percentile of drawn bodies | none | closed as measured, not a bug (Lane 04, 4:44 AM EST 11-16: hosted bodies take F from the star age, Th/U 5th to 95th percentile 2.91 to 4.40, median 3.62, Earth 3.83 at the 62nd percentile; the audit measured the host-less path only) |
| GEN.1632 | (bug) Stand-in registry: 102 ids reused across sections, 30 code tags with a different tier or tweak than the registry, 5 code ids not in the registry, 2 rows naming constants that no longer exist | none | done, PR #6692 (2:43 PM EST 11-15); follow-up PR #6718 |
| GEN.1633 | (bug) physics/belt_mass.py cannot be imported on its own | none | done (PR 6857, Lane 06, merged 9:34 AM EST 11-16: belt_mass imports alone; the cycle through collision_outcome, planets and irregular_moons is broken; an import test covers it) |
| GEN.1634 | (bug) The snow line scatter in the code is a factor of 4, but the text says 2 to 3 | none | done, PR #6168 |
| GEN.1635 | (bug) Ordinary M dwarfs are labelled Subdwarf (class VI): the rule in stellar_evolution.py (about lines 228-232, 0.3 dex under the dwarf line) catches every M dwarf under 0.4 Msun with [Fe/H] of -0.2 or lower (13 of 270 single stars, all M3-M5 at [Fe/H] -0.08 to -0.34; real subdwarfs sit near -1 or lower) | none | done (PR 6882, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1636 | (bug) Two Earth heat-flow references: surface_pressure uses 0.0614 W/m2 for outgassing, life_supply.json and hydrothermal_deposits use the measured 0.087 W/m2, so an exact Earth twin scores 0.6 to 0.7 for life energy and ores | none | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6815; biogenic_oxygen is GEN.1762) |
| GEN.1637 | (bug) The small-body density taper (compaction.py, a stand-in) makes 300 to 450 km bodies 20 to 100 percent denser than measured Kuiper belt bodies | none | done (PR 6867, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1638 | (bug) Class H is unreachable by construction: groundwater() is none for every liquid-surface world, so treat a liquid-surface world with ocean cover under 0.2 as having a reachable water table | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1639 | (bug) The shape-setting temperature has no latent heat or convective loss, so with canonical 26Al every rocky body over about 100 km and every ice-rock body over 200 km comes out round (Proteus, Hyperion, Phoebe and Pallas analogues would be round) | GEN.1201 | open |
| GEN.1640 | (bug) The pre-main-sequence luminosity is brighter than BHAC15 at 10 Myr from 0.5 solar masses up (1.0 Msun gives 0.75 Lsun against 0.46), and 1.4 Msun stars reach the main sequence at 8.6 Myr | none | done (PR 6924, Lane 05, merged in Train 41, PR 6971, 9:38 PM EST 11-16) |
| GEN.1641 | (bug) GEN.1521's chain rule pushes neighbouring planets past 40 mutual Hill radii, so belt_origin makes many gap belts and belts per system nearly double (G2V 1.21 to 1.73) | GEN.1521 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| GEN.1642 | Real-gas fugacity coefficients in gas_equilibrium.solve (Peng-Robinson for the species with critical constants, stand-ins for the rest), replacing the GEN.1613 fO2 clamp | GEN.1613 | open |
| GEN.1643 | Fit the trojan swarm scales TJ9 to TJ11 (libration amplitude, eccentricity, inclination) to the proper elements of the Jupiter and Neptune Trojan catalogues | GEN.1150 | done earlier (commit 3087e7baf6: TJ9 to TJ11 fitted to debiased Jupiter proper elements, rows at L1 and L2; found stale by Lane 07, 6:50 AM EST 11-16) |
| GEN.1644 | Freezing curve of the sulfuric acid hydrates for the cold acid cloud (registry row 6.228:SV7) | none | done (PR 7287, Lane 05, Train 51, PR 7339, merged 11:26 PM EST 11-20) |
| GEN.1645 | Wire the planet and sibling-planet Kozai screen (physics/kozai_planets.py, stand-ins KZP1 and KZP2) into generation once the companion planes are stored | GEN.1500 | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6968) |
| GEN.1646 | Trace the nitrogen air excess left after GEN.1583 A, B and C (Earth-analog N2 median about 134 kPa against about 80); first suspect the dry carbon bracket middle (0.056 wt% CO2 against the bulk silicate Earth 0.042) | GEN.1583 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1647 | Trojan tadpole cut: the swarm draw and trojans.motion cut at TADPOLE_LIMIT_DEG 23.9 (the nearest a tadpole comes to the secondary), not at the widest tadpole libration amplitude (about 78 degrees), so the generated mean amplitude cannot reach the observed one | GEN.1643 | done earlier (commit 3087e7baf6: TADPOLE_LIMIT_DEG is an amplitude of 78.05 degrees, read by trojan_swarm and trojans.motion; found stale by Lane 07, 6:45 AM EST 11-16) |
| GEN.1648 | Planets around a black hole with no accretion disk: 18 of 40 seeds carry planets (up to 7), while a test and its comment say the snow-line physics leaves none; decide from physics which is right | none | done, PR #6366 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1649 | Lock-free cleanup: the request bookkeeping list built once, not appended, removed and re-appended | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1650 | Planet.__init__: drop the dead moves, the dead distance_override and the relic comment; one build path | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1651 | BuildRecord dataclass replaces the twenty private attributes stashed on bodies during a build | GEN.1649 | done (PR 6871, Lane 14, merged 10:47 AM EST 11-16: the twenty private attributes a build stashed on bodies are the fields of one BuildRecord, body.build; body values on seeds 0 to 13 identical to main) |
| GEN.1652 | One finish-a-body chain replacing the nine partial copies (planet.py, planets.py, validation.py, life.py, system.py) | GEN.1651 | done (slice 1 PR 7018; Lane 14, 3:06 AM EST 11-17: the tide disagreement is overwritten by the final tide pass (4 of 40 seeds moved only at 1e-10), daylight is made by generate_spin in each copy, the life copy changed 0 of 62 classes over seeds 0 to 174; slice 3 already true through _finish_motion_and_moons) |
| GEN.1653 | apply_class runs only as the last step of the finish chain (class before bands is the H3 cause) | GEN.1652 | done (folded into GEN.1745: the one apply_class runs at the end of life.apply_life_data; confirmed by TEST.819, 2026-11-22) |
| GEN.1654 | One air closure shared by surface_air.solve, biogenic_oxygen.store_air and the stored greenhouse factor | none | open |
| GEN.1655 | rebalance_co2 folded into surface_air's fixed-point loop instead of storing an unfinished iteration | GEN.1654 | open |
| GEN.1656 | StarSystem.__init__: one _build_host for primary, secondary and members, and one ceiling trim after the age settles | GEN.1652 | done (PR 7156 merged 10:19 PM EST 11-17: one _build_host for every host kind, output unchanged on 42 systems; the single trim is GEN.1657) |
| GEN.1657 | calculate_atmospheric_conditions: the three post-hoc corrections move into the solver | GEN.1654 | done, PR #6367 (output identical) |
| GEN.1658 | GEN.570 slice: the three body tables generated from PlanetaryObject.FIELD_UNITS (plus SQL type and nullability columns) | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1659 | Low: settle_giant runs twice per giant and _air_replay is set twice | none | done, Train 33 PR #6741 (5:25 PM EST 11-15), PR #6696 |
| GEN.1660 | Remove the backward-compat shims and the 13 functions nothing calls | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1661 | (bug) Belt secular pull crashes with a singular matrix for about 3.8% of systems asked for a habitable world and an asteroid belt | none | closed, already fixed on main (Lane 04, 3:07 AM EST 11-16: secular_chain._drive solves a rank-short block by least squares and holds belt rings at a zero fixed point, comment names GEN.1661; the five seeds and 56 more systems give no singular matrix) |
| GEN.1662 | Bright-star backfill: one Band object and one loop replace the two parallel luminosity and mass pipelines in run_plan and bright_stars (about 85% identical) | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1663 | Sector phenomena: generate_sector_phenomena's five per-kind branches become columns of phenomena/registry.py | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1664 | StarSystem.hosts (host, orbiters) becomes the one list, replacing planets, secondary_planets and member_planets (135 sites) and the 52 binary_type tests; store and load loop once | GEN.1656 | open (unassigned) |
| GEN.1665 | One _advance_rows with a per-kind stepper replaces the three copies of one loop in store.advance_galactic_positions and its five sibling advance_* functions | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1666 | describe/sheet.sheet becomes per-kind row providers on the kind-table registry; query.resolve_object follows when DB.73 lands | DB.128 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1667 | (bug) test_secular_exchange_generation has 2 failures on Train 25: seed 1 no longer makes a belt | none | done, green on main 08333800ca (Lane 07, 11:09 AM EST 11-15; fixed by earlier trains) |
| GEN.1668 | Promoted belt planets run through settle_obliquity and the rest of the settle pass: tilt range, chaotic-tilt check, tides and moon tilts | GEN.1510 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1669 | (bug) A forced K5VI star classifies as subdwarf only about 92% of the time; a forced luminosity class must always hold | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1670 | Sulfur speciation in the equilibrium step, so warm water-poor rocky bodies can hold SO2 and class Y can occur | GEN.1562 package | done, PR #6461 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1671 | Physics helpers written once: elements.finite_number/positive_number/load_rule_numbers (16 copies), physics/vec3.py (4), spin.spin_axis_of/orbit_normal_of (2), ore_deposits.body_stream (4) | none | done (PR 7273, Lane 07, merged 9:00 AM EST 11-19: number checks, rule loaders, vec3 and axis helpers written once; output identical) |
| GEN.1672 | (bug) Clamp the age term of the envelope thickness at 0.1 Gyr so a young planet gets no extrapolated puff | none | done, PR #6354 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1673 | A better planet spacing rule (GEN.1521 chain rule) so far fewer belts need nudging outward | GEN.1641 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1674 | Every body in the Class D size range or larger gets a full planet class, wherever it sits (all round belt members past the 10-per-belt cap, asteroid fields, Kuiper and scattered-disk objects, Trojans, irregular moons, small rogues) | GEN.1510 | done (already delivered: reports/gen1674-class-d-bodies-slice0-2026-11-13.md, generation/belt_ondemand.py, belt-evolution.md section 14; on demand and class last per Boss; confirmed 10:00 PM EST 11-17) |
| GEN.1675 | A body's air carries the CO and methane its surface ices give off: gases from the bulk CO and CH4 ice at their saturation vapor pressure at the surface temperature, not an N2-only air | none | done, PR #6423 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1676 | Habitability rating by the body, not by equipment, for oxygen, gases and pressure: low inspired oxygen on a log curve (Yellow below 8 kPa, Red from about 4 kPa), the CO/H2S/SO2 respirator credit (FILTER_FACTOR) removed, and the pressure Green edge moved from 14.3 kPa (oxygen mask) to 33.7 kPa (Everest summit) | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1677 | Design: remove the rest of the equipment-based habitability scoring: UV edges from sun-cover clothing and a full suit, temperature edges named after gear plus YELLOW_CREDIT | none | done (PR 7326, Lane 14, Train 52, PR 7368, merged 11:05 AM EST 11-21; Boss 5:46 PM EST 11-20 all five option 1) |
| GEN.1678 | Delivered-water classes read a stellar-mass snow line (the viscous-disk snow line of [R3193: Eq. 2 and 3], or a stellar-mass term), so M-dwarf Earths come out dry as observed | none | done, PR #6389 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1679 | The icy-or-rocky origin test (origin_of) reads the same stellar-mass snow line as the delivered-water classes | GEN.1678 | done, PR #6391 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1680 | Galaxy run order: sectors, link, one hoisted clear that records the scatter limits, then backfill, then the mass and luminosity scatters and phenomena | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1681 | Luminous-star default floor rises from 9,000 to 18,000 solar luminosities | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| GEN.1682 | Phenomena rings drawn in the backfill as well | GEN.1680 | done (PR 7186, Train 46, PR 7215, merged 6:54 AM EST 11-18: below-cut neutron stars and black holes of the backfill rings share the main draw) |
| GEN.1683 | One combined mass and luminosity scatter pass (design, then build) | GEN.1680 | closed as finding (Lane 15, /mnt/project-files/reports/gen1683-combined-scatter-pass-2026-11-13.md): a combined pass saves about 13 percent and cannot share draws; follow-ups PERF.264 and PERF.265 |
| GEN.1684 | Finish the roundness wiring GEN.1201 left: the sphericity factor, the ice, rock and metal strengths, the rock creep columns, is_round, the ice-type strength ratio and the compaction taper are still unread | none | done, PR #6409 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1685 | The hierarchy stability gate reads the independent overlap checker (planetgen.physics.clearance) | none | closed by design, PR 6405 (Lane 05): clearance.py must not share code with the generator it checks, so it stays a test-side audit |
| GEN.1686 | Radius and speed laws written twice: pulsar planets, rogue yield and the AM CVn donor use their own formulas instead of the shared ones | none | done, PR #6471 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1687 | Constants written by hand: 101300 Pa, 365.25-day years, a second Earth mass and a local MPC_PER_PC instead of the shared constants and units | none | done, PR #6471 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1688 | (bug) small_body_composition: the METAL_ROWS set is shadowed by a later tuple of the same name, so nickel and cohenite group as rock | none | done, PR #6471 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1689 | Roche coefficient written twice: rings uses 2.456, orbits uses 2.44 | none | done, PR #6471 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1690 | The sphere walk is written three times with different band order (spherical.sphere_rows, region._compute_arcs and _band_arc, window.cells_in_ball) | none | done, PR #6471 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1691 | Fold the generation and storage duplicates: two child-table lists, two block walkers, two tree readers, two _number helpers, a describe helper that hides bad data, and the belt and field member blocks built twice | none | done, PR #6510 (8:48 PM EST 11-14) |
| GEN.1692 | (bug) Belt members promoted to planets keep the member's radius instead of the structure model's, so test_sweep_bulk is red on main | none | done, PR #6418 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1693 | (bug) Promoted belt members cross a neighbouring planet or reach into the next belt (secular forcing lifts e to 0.5), so test_clearance is red on main (34 of 95 seeds) | none | done, PR #6428 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1694 | (bug) The galactic ozone-loss flag is always on: activity.lethal_event_rate_per_gyr uses Milky Way constants, treats an event rate as a permanent state, and the default galactic distance (4,228 ly) gives 164.7 per Gyr against the limit of 10, so every oxygen world keeps 10 percent of its ozone and no world is ever Blue | none | done, PR #6470 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1695 | (bug) The methane haze gate (aerosols.haze_gate) opens on the CH4/CO2 ratio alone, so 16 ppm of methane blocks 91 percent of sunlight and freezes a 304 K ocean | none | done, PR #6455 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1696 | (bug) The climate solve starts from the airless temperature (air_final.py:83), so a world with a warm and a frozen climate for the same air always gets the frozen one | none | done, PR #6456 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1697 | (bug) Continental weathering keeps running under a global ice sheet (surface_air._weathers, surface_pressure.carbonate_pco2_bar), so volcanic CO2 never builds up to thaw a snowball | none | done, PR #6456 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1698 | (bug) H2S and SO2 have no sink on habitable-zone planets (no ocean solution, no pyrite burial), so after the S2 condensation limit they still hold 3,240 to 13,300 kPa of H2S and 172 to 675 kPa of SO2 | GEN.1562 | closed (not reproducible, reports/gen1698-h2s-so2-sinks-2026-11-19/; follow-ups GEN.1813, GEN.1814) |
| GEN.1699 | (bug) Technological civilizations drop from about 3 percent of candidate systems on main to under 1 percent on Train 26 | none | closed as a true result (Train Manager, reports/civilization-drop-2026-11-14/report.md, 2:04 AM EST 11-14): 1.7 to 1.2 percent over about 1,100 candidates, Fisher p 0.38, no code cause |
| GEN.1700 | Replace the hand-tuned cap on a captured moon (planet_moons.EXCHANGE_MAX_RATIO, stand-in PSM4, L3) with the bound of the binary encounter built from the generated partners | GEN.1157 | done, PR #6474 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1701 | Check the continental weathering law against Earth and the published low-CO2 limit: warm land worlds draw CO2 to near zero (Earth copies median 4 Pa, real warm planets 0 to 0.12 Pa) | none | closed as a true result (Lane 15, reports/gen1701-weathering-law-check-2026-11-14.md, 11:55 PM EST 11-13): the law matches its source and Earth; seafloor option is GEN.1712 |
| GEN.1702 | A habitable-world request asks only for temperature and a surface ocean, so its kept planets are all-ocean and none is Class M: also ask for 20 to 95 percent water cover and 50 to 250 kPa total pressure | none | done, PR #6467 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1703 | The Air rating gives Blue with less oxygen than Class M needs: Blue Air must need at least 16 kPa of O2, the same floor as Class M | none | done, PR #6479 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1704 | Class M abundance tier setting (Science, Sparse, Scattered, Plentiful, Abundant) stored with the galaxy and shown on the Generate page; Science is the default and adjusts nothing | GEN.1702 | done earlier (PR 6469 (Class M abundance tiers, merged 9:11 AM EST 11-14); found in Lane 07's stale sweep, 11-16) |
| GEN.1705 | A meter of Class M and Blue worlds per 1,000 Sun-like systems, with the habitable-zone funnel, reusing the repo census | none | done earlier (PR 6469 (the Class M meter, merged 9:11 AM EST 11-14); found in Lane 07's stale sweep, 11-16) |
| GEN.1706 | Calibrate the Class M tier dial values by census once the phase 1 bugs are fixed | GEN.1694-1698 | open (unassigned) |
| GEN.1707 | Two-threshold oxygen law: oxygen rises first to a plateau when the reductant sink falls below the source, then to the balance level when the sink falls below a third of the source | none | done, PR #6466 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1708 | (bug) The Bern water law is read in the wrong snow-line unit since GEN.1611, so rocky planets sit about 1.7 times too far out on the law and are born too wet | none | closed as done by GEN.1678 (Lane 21, 2:18 AM EST 11-14): GEN.1678 moves the snow line to about 2.47 AU, the law reads x 0.40 at 1 AU against its own 0.37; PR 6472 closed |
| GEN.1709 | Measure-first: habitable-zone planet supply looks 2 to 4 times low (0.205 planets of 0.5 to 1.5 Earth radii and 0.061 of 1.5 to 2.5 per Sun-like system in 0.36 to 1.1 sunlight, against 0.37 to 0.79 and 0.16 to 0.29 per star) | none | done (PR 6884, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1710 | (bug) Two different "envelope is gone" cuts: a rocky planet has ground when its stored envelope is under 0.5 percent of its mass, but envelope_escape.BARE_BELOW is 0.2 percent, so envelopes of 0.2 to 0.5 percent vanish silently | none | done (PR 6877, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1711 | Habitable-zone sub-Neptunes of 3 to 6 Earth masses come out larger than Kepler's (2.7 to 3.8 Earth radii against 2.1 to 2.6): the starting envelope median above 3.72 Earth masses is 10 percent against inferred birth values of 1 to 4 percent (stand-in EC1, T9, L3) | none | done (PR 6905, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1712 | Measure-first: how far would the source model's seafloor weathering and carbonate source lift CO2 on warm land-and-sea worlds (300 to 330 K), and what share would then clear the 2 Pa life floor | none | closed as a true result (Lane 15, reports/gen1712-seafloor-sink-measure-2026-11-14.md, 12:07 AM EST 11-14): the seafloor sink lowers warm CO2; the build with limits is GEN.1713 |
| GEN.1713 | Full carbon balance for the CO2 law: add seafloor dissolution beside continental weathering, each sink held to its published limit, then census CO2 on warm land-and-sea worlds | none | done, PR #6483 in Train 27, PR #6485 (11:13 AM EST 11-14) |
| GEN.1714 | Life-bearing planets fell 20 percent (2.39 to 1.91 per candidate system) and dead worlds 56 percent after GEN.492's potassium depletion by mass: Boss to decide whether to revisit the potassium range | none | closed as checked (Lane 21, 2:40 PM EST 11-14, on Boss's answer): the source allows no wider range; report reports/potassium-depletion-range-check-2026-11-14.md |
| GEN.1715 | Bistable climates fell from 11 to 1 per 200 keys after Train 27 | none | done, PR #6509 in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| GEN.1716 | (bug) The air and climate solve depends on its start temperature at its switches: the ocean on/off switch at 273 K and its flip-count lock (HCl and HF stay in the air or dissolve, 50 kPa against 14 kPa), the mixture recipe frozen at step 8 from the temperature then, and steam solutions on hot worlds | none | done, PRs #6522 and #6540 in Train 29 PR #6589 (10:14 PM EST 11-14) |
| GEN.1717 | (bug) Rocky planets under a deep hydrogen envelope (4 to 20 percent) store 1 bar temperatures of 1,100 to 3,500 K at a no-air temperature of about 400 K (greenhouse factor 85 to 5,300) | none | done, PR #6612 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1718 | (bug) The air solve does not settle for about 6 to 10 percent of airs (7 of 72 water bodies; 8 of 129 airs on Train 24): temperature and surface pressure are iterated one at a time, so the pressure drifts while the temperature closes | none | done, part 2 PR #6606 in Train 31, PR #6664 (8:26 AM EST 11-15); part 1 PR #6541 |
| GEN.1719 | Hazy-envelope balance fix found by the Train 28 gate (Lane 15) | none | done, in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| GEN.1720 | (bug) Class G (thick CO2 of 46 to 4,700 kPa over a global ocean) takes 19 of 27 right-gravity liquid-ocean planets around Sun-like stars, and G rose from 27 to 47 per 346 systems between the Train 26 and Train 28 censuses | none | done, PR #6601 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1721 | Class M abundance tiers also raise classes H, O, P and R in proportion, with M in front: the water dial gets a dry share for H (Earth's class weighted most), and the meter prints a five-class table (shape, passes, first failing gate) | GEN.1706 | done, slice 2 PR #6599 in Train 31, PR #6664 (8:26 AM EST 11-15); slice 1 PR #6575 |
| GEN.1722 | Research first: can a desert, glaciated or hothouse world with no wide sunlit sea build 16 kPa of oxygen, and does the generator's oxygen chain deny it for a physical reason or by omission | none | done, research report life-refuges-research-gen1722-2026-11-14.md (8:55 PM EST 11-14); build in GEN.1723 and GEN.1721 |
| GEN.1723 | Life will find a way: oxygenic life (classes 1a, 1b, 1c) is present wherever a world has light and any liquid water at its surface (a brine seep or seasonal melt as much as an open sea), on every galaxy including Science | none | done, PR #6579 in Train 30, PR #6615 (4:21 AM EST 11-15) |
| GEN.1724 | Research: a sourced table of life adaptations to cold, heat, dryness, salt and low light, by climate type and life type, feeding GEN.1721 and GEN.1723 | none | done (research report /mnt/project-files/reports/life-adaptations-climate-2026-11-14.md; GEN.1727 stays open) |
| GEN.1725 | A data table of adaptations for all life types (cold, heat, dry, low light and ice-cover traits) extending the GEN.876 life traits, widening the GEN.1723 refuge gate where sourced; not built until Boss says | GEN.1724, GEN.1723 | done, PR #6595 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1726 | A sourced law for light through ice and snow (transmission by thickness, grain and impurity) for the refuge gate and lit water under thin ice | none | done, PR #6583 (9:58 PM EST 11-14) |
| GEN.1727 | Check the lichen 256 K photosynthesis floor in the GEN.1724 report against its source paper before it is used as a refuge limit | none | open |
| GEN.1728 | A world's ice and snow thickness from a growth law (temperature and snowfall), so the GEN.1726 light law can run on real worlds | none | done, PR #6596 in Train 31, PR #6664 (8:26 AM EST 11-15) |
| GEN.1729 | Land plants in the oxygen law, on every galaxy including Science: wet land adds to the oxygen source, so desert worlds (class H) can reach 16 kPa | GEN.1723 | done, PR #6655 in Train 32, PR #6714 (2:39 PM EST 11-15) |
| GEN.1730 | Real-depth desert seas: halite-saturated salt sea instead of a seep brine, on every galaxy (measure first) | GEN.1721 | done, Train 33 PR #6741 (5:25 PM EST 11-15), PR #6674 |
| GEN.1731 | Warm Earth-shaped worlds (289 to 306 K) lose nearly all CO2 to weathering on the tier presets: decision on the warm side | GEN.1720 | closed, no code: Boss 10:36 AM EST 11-15 kept the weathering law |
| GEN.1732 | Reduced airs (NH3, CH4, H2) on oxidized-mantle worlds: measure why before any change | none | done (loss ramp 215 to 245 K in surface_air.solve, rows PC1 to PC5, Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6957; the loss as an air-history step is GEN.1745 slice 2c; ramp branches GEN.1780) |
| GEN.1733 | Oxygen on oxygen-rich worlds piles at the 35.5 kPa class limit instead of spreading near Earth's 21 kPa: measure the oxygen law's ceiling | GEN.1723 | done, Train 33 PR #6741 (5:25 PM EST 11-15), PR #6645 |
| GEN.1734 | (bug) RecursionError in copy.deepcopy of a Planet in life._trial_copy from run_sector._add_planetary_nebula | none | done, PR #6620 (3:04 AM EST 11-15) |
| GEN.1735 | Refuge term reads ice_growth.lid_of for lakes and seasonal lids (mean temperature, year swing, absorbed flux per surface-water place) | GEN.1728 | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6812; lakes are GEN.1761) |
| GEN.1736 | (bug) Class M's 2 Pa CO2 floor is not rechecked after the CO2 rebalance (seed 30143: class M at 1.4 Pa) | none | done, PR #6670 in Train 32, PR #6714 (2:39 PM EST 11-15) |
| GEN.1737 | (bug) Class X never appears: its 190 to 240 K band, airless gate and 10 percent ammonia floor miss every stored ammonia ocean (0 of 309 on 480 systems) | GEN.1617 | done, Train 34 PR #6754 (7:43 PM EST 11-15), PR #6722 |
| GEN.1738 | (bug) Sector generation stops with ValueError "an abundance must not be negative" (mixture_giant into gas_equilibrium), red in test_db_column_round_trip | none | closed, not reproduced: Lane 16 withdrew the report 11:44 AM EST 11-15 (the error text appears only in 10-30 to 11-06 logs); Lane 04 found no negative in about 3,000 systems and 600 fuzzed giants |
| GEN.1739 | Research: a time-stepped air history for rocky worlds (hydrogen envelope to class M), life ages with mass extinctions and climate swings, a consumes and gives-off ledger for every life class, and the air history stored in the database | none | done, research and design report reports/air-history-design-gen1739-2026-11-15.md; Boss picked option 1 "Full history, events, life ages" 11:23 AM EST 11-15; build filed as GEN.1740-1746 and API.51 |
| GEN.1740 | Research: a shock-to-kill law for mass extinctions, verifying the published kill curve | none | done, report reports/shock-to-kill-gen1740-2026-11-15.md (trigger: a swing over 5.2 K at over 10 K/Myr; kill size pending) |
| GEN.1741 | Research: the early envelope timeline, loss before envelope_escape's 1 Gyr onset and envelopes for 0.2 to 1 Earth mass bodies (research thread report) | none | done, report reports/early-envelope-gen1741-2026-11-15.md; new item GEN.1748 for nebular envelopes under 1 Earth mass |
| GEN.1742 | Research: the missing life ledger rates (CO eating, aerobic methane eating, denitrification to N2 and N2O, sulfate reduction to H2S, the diffusion-limited hydrogen escape constant) | none | done, report reports/ledger-rates-gen1742-2026-11-15.md (11:32 AM EST 11-15) |
| GEN.1743 | A balanced C, H, O, N, S reaction ledger for every life class with a balance test, replacing the life_ledger.json rows | GEN.1742 | done, PR #6697 (12:47 PM EST 11-15) |
| GEN.1744 | Oxygenic life variants 1b and 1c use their own light bands in biogenic_oxygen.active_light_ratio (all use 400 to 700 nm today; Science output changes) | none | done, Train 35 PR #6763 (9:35 PM EST 11-15), PR #6744 |
| GEN.1745 | A forward air history engine (physics/air_history.py): light, heat, escape, weathering and oxygen laws at stepped ages; the final solve takes its stores from the history; removes the backwards life_air.air_history rebuild and the one-shot apply_gases and _build_oxygen; a packed air_history column on planets, moons and rogues with a migration; progress counts | GEN.1743, GEN.1741 | done (slice 4b PR 7306, Lane 02, Train 51, PR 7339, merged 11:26 PM EST 11-20; migration 0270 air_history) |
| GEN.1746 | Air history events (flood basalts, impacts, snowballs) on a body-keyed random stream, mass extinctions, a life ages table, API and page | GEN.1745, GEN.1740 | open (unassigned, was Lane 02; Boss 11-19: life age ends at 30 percent of species killed) |
| GEN.1747 | (bug) life_ledger.json and three source sites cite R3394 and R3395 (two 2018 aurora papers) for the photoferrotroph iron supply and Earth H2 outgassing; the paper meant is R3393 (Ozaki et al., primitive photosynthesis and Earth's early climate) | none | done, PR #6697 (12:47 PM EST 11-15) |
| GEN.1748 | Nebular hydrogen envelopes for bodies under 1 Earth mass (source in reports/early-envelope-gen1741-2026-11-15.md): small rocky bodies capture and lose an envelope in the disk, changing their water and finished state | GEN.1741 | done, Train 35 PR #6763 (9:35 PM EST 11-15), PRs #6751, #6760 |
| GEN.1749 | (bug) A rocky body with no stored rock P2O5 (rock_p2o5_fraction None) gets ocean phosphate None, so the life law's chemistry term is 0 and any liquid sea on it is lifeless (seed 30391, Oleodzo II, Abundant) | none | done, Train 35 PR #6763 (9:35 PM EST 11-15), PR #6724 |
| GEN.1750 | Research and build: moons that cross the evection resonance on their way out (capture eccentricity and the migration rate through it) | GEN.1449 | done, Train 34 PR #6754 (7:43 PM EST 11-15), PR #6737 |
| GEN.1751 | Check the soft edge of a life class window: Ivivaza IV (seed 30193) carries life class 4 at 445 K, 50 K (over 3 sigma) above the 255 to 395 K window | none | closed by design, Lane 04 census 7:00 PM EST 11-15: the soft edge is a score in a pick capped by the 0.005 floor (at most 49 K past the edge), 5.4 percent of 316 life bodies outside their window, none under factor 0.02; Ivivaza IV not reproduced on main |
| GEN.1752 | Class comes last for small and belt bodies: a finished body with air or life takes the class that fits best on the class-fit edges, not Asteroid or D by size or belt membership (Boss rule) | none | done (Train 36, PR 6761, merged 2:54 AM EST 11-16) |
| GEN.1753 | Restored and edited bodies start from their own stored birth numbers (birth eccentricity, birth spin, capture draws from body_history) instead of drawing new ones, and the GEN.1739 air history reads them | GEN.1533 | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6804, migration 0266) |
| GEN.1754 | Nebular envelopes and their water for bodies of 1 Earth mass and up (the GEN.1748 source stops at 0.3 percent hydrogen) | GEN.1748 | done (Train 36, PR 6785, merged 2:54 AM EST 11-16) |
| GEN.1755 | (bug, measure first) Class D size bodies (under 0.001 Earth masses) at 1 to 5 AU of F, G and K stars are tidally locked 17 to 59 percent of the time, where the standard tide time gives about zero | none | done (Train 36, PR 6787, merged 2:54 AM EST 11-16) |
| GEN.1756 | Check: 12.9 percent of rocky planets of 0.1 Earth masses or more inside 0.1 AU are not tidally locked (free spin 5 to 36 h on 95 to 750 h orbits, at every star age) though the simple tide time locks them all within the star's age | none | done (Train 36, PR 6787, merged 2:54 AM EST 11-16) |
| GEN.1757 | Check: 742 moons (1.02 percent of bodies, up from 0.8 percent at Train 28) carry no class letter; confirm every one is an Asteroid object (under roundness ratio 1, no air, liquid or life, GEN.1160 and GEN.1752) and none is a classifiable moon left unclassed | none | closed as checked, no bug (Lane 03, 12:31 AM EST 11-16: all 744 unclassed bodies have no air, liquid or life; 172 regenerated from 120 systems are all under roundness ratio 1, so Asteroid objects under GEN.1160 and GEN.1752; the rise to 1.02 percent is the default system mix) |
| GEN.1758 | (bug, measure first) Gas giants almost never appear in a default system: 1 giant among about 230 planets over 21 seeds, where an older test expected one within 12 systems | none | closed as measured, no change (Lane 04, 11:58 PM EST 11-15: 270 G2V systems give a 50 Me or heavier giant in 16 percent, Jupiter-mass in 11 percent, matching the tuned 0.14 and the observed 10 to 20 percent; the default mix is 77 percent stars under 0.6 solar masses, so about 2 percent is by design) |
| GEN.1759 | Tidal heating and circularisation of icy bodies use the ice-shell k2/Q outside its domain: interior_heat and ocean_tides read the shell formula where the shell is thicker than the body (no ocean) or where the surface is above ice's melting point, the same wrong domain GEN.1755 and GEN.1756 fixed for spin | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6806) |
| GEN.1760 | (bug) Orbits are circularised before the surface temperature is known, so every icy-by-water body is tidally treated as a 100 K ice shell then, and a warm water world keeps an eccentric orbit a rock tide would have worn down (Eltotecius I: e 0.43 at 0.03 AU) | done (Train 38, PR 6864, merged 10:07 AM EST 11-16; PR 6831, Lane 07: a warm icy body's orbit is circularised with its settled surface temperature) |
| GEN.1761 | Refuge term for lakes and seasonal lids on worlds that are not an ice-covered ocean: store a lake share per body so ice_growth.lid_of can give lakes their own lid (the lake half of GEN.1735) | closed as measured, no change (Lane 04, 6:47 AM EST 11-16: of 728 rocky bodies in 60 systems, only 8 ice worlds have any melting place and all 8 already count as refuges through the melt-hole steps; a lake share could only enlarge an existing refuge, about 1 percent of bodies, so no stored column) |
| GEN.1762 | biogenic_oxygen.EARTH_HEAT_W (4.4e13 W) is a fourth Earth heat reference, so an Earth twin gets 0.7 of Earth's reductant flux; read the one Earth heat reference GEN.1636 settled on, and say why the interior model's Earth twin gives 0.0614 W/m2 against the measured 0.087 | done (Train 39, PR 6909, merged 2:01 PM EST 11-16; item PR 6842, Lane 04) |
| GEN.1763 | A body freed from the 375 K guard (GEN.1579) can degas thousands of bar of CO2 and OCS at 600 K: one class N body in Lane 03's 80-system run has 7,825 bar and a greenhouse asking 1,481 K; check carbonate and sulfur degassing at that heat against sources | closed, no code change (Lane 03, 12:13 PM EST 11-16, report reports/gen1763-hot-wet-body-degassing-2026-11-16.md): no degassing law is wrong at 500 to 600 K; the 7,825 bar body kept its carbon because its ocean was all vapor so weathering was off, and it no longer exists on main after GEN.1754; the dry-surface carbonate buffer is GEN.1767 |
| GEN.1764 | Wire or delete two unread belt functions left when GEN.1068 and GEN.1072 closed: belt_origin.destroyed_planet and clearance_ledger.log_uniform_quantile | done (PR 6868, Lane 06, merged 10:36 AM EST 11-16: belt_origin.destroyed_planet and clearance_ledger.log_uniform_quantile/restricted_quantile deleted with their wiring-register lines and registry row BG10; nothing generated changes) |
| GEN.1765 | Draw a star's own comets from physics instead of the hand-set shape of GEN.595: a power-law nucleus size and a supply from the system's outer belt | done (PRs 6876 and 6879, Lane 06, merged in Train 40, PR 6938, 6:47 PM EST 11-16); Boss 8:43 PM EST 11-16: physics with a scale setting, GEN.1775 |
| GEN.1766 | (bug) The life-air caps are worked before the air settles: a life-bearing world whose air holds water vapor can freeze it out when methane cools it, leaving methane, hydrogen or hydrogen sulfide above their caps (3 test_life_air reds after GEN.1579) | done (PR 6880, Lane 03, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1767 | Research a dry-surface carbonate buffer for bodies whose ocean has gone (carbonate-silicate equilibrium on dry rock, limited by the crust's calcium): today weathering switches off when the ocean is all vapor and nothing takes the carbon | done (PR 7234 with Lane 02 fixes 7252 and 7253, Train 48, PR 7259, merged 5:49 AM EST 11-19: dry non-giant worlds at 500 K and up balance CO2 against carbonate rock; stand-in section 6.310; R5313 to R5316; Boss 5:53 PM EST 11-19 kept both knobs: 500 K floor, calcium share 1.0) |
| GEN.1768 | (bug) A hot thick non-steam body holds 339 bar of oxygen in a 374 bar air (Ebge Angus V on main, 180-system run): check where that oxygen comes from in the oxygen balance | closed, no code change (Lane 02, 12:23 PM EST 11-16, traced on main a756e09b0a seed 4008): the 339 bar O2 is the abiotic-oxygen recipe row j5, oxygen left by photolyzed ocean water with a drawn crust sink of 0.11; it is under what the body's own water loss implies (about 880 bar), so no ledger error; the weak part, the drawn sink, is GEN.1769 |
| GEN.1769 | Research a derived oxygen sink for abiotic-oxygen worlds (crust iron and sulfur oxidized by the lost water's oxygen, and the magma ocean's uptake) in place of the uniform 0 to 0.9 OXYGEN_SINK draw | done (slice 2 PR 7331, Lane 02, Train 52, PR 7368, merged 11:05 AM EST 11-21; Boss 5:45 PM EST 11-20 fix and widen; slice 3 dropped) |
| GEN.1770 | (bug) Tiny far bodies (belt bodies that became planets, GEN.1510) let none of their interior heat out: a cold mantle past the convecting range returns 0 flux, giving Urey ratios up to 2e7 (test_migration_interior_heat red) | done (PR 6903, Lane 07, merged in Train 40, PR 6938, 6:47 PM EST 11-16) |
| GEN.1771 | (bug) physics/atmospheric_radiation passes more UV-C through a thicker or more oxygen-rich air at fixed ozone: on a class N world the UV-C transmission rises from 2.1e-5 to 3.1e-4 as oxygen goes from half to 16 times, and a doubled air column passes 13 percent more | closed, not reproduced (Lane 02, 7:08 AM EST 11-18: on main bbc8ddd196 no body passes more UV-C under a doubled column or more oxygen; the reported world no longer exists after the draws moved) |
| GEN.1772 | (bug) Civilizations on worlds whose air the species placement refuses (the air cannot be breathed) | done (PR 6963, Lane 04, merged 9:05 PM EST 11-16) |
| GEN.1773 | (bug) A body past the runaway limit keeps an ocean (Venus twin at 586 K, 118 bar) | done (Train 43, PR 7084, 11-17) |
| GEN.1774 | Check the envelope escape law against the radius valley (temperate super-Earths with no ground) | done (Train 42 (PR 7003, 1:32 AM EST 11-17), PR 6978: smooth keep share 1 to 3 Earth masses, registered tweak) |
| GEN.1775 | Comet abundance setting (physics at Science, tiers scale it, like Class M and Rogue planets) | done (Train 43, PR 7084, 11-17) |
| GEN.1776 | Civilizations arise only in CO2-rich air (19 to 792 kPa), none Earth-like | closed, measured, no code change (Lane 04, 9:49 PM EST 11-16; linked to GEN.1720 and GEN.1731; Boss kept the life clock stand-ins, 9:51 PM EST) |
| GEN.1777 | (high) No Class M family at Plentiful: funnel and a tunable CO2 lever. Measure whether the CO2 supply needs a tweak (report first, Boss decides) | done, decided (Boss 4:49 PM EST 11-17: oxygen rise next, GEN.1745 slice 3) |
| GEN.1778 | (bug) A habitable request can end with no class and still at "aim" | done (PR 7042, 4:13 AM EST 11-17: aim only when a world meets the conditions and has life; F5V case is GEN.1783) |
| GEN.1779 | (bug, high) A system build got about 2.4 times slower (test_gen1254_scatter_uid past its guard) | closed, not a regression (Lane 14, 2:16 AM EST 11-17: 144 s on main against 161 s on the 617 s commit; heavy list kept; speed work in PERF.276) |
| GEN.1780 | The GEN.1732 haze loss ramp may have two branches (seed 106: 229 K to 134 K) | done (PR 7197, Train 46, PR 7215, merged 6:54 AM EST 11-18: monotone guard on the old table; refit continues under GEN.1796 and GEN.1781) |
| GEN.1781 | Doubling methane cools hydrogen-rich airs: pair absorption missing or real anti-greenhouse? | open (unassigned) |
| GEN.1782 | Class D small bodies do not scale with metallicity (more in the halo) | closed, not a bug (Lane 06, 3:33 AM EST 11-17: 11.2 disk against 11.9 halo over 130 systems each, within noise; the count is pinned at ten per belt; cap question stays GEN.1674) |
| GEN.1783 | (bug) A wide-binary planet's apoapsis passes the stability limit the validator uses | done (Train 43, PR 7084, 11-17) |
| GEN.1784 | The exobase search underestimates the exobase height (median 6 percent, up to 25) (lock) | done (Train 43, PR 7084, 11-17) |
| GEN.1785 | Class census shifts since 8656686b7: explain each, fix faults, renew ranges | GEN.1390 | done (W1/G1 fix PR 7208 in Train 46, PR 7215; harness PR 7205; Lane 04 census on bbc8ddd196: W1 4185 of 4185, G1 22 of 22; giants 2 to 8 au flag moved to GEN.1797) |
| GEN.1786 | Held resonance eccentricity not saved or restored since GEN.1651 (bug) | GEN.1651 | done (PR 7057, 11-17) |
| GEN.1787 | Version- or library-dependent maths uses fail the GEN.135 scan; switch to detmath (bug) | GEN.135 | done (Train 44, PR 7149) |
| GEN.1788 | Review giant scattering physics; comets follow (Science comets 0 percent) | GEN.1775 | done (Train 44, PR 7149) |
| GEN.1789 | (high) Oxygen source against reductant sink: reshape options for the oxygen stand-ins, report first | GEN.1777 | done (report filled by Lane 04, 3:24 AM EST 11-18: Class M unchanged on every oxygen option, no-sink ceiling Plentiful 13.3, Abundant 10.0, Science 3.3 per 1,000) |
| GEN.1790 | Envelope past the climate ceiling boils off; lava vapor held and logged | GEN.1745 | done (PR 7305, Lane 14, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1791 | Lever search for Class M and M-like worlds at the Abundant tier (report) | GEN.1789 | done (report reports/class-m-levers-gen1791-2026-11-18/; the added lever is GEN.1807) |
| GEN.1792 | (bug) Dwarf planets pile up at the e 0.5 and i 60 degree caps | GEN.1468 | done (PR 7137, Train 45, PR 7202, merged 4:36 AM EST 11-18: belt orbit draws truncated by inverse CDF) |
| GEN.1793 | M dwarfs carry about half the observed close-in small planets | none | closed, no output change (PR 7227, Lane 04, merged 6:44 PM EST 11-18: the code already follows the sourced fixed-period edge [R3196]; row note and cube-root test) |
| GEN.1794 | Cold-air condensation laws for OCS, CS2 and SO3 | none | done (PR 7207 with 7212 and 7213, Train 46, PR 7215, merged 6:54 AM EST 11-18: OCS, CS2 and SO3 condensation) |
| GEN.1795 | Train 45 gate: the W20 other-branch search stops after two agreeing starts | none | done (PR 7190, Train 45, PR 7202, merged 4:36 AM EST 11-18) |
| GEN.1796 | Greenhouse table refit for cold dense nitrogen airs (TEST.790 red) | none | done (PR 7275, Lane 05, Train 52, PR 7368, merged 11:05 AM EST 11-21; rounds 13 and 14) |
| GEN.1797 | Giant occurrence at 2 to 8 au under the observed range (0.050 against 0.0556 to 0.2283) | none | done (PR 7254 with Lane 06 fixes 7262 and 7267, Train 49, PR 7271, merged 8:34 AM EST 11-19: giants follow the one spacing rule, eccentricity drawn in the architecture) |
| GEN.1798 | Build earlier life steps (LF49) for the Class M set | GEN.1791 | done (PR 7260, Train 50, PR 7294, merged 1:38 PM EST 11-19) |
| GEN.1799 | Build the lower oxygenic CO2 floor (class 1 0.5 Pa, class 2 2 Pa) | GEN.1791 | done (PR 7260, Train 50, PR 7294, merged 1:38 PM EST 11-19) |
| GEN.1800 | Build the quiet interior lever, sink factor inside the published range | GEN.1791 | done (PR 7260, Train 50, PR 7294, merged 1:38 PM EST 11-19) |
| GEN.1801 | Build second oxygen rise ratio 2 (BO12) | GEN.1791 | done (PR 7260, Train 50, PR 7294, merged 1:38 PM EST 11-19; the four layers measured Plentiful Class M 9 to 12 per 1,000) |
| GEN.1802 | Planets spaced at birth from dials drawn for the first zone (dial reach) | GEN.1797 | done (PR 7264, Lane 06, Train 50, PR 7294, merged 1:38 PM EST 11-19; zone crossings 0.25 to 0 per system; reconcile_zone kept for belts) |
| GEN.1803 | Untabled infrared gases get sourced band strengths, not a per-kilogram stand-in | GEN.1621 | open (unassigned, was Lane 02) |
| GEN.1804 | Moons held in the evection resonance only while the tide and the spin allow it | none | done (PR 7288, Lane 07, Train 51, PR 7339, merged 11:26 PM EST 11-20) |
| GEN.1805 | (bug report) The same seed seemed to differ after other seeds in one process | none | closed (not a bug: a log-parsing mistake; guard test PR 7302, Lane 14, merged 3:42 PM EST 11-19) |
| GEN.1806 | (bug) A NaN effect contribution stops a sector save (effect_ledger.split_sources via save_sector) | none | done (PR 7318, Lane 15, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1532 | (bug) 88 percent of class T planets sit at 1.000 bar within 0.1 percent: find the pinned placeholder pressure | none | closed, by design: the 1 bar reference level of a groundless body (GEN.1334) |
| GEN.1479 | A derived stamp per row and per family, so rescore-habitability, the effect-ledger refill and fill-map-luminosity touch only rows that are not current (audit C6, F6) | none | done, PR #5869 |
| GEN.1478 | Stored system fields: mass of everything in the system, brightest-star luminosity, total luminosity and body counts on star_systems, and the mass and light centres on sector_stats (audit F1 to F5) | none | done (Train 22 or earlier, 2026-11-11) |
| GEN.1477 | Settle, the gravity grid and the orbit influence set read the neighbourhood once per chunk of sectors in cell-key order, not about 125 times per sector (audit C5) | none | done, PR #5831 |
| GEN.1807 | Widen the habitable-world testing zone by 50 percent of its width on each side | GEN.1791 | done (PR 7329, Class M levers thread, Train 52, PR 7368, merged 11:05 AM EST 11-21; Boss 5:49 PM EST 11-20; Class M 7 to 11, M-like 12 to 14 per 400 Abundant systems; stand-in PA20) |
| GEN.1808 | Adaptation record for life classes 1a, 1b, 1c and 2, with the refuge temperature range | GEN.1725 | done (PR 7351, Lane 02, merged 6:01 AM EST 11-21; section 6.318 AE1, AE2; golden byte-identical) |
| GEN.1809 | The adaptations life needed are stored for every living body | GEN.1808 | done (Lane 02, PR 7362, Train 53, migration 0274, 2026-11-22) |
| GEN.1810 | Research refuge limits for life classes 3a to 9 | GEN.1808 | done (report reports/life-refuges-classes-3a-9-gen1810-2026-11-21.md, Lane 02, 7:23 AM EST 11-21) |
| GEN.1811 | The adaptation record covers every life class, naming what life needed past measured limits | GEN.1810 | done (PR 7363, Lane 02, merged 9:08 AM EST 11-21; section 6.320 AH1 to AH7) |
| GEN.1812 | Past habitable windows and high-CO2 worlds measured | GEN.1745 | closed (report done; Boss 2:29 PM EST 2026-11-21: no window gate; carbon sink filed as GEN.1821) |
| GEN.1813 | Hot ocean worlds hold the sulfur their supply and sinks allow | GEN.1698 | done (Lane 02, PR 7352, Train 53, 2026-11-22) |
| GEN.1814 | Lava worlds hold the sulfur their melt can dissolve | GEN.1698 | done (PR 7335, Lane 07, Train 52, PR 7368, merged 11:05 AM EST 11-21; section 6.319) |
| GEN.1815 | Moon ladder adds a Radau step for stiff moon histories | none | done (PR 7333, Lane 07, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1816 | The silent "moons stay as born" fallback becomes physics: moons that fall within the age are lost and the planet is flagged | GEN.1815 | done (PR 7336, Lane 07, Train 52, PR 7368, merged 11:05 AM EST 11-21; 2 of 3,947 histories fell through) |
| GEN.1817 | A W5 chain planet's forced eccentricity always rebuilds its position | none | done (PR 7344, Lane 07, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| GEN.1818 | The moon integrator's error control holds the heat state to its own tolerance | GEN.1815 | done (PR 7357, Lane 07, Train 52, PR 7368, merged 11:05 AM EST 11-21; 300-system measure in reports/gen1818-heat-tolerance-2026-11-21/; stand-ins TM10, TM11) |
| GEN.1819 | Life records the pressure it lives under | GEN.1811 | done (Lane 02, PR 7367 records life past the table; Boss 2:31 PM EST 2026-11-21: no pressure ceiling) |
| GEN.1820 | Code the trojan and air-history work built is read or removed | GEN.754 | done (Lane 06 PR 7371, Lane 02 PR 7372, 2026-11-21) |
| GEN.1821 | Life draws CO2 down as a carbon sink | GEN.1812 | done (Lane 02, PR 7400, Train 58, 2026-11-23; Boss option 2) |
| GEN.1822 | The sub-ice and aquifer clocks read the habitat temperature | GEN.1810 | done (underwater thread, PR 7375, Train 54, 2026-11-22) |
| GEN.1823 | Class 4b loses its unsourced abiotic nitrate | GEN.1810 | done (underwater thread, PR 7375, Train 54, 2026-11-22) |
| GEN.1824 | Sealed oceans keep the oxygen their sources and sinks allow | GEN.1822 | done (Lane 07, PR 7376, Train 54, 2026-11-22; comet oxygen stays off pending Boss card) |
| GEN.1825 | Sealed-ocean life capped by its fuel supply | GEN.1822 | done (underwater thread, PR 7387, Train 55, 2026-11-22) |
| GEN.1826 | Class 4b life drawn after the final air | GEN.1745 | done (Lane 07, PR 7388, Train 56, 2026-11-22) |
| GEN.1827 | The fingerprint keys planets.lagrange_host_id by the giant, so chart order does not change it | GEN.1151 | done (Lane 06, PR 7377, 2026-11-21) |
| GEN.1828 | Research: why the late-accretion giant groups sit at the floor | GEN.1493 | done (Lane 06, answered: inner rocky planets fine, far-out rocky bodies have no source; Boss closed 10:29 PM EST 2026-11-21; reports/gen1828-giant-groups-at-the-floor-2026-11-22.md) |
| GEN.1829 | Research: why the Earth analog drifted warm | GEN.1745 | done (Lane 06, answered 2026-11-22, reports/gen1829-earth-analog-drift-2026-11-22.md; WW2 became GEN.1830, the analog fix TEST.820) |
| GEN.1830 | The wet-land setting WW2 moves from 0.71 to 0.55 so Earth's own water waters Earth's land | GEN.1829 | done (Lane 06, PR 7393, Train 57, Boss yes 3:24 PM EST 2026-11-22) |
| GEN.1831 | Research: does an Earth copy hold too much nitrogen | GEN.1829 | done (Lane 07, answered: sampling, about Earth's; reports/gen1831-earth-nitrogen-2026-11-22.md) |
| GEN.1832 | A More Habitable Worlds checkbox replaces the Class M tier choice | GEN.1791 | done (Lane 16, PR 7396, Train 58, 2026-11-23; the golden plan pins Science until the 8.1 renewal decides its tier) |
| GEN.1833 | Research: the nitrogen sinks of a rocky world's air | GEN.1831 | done (Lane 07, answered; reports/gen1833-nitrogen-sinks-2026-11-22.md; ocean sink built as GEN.1834) |
| GEN.1834 | Oceans dissolve nitrogen out of the air | GEN.1833 | done (Lane 07, PR 7407, Train 59, 2026-11-23) |
| GEN.1835 | Research: why a true Earth copy is cold and oxygen-poor | GEN.1829 | done (Lane 05, answered 2026-11-22: wet albedo centre, oxygen source per Earth's ocean area, weathering land reference; reports/gen1835-earth-copy-2026-11-23/; Boss cards open) |
| GEN.1836 | A wet world's albedo centres on the Earth's 0.30 | GEN.1835 | done (retired in the TODO docs pass of 2026-11-29) |
| GEN.1837 | The oxygen source scales by the world's own ocean area | GEN.1835 | done (Lane 02, PR 7410, Train 59, 2026-11-23; Boss yes 11:25 PM EST 2026-11-22; stand-in row BO16) |
| GEN.1838 | (bug) A fixture fauna count fails after Trains 58 and 59 | none | done (PR 7419, 2026-11-23) |
| GEN.1839 | Density modes of small planets (Luque and Palle) | none | done (Lane 04, PR 7439, 2026-11-23) |
| GEN.1840 | The smallest ice mass scales with the star's mass | none | open (8.2, unassigned, was Lane 04) |
| GEN.1841 | A test of the white dwarf mantle range | none | done (Lane 04, PR 7441, 2026-11-23) |
| GEN.1842 | Central ring maximum cluster calibration | none | done (Lane 16, Train 62) |
| GEN.1843 | Bubble radius power law | GEN.391 | done (Lane 06, with GEN.392, PR 7522) |
| GEN.1844 | Cluster millisecond pulsars follow the encounter rate | GEN.330 | done (PR 7554, Train 66, 2026-11-29) |
| GEN.1845 | The median starting envelope of a heavy core is 0.025 | none | done (PR 7506, Train 66, 2026-11-29) |
| GEN.1846 | Nuclear ring radius distribution | GEN.282 | done (Lane 16, Train 62) |
| GEN.1847 | Ring gas dispersion by ring size | none | done (Lane 16, Train 62) |
| GEN.1848 | A moon's stable range after Kozai and resonance pumps | none | done (Lane 07, Train 61) |
| GEN.1849 | Free brown dwarfs get a star-like table | none | open (8.2, unassigned, was Lane 05) |
| GEN.1850 | Peculiar velocities and non-circular galactic orbits | GEN.554 | open (8.2) |
| GEN.1851 | (bug) Neutron star and white dwarf pairs skip the gravitational-wave survival check | none | done (Lane 16, Train 63) |
| GEN.1852 | Life ages end at a 60 percent extinction | none | done (Lane 02, Train 65) |
| GEN.1853 | (bug) Carbon burial left dose and UV stale after rebalancing | none | done (Lane 14, Train 64) |
| GEN.1854 | (bug) The greenhouse table was not monotone in minor gases at high CO2 | none | done (Lane 02, Train 65) |
| GEN.1855 | (bug) The Algol share fell below the observed floor | none | done (Lane 16, Train 63) |
| GEN.1856 | (bug) A null rotation period in parallel generation | none | done (Lane 07, Train 62) |
| GEN.1857 | Small-planet count after the envelope change | none | done (Lane 04, report) |
| GEN.1858 | Hot-zone planet share window | TEST.838 | done (Lane 16, PR 7509) |
| GEN.1859 | Inner-planet core mass spread | none | done (Lane 04, report) |
| GEN.1860 | The radius valley's loss law and period slope | none | closed (the valley tests pass on main at a 1 Gyr onset: slope -0.121, valley 1.851; GEN.1862 is held separately) |
| GEN.1861 | The inner core mass cap is 20 Earth masses | none | done (PR 7506, Train 66, 2026-11-29) |
| GEN.1862 | Bare cores follow a sourced mass-radius law | none | done (PR 7500, 2026-12-02) |
| GEN.1863 | (bug) The polar orbit's final roll plane | none | done (Lane 17) |
| GEN.1864 | Two steady states by start: the solver fixed | none | done (Lane 02, Train 65) |
| GEN.1865 | (bug) Kozai-pumped eccentricity passed the orbit bound | none | done (Lane 07, Train 63) |
| GEN.1866 | (bug) A Wolf-Rayet system got planets | none | done (Lane 05, Train 64) |
| GEN.1867 | (bug) An encounter window moon read back differently | none | done (Lane 07) |
| GEN.1868 | (bug) Steam-start worlds above 2,000 K | none | done (Lane 02, Train 65) |
| GEN.1869 | GEN.448's companion laws are called only by tests | GEN.448 | done (Train 68, PR 7616, 2026-11-30) |
| GEN.1870 | Planet masses against the RV mass function | none | done (PR 7537, Train 66, 2026-11-29) |
| GEN.1871 | Too few small planets at 256 to 500 days | none | open (unassigned, was Lane 04, study) |
| GEN.1872 | (bug) The sulfur cloud UV-C used a blackbody share | none | done (Lane 02, Train 65) |
| GEN.1873 | (bug) Bug sweep finds (supervisor and engine) | none | done (PR 7518) |
| GEN.1874 | (bug) Chaotic tilt and fallen moons were not restored on load | none | done (Lane 07, Train 65) |
| GEN.1875 | The kill curve reaches the end-Permian | none | done (Lane 02, Train 65) |
| GEN.1876 | M dwarf activity lifetimes | none | done (PR 7611, 2026-11-30) |
| GEN.1877 | (bug) Too many tidally locked planets | none | done (Lane 07, Train 65) |
| GEN.1878 | (bug) A planet without life returned a life-air history | none | done (PR 7521, test stale) |
| GEN.1879 | (bug) class_census.py failed every system | none | done (Lane 17, Train 64) |
| GEN.1880 | Class T super-puffs | none | done (not a bug, by design) |
| GEN.1881 | (bug) A moon's star exposure came from its distance to its planet | none | done (Lane 02, Train 64) |
| GEN.1882 | (bug) The clearance verifier ignored Lagrange columns | none | done (Lane 17, Train 64) |
| GEN.1883 | (bug) The sample galaxy was not deterministic | none | done (Lane 16, PR 7526) |
| GEN.1884 | Too many debris disks around Sun-like stars | none | done (PR 7549, Train 66, 2026-11-29) |
| GEN.1885 | (bug) Generated systems overlapped in test_clearance | GEN.1882 | done (Lane 07, PR 7532) |
| GEN.1886 | Porous-core tidal heating of small water-rich bodies | GEN.1877 | done (Lane 07, Train 65) |
| GEN.1887 | Inner small-planet radius bins | GEN.1870 | folded into GEN.1870 |
| GEN.1888 | Fewer civilizations than the design doc said | none | done (PR 7554, Train 66, 2026-11-29) |
| GEN.1889 | M5V air-poor bodies | GEN.1890 | folded into GEN.1890 |
| GEN.1890 | The M dwarf EUV to X-ray ratio | none | done (Lane 02, Train 65) |
| GEN.1891 | (bug) The abiotic oxygen test bound | none | done (Lane 02, PR 7541) |
| GEN.1892 | The debris detection cut toward cool stars | none | done (PR 7549, Train 66, 2026-11-29) |
| GEN.1893 | Remnant phenomenon rows build their stored trees | none | done (PR 7565, Train 66, 2026-11-29) |
| GEN.1894 | The greenhouse table is monotone in every infrared gas | none | done (PR 7568, Train 66, 2026-11-29) |
| GEN.1895 | A and F debris belts too dim | none | done (measured, not a bug) |
| GEN.1896 | The double white dwarf merger share | TEST.164 | done (PR 7553, Train 66, 2026-11-29) |
| GEN.1897 | The cascade top size | none | done (measured, kept) |
| GEN.1898 | Old metal-poor stars and the red giant branch | none | done (withdrawn, measurement error) |
| GEN.1899 | The intermediate ground albedo | none | done (PR 7562, Train 66, 2026-11-29) |
| GEN.1900 | The felsic ground from the haplogranite minimum | none | done (PR 7570, 2026-11-29) |
| GEN.1901 | The oxidized ground from iron and oxygen | none | done (PR 7571, 2026-11-29) |
| GEN.1902 | The galaxy shape draw keeps to its limits | none | done (PR 7557, Train 66, 2026-11-29) |
| GEN.1903 | Icy rock fraction from formation physics | GEN.522 | done (PR 7558, Train 66, 2026-11-29) |
| GEN.1904 | Comet volatiles from formation temperature | none | done (PR 7575, 2026-11-29) |
| GEN.1905 | Stripped icy rock fraction from collisions | GEN.1903 | done (PR 7559, Train 66, 2026-11-29) |
| GEN.1906 | The CIVILIZATION_CHANCE docstring | GEN.1888 | done (PR 7554, Train 66, 2026-11-29) |
| GEN.1907 | (bug) A hydrogen giant cycles unsettled | GEN.1894 | done (Train 68, PR 7616, 2026-11-30) |
| GEN.1908 | (bug) Two steam-start airs depend on the start | GEN.1864 | done (PR 7584, 2026-11-29) |
| GEN.1909 | Stored rock alkalis | none | done (by design: outer-zone rocks keep chondritic alkalis) |
| GEN.1910 | Deep steam water worlds, class X | GEN.1868 | done (Train 68, PR 7616, 2026-11-30) |
| GEN.1911 | One disk temperature law | none | done (Train 69, PR 7620, 2026-11-30) |
| GEN.1912 | Builders pass the formation temperature | GEN.1904 | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1913 | A physical source for the top-up field mass replaces TF1 | GEN.1103 | done (Train 70, PR 7657, 2026-12-01) |
| GEN.1914 | (bug) A steam world over an ocean lost its air and water | GEN.1910 | done (Train 68, PR 7616, 2026-11-30) |
| GEN.1915 | Generated comets draw noble gases from their zone | GEN.1912 | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1916 | Life's light through the air and clouds | GEN.878 | open (8.2) |
| GEN.1917 | Pigment bands follow a measured curve | GEN.878 | open (8.2) |
| GEN.1918 | Systems record ejected planetesimals | GEN.1913 | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1919 | (bug) Oxidized ground crashed on a carbon-rock world | GEN.1901 | done (Train 68, PR 7616, 2026-11-30) |
| GEN.1920 | (bug) A hot carbon world keeps 25 kPa oxygen | none | done (Train 69, PR 7620, 2026-11-30) |
| GEN.1921 | (bug) Several steady states: history decides | GEN.1864 | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1922 | Life energy curve per metabolism and by chemistry | GEN.878 | open (8.2) |
| GEN.1923 | (bug) Class M fell on the Earth analog check | none | done (report: the analog had inherited a ring; TEST.869) |
| GEN.1924 | (bug) A pushed belt kept its old mass | none | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1925 | Ejected planetesimals held to the giants' cores | GEN.1918 | done (Train 71, PR 7693, 2026-12-02) |
| GEN.1926 | The enclosed-mass build screens empty columns | GEN.395 | done (PR 7644, 2026-12-01) |
| GEN.1927 | Research: Sector-Lite probed sectors | none | open (8.2, unassigned, was the research thread) |
| GEN.1928 | (bug) Spin tide torque factor 3 against 3/2 | GEN.957 | open (unassigned) |
| GEN.1929 | (bug) Uncharted-system job config differs from the fill | GEN.1927 | done (PR 7656, 2026-12-01) |
| GEN.1930 | Stars and planets on separate stage D streams | GEN.1927 | open (8.2) |
| GEN.1931 | (bug) The seasonal temperature map closes its energy | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1932 | (bug) A lit body keeps its own heat in its balance | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1933 | (bug) Light gases escape before the rest freeze out | none | done (release 8.0.5176, 2026-12-18) |
| GEN.1934 | (bug) The orbital period uses both masses, not the primary's alone | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1935 | (bug) A giant's depth text reads the stored levels | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1936 | The oxygen buffer of a molten surface follows the melt's own chemistry | none | done (release 8.0.5177, 2026-12-18) |
| GEN.1937 | One melting-curve set | none | open (unassigned) |
| GEN.1938 | Giant ices capped at the stored 1 bar level | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1939 | Class T has no pressure floor | none | done (release 8.0.5178, 2026-12-18) |
| GEN.1940 | Thin-shell induction takes the derived factor 1/3 | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1941 | (bug) Pre-placed bright stars take the galaxy's own abundance and comet tiers | none | done (Train 72, PR 7711, 2026-12-04) |
| GEN.1942 | (bug) A star past the heaviest track node gets a NaN lifetime | none | done (release 8.0.5179, 2026-12-18) |
| GEN.1943 | (bug) A ring's cold flag was always true | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1944 | A giant's heat refuses a missing age instead of taking 4.6 Gyr | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1945 | (bug) An airless rogue with surface water was stored at 2.725 K | none | done (release 8.0.5149, 2026-12-11) |
| GEN.1946 | (bug) A rogue's temperature map had a day side | none | done (release 8.0.5149, 2026-12-11) |
| GEN.1947 | (bug) Same seed gave another system under load | none | done (false alarm: the census script asked for habitable systems on the first seeds) |
| GEN.1948 | (bug) The iron core adiabat is a straight line | none | done (release 8.0.5212, 2026-12-18) |
| GEN.1949 | (bug) A rogue planet draws a star's cosmic-ray modulation | none | done (release 8.0.5191, 2026-12-18) |
| GEN.1950 | (bug) The 20 K night floor becomes the body's own heat, then 2.725 K | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1951 | (bug) Sea relief and a water table are bounded by the body's size | none | open (unassigned) |
| GEN.1952 | (bug) A water table is bounded by the radius | none | merged into GEN.1951 |
| GEN.1953 | (bug) Ground heat uses the half-space form | none | open (unassigned) |
| GEN.1954 | (bug) The stored bands read the map | none | done (release 8.0.5180, 2026-12-18) |
| GEN.1955 | (bug) Magnetic induction uses the conducting shell's radius | none | done (release 8.0.5181, 2026-12-18) |
| GEN.1956 | (bug) The 4.5 Gyr no-age fallback in 13 more places | none | done (release 8.0.5182, 2026-12-18) |
| GEN.1957 | (bug) A thick air's greenhouse runs past the star's own temperature | none | done (release 8.0.5183, 2026-12-18) |
| GEN.1958 | (bug) A lava-family body ends under the melting point | none | open (unassigned, PR 7751) |
| GEN.1959 | (bug) Sulfur fills the crust's sinks while the surface is molten | none | done (release 8.0.5213, 2026-12-18) |
| GEN.1960 | A sourced solidus | none | merged into GEN.1937 |
| GEN.1961 | (bug) Diffusion-limited escape uses the rest of the air's mass | none | done (release 8.0.5184, 2026-12-18) |
| GEN.1962 | A main light gas drags heavier gases with it | none | open (unassigned) |
| GEN.1963 | (bug) The temperature series aliases and rings the day | none | open (unassigned) |
| GEN.1964 | How deep starlight reaches in a thick air over ground | none | open (unassigned) |
| GEN.1965 | (bug) Each ring draws its own stream | none | done (Train 72, PR 7711, 2026-12-04) |
| GEN.1966 | (bug) A moon's climate reads its planet's year, not its month | none | done (release 8.0.5185, 2026-12-18) |
| GEN.1967 | (bug) Work days per year count standard-year hours | none | done (release 8.0.5186, 2026-12-18) |
| GEN.1968 | (bug) Airless icy rogue at 2.725 K | none | closed (duplicate of GEN.1945) |
| GEN.1969 | (bug) The band law spreads only the starlight's share | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.1970 | (bug) Generator maths go through util.detmath | none | done (Train 72, PR 7711, 2026-12-04) |
| GEN.1971 | A star above the heaviest track node holds that node's shares | none | done (release 8.0.5179, 2026-12-18) |
| GEN.1972 | Moon occurrence by planet mass and orbit | none | done (report, Lane 07, 2026-12-02) |
| GEN.1973 | Seasons of an eccentric orbit | none | open (unassigned) |
| GEN.1974 | (bug) An ice giant's radius comes from giant_structure | none | open (unassigned) |
| GEN.1975 | (bug) Belt dose follows the field at the belt's peak | none | done (release 8.0.5187, 2026-12-18) |
| GEN.1976 | The second hard life milestone is named for the class's energy source | none | done (Train 73, PR 7721, 2026-12-05) |
| GEN.1977 | (bug) A giant's regular moons follow circumplanetary disk physics | none | done (Train 73, PR 7721, 2026-12-05) |
| GEN.1978 | Small-body binary rate | none | done (report, Lane 07, 2026-12-03; found GEN.1996) |
| GEN.1979 | (bug) The Eggleton-Kiseleva criterion takes the source's mass ratios | none | done (merged on main, release note pending) |
| GEN.1980 | (bug) A sub-Neptune's radius includes R_atm | none | closed (Boss card 2026-12-09: the current law stays) |
| GEN.1981 | (bug) Cassini state tilt sign | none | done (release 8.0.5188, 2026-12-18) |
| GEN.1982 | (bug) A giant's own heat comes from a sourced cooling law | none | open (unassigned) |
| GEN.1983 | (bug) The planetesimal share counts per radian, not per orbit | none | done (release 8.0.5189, 2026-12-18) |
| GEN.1984 | (bug) A resonant pair's outer coefficient takes the outer body's own term | none | done (merged on main, release note pending) |
| GEN.1985 | (bug) The cascade ratio takes the star's mass | none | done (merged on main, release note pending) |
| GEN.1986 | (bug) Lava vapor reads the body's own rock | none | done (release 8.0.5190, 2026-12-18) |
| GEN.1987 | (bug) One white dwarf mass-radius relation | none | done (release 8.0.5191, 2026-12-18) |
| GEN.1988 | (bug) Trona's charge balance, and trona or natron below 305.65 K | none | done (release 8.0.5214, 2026-12-18) |
| GEN.1989 | Why a solver-tolerance difference flips a class | none | done (report, Lane 02, 2026-12-02) |
| GEN.1990 | Life-stage carbon burial and the CO2 floor | none | closed (not a bug: the cold floor is the sealed ocean carbonate capacity, 2026-12-03) |
| GEN.1991 | Belt members keep the water ice their size, temperature and age allow | none | done (Train 72, PR 7711, 2026-12-04) |
| GEN.1992 | The refractory-inclusion share of a zone sets every dry body's inclusions | none | done (Train 72, PR 7711, 2026-12-04) |
| GEN.1993 | A carbon-grain retention law for the dry zone (S, E, K, L) | none | open (unassigned, was Lane 04) |
| GEN.1994 | Ice cover limits the air-ocean CO2 exchange of a sealed world | none | open (unassigned) |
| GEN.1995 | The ice an icy body keeps at formation | none | done (Train 72, PR 7711, 2026-12-04; formation part a reported gap) |
| GEN.1996 | (bug) Small bodies get the moons their draw gives them | none | done (Train 73, PR 7721, 2026-12-05) |
| GEN.1997 | The size ratio of real small-body binaries | none | done (report, Boss answered, 2026-12-03) |
| GEN.1998 | The moon rate of large trans-Neptunian dwarf planets | none | done (report, 2026-12-10) |
| GEN.1999 | (bug) A moon's tide rate takes the sign of its planet's spin | none | done (Train 73, PR 7721, 2026-12-05) |
| GEN.2000 | A formation law for the ice comet-forming pebbles lose | none | closed (no source found, search 2026-12-03; gap kept on GEN.1995) |
| GEN.2001 | The tide on small-body moons | none | done (report, Lane 07, 2026-12-03) |
| GEN.2002 | A small-body binary is built as one fission pair | none | done (release 8.0.5192, 2026-12-18) |
| GEN.2003 | (bug) A moon's eccentricity settles through its own tide history | none | done (Train 73, PR 7721, 2026-12-05) |
| GEN.2004 | Near-equal cold classical pairs are built as a pair node | none | dropped, folded into GEN.555 |
| GEN.2005 | (bug) Trojan regions after Train 71 | none | closed (not a bug: chance, 2026-12-04) |
| GEN.2006 | (bug) A close moon's tide heats the Earth analog 90 K | none | closed (not a tide fault, 2026-12-04) |
| GEN.2007 | How steep the air history is in a planet's heat flow | none | done (report, Lane 02, 2026-12-04) |
| GEN.2008 | (bug) The air is made on the lid the body ends with | none | open (unassigned) |
| GEN.2009 | (bug) Aqueous alteration's full_until clamp stores C and B bodies nearly fully altered | none | done (release 8.0.5195, 2026-12-18) |
| GEN.2010 | (bug) A collision remnant's ice share is the field's mass-weighted mean | none | done (PR 7724, 2026-12-09) |
| GEN.2011 | (bug) Carbon-rock planets get drawn FeO | none | done (release 8.0.5196, 2026-12-18) |
| GEN.2012 | (bug) Henry's law in mixture_sinks uses the gas's molar mass, not the air's mean | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2013 | (bug) Volcanic water return is not set against the remaining escape potential | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2014 | (bug) The air history holds the whole bulk water at the surface | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2015 | (bug) The W19 nightside collapse is asked at any pressure and drops the whole air | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2016 | (bug) evolved_oxidized scales the excess oxygen whole by the carbon ratio | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2017 | (bug) The one-off rogue planet is always a brown dwarf | none | done (release 8.0.5191, 2026-12-18) |
| GEN.2018 | (bug) A supernova remnant's black hole core has no age or mass class | none | done (release 8.0.5191, 2026-12-18) |
| GEN.2019 | (bug) cloud.py holds its own parsec in centimetres | none | done (release 8.0.5191, 2026-12-18) |
| GEN.2020 | (bug) clusters.py holds unregistered literals | none | done (release 8.0.5191, 2026-12-18) |
| GEN.2021 | (bug) Three modules hold their own Earth mass | none | done (release 8.0.5197, 2026-12-18) |
| GEN.2022 | (bug) The API neighborhood fill backfills bright stars from the center sector only | none | done (PR 7760, 2026-12-09) |
| GEN.2023 | (bug) Carbon dioxide never condenses in the air column | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2024 | (bug) A world that fits no class is named Carbon dioxide world | none | done (release 8.0.5198, 2026-12-18) |
| GEN.2025 | (bug) A close pair read back from the database has no [Fe/H] | none | done (release 8.0.5199, 2026-12-18) |
| GEN.2026 | (bug) HCl and HF stay in the air over frozen seas, ice and brines | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2027 | (bug) The air's argon is right only at the Solar System's age | none | done (release 8.0.5215, 2026-12-18) |
| GEN.2028 | (bug) Four rules freeze wet worlds at 255 to 262 K | none | open (unassigned) |
| GEN.2029 | (bug) Ice in a vacuum is kept up to an unregistered 220 K | none | open (unassigned) |
| GEN.2030 | (bug) The greenhouse table reads hot steam airs at 12,000 to 18,000 K | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.2031 | (bug) Carbon burial compares the source after the rise with the sink at the old balance | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2032 | (bug) The Cassini tilt of a moon is too large when its precession constant is near its node regression | none | open (unassigned, was Lane 07, PR 7758) |
| GEN.2033 | (bug) The greenhouse table strays from its model for argon, trace gases and airs of 3 bar or more | none | open (unassigned) |
| GEN.2034 | (bug) A world can lose all its carbon as methane before photolysis keeps it | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2035 | (bug) A moon's stable range can end at 0 km, and a dropped moon comes back | none | done (merged on main, release note pending) |
| GEN.2036 | (bug) A world rated blue or green lists survival gear for its gravity | none | done (release 8.0.5200, 2026-12-18) |
| GEN.2037 | Mantle carbon from the soot line scales the outgassing constant (fringe F8) | none | open (unassigned, was Lane 05) |
| GEN.2038 | (bug) A locked world's hottest point is its mean times 1.109, with no heat carried to the night side (fringe F26, F27) | none | done (release 8.0.5216, 2026-12-18) |
| GEN.2039 | The land-life weathering factor (fringe F1) | none | open (unassigned, was Lane 05) |
| GEN.2040 | Early photosystem II shortens the steps from first life to oxygen (fringe F29) | none | open (unassigned, was Lane 05) |
| GEN.2041 | Pebble flux gives two modes of planet mass (fringe F14) | none | open (unassigned, was Lane 05) |
| GEN.2042 | (bug) Far too many planets are tidally locked | none | closed (Boss card 2026-12-09: the law stays, 114 of 129 locked habitable-zone worlds orbit M dwarfs; GEN.2038 fixes locked climates; the real star mix stays) |
| GEN.2043 | (bug) The Abundant tier makes 30 Class M worlds per 1,000 Sun-like systems against 1 in 10 | none | open (unassigned) |
| GEN.2044 | (bug) The air column's humidity falls to zero aloft, so the runaway limits read a dry column | none | done (retired in the TODO docs pass of 2026-12-25, PR 7868) |
| GEN.2045 | (bug) A regular moon's Cassini tilt is taken to the planet's equator where the Laplace plane rules | none | done (release 8.0.5201, 2026-12-18) |
| GEN.2046 | Interstellar comets and asteroid fields draw their own age, not Earth's 4.5 Gyr | none | done (release 8.0.5202, 2026-12-18) |
| GEN.2047 | The column's stratosphere absorbs no sunlight | none | open (unassigned) |
| GEN.2048 | (bug) The air table read a silicate-vapor air far too hot | none | done (PR 7835, Train 74, 2026-12-10) |
| GEN.2049 | (bug) Large trans-Neptunian bodies hold moons at 1 in 12 instead of the measured rate | none | done (release 8.0.5203, 2026-12-18) |
| GEN.2050 | The moons of large trans-Neptunian bodies are too heavy | none | done (release 8.0.5204, 2026-12-18) |
| GEN.2051 | (bug) The further moons of large trans-Neptunian bodies sit outside every measured system | none | done (release 8.0.5205, 2026-12-18) |
| GEN.2052 | (bug) A rogue planet's kind label is always Terrestrial | none | merged into GEN.2075 |
| GEN.2053 | (bug) The cluster field file's version hash covers 8 of the 34 modules its numbers come from | none | done (PR 7833, 2026-12-10) |
| GEN.2054 | (bug) A system name of only white space crashes naming | none | done (PR 7844, 2026-12-10) |
| GEN.2055 | (bug) System file values are applied unchecked | none | done (PR 7848, 2026-12-10) |
| GEN.2056 | (bug) A directive minimum under about 70 loops forever | none | done (PR 7845, 2026-12-10) |
| GEN.2057 | (bug) A phase quantity of no family is accepted as a request and never met | none | open (unassigned) |
| GEN.2058 | The nahcolite and trona line in a drying brine is the sourced line, not a stand-in | none | done (release 8.0.5217, 2026-12-18) |
| GEN.2059 | (bug) A directive type with an empty star type is accepted | none | done (PR 7845, 2026-12-10) |
| GEN.2060 | (bug) A directive minimum of 0 is kept in the digest but not the record | none | done (PR 7845, 2026-12-10) |
| GEN.2061 | (bug) Plain sector run directive minimums are never judged | none | done (PR 7845, 2026-12-10) |
| GEN.2062 | (bug) test_generated_moons_draw_their_origin_first raises CeilingReached | none | closed (duplicate of GEN.2067; not red on main, the Train 75 head's own red) |
| GEN.2063 | (bug) A giant's planet-size captured moon crashes the build for parents over about 500 Earth masses | none | open (unassigned, PR 7847) |
| GEN.2064 | (bug) A huge sector run's estimate runs out of memory | none | open (unassigned) |
| GEN.2065 | (bug) A moon the size rule dropped comes back bare when the moon history fails to integrate | none | done (release 8.0.5218, 2026-12-18) |
| GEN.2066 | (bug) The compaction mass-to-radius and radius-to-density lines disagree by up to 0.6 percent under 1e20 kg | none | done (release 8.0.5206, 2026-12-18) |
| GEN.2067 | (bug) A held moon's eccentricity is more than its heated mantle can sustain | none | done (release 8.0.5207, 2026-12-18) |
| GEN.2068 | (bug) A body's spin passes what it can hold: a gas giant's day has no breakup check and the rocky cap is past a balanced body's limit | none | open (unassigned) |
| GEN.2069 | (bug) The rocky spin cap is past what a balanced body holds | none | merged into GEN.2068 |
| GEN.2070 | (bug) test_binary_pair_age_and_mass raises CeilingReached from air_final for B3V and A0V binaries | none | open (unassigned) |
| GEN.2071 | Reduce Tidally Locked Worlds: a generation setting, on by default | none | dropped, folded into GEN.2202 |
| GEN.2072 | (bug) The class digit is not in the help | none | open (unassigned) |
| GEN.2073 | The life section says why a world has no animal, plant or sentient life | none | open (unassigned) |
| GEN.2074 | Life Abundance slider (energy scale on life) | none | done (PR 7856, 2026-12-18) |
| GEN.2075 | Rogue planets get a letter class like any other world | none | open (unassigned) |
| GEN.2076 | Planet Material slider: scales the material that accretes into the planets around a star | none | done (release 8.0.5220, 2026-12-19) |
| GEN.2077 | The first system of a run that makes more than one system is a large, bright star | none | open (unassigned) |
| GEN.2078 | (bug) Relative humidity clamps at 99 percent on a hot ocean world | none | open (unassigned) |
| GEN.2079 | (bug) Ocean pH and water activity ignore temperature and air | none | open (unassigned) |
| GEN.2080 | (bug) kept_shares raises ZeroDivisionError for a denormal trace share | none | done (release 8.0.5208, 2026-12-18) |
| GEN.2081 | (title not recorded here) | none | done (shipped on main before this pass; the map's counter was stale) |
| GEN.2082 | Cap each domain's color by its gear | none | done (PR 7865) |
| GEN.2083 | The low-gravity band and rigs of the survival equipment | none | done (PR 7865) |
| GEN.2084 | Retire classes H, O, P and R into Class M | none | done (PR 7867, merged 2026-12-19) |
| GEN.2085 | Measure the Life energy default and the oxygen sink | none | open (unassigned, PR 7869) |
| GEN.2086 | Oxygen sink research: an age and crust-maturity factor on the reductant flux R | none | open (unassigned, PR 7869 holds the research) |
| GEN.2087 | (bug) Carbon dioxide on class 3 worlds ends near zero | none | open (unassigned) |
| GEN.2088 | The Class M meter reads the galaxy's Life energy default | none | open (unassigned) |
| GEN.2089 | Reserved by the oxygen thread, never used | none | dropped (reserved by the oxygen thread, never used) |
| GEN.2090 | An oxygen-free route to complex cells (fiction F1, absurdity index 15) | none | done (retired in the TODO docs pass of 2026-12-25, PR 7866) |
| GEN.2091 | No class is barred from animals or sentience by type (fiction F2, index 25) | none | done (retired in the TODO docs pass of 2026-12-25, PR 7866) |
| GEN.2092 | Aerial habitat for hot wet worlds (fiction F3, index 42) | none | done (retired in the TODO docs pass of 2026-12-25, PR 7866) |
| GEN.2093 | Pressure-aware upper temperature limit for water classes (fiction F4, index 45) | none | done (retired in the TODO docs pass of 2026-12-25, PR 7866) |
| GEN.2094 | A biosphere regulates its planet: emergent Gaia (fiction F5, index about 30) | none | open (unassigned) |
| GEN.2095 | Dormancy: a dormant window beside the active window (fiction F6, index 3 to 30) | none | open (unassigned) |
| GEN.2096 | Headline of the Earth-assumption removal: no Earth-fitted life rule is left | none | open (unassigned) |
| GEN.2097 | Every planetary body gets an air history, with a 500 Pa decision tree and a quick physical-possibility gate | none | open (unassigned, after PR 7868) |
| GEN.2098 | Weatherability is a per-planet draw (fringe F2) | none | open (unassigned) |
| GEN.2099 | The weathering law follows land by a sourced exponent, not linearly | none | open (unassigned) |
| GEN.2100 | Water made in place and the Al-26 water budget (fringe F11, F12) | none | open (unassigned) |
| GEN.2101 | Mantle water cycling and the land fraction (fringe F15, F16) | none | dropped (covered by GEN.1574, Boss 12-20) |
| GEN.2102 | Zone edges shift with planet mass; rotation that is not locked (fringe F24, F25) | none | open (unassigned) |
| GEN.2103 | Day length gates the oxygen a mat exports (fringe F30) | none | open (unassigned) |
| GEN.2104 | Read the sources of the removal plan and label every stand-in with a source rung and an absurdity index | none | open (unassigned) |
| GEN.2105 | The stability library: molecules, activation energies, half-lives, solvent and pH behaviour | none | open (unassigned) |
| GEN.2106 | Shadow sweep: the chemistry solver's windows beside today's windows | none | open (unassigned) |
| GEN.2107 | Power per genome replaces the oxygen gate on complex cells (plan H1) | none | open (unassigned) |
| GEN.2108 | Temperature windows from molecular stability (plan H11) | none | open (unassigned) |
| GEN.2109 | Sentience from energy and pace per class, with no cap (plan H14, N2) | none | open (unassigned) |
| GEN.2110 | Complexity thresholds derived from energy per genome and cell area (plan H7) | none | open (unassigned) |
| GEN.2111 | The oxygenic step from a photon budget, not the chlorophyll classes (plan H2) | none | open (unassigned) |
| GEN.2112 | The oxygen store from the planet's own reductants, not Earth's 0.714 Gyr (plan H3) | none | open (unassigned) |
| GEN.2113 | Gated steps instead of lucky steps (plan H5) | none | open (unassigned) |
| GEN.2114 | Layer habitats from droplet residence time (plan H10) | none | open (unassigned) |
| GEN.2115 | No Boltzmann clamp: each class's own activation energy sets its pace (plan M6) | none | open (unassigned) |
| GEN.2116 | An explicit chemosynthesis budget from Gibbs-energy flux (plan M8) | none | open (unassigned) |
| GEN.2117 | Life classes from chemistry triples: the class solver (plan M9) | none | open (unassigned) |
| GEN.2118 | Abiogenesis rate from precursor availability (plan M4) | none | open (unassigned) |
| GEN.2119 | Nutrient limits on burial and biomass: phosphorus, nitrogen, iron (plan M15) | none | dropped, folded into GEN.2131 |
| GEN.2120 | Unusual energy sources in the library: vent light, radiolysis (plan N3) | none | open (unassigned) |
| GEN.2121 | Gravity, spin and shape change what a habitat can be (plan N4) | none | open (unassigned) |
| GEN.2122 | Periodic habitability around variable and dimming stars (plan N5) | none | open (unassigned) |
| GEN.2123 | Dependent and parasitic life, same-biosphere hosts only (plan N6) | none | open (unassigned) |
| GEN.2124 | (bug) Eight census draws die in generate_moons, and moons rose from 5,102 to 41,212 with 18,763 unclassed | none | open (unassigned) |
| GEN.2125 | (bug) The air stack warms worlds with sampled water by 7 K and puts 34 over 343 K | none | open (unassigned) |
| GEN.2126 | A fiction setting: ideas with absurdity index 50 and over, off by default | none | open (unassigned) |
| GEN.2127 | Life cycles C0: measure and audit who feeds whom, before anything changes | none | open (unassigned) |
| GEN.2128 | Life cycles C1: close the ledger so every product has an eater and every input a maker | none | open (unassigned) |
| GEN.2129 | Life cycles C2: gross and net carbon, the return flow of respiration and burial that depends on oxidant | none | open (unassigned) |
| GEN.2130 | Life cycles C3: shared fuels, fermentation hydrogen and classes that start after their producer | none | open (unassigned) |
| GEN.2131 | Life cycles C4: nutrients limit production and burial (phosphorus, nitrogen, iron) | none | open (unassigned) |
| GEN.2132 | Life cycles C5: loop signs, gain and the connectivity of each world's species graph | none | open (unassigned) |
| GEN.2133 | Life cycles C6: a trophic ladder from production and transfer efficiency | none | open (unassigned) |
| GEN.2134 | Headline of the life cycles: who feeds whom is computed, not assumed | none | open (unassigned) |
| GEN.2135 | Collision and crossing screen with rates: which bodies can reach which, how often and when | none | open (unassigned) |
| GEN.2136 | Apply a collision outcome to stored bodies, as one pure function (planet, belt, star and rogue branches) | none | open (unassigned) |
| GEN.2137 | A restricted three-body library: Jacobi constant, zero-velocity curve, L1 gate and rotating frame | none | open (unassigned) |
| GEN.2138 | An orbit regime classifier for every planet and moon of a tree | none | open (unassigned) |
| GEN.2139 | Calibrate the retrograde stable edge and the chaotic band edge with an N-body sample | none | open (unassigned) |
| GEN.2140 | A wide-node history law: a seeded pericentre random walk over an age | none | open (unassigned) |
| GEN.2141 | One event record with a time: kinds, bodies, outcome numbers, one migration | none | open (unassigned) |
| GEN.2142 | Body clock: a formation-relative age for every planet and moon (age fixes A and B) | none | open (unassigned) |
| GEN.2143 | Time of late events: collisional debris belts, asteroid families and instabilities start from their event (age fix C) | none | open (unassigned) |
| GEN.2144 | Cluster mates share an age; halo, bulge and globular populations form in short bursts (age fix D) | none | open (unassigned) |
| GEN.2145 | Life starts from the body: when the surface and ocean settle, not at a flat 0.1 Gyr (age fix E) | none | open (unassigned) |
| GEN.2146 | Impacts no longer take the credit for the whole extinction curve (fix H) | none | dropped, folded into GEN.1746 |
| GEN.2147 | Giant impact, piece 1: one stored giant impact per rocky planet (mass ratio 0.02 to 0.5) | none | open (unassigned) |
| GEN.2148 | Giant impact, piece 2: the moon comes from the event | none | open (unassigned) |
| GEN.2149 | Giant impact, piece 3: the impactor's composition is mixed into the target | none | open (unassigned) |
| GEN.2150 | Giant impact, piece 4: a dense mantle remnant (LLSVP hypothesis) | none | open (unassigned) |
| GEN.2151 | Impacts only from generated objects: the impactor comes from the small-body supply or a reservoir, rate from the supply | none | open (unassigned) |
| GEN.2152 | Loss with a time: an unstable orbit is legal and stores when it collides, is thrown or driven in | none | open (unassigned) |
| GEN.2153 | Wire the wide-node history into the generator: planets of a wide pair are thrown, driven in or stripped with a time | none | open (unassigned) |
| GEN.2154 | Impact delivery: an impact adds elements and life chemicals the planet did not have (oxygen, carbon, nitrogen, sulfur, phosphorus, organics) | none | open (unassigned) |
| GEN.2155 | Impact retention and loss: what survives the hit, including organics, and the oxidation shift | none | open (unassigned) |
| GEN.2156 | Impact delivery feeds the air, the volatile budget, the life supply and abiogenesis | none | open (unassigned) |
| GEN.2157 | Apply the giant-impact outcome to the stored target: the body is made again after the hit (impact piece 8) | none | open (unassigned) |
| GEN.2158 | Store and show the orbit regime, the hopper era and the chaotic zone (orbit items P7 and M5) | none | open (unassigned) |
| GEN.2159 | Orbital update C1: the perturbed pass with analytic perturber tracks and the tiered span rule | none | open (unassigned) |
| GEN.2160 | Orbital update C2: encounter finding and resolution stages in the orbit job | none | open (unassigned) |
| GEN.2161 | Orbital update C3a: tier-1 secular rates stored on the node rows (stored periapsis and node rates) | none | open (unassigned) |
| GEN.2162 | Orbital update C4: stellar collisions and mergers, and the fate of both stars' planets | none | open (unassigned) |
| GEN.2163 | Orbital update C5: event kinds flyby, hop and secular_peak written by the update, and the last-events admin view | none | open (unassigned) |
| GEN.2164 | Diagram D1: an orbit-model interface (kepler, node, trojan arc, path) with samples drawn and interpolated in the browser | none | open (unassigned) |
| GEN.2165 | Diagram D2: a pair-frame scene and a forbidden-region layer | none | open (unassigned) |
| GEN.2166 | Diagram D3: a forecast overlay, a predicted star pass or planet collision with its time and distance beside past events | none | open (unassigned) |
| GEN.2167 | Co-orbital planets: horseshoe and quasi-satellite beyond the whole-planet trojans (optional, last) | none | open (unassigned) |
| GEN.2168 | Headline of the body clock and impacts: every body ages from its own formation and every impact is a generated event | none | open (unassigned) |
| GEN.2169 | One forward run for the update and the time-forward view, with a forecast endpoint (engine item C6) | none | open (unassigned) |
| GEN.2170 | Orbital update C3b: wide-node drift forward in time (galactic tide and passing stars) | none | open (unassigned) |
| GEN.2171 | Cluster dynamics: many stars bound together, design and build (engine item C7, the headline of GEN.2177 to GEN.2183) | none | open (unassigned) |
| GEN.2172 | Light series library: minimum, mean and maximum flux per star, time over or under thresholds, and the shadow record (L1) | none | open (unassigned) |
| GEN.2173 | Orbit stages stored on each body: from an age to an age, one set of elements, the regime and the event that began it (L2) | none | open (unassigned) |
| GEN.2174 | Climate and life response by orbit stage: air history, runaway loss, nightside collapse and the life age read the light series (L3) | none | open (unassigned) |
| GEN.2175 | Live light readout and stage markers in the time-forward view (L4) | none | dropped, folded into GEN.2166 |
| GEN.2176 | A moon's shadow behind its planet as a stored annual curve with the longest dark span (L5) | none | open (unassigned) |
| GEN.2177 | Cluster state over time: mass, half-mass radius, density, dispersion, N and regime at any age (cluster item K1) | none | open (unassigned) |
| GEN.2178 | Deterministic encounter stream for a cluster star, with a survival fraction equal to cluster_unbinding's (cluster item K2) | none | open (unassigned) |
| GEN.2179 | A member star moves in its cluster's potential, not as a point in the galactic one (cluster item K3) | none | open (unassigned) |
| GEN.2180 | Encounter effects on a system in a cluster: planets and companions lose, gain or collide through the stream (cluster item K4) | none | open (unassigned) |
| GEN.2181 | Local patch integration: a star in view or sent close by an encounter is integrated with the cluster stars around it (cluster item K5) | none | open (unassigned) |
| GEN.2182 | Dense-core collisions and mergers in a cluster (cluster item K6) | none | dropped, folded into GEN.2162 |
| GEN.2183 | The cluster in the diagram: its profile, member positions and the patch radius (cluster item K7) | none | open (unassigned) |
| GEN.2184 | Headline of the mass object chain: every body with mass is a point of mass under one rule set, from the smallest asteroid to the biggest black hole | none | open (unassigned) |
| GEN.2185 | Oblateness (J2) as a pure function: J2 from radius, spin and density, the precession rates it gives moons and rings, and the Laplace plane (gravity item G2, pure half) | none | open (unassigned) |
| GEN.2186 | One gravity-source accessor, and one Hill and one Roche function, replacing the six Hill copies (gravity item G3) | none | open (unassigned) |
| GEN.2187 | The Orbit object: the home of all two-body orbit code, a frozen object that holds one orbit and carries every function that needs only that orbit | none | open (unassigned) |
| GEN.2188 | Oblateness (J2) read in generation: moons, rings, the Laplace plane and the Kozai and Hill screens use a giant's J2, which locks stored output (gravity item G2, read half) | none | open (unassigned) |
| GEN.2189 | The propagator interface and the Wisdom-Holman step (tier 2): one `advance(snapshot, t0, t1)` returning states and dense output, as a compiled kernel with a fixed operation order | none | open (unassigned) |
| GEN.2190 | The event finder library: crossing screen on Orbits, closest-approach sweep, root finding on dense output, and the horizon law for what can be predicted | none | open (unassigned) |
| GEN.2191 | The secular rates library (tier 1): Laplace-Lagrange, the Kozai quadrupole and octupole terms, general relativity, tides and the galactic tide as rates on orbital elements | none | open (unassigned) |
| GEN.2192 | A same-bits check of the closed-form and Wisdom-Holman kernels across the build machines | none | open (unassigned) |
| GEN.2193 | The Path record: the dense output of one Propagator step, read by the event finder, the diagram and the browser twin | none | open (unassigned) |
| GEN.2194 | (bug) Life readings use the 1D runaway limit: every kind of a locked world at 1.25 times Earth flux reads "Declining, Dying out, conditions last about 0.1 Gyr" | none | dropped, folded into GEN.2201 |
| GEN.2195 | (bug) Bring back a hothouse class: worlds that fit Class M only by the hot-end list get a class letter of their own again, so M means the 275 to 305 K sweet spot | none | open (unassigned) |
| GEN.2196 | (bug) Adjacent asteroid belts merge into one belt | none | open (unassigned) |
| GEN.2197 | Impactor source populations: for every body in a system, the objects that can hit it, how many, how big and how fast | none | open (unassigned) |
| GEN.2198 | Impact history for every body: each hit is a stored event from a real source, the same rules for planets, moons, dwarf bodies, belts and giants | none | open (unassigned) |
| GEN.2199 | Ice-shell breach on ice-covered-ocean bodies: a breach delivers volatiles and can unseal the stored ocean | none | open (unassigned) |
| GEN.2200 | Crater painter reads the stored impact history instead of a display-only record | none | open (unassigned) |
| GEN.2201 | Life readings from the generator's own forward climate: a stored horizon and trend for every body, one limit for every body (replaces GEN.2194) | none | open (unassigned) |
| GEN.2202 | Lock state from physics for every body: birth spin, tidal despin with the body's own Q and the air tide, resonances and time since formation; the locked share is an output, no setting (replaces GEN.2071) | none | open (unassigned) |
| GEN.2203 | The class letter reads the finished body only: no stored fudge width, and the dials steer physical causes, never the label | none | open (unassigned) |
| GEN.2204 | Atmosphere retention from escape physics: a body keeps what its integrated loss leaves, not a random share, with the shoreline by regime | none | open (unassigned) |
| GEN.2205 | Trojan survival limits from the N-body calibration: eccentricity, inclination, ramp and margin read a measured stability map | none | open (unassigned) |
| GEN.2206 | Neutron stars and black holes of the scatter are derived per cell from the seeds, not stored, with the same position, mass and gravitational pull as a stored row | none | dropped (Boss, 9:09 PM EST 12-22: the scatter rows stay stored) |
| GEN.2207 | Keep the cell gravity table in step: written at the scatter draw, rewritten when a sector is generated or deleted, never counted twice | none | open (unassigned) |
| GEN.2208 | The pull of the cells feeds the motion of stars and other objects: the propagator and the cluster state read the cell summaries as one more source | none | open (unassigned) |
| GEN.2209 | One gravity library for the functions that belong to no object; every other gravity function lives in the mass object, the Orbit object or the System object | none | open (unassigned) |
| GEN.2210 | One recursive rule at every scale: sources(host, scale) gives a body its exact members, its parent's other members as points, neighbour systems as points, cell summaries as points and the smooth galaxy | none | open (unassigned) |
| GEN.2211 | (bug) A low-metal disk draws a belt far heavier than its own isolation mass, so belt promotion floods the system with tiny planets (Idofupfis: 194 Class D planets of about 2e20 kg) | none | open (unassigned) |
| MAP.2.1 | MAP.16 |
| MAP.2.1.1 | MAP.17 |
| MAP.2.1.2 | MAP.18 |
| MAP.2.1.3 | MAP.19 |
| MAP.2.2 | MAP.20 |
| MAP.2.3 | MAP.21 |
| MAP.2.4 | MAP.22 |
| MAP.2.5 | MAP.23 |
| MAP.2.6 | MAP.24 |
| MAP.2.7 | MAP.25 |
| MAP.2.7.1 | MAP.26 |
| MAP.2.8 | MAP.27 |
| MAP.2.9 | MAP.28 |
| MAP.2.10 | MAP.29 |
| MAP.3.1 | MAP.30 |
| MAP.5.1 | MAP.31 |
| MAP.5.2 | MAP.32 |
| MAP.5.3 | MAP.33 |
| MAP.5.4 | MAP.34 |
| MAP.5.5 | MAP.35 |
| MAP.5.6 | MAP.36 |
| MAP.5.6.1 | MAP.37 |
| MAP.5.7 | MAP.38 |
| MAP.5.8 | MAP.39 |
| MAP.5.9 | MAP.40 |
| MAP.5.10 | MAP.41 |
| MAP.5.11 | MAP.42 |
| MAP.5.11.1 | MAP.43 |
| MAP.5.11.2 | MAP.44 |
| MAP.11.1 | MAP.45 |
| MAP.11.2 | MAP.46 |
| MAP.14.1 | MAP.47 |
| MAP.14.2 | MAP.48 |
| PERF.1.1 | PERF.3 |
| PERF.1.2 | PERF.4 |
| PERF.1.3 | PERF.5 |
| PERF.1.4 | PERF.6 |
| PERF.1.5 | PERF.7 |
| PERF.1.6 | PERF.8 |
| PERF.1.7 | PERF.9 |
| PERF.1.8 | PERF.10 |
| PERF.1.9 | PERF.11 |
| PERF.255 | Three tests run past the 900 second timeout (gas_equilibrium, tidal_rheology, detmath): test_fuzz_system_generation moons_orbit_inside and moons_orbit_outside, and test_barred_world | none | done, PR #5787 |
| PERF.257 | Warm-up keeps its app per worker and starts with a stamp check (audit C8) | none | done, PR #5824 |
| PERF.258 | check-values runs 34 separate COUNT scans (13 on planets, 13 on moons, 5 on stars): one scan per table gives the same output | none | done, PR #5828 |
| PERF.259 | The air is made again for the same body: skip or share whole-body re-runs that start from equal state (bit-identical) | none | done, closed as a finding (Lane 14, 2026-11-09: the air re-runs draw from the random stream, so skipping an equal one moves later draws; not buildable bit-identical) |
| PERF.256 | A galaxy rerun skips scatters that are already current (the planner rule: a job whose outputs are stored is not planned) (audit C4) | OPS.123, GEN.1476 | done (Train 22 or earlier, 2026-11-11) |
| PERF.284 | Stage 13 builds the phenomenon scatter address index first | none | done (PR 7323, Lane 13, merged 11-20) |
| PERF.285 | Find why generation is 4.5 times slower than on 11-15 | none | closed (explained: about 85 percent is the GEN.1745 air history Boss approved, build time irrelevant per Boss 2026-11-16; Lane 13 2026-11-22) |
| PERF.286 | The galaxy fingerprint streams its rows | OPS.247 | done (Lane 13, PR 7403, 2026-11-22; the output side is PERF.287) |
| PERF.287 | The galaxy fingerprint keeps its output out of memory | OPS.247 | open (unassigned, was Lane 13) |
| PERF.288 | (bug) The system page query count | none | done (PR 7421) |
| PERF.289 | Generation slowed down: tests over their limits | none | open (unassigned, was Lane 13; step 1 PR 7530) |
| PERF.290 | Promoted belt planets finished once | none | done (Train 64) |
| PERF.291 | Forced-comet wide binaries were slow | none | done (PRs 7539, 7540) |
| PERF.292 | Duplicate of PERF.289 | PERF.289 | retired as duplicate |
| PERF.293 | (bug) Belt member pages took up to 27 s | none | done (PR 7601) |
| PERF.294 | (bug) Nebula box read scanned for the largest radius | TEST.135 | done (Train 68, PR 7616, 2026-11-30) |
| PERF.295 | (bug) Scattered nebula read walked the table | TEST.135 | done (Train 68, PR 7616, 2026-11-30) |
| PERF.296 | (bug) Counting all systems read every row | TEST.135 | done (Train 68, PR 7616, 2026-11-30) |
| PERF.297 | (bug) Systems table by name over budget | TEST.133 | done (PR 7613, 2026-11-30) |
| PERF.298 | (bug) Sectors sort budget cases ran without stored counts | TEST.133 | done (PR 7603) |
| PERF.299 | (bug) Sky pages of a new sector time out | OPS.324 | open (unassigned, was Lane 13) |
| PERF.300 | (bug) The mass table is kept on disk | none | done (PR 7642, 2026-12-01) |
| PERF.301 | (bug) The air history solve makes generation slow | none | open (unassigned) |
| PERF.302 | (bug) breakpoints.Declaration.legal_cuts is rebuilt per read | none | open (unassigned, was bug hunt) |
| PERF.303 | A full random system takes 20 to 554 s, 96 percent in the air solver | none | open (unassigned, was Lane 13, PR 7728) |
| PERF.304 | (bug) Seed 7 sector (2,0,0) with 4 systems takes 28 minutes on one core | none | open (unassigned) |
| PERF.305 | (bug) Web workers rebuild the sampling tables after every update | none | done (PR 7810, 2026-12-10) |
| PERF.306 | (bug) Only 2 of 15 Neighborhood units run at a time and the host sits at about 0.3 load per core for 13 hours | none | done (retired in the TODO docs pass of 2026-12-23, PR 7935) |
| SEC.2.1 | SEC.3 |
| SEC.2.2 | SEC.4 |
| SEC.2.3 | SEC.5 |
| SEC.2.4 | SEC.6 |
| SEC.2.5 | SEC.7 |
| SEC.2.6 | SEC.8 |
| SEC.2.7 | SEC.9 |
| SEC.2.8 | SEC.10 |
| SEC.2.9 | SEC.11 |
| SEC.2.10 | SEC.12 |
| SEC.2.11 | SEC.13 |
| SEC.2.12 | SEC.14 |
| SEC.2.13 | SEC.15 |
| SEC.2.14 | SEC.16 |
| SEC.2.14.1 | SEC.17 |
| SEC.2.14.2 | SEC.18 |
| SEC.2.14.3 | SEC.19 |
| SEC.37 | Update.sh and the guards run as root from a checkout the web user owns: make the code tree root-owned | none | done, PR #5421 |
| SEC.38 | World-writable running/ and stop-reason folders that root trusts: forged pid marker and symlink overwrite | none | done, PR #5425 |
| SEC.39 | A run's own queue still uses pickle and Redis has no ACL user: use ids or add an ACL | none | done, PR #5439 |
| SEC.40 | Bump nltk from 3.10.3 to 3.10.4 in both lock files (advisory PYSEC-2026-3740) | none | done, PR #5452 |
| SEC.41 | GET /api/galaxy/made?since=nan: reject non-finite floats | none | done, PR #5452 |
| DOC.109 | Rewrite INSTALL.md to set up the Redis user and password: create the planetgen user from examples/redis/planetgen-acl.conf, turn off the passwordless default user, put the password in redis.url, and say what update.sh warns about | none | done, PR #5456 |
| DOC.110 | Fictional materials part 20: reference docs and help for the setting | ADM.143 | open |
| DOC.111 | The link-neighbors command is in no document | none | done, PR #5755 |
| DOC.112 | The /references/data page shows H2O, CO2, CH4, N2 and O2 without the formula written out | none | done, PR #5767 |
| DOC.113 | Design note: break every run into small queued jobs that spawn subjobs, with a memory claim and declared previous steps | none | done, PR #5751 |
| DOC.114 | Full refresh of all documents of all types against main: READMEs, design notes, plan files, reports, change notes, generated pages and help text | none | open |
| DOC.115 | One unified planning source: the plan files consolidated so that docs/TODO.md stays the item list and every other plan file points at it, with item numbers and links kept | DOC.114 | done (docs/plan/README.md is the one entry point listing every plan file and its single source; it points at the plan files rather than merging them; confirmed by the docs thread 11-16) |
| DOC.116 | A script that builds HTML pages from the docs directory for GitHub Pages: scripts/build_docs_site.py writes docs/site/ | none | done, PR #5791 |
| DOC.117 | History sweep: read every commit, item, choice, issue and pull request, alive or dead, and add past choices, rejected paths and trends to the design documents | DOC.114 | open |
| DOC.119 | A request to the spakr owner: a typed planetgen_ref field on place pages, a links lookup for public pages with a batch form, and an API version header | none | open |
| DOC.118 | A developer page for spakr's author: the identifier spec, the galaxy key, the stability rules, the site and object calls, the integration key rules and the lookup contract | none | open |
| DOC.121 | Comments and docstrings pass | none | open (unassigned, was cleanup thread) |
| DOC.122 | (bug) The route inventory lists call-registered routes | none | done (PR 7669, 2026-12-02) |
| DOC.123 | (bug) No item ever gets the status dropped in the TODO pages | none | done (PR 7761, 2026-12-09) |
| DOC.124 | (bug) The compaction table's text says the taper starts at 1e19 kg | none | done (PR 7761, 2026-12-09) |
| DOC.125 | (bug) The life class page writes Colour | none | done (PR 7761, 2026-12-09) |
| DOC.126 | (bug) The page builders hold 22 British spellings and no guard reads them | none | open (unassigned) |
| DOC.127 | The Object ID example shows 10 sector digits | none | open (unassigned, was Lane 16) |
| DOC.128 | (bug) database-columns.md is stale after Train 74 | none | done (PR 7842, 2026-12-10) |
| DOC.129 | (bug) The docs site pages mark a star's type, a page number and a suspended hyphen as formulas | none | open (unassigned) |
| DOC.130 | Add the franchise inspirations to the References page and check each against its copyright page | none | open (unassigned, after PR 7866) |
| DOC.131 | A tweak register page: every fiction and fringe value with its source rung, index and item | none | open (unassigned) |
| DOC.132 | Gravity documentation: the design note, the gravity map page, the help text, the architecture map and the docs index kept true as the gravity items land | none | open (unassigned) |
| SEC.42 | Hardening after 8.1: pin and limit the workflows, harden the gunicorn unit, parse the SVG check with defusedxml | none | done, PR #5457 |
| SEC.45 | A worker-side allowlist of the functions a queue job may name, so a Redis user without the password cannot get a worker to run an arbitrary function | none | done, PR #5468 |
| SEC.46 | Accept /home and /Users in the config.json folder check, for installs in a home folder on a shared machine (SEC.44 follow-up, Boss) | none | done, PR #5444 |
| SEC.43 | An Update button in the admin pages: update.sh runs as root from a request file, never from a root shell | none | done, PR #5426 |
| SEC.44 | Root reads folder paths from the web-editable config.json and chowns them: a web-user compromise can pick a path root then changes | none | done, PR #5442 |
| SEC.47 | Integration keys: issue, hash, scope, rotate and revoke an API key made by the PlanetGen owner for a linked site, limited to read-only calls on the object API and the site identity call | USR.28 | open |
| SEC.48 | Mask keys and credentials in every log: the first 4 characters, X's for the middle, the last 2 characters | none | done, carried in PR #6408 (PR 6319, Lane 05, 7:04 PM EST 11-13) |
| SEC.49 | (bug) The API call log read SESSION_COOKIE_NAME, so __Host- sessions were logged as anonymous | none | done, PR #6454 (11:25 PM EST 11-13) |
| SEC.50 | (bug) The log masker hides ordinary words: update.sh logs "Skipping the population pass: XXXXXX math check failed." for "the math check failed" | none | done, PR #6513 (12:36 PM EST 11-14) |
| SEC.51 | (bug) The activity log pattern ends in \Z | none | open (unassigned, was bug hunt) |
| SEC.52 | (bug) cachebuild trusts its marker files | none | open (unassigned, was bug hunt) |
| SEC.53 | (bug) A refuse marker is believed only from root or the site user | none | open (unassigned, was bug hunt) |
| SEC.54 | (bug) lift_lockout with an empty user lifts nothing | none | open (unassigned, was bug hunt) |
| SEC.55 | (bug) Ten admin read routes ask for a fresh login | none | open (unassigned, was bug hunt) |
| SEC.56 | (bug) assets._NAME ends in \Z | none | done (PR 7730, 2026-12-09) |
| SEC.57 | (bug) The job argument encoder stores the MySQL password in the Redis job hash | none | open (unassigned, was bug hunt) |
| SEC.58 | (bug) The per-username sign-in lock counts each spelling of a name apart | none | done (PR 7830, 2026-12-10) |
| SEC.59 | (bug) The log mask ends a URL password at the first @ | none | done (PR 7831, 2026-12-10) |
| SEC.60 | (bug) The Settings page and config get show the Redis URL password whole | none | done (PR 7831, 2026-12-10) |
| SEC.61 | (bug) Disabling TOTP clears sign-in failures before checking the code | none | done (PR 7793, 2026-12-10) |
| SEC.62 | (bug) Root follows links the web user can plant in the state folder | none | done (PR 7794, 2026-12-10) |
| SEC.63 | (bug) update.sh appends logs by name as root in a web-group folder | none | done (PR 7796, 2026-12-10) |
| SEC.64 | (bug) Root's commands write logs to paths from the web user's config | none | done (PR 7798, 2026-12-10) |
| SEC.65 | (bug) Root's unit debug writes and prune follow links | none | done (PR 7800, 2026-12-10) |
| SEC.66 | (bug) A restarted attempt's debug log copies any file its ledger names | none | done (PR 7800, 2026-12-10) |
| SEC.67 | (bug) stop_reason opens shared folders by name as root | none | done (PR 7802, 2026-12-10) |
| SEC.68 | (bug) The update cache wipe follows a swapped folder link | none | done (PR 7803, 2026-12-10) |
| SEC.69 | (bug) Root's cancel signals a process group named by a web-writable file | none | done (PR 7806, 2026-12-10) |
| SEC.70 | (bug) update.sh --reset-jobs kills processes named by Redis records | none | done (PR 7807, 2026-12-10) |
| SEC.71 | (bug) The band table lock follows a dangling link as root | none | done (PR 7810, 2026-12-10) |
| SEC.72 | (bug) update.sh's chmod follows links in state/ or jobs/ | none | done (PR 7811, 2026-12-10) |
| SEC.73 | (bug) The backup lock open hangs on a planted FIFO | none | done (PR 7810, 2026-12-10) |
| SEC.74 | (bug) log_mask's quick check is narrower than the Python mask | none | done (PR 7831, 2026-12-10) |
| SEC.75 | (bug) An Authorization header with another scheme leaks its credential | none | done (PR 7831, 2026-12-10) |
| TEST.1 | Test category and suite markers | none | done, PR #251 (db/slow/browser markers; test_todo_tags reads bump_version.TODO_CATEGORIES) |
| TEST.2 | Parallel test runs | none | done, PRs #246 and #248 (pytest-xdist, per-worker control DB; the template schema was dropped, about 0.35 s per DB test) |
| TEST.3 | MariaDB in CI | none | done, PR #251 (CI legs MySQL 8.0, MySQL 8.4, MariaDB 11.4; 10.11 covered by local runs) |
| TEST.4 | Revive and widen the known-bug tests | none | done, PR #303 |
| TEST.5 | Real 4 pc in boundary tests | none | done, PR #303 |
| TEST.6 | SQL portability lint | none | done, PR #315 |
| TEST.7 | Strict sql_mode on both engines | none | done, PR #315 |
| TEST.8 | Migrate from real old schemas | none | done, PR #315 |
| TEST.9 | Migration crash and re-run | none | done, PR #315 |
| TEST.10 | Database newer than the code | none | done, PR #288 |
| TEST.11 | Every column round-trips | none | done, PR #315 |
| TEST.12 | Boundary values round-trip | none | done, PR #315 |
| TEST.13 | Collation collisions | none | done, PR #315 |
| TEST.14 | CHECK constraints enforced | none | done, PR #315 |
| TEST.15 | Sector save fails halfway | none | done, PR #315 |
| TEST.16 | Id blocks after reset and rollback | none | done, PR #315 |
| TEST.17 | Batched writes at the limits | none | done, PR #315 |
| TEST.18 | Full-text search edge cases | none | done, PR #315 |
| TEST.19 | Same galaxy at any worker count | none | done, PR #321 |
| TEST.20 | Work queue failure paths | none | done, PR #305 |
| TEST.21 | Cancelling a run | none | done, PR #305 |
| TEST.22 | Every bulk mode in parallel | none | done, PR #321 |
| TEST.23 | Resume after an interrupted fill | none | done, PR #303 |
| TEST.24 | Bright-star scatter edge cases | none | done, PR #303 |
| TEST.25 | Interrupted bright-star scatter | none | done, PR #303 |
| TEST.26 | `--force` scatter then fill | none | done, PR #303 |
| TEST.27 | Progress and ETA under bad clocks | none | done, PR #321 |
| TEST.28 | CLI errors by message | none | done, PR #303 |
| TEST.29 | Limits stay consistent | none | done, PR #303 |
| TEST.30 | Grid seams and the nucleus | none | done, PR #303 |
| TEST.31 | Sector placement exhaustion | none | done, PR #303 |
| TEST.32 | System builder internals | none | done, PR #303 |
| TEST.33 | Moon stability helpers | none | done, PR #303 |
| TEST.34 | Kepler solver extremes | none | done, PR #303 |
| TEST.35 | Star and evolution helpers | none | done, PR #303 |
| TEST.36 | Phenomenon class helpers | none | done, PR #303 |
| TEST.37 | Names under parallel saves | none | done, PR #321 |
| TEST.38 | Population incremental rescans | none | done, PR #321 |
| TEST.39 | Navigation graph | none | done, PR #321 |
| TEST.40 | Two admins start a job at once | none | done, PR #302 |
| TEST.41 | Job files damaged | none | done, PR #302 |
| TEST.42 | Pages fresh after a CLI write | none | done, PR #293 |
| TEST.43 | Auth sweep over every route | none | done, PR #293 |
| TEST.44 | What an API key may do | none | done, PR #293 |
| TEST.45 | More than one admin | none | done, PR #293 |
| TEST.46 | Trusted device and TOTP edge cases | none | done, PR #293 |
| TEST.47 | Oversized requests | none | done, PR #293 |
| TEST.48 | Security headers everywhere | none | done, PR #293 |
| TEST.49 | Thin API routes | none | done, PR #293 |
| TEST.50 | Galaxy URLs combined | none | done, PR #293 |
| TEST.51 | Page-number sweep gaps | none | done, PR #293 |
| TEST.52 | Old URLs and error codes | none | done, PR #293 |
| TEST.53 | Formatters with bad numbers | none | done, PR #293 |
| TEST.54 | Caches under threads | none | done, PR #293 |
| TEST.55 | Map buttons do something | none | done, PR #307 |
| TEST.56 | No overlapping controls | none | done, PR #307 |
| TEST.57 | Galaxy Map JavaScript logic | none | done, PR #307 |
| TEST.58 | Other map JavaScript | none | done, PR #307 |
| TEST.59 | Galaxy Map drill-down in a browser | none | done, PR #307 |
| TEST.60 | Admin script command lines | none | done, PR #288 |
| TEST.61 | SQLite import script | none | done, PR #288 |
| TEST.62 | update.sh against a real database | none | done, PR #288 |
| TEST.63 | Math check that runs first (new parent) | none | done, PRs #281 and #290 |
| TEST.64 | Reference values | none | done, PR #281 |
| TEST.65 | Identities and invariants | none | done, PR #281 |
| TEST.66 | Distributions match their targets | none | done, PR #281 |
| TEST.67 | Runs first in the suite and in CI | none | done, PR #281 |
| TEST.68 | Gate before bulk generation | none | done, PR #290 |
| TEST.69 | Intermittent failure in the colony test (bug) | none | done, PR #303 |
| TEST.70 | Tests for the map JavaScript | none | done, PR #351 |
| TEST.71 | Intermittent failure in the admin planet-regenerate test (bug) | none | done, PR #484 |
| TEST.72 | Intermittent failure in the two-step (2FA) sign-in test (bug) | none | done, PR #612 |
| TEST.73 | Intermittent failure in the parallel galaxy-run interrupt test (bug) | none | done, PR #371 |
| TEST.74 | Generation tests at more than one worker | none | done, PR #371 |
| TEST.75 | Tests for forcing and prevalence | none | done, PR #502 |
| TEST.76 | A bright-star test breaks on Python 3.9 and 3.10 (bug) | none | done, PR #371 |
| TEST.77 | A golden-seed regression test | none | done, PR #3152 |
| TEST.78 | A resume test's sector query fails under ONLY_FULL_GROUP_BY on MariaDB 10.11 (bug) | none | done, PR #484 |
| TEST.79 | Route edge cases, written before NAV.12 | none | done, PR #427 |
| TEST.80 | Intermittent failure in the admin change-star test (bug) | none | done, PR #442 |
| TEST.81 | Two processes reserving id blocks of one table can deadlock (bug) | none | done, PR #442 |
| TEST.82 | Intermittent failure in the orbit-ceiling trim test (bug) | none | done, PR #484 |
| TEST.83 | Rate-limit tests fail under parallel load (bug) | none | done, PR #643 |
| TEST.84 | The every-column round-trip test depends on whether a quasar got placed (bug) | none | done, PR #484 |
| TEST.85 | Name collisions can count -1 existing names and fail generation (bug) | none | done, PR #403 |
| TEST.86 | Intermittent failure in the concurrent-insert recovery test (bug) | none | done, PR #484 |
| TEST.87 | The two-process id-block test times out under full parallel load (bug) | none | done, PR #442 |
| TEST.88 | The facilities test fails when the drawn gas giant's sphere of influence is too small (bug) | none | done, PR #484 |
| TEST.89 | The Galaxy Map drill-down browser test fails intermittently (bug) | none | done, PR #484 |
| TEST.90 | test_old_jobs_are_pruned raises JobBusy under parallel tests (bug) | none | done, PR #484 |
| TEST.91 | The System Map drill-and-measure browser test can't click the first moon (bug) | none | done, PR #493 |
| TEST.92 | The web job runner's first-failure test reports the job as interrupted under full-suite load (bug) | none | done, PR #522 |
| TEST.93 | Timing tests fail and MariaDB drops connections under full-suite load (bug) | none | done, PR #522 |
| TEST.94 | test_old_jobs_are_pruned raises JobBusy again: the job lock outlives the finished job (bug) | none | done, PR #549 |
| TEST.95 | test_stabilize_lunar_system_respaces_crowded_moons keeps only one moon in the full suite (bug) | none | done, PR #549 |
| TEST.96 | test_galaxy_map_camera_presets_at_each_zoom_step fails in the full suite (bug) | none | done, PR #549 |
| TEST.97 | test_class_change_regenerates_surface_conditions raises StopIteration in the full suite (bug) | none | done, PR #549 |
| TEST.98 | test_scale_line_follows_the_zoom fails in the full suite (bug) | none | done, PR #549 |
| TEST.99 | test_slab_buttons_have_lines_that_follow_the_view fails in the full suite (bug) | none | done, PR #549 |
| TEST.100 | test_hover_while_picking_a_slab fails in the full suite (bug) | none | done, PR #549 |
| TEST.101 | test_interrupting_a_parallel_galaxy_run[2-True] fails in the full suite (bug) | none | done, PR #549 |
| TEST.102 | test_a_pass_removes_species_stored_without_a_civilization fails now and then in the full suite (bug) | none | done, PR #610 |
| TEST.103 | test_controls_do_not_overlap fails on clean main: controls overlap on the sector page at 600 and 820 px (bug) | none | done, PR #625 |
| TEST.104 | test_system_map_selection_drill_and_measure fails now and then under load (bug) | none | done, PR #634 |
| TEST.105 | test_web_a11y.py fails on the Admin hub: its links have 2.49:1 contrast (bug) | none | done, PR #648 |
| TEST.106 | test_controls_do_not_overlap fails on the Sector Map at 390, 600 and 1280 px: its buttons overlap the Contents filters (bug) | none | done, PR #650 |
| TEST.107 | test_controls_do_not_overlap fails on main for /galaxy at 390 px and /sector: buttons overlap each other (bug) | none | closed, not reproducible (passes on main) |
| TEST.108 | test_a_planet_holds_one_whose_system_frame_is_its_offset_from_the_star fails about one run in four (bug) | none | done, PR #690 |
| TEST.109 | test_sector_map_click_on_the_selected_nebula_clears_it fails on main since PR #605 (bug) | none | done, PR #690 |
| TEST.110 | Object ID tests: identical IDs on 1 and 4 workers, none reused, none missing | none | done, PR #1075 |
| TEST.111 | test_ensure_sector_generated_creates_then_reuses_the_same_sector fails in a busy parallel run (bug) | none | done, PR #4834 |
| TEST.112 | test_regenerate_phenomenon_keeps_id_name_and_place fails now and then in the full suite (bug) | none | done, PR #955 |
| TEST.113 | tests/js/generatejobs.test.mjs fails on main: "asks for the job's status two seconds in" (bug) | none | done, PR #920 |
| TEST.114 | test_the_check_writes_nothing fails now and then in a parallel full run (bug) | none | done, PR #946 |
| TEST.115 | Three tests fail on the Windows CI leg in every recent run: Redis in WSL is unreachable (bug) | none | done, PR #981 |
| TEST.116 | test_bughunt_end_to_end stores M2V or M6V where it expects K2V on the MySQL 8.4 and MariaDB legs once (bug) | none | done, PR #4834 |
| TEST.117 | generatejobs.test.mjs fails on main since PERF.33 (PR #910) (bug) | none | done, PR #920 |
| TEST.118 | test_star_scatter_passes.py fails twice on main since GEN.184 raised the luminosity floor to 2500 or more (bug) | none | done, PR #975 |
| TEST.119 | 15 browser map tests fail on main since the UX.86 menu regrouping (bug) | none | done, PR #993 |
| TEST.120 | test_sampled_stars_stay_inside_their_mass_range still fails on main after TEST.118 (bug) | none | done, PR #975 |
| TEST.121 | test_open_map_menus_hold_no_overlap fails under load: the Menu panel intercepts the close click (bug) | none | done, PR #1002 |
| TEST.122 | Browser map tests fail on plain main in Bugfixes lane 2's container (fixture maps, controls, system-page maps) (bug) | none | done, PR #1125 |
| TEST.123 | test_a_loaded_sector_knows_every_objects_cell_and_velocity fails once under full-suite load (bug) | none | done, PR #1121 |
| TEST.124 | Phenomena page tests fail with KeyError scattered in system_pages._phenomena_load (bug) | none | done, PR #1077 |
| TEST.125 | Three browser-map tests fail on main with "no generated system has a moon" (bug) | none | done, PR #1313 |
| TEST.126 | The heavy WebGL browser-map tests time out when four workers run them together (bug) | none | done, PR #4876 |
| TEST.127 | test_nebula_shape_endpoint_serves_a_mesh failed once in a full parallel run (bug) | none | done, PR #4834 |
| TEST.128 | test_spatial_position_db and test_web_db_fields fail under a parallel run on one MySQL (bug) | none | done, PR #4834 |
| TEST.129 | Two orbit-update tests fail on the MySQL 8.4 leg: the stored last_updated_at rounds up (bug) | none | done, PR #1313 |
| TEST.130 | test_the_scene_positions_at_the_epoch_match_the_stored_ones fails when a random system has comets (bug) | none | done, PR #3017 |
| TEST.131 | Tests for the gravity field evaluator: two bodies, Lagrange points, softening and the rotation curve | none | merged into GEN.198 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.132 | test_a_fill_after_a_layer_failed_mid_scatter_builds_no_leftover_star failed once in a full parallel run (bug) | none | done, PR #1578 |
| TEST.133 | A reusable big-galaxy query budget test: EXPLAIN every page and list query on 2,000,000 systems | none | done, PR #1405 |
| TEST.134 | test_many_processes_starting_at_once_start_one_job fails under a parallel run (bug) | none | done, PR #2124 |
| TEST.135 | Big-galaxy query-budget test for the nebula reads | none | done (Train 68, PR 7616, 2026-11-30) |
| TEST.136 | A nebula-rate audit test: the nebula counts and fillings stay inside the observed bands | none | done, PR #1239 |
| TEST.137 | test_a_neighborhood_from_the_generate_page[core] fails once under load (bug) | none | done, PR #4850 |
| TEST.138 | test_open_map_menus_hold_no_overlap[web.galaxy-1280] fails once in a full parallel run (bug) | none | merged into TEST.126 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.139 | Rework, optimise and rebuild the whole test suite so it runs faster and in modules | none | done, PR #1605 |
| TEST.140 | test_a_body_is_reached_by_its_id_and_a_row_number_names_nothing fails once in a full parallel run (bug) | none | done, PR #4834 |
| TEST.141 | test_interrupting_a_parallel_galaxy_run_leaves_no_half_written_sector[15-True] fails once in a full parallel run (bug) | none | done, PR #4834 |
| TEST.142 | test_a_table_keeps_its_sort_and_filter_across_a_reload fails on main: its fake get_systems lacks the new `after` argument (bug) | none | done, PR #1313 |
| TEST.143 | test_install_checkout_leaves_a_current_editable_install_alone fails when the suite runs from a git worktree (bug) | none | done, PR #1313 |
| TEST.144 | test_every_plain_button_does_something[web.sector] failed once in a full parallel run (bug) | none | merged into TEST.126 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.145 | Subprocess tests must run the checkout under test, not the installed copy of another checkout (bug) | none | done, PR #1367 |
| TEST.146 | Rate-limit tests fail when the between-test reset wipes every limiter key on the shared Redis (bug) | none | done, PR #1367 |
| TEST.147 | Two nebula-field table tests fail under load and pass alone (bug) | none | done, PR #1405 |
| TEST.148 | Investigate resuming a test run where it left off when the build is the same | none | merged into TEST.208 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.149 | Two physics tests fail under load and pass alone (bug) | none | done, PR #1405 |
| TEST.150 | Test run progress log and build id for resuming a run | none | done, PR #1431 |
| TEST.151 | scripts/test.py --resume: skip the tests that passed in a run of the same build | none | done, PR #1484 |
| TEST.152 | Clear leftover Redis keys at the start of a resumed run; merge the dependency map; document resuming | none | done, PR #1520 |
| TEST.153 | A single hung test can stall a whole run (bug) | none | done, PR #1451 |
| TEST.154 | A flaky test: the first facility's host is not the first planet of the random system in test_a_body_is_reached_by_its_id_and_a_row_number_names_nothing (bug) | none | done, PR #1486 |
| TEST.155 | Wording and index agree: property test | none | done, PR #2206 |
| TEST.156 | Rewrite the tests that name ring, layer and slot | none | done, PR #2050 |
| TEST.157 | A flaky test: test_system_detail_names_the_containing_nebula fails now and then (bug) | none | done, PR #1572 |
| TEST.158 | The math check tests the spherical shell, band and wedge grid | none | done, PR #1697 |
| TEST.159 | Whole-sphere tests: required stars per nebula kind, Wolf-Rayet counts, tiling at the reach, profile and empty-sector determinism, and the pre-placed share per population | none | done, PR #2504 |
| TEST.160 | Representation audit: seeded sectors in each region class show every kind at its expected frequency, with systems and required contents checked | none | done, PR #2504 |
| TEST.161 | Fill-stage and system-pass tests: stream independence, same seed same system, and the probability table | none | done, PR #3957 |
| TEST.162 | Multiplicity audit: companion states, row bookkeeping, stability, determinism, no planets in a scatter, fill reuse, motion and the census anchors | none | done (retired in the TODO docs pass of 2026-11-29) |
| TEST.163 | test_nav_ends_picked_from_bookmarks_on_every_page fails: #course-heading count is 0 on the nav route page (bug) | none | done, PR #1801 |
| TEST.164 | Catalogue type audit: type counts, region gates, the N tail, interaction consistency and group decay | none | done (PR 7553, Train 66, 2026-11-29) |
| TEST.165 | Re-measure the region query on a real generated galaxy, warm and cold | none | done, PR #3980 |
| TEST.166 | The cell key follows an object across a cube boundary, and the point columns and the key round-trip bit for bit | none | done, PR #1881 |
| TEST.167 | test_random_start_mode_respects_min_start_density hit a 900 s timeout in a full run and passes alone (bug) | none | merged into TEST.111 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.168 | Control sweep: a browser test drives every control on every page against a spherical galaxy with 96-bit IDs | none | done (PR 7598, 2026-11-29) |
| TEST.169 | Admin page browser tests: every admin page and task works end to end after the streamline | none | open |
| TEST.170 | test_math_check::test_whole_run_is_fast and the Galaxy Map breadcrumb folding test fail under full-suite load and pass alone (bug) | none | done, PR #2124 |
| TEST.171 | test_gen_resume::test_sectors_a_forced_scatter_skipped_fill_correctly_afterwards failed once under gate load with no scattered system (0 > 0) and passes alone (bug) | none | done, PR #2124 |
| TEST.172 | test_galaxy_map_forward_to_current_jumps_to_the_newest_view failed once: clicking a Galaxy Map block with 0 sectors charted did nothing, and it passes alone (bug) | none | done, PR #2124 |
| TEST.173 | test_gen_bright_scatter_edges::test_a_fill_after_a_shell_failed_mid_scatter_builds_no_leftover_star failed once under gate load with an empty ring in _nearest (bug) | none | merged into TEST.171 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.174 | test_web_a11y::test_page_is_accessible_and_fits[web.sector-desktop-light] failed once under gate load and passes alone (bug) | none | done, PR #2124 |
| TEST.175 | Edit everything end to end: the headline scenarios with approval and undo | none | open |
| TEST.176 | Plan engine properties: any sequence of edits leaves every system valid, and undo restores every row | none | open |
| TEST.177 | Edited sectors survive repair, regeneration and the golden seed | none | open |
| TEST.178 | Roles end to end: user, moderator and admin through the whole request chain | none | open |
| TEST.179 | Permission matrix test: every route and page checked for every role against the catalogue | none | open |
| TEST.180 | Backup and repair end to end: take a full archive, lose the control schema and the live parity file, restore and repair, and prove the galaxy and the logins come back | none | open |
| TEST.181 | The order-independence test: the same sectors at 1 and 4 workers and in two orders | none | done, PR #2628 |
| TEST.182 | Put one block-first backfill into the golden galaxy | none | open |
| TEST.183 | A test that fails when a new output path formats its own lines | none | done, PR #4450 |
| TEST.184 | Whole-sphere tests, nebula and Wolf-Rayet side: contents per class, the Wolf-Rayet count, tiling, determinism and the King solver | none | done, PR #2504 |
| TEST.185 | Whole-sphere tests, component side: pre-placed share per population, no double count of a cluster star, nothing hosted in a halo or old cluster cell, D and E members inside their radius | none | done, PR #2504 |
| TEST.186 | Census audit harness: fill seeded sectors per region class, count by kind and stage, compare to expectation within k Poisson sigma, print one report | none | done, PR #2040 |
| TEST.187 | Browser-test failure reports are buried in the werkzeug request log: set that logger to WARNING in the test server | none | done, PR #2050 |
| TEST.188 | The skimage marching-cubes call reads `.shape` in a way NumPy 2.5 deprecates: change the call and keep the warning out of the log | none | done, PR #2050 |
| TEST.189 | A test that runs `migrate` leaves maintenance mode on: restore `state/maintenance.json` in the fixture (bug) | none | done, PR #2124 |
| TEST.190 | A failing session fixture makes every dependent test wait its full 900 s timeout: fail the dependents at once (bug) | none | done, PR #6133 |
| TEST.191 | The plan tests write real settings JSON into `/var/lib/planetGen/jobs/galaxy-settings` and log "No naming key drawn ... Unknown database": give them a temporary directory and a test database | none | done, PR #2070 |
| TEST.192 | The galaxy-grid fuzz test `test_skeleton_bound_is_an_upper_bound_at_every_angle` fails on a float cancellation of the halo subtraction far above the disk (bug) | none | done, PR #1883 |
| TEST.193 | A module fixture's `DROP DATABASE IF EXISTS` blocks for 853 s on a metadata lock that another connection holds, so a browser test hangs in teardown (bug) | none | done, PR #1997 |
| TEST.194 | `test_system_map_selection_drill_and_measure` failed once in the browser phase of a full run under load and passed alone: find the cause and make it robust (bug) | none | done, PR #4874 |
| TEST.195 | `test_opening_a_sector_is_one_continuous_view_with_a_filled_panel` timed out at 30 s fetching `/sector/<id>/galaxy` inside a full gate run and passed alone (bug) | none | merged into TEST.193 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.196 | Close-binary check: generated close-binary fractions by primary mass and [Fe/H] bin against the published ranges, with out-of-range bins flagged | none | done, PR #2642 |
| TEST.197 | `test_page_is_accessible_and_fits[web.sector-phone-light]` failed under load and passed alone: find the cause and make it robust (bug) | none | merged into TEST.174 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.198 | `test_galaxy_map_does_not_prefetch_on_a_data_saving_connection` failed with a `/galaxy/tiles` net::ERR under load and passed alone: find the cause and make it robust (bug) | none | done, PR #4850 |
| TEST.199 | `test_skeleton_bound_is_an_upper_bound_at_every_angle` fails on main for a far-tail case: the halo subtraction loses precision, 2.4e-9 against a 1e-9 tolerance (bug) | none | done, PR #2124 |
| TEST.200 | The nightly local offset limit is documented and pinned by `test_local_offset_after_a_rotation_is_within_one_ulp_of_the_absolute_point` | none | done, PR #3962 |
| TEST.201 | `block_stats` totals do not depend on the order of the rows: a test | none | done, PR #3959 |
| TEST.202 | `test_galaxy_map_drill_down_by_clicks` failed under load and passed alone: call 28 s to 52 s on a loaded worker (bug) | none | merged into TEST.172 (Boss, 2026-10-16, 11:58 PM EDT: consolidation sweep) |
| TEST.203 | `test_one_worker_leaves_the_runs_own_random_stream_alone` failed once under heavy load with WorkerDied "the task's job ended canceled" and passes alone (bug) | none | done, PR #2124 |
| TEST.204 | Family plausibility tests: masses, sizes, indices, bulge shares, bar fractions and arm pitch fall inside the published ranges | none | open |
| TEST.205 | `test_no_reserved_word_is_an_unquoted_identifier` fails on main: the DB.18 migration helpers use LOCK in `ALGORITHM=INPLACE, LOCK=NONE` (bug) | none | done, PR #1927 |
| TEST.206 | Superbubble density tests: rim excess, interior depletion, old stars unchanged, scatter against fill and determinism | none | done (PR 7605, 2026-11-29) |
| TEST.207 | The page_targets fixture of the web accessibility tests errors 24 tests: web.admin_backup answers 302 and 404 with the sample database (bug) | none | withdrawn: fixed before it was filed (PR #1921, NO_SAMPLE_OBJECT, 2026-10-16, 9:26 PM EDT) |
| TEST.208 | `scripts/test.py --resume` reuses an earlier pass across builds when none of that test's own dependencies changed | none | done, PR #2124 |
| TEST.209 | One consistency sweep over every planet and moon class: composition, density, temperature, ozone, aerosols and text all agree | none | done, PR #3613 |
| TEST.210 | A bulk composition sweep over every class: fractions, density, mass, radius and gravity agree | none | done, PR #3613 |
| TEST.211 | A star composition sweep: every kind of star, remnant and brown dwarf, fractions, trends and determinism | none | done, PR #3625 |
| TEST.212 | A radiation sweep over every class: transmission, greenhouse, shielding and dose agree with the composition | none | open |
| TEST.213 | `test_a_systems_disc_fades_in_as_the_camera_comes_up_to_its_star` failed in a loaded browser run: the wheel loop opened the system before the disc reached full share (bug) | none | done, PR #2103 |
| TEST.214 | Every registered possibility table: for every class the gated weights add up to 100 percent, no class has an empty gate, and every row has a source and a licence | none | done, PR #3615 |
| TEST.215 | The Solar System calibration rows live in test files only: a flag fences them and a test fails when a generator table reads one | none | done, PR #3954 |
| TEST.216 | `test_systems_inside_a_nebula_point_at_it_and_the_innermost_wins` failed in the full parallel gate: the nested system's `inside_nebula_id` was None, and it passes alone (bug) | none | done, PR #2124 |
| TEST.217 | `test_every_column_is_written` found a NULL in every row of `moons.evolutionary_speed` in the full parallel gate, and passes alone (bug) | none | done, PR #1989 |
| TEST.218 | `test_first_control_connections_at_once` leaves 3 idle connections open on `planetgen_test_*` when its fixture ends: the test should close its own connections (bug) | none | done, PR #2899 |
| TEST.219 | Browser pages still have 1 to 7 requests running 8 s after the server stops: find what keeps them busy and make it faster | none | done, PR #4052 |
| TEST.220 | test_the_scatter_lists_each_shells_phenomena_by_kind_like_the_star_scatter finds `neutron-star` inside `magnetar neutron-star` (bug) | none | done, PR #2214 |
| TEST.221 | test_a_runaway_system_moves_beyond_the_rotation_curve_and_its_stars_and_bodies_share_it raises StopIteration when the first system's only planet entry is an asteroid belt (bug) | none | done, PR #2070 |
| TEST.222 | Remove the NumPy 2.5 deprecation filter around the skimage marching-cubes call once scikit-image stops raising it | none | open |
| TEST.223 | Two galaxy-map browser tests fail in a loaded full browser run and pass alone: the free camera from a window down, and forward to the current view (bug) | none | done, PR #2252 |
| TEST.224 | `test_systems_inside_a_nebula_point_at_it_and_the_innermost_wins` failed once in a full gate: the nested system's inside_nebula_id was None (bug) | none | done, PR #2124 |
| TEST.225 | `test_random_start_neighborhood_matches_the_real_skeleton_plan` generated 18,210 systems against a predicted 83,346.6 in one gate run (bug) | none | done, PR #2227 |
| TEST.226 | Tests for the plan configuration and its two switches: the interior is identical with each combination, off generates nothing beyond the boundaries, addresses outside them are refused, the 8.1 sphere is the all-on case | none | open |
| TEST.227 | test_a_failed_job_shows_its_error_and_try_again_starts_a_new_one[light-phone] failed in a loaded browser run and passes alone (bug) | none | done, PR #2261 |
| TEST.228 | test_stars_and_phenomena_fit_within_their_sectors_real_cells compares a dark cloud's centre with its sector's cell, but the cloud is filed by its centroid | none | done (already fixed on main, confirmed by Lane 04 2026-11-12) |
| TEST.229 | The browser phase of a gate stalls for minutes at one test with a headless_shell gpu process near 200% CPU (bug) | none | dropped, folded into TEST.344 |
| TEST.230 | test_o_stars_sit_in_h_ii_regions_and_cool_stars_light_nothing fails in about 10 of 12 runs since the stellar bundle merged (bug) | none | done, PR #2128 |
| TEST.231 | test_the_wheel_anchors_on_the_star_under_the_pointer_not_the_mesh_behind_it failed alone once in 8 runs (bug) | none | done, PR #2147 |
| TEST.232 | The a11y page_targets fixture fails 199 browser tests when /search answers 202 (slow-page job) under load (bug) | none | done, PR #2149 |
| TEST.233 | test_a_measured_feature_moves_by_the_percentage[asteroid_belt-30] failed once in a loaded gate and passed 13 of 13 alone: its seed changes every run (bug) | none | done, PR #2899 |
| TEST.234 | test_the_review_and_error_pages_are_accessible[admin] found 606 px of width on a 390 px page once, at the site gear dropdown (bug) | none | done, PR #5004 |
| TEST.235 | test_stop_waiting_stops_the_polling_and_check_again_picks_it_up[light] failed once in a loaded gate and passes alone (bug) | none | done, PR #2218 |
| TEST.236 | test_galaxy_map_drill_down_by_clicks rejects a window address with a negative band, because its regex allows a minus sign only on the wedge (bug) | none | done, PR #2227 |
| TEST.237 | The wheel-anchor browser test failed alone at box load 9.7 (call 5.47 s) after the TEST.231 fix merged (bug) | none | stale (Lane 14 run on main d1a32d39cb, 11-19: the wheel-anchor test passes) |
| TEST.238 | test_a_plan_run_stores_the_scatter_and_its_seed_and_a_rerun_replaces_it fails in a gate with no hypervelocity-star stored, and passes alone (bug) | none | done, PR #2252 |
| TEST.239 | Tests for the unified chain: determinism by host, representation counts per kind and level, rogue and comet rates, derived remnant shares | none | open |
| TEST.240 | Round-trip and registry tests for the mass object core: every kind's stored row round-trips, and no kind table is named in a list the registry should own | none | open |
| TEST.241 | Test: no absolute position is stored for anything inside a system, so every 8.1 item that stores a position stores it parent-relative | none | done, PR #2454 |
| TEST.242 | Tests: invariants for any system at any time: zero mass-weighted offset sum, add and remove returns exactly, a parent change keeps every absolute position, one member equals the binary formula bit for bit | none | dropped, folded into GEN.576 |
| TEST.243 | Two test_web_browser_units tests errored in setup, one after 1041 s in pymysql (bug) | none | closed, could not reproduce |
| TEST.244 | Tests: re-primary and reparent invariants, frame round trips, momentum conservation, a moon's velocity as the sum of its hops, a locked body's rate follows a primary change | none | dropped, folded into GEN.583 |
| TEST.245 | test_generate_sector_real_capacity_overflow_returns_a_partial_sector fails in about 1 run in 100 because it draws an unseeded sector, so the draw sometimes fits all 120 systems (bug) | none | done, PR #2227 |
| TEST.246 | The web edit menu tests time out in setup in a loaded gate: the accessibility site database backfill took 1024 s while other tests ran, and the tests pass alone in 46 to 49 s (bug) | none | done, PR #2286 |
| TEST.247 | The random-start neighbourhood test with --min-start-density 1000 (dense_core) takes 466 s alone and 554 s with its sibling, and times out at 900 s under gate load (bug) | none | done, PR #2272 |
| TEST.248 | The slow-pages test 'stop waiting stops the polling and check again picks it up' fails in a loaded browser phase: the status line still reads 'About 30% ... about 5 s left.' where 'Stopped waiting.' is expected, and it passes alone in 0.3 s (bug) | none | done, PR #2261 |
| TEST.249 | The sector and system page query-count test fails once in the non-browser phase: 12 statements for a lone system where 11 for one with planets, on unseeded systems (bug) | none | done, PR #2272 |
| TEST.250 | test_workers.py: two tests fail once in a full run because ensure_workers is the inline test stand-in although the module is marked real_queue (something left the inline queue patch active in that xdist worker) (bug) | none | done, PR #2267 |
| TEST.251 | test_orbital_facilities_advance_their_phase fails once in a gate: advance_facility_orbits returns 0 where 1 is expected for orbit_clock(period / 4) (bug) | none | done, PR #2272 |
| TEST.252 | test_a_double_click_on_a_star_flies_the_camera_to_it fails once in a loaded gate and passes alone (bug) | none | done, PR #2286 |
| TEST.253 | test_nebula_shape_endpoint_serves_a_mesh fails once under load: the largest vertex radius is 1.0288 against a bound of 1.0, and it passes alone (bug) | none | done, PR #2332 |
| TEST.254 | test_core_ball_batch_fill_makes_planets builds 4 systems instead of 3 for some random galaxy seeds (bug) | none | done, PR #4834 |
| TEST.255 | test_workers: two real-Redis worker tests fail in loaded gates and pass alone, again after TEST.250's fix (bug) | none | done, PR #2332 |
| TEST.256 | test_black_hole_density: the black-hole stream test fails in loaded and full gates and passes alone (bug) | none | done, PR #2327 |
| TEST.257 | test_sector_page_and_tiles_show_a_phenomenon_the_cli_added asserts an empty cloud list on an unseeded galaxy and sometimes gets a nebula (bug) | none | done, PR #2416 |
| TEST.258 | Other tests that scatter a low shell of the toy shape may hold gigabytes after GEN.404: sweep them for resident memory | none | done, PR #2461 |
| TEST.259 | test_open_map_menus_hold_no_overlap audits the menu boxes while the open animation is still moving and reports an overlap that is gone a frame later (bug) | none | done, PR #2332 |
| TEST.260 | test_galaxy_absurd_radius_is_clean[200.0] hangs past its 10 s limit on main and leaves the run lock set, so every later test that starts a run fails (bug) | none | done, PR #2425 |
| TEST.261 | Release gate: a full bug hunt audit of the whole code base and its behaviour, done before every major or minor version change (8.1 first) | none | open |
| TEST.262 | test_a_double_click_flies_even_when_the_page_is_slow_to_answer_the_first_click fails once under load: the camera target stays at (3.56, -1.36, -0.29) instead of (0, 0, 0) (bug) | none | done, PR #4850 |
| TEST.263 | test_every_check_rejects_a_bad_row fails on main: the seeded rich galaxy has no planet_reflection_spectrum row to break planet_reflection_spectrum_chk_1 on (bug) | none | done, PR #2416 |
| TEST.264 | test_web_a11y: every page test errors on main because the new /lists/<kind> route has no sample value in sample_params (bug) | none | done, PR #2425 |
| TEST.265 | A test database drop ended another worker's query: "Lost connection to MySQL server during query" and 503 "database unavailable" in parallel gates (bug) | none | done, PR #2442 |
| TEST.266 | test_interrupting_a_parallel_galaxy_run_leaves_no_half_written_sector[15-False] fails under load with "run ... is running" (Busy) and passes alone (bug) | none | done, PR #2466 |
| TEST.267 | test_object_list.py::test_a_walk_of_the_pages_visits_every_object_once_in_the_order_of_the_sort[False-mass] fails once with "the galaxy has too few planets for a page walk" on unseeded galaxy data (bug) | none | done, PR #2485 |
| TEST.268 | Four test_galaxy_gen tests for an address outside the outline fail on main: generate exits with status 1 (bug) | none | done, PR #2502 |
| TEST.269 | test_only_the_newest_archives_are_kept compares archive names as plain strings, so two saves in one second fail it (bug) | none | done, PR #2494 |
| TEST.270 | check-db reports a damaged revision during a full parallel gate and fails two db_check tests (flake) | none | done, PR #2573 |
| TEST.271 | test_drop_database_holders gentle_wait fails on a clean main with MySQL "Lock wait timeout exceeded" (bug) | none | done, PR #2441 |
| TEST.272 | test_a_star_in_an_opened_sector_is_selectable (browser) fails in a full gate on main (bug) | none | done, PR #2573 |
| TEST.273 | test_the_index_takes_its_size_off_the_tile_cache_budget fails once in a full run: max_cache_bytes 1073577984 against 1073741824 (flake) | none | done, PR #2899 |
| TEST.274 | test_orbital_limits.py::test_a_circular_body_far_from_its_epoch_is_where_the_remainder_puts_it fails on main: _relative_circular_km was removed by #2481 (bug) | none | done, PR #2493 |
| TEST.275 | test_fuzz_web_routes shape-report case runs past the 900 s pytest limit on main: /admin/generate/shape-report under hostile query strings (bug) | none | done, PR #2600 |
| TEST.275 | test_fuzz_web_routes shape-report case runs past the 900 s pytest limit on main: /admin/generate/shape-report under hostile query strings (bug) | none | done, PR #2600 |
| TEST.276 | test_clearing_a_scatter_with_nothing_stored_says_so_and_changes_nothing fails once under parallel load with empty captured output (flake) | none | done, PR #3732 |
| TEST.277 | test_a_dead_worker_never_hangs_the_run times out once each for [1] and [2] under heavy load (flake) | none | done, PR #2600 |
| TEST.278 | test_column_units fails on main: 36 columns of orbital_events and orbital_event_bodies are not declared in column_units.py (bug) | none | done, PR #2510 |
| TEST.279 | Eight phenomenon page tests answer 404 on main: test_web_system_phen.py and test_class_pages.py (bug) | none | done, PR #2540 |
| TEST.280 | Five tests are refused as Busy in a full gate because workers share the default Redis database (race) | none | done, PR #2573 |
| TEST.281 | test_a_star_in_an_opened_sector_is_selectable fails on main: no click on a star in an opened sector selects it (bug) | none | done, PR #2619 |
| TEST.282 | test_precision imports calculate_hill_sphere from generation.star, where GEN.565d moved it away: ImportError on main (bug) | none | done, PR #2547 |
| TEST.283 | Re-run the whole-sphere audits TEST.185, TEST.184, TEST.159 and TEST.160 on main after the PERF.146 speedups | none | done, audits run on main dd6d46d0 (9:57 PM EDT) |
| TEST.284 | test_an_uncharted_black_hole_page_names_its_class fails under parallel load in the changed gate: the page renders without the class name (bug) | none | done, PR #4809 |
| TEST.285 | test_a_real_run_of_the_plan_writes_the_json_and_drops_its_databases fails on a machine without the static downloads: the plan step exits 1 and the test expects 0 (bug) | none | done, PR #2602 |
| TEST.286 | test_quasar_physics_follows_from_mass_and_eddington_ratio fails by chance: it builds 50 quasars with no seed and a mass draw below 1e5 breaks its assertion (bug) | none | done, PR #2612 |
| TEST.287 | test_web_browser_fixture_maps.py::test_galaxy_breadcrumb_always_matches_the_view_its_url_names times out in the browser phase under load (bug) | none | done, PR #4850 |
| TEST.288 | test_work_queue_admin.py::test_a_paused_queue_node_stands_by_until_resumed[2] fails in the four-worker non-browser phase: the lease holder is another test worker's node (bug) | none | done, PR #2625 |
| TEST.289 | Two API tests fail once under the gate's four workers: test_a_neighborhood_job_runs_its_sectors_through_the_wrapper and test_a_quick_edit_answers_in_the_same_response (bug) | none | done, PR #4834 |
| TEST.290 | test_work_units and test_galaxy_seed each fail once under the gate load: a galaxy run stores each stage once, and a new seed replaces the old only before any sector (bug) | none | done, PR #5500 |
| TEST.291 | test_a_star_in_a_sector_far_from_the_core_is_selectable fails once in the gate and passes alone (bug) | none | done, PR #2669 |
| TEST.292 | test_web_browser_sector_reach.py::test_a_systems_disc_fades_in_as_the_camera_comes_up_to_its_star fails at 130 s under load 9.7 and takes 97 s alone (bug) | none | done, PR #5133 |
| TEST.293 | test_comet_population.py::test_a_draw_is_deterministic_from_its_seed_at_one_and_four_workers fails once under the gate load and passes alone (bug) | none | done, PR #2663 |
| TEST.294 | full --check run on a main checkout has an empty change set and reports every failure as not selected (the dependency map itself selects test_validation.py::test_system_methods_still_delegate for the GEN.325 change) (bug) | none | done, PR #2663 |
| TEST.295 | test_parallel_generation.py::test_one_worker_draws_what_two_and_four_workers_draw hit the 900 s timeout waiting for its queue workers in a saturated gate (bug) | none | done, PR #4842 |
| TEST.296 | test_species_limits.py::test_a_generated_galaxys_species_are_all_inside_their_limits fails once in a gate: population.run_pass makes 1 new species where 2 or more are expected (bug) | none | done, PR #2687 |
| TEST.297 | The 13 tests of test_work_queue_failures.py and test_web_browser_sector_open.py::test_opening_a_sector_is_one_continuous_view_with_a_filled_panel fail in a gate at load 6 to 8 and pass alone (bug) | none | done, PR #4848 |
| TEST.298 | test_admin_script_cli.py: four fixture-finalizer errors under load in a gate (bug) | none | done, PR #4809 |
| TEST.299 | test_api_species_tech_filters fails once in a full run: the first species of the tech-descending list has tech 6.55, not the 6.0 the test set (bug) | none | done, PR #2945 |
| TEST.300 | End-to-end browser tests for the habitability system: symbols on lists, sector colouring and habitable-world markers | none | done, PR #5500 |
| TEST.301 | Tests for the condition-based classes: every planet and moon class from its conditions, class and PHI-6 agreement, reclassification after an edit, determinism | none | done, PR #3619 |
| TEST.302 | benchmark_suite.stop_workers() kills other tests' queue workers: test_benchmark_suite fails or breaks test_queue_pause, test_reset_jobs, test_workers and test_api_jobs with exit -9 when the data sets are fetched (bug) | none | done, PR #4042 |
| TEST.303 | test_update_database_step::test_a_failed_migration_stops_the_step_and_keeps_the_version fails on untouched main on the lane machines because the test database user lacks GRANT (bug) | none | dropped (Debug mode thread, 2:21 PM EDT 2026-10-24 as the lane reported: its own test MySQL user lacked GRANT OPTION) |
| TEST.304 | Nine Playwright test files are not marked browser, so they run in the all-core phase | none | done, PR #2945 |
| TEST.305 | The sector-map browser tests wait 120 s for the star list and fail on a fresh four-core box (bug) | none | closed, no change (not reproduced: the file passes 103 of 103 alone on a clean four-core machine, Bug Hunt 7:38 AM EDT 2026-10-24; load-bound, see TEST.302) |
| TEST.306 | Five physics modules are imported only by tests and no item names them | none | done, no code (2:59 AM EDT 2026-10-24: Bug Hunt checked, nothing deleted; GEN.197, GEN.110, GEN.479 and GEN.428 name the modules) |
| TEST.307 | test_systems.py::test_asteroid_belt_and_habitable_world_forced_together_both_succeed[A0V] fails about once in 5 to 8 runs (bug) | none | done, PR #4834 |
| TEST.308 | Body rendering tests: look record stability, painter determinism, tier switching and the memory ceiling | none | dropped (Boss, 10:26 PM EDT 2026-10-23: tests ride with each body-rendering item) |
| TEST.309 | Delete the dead, duplicate and tombstone regression tests, the unused test imports and variables, and the unused galaxy_shape_visualizer_cli.py tool | none | done, PR #2771 |
| TEST.310 | Re-run the 16 tests that failed in the Blocker 5 gate on current main in an environment with MySQL and Redis, and report | none | done, PR #2837 |
| TEST.311 | test_hosted_nebula_rows::test_a_pre_placed_star_rolls_the_nebula_its_sector_builds fails on main (bug) | none | done, PR #2945 |
| TEST.312 | test_datasets_real::test_the_catalogue_reports_nothing_missing fails on main for the new ozone_uv dataset (bug) | none | done, PR #2810 |
| TEST.313 | test_systems.py test_asteroid_belt_and_habitable_world_forced_together_both_succeed[M5V] is a random flake: about 2 in 12 runs the belt is missing (bug) | none | done, PR #2918 |
| TEST.314 | Only classify writes the class column, and the class is recomputed when an input is edited | none | open |
| TEST.315 | TEST.210 reports the class shares and ranges as outputs; TEST.209 adds that the class agrees with the conditions | none | done, PR #3568 |
| TEST.316 | test_no_page_shows_a_formula_that_is_not_written_out fails on main: /classes/habitability shows a bare "CO2" (bug) | none | done, PR #2850 |
| TEST.317 | test_a_systems_disc_fades_in_as_the_camera_comes_up_to_its_star fails under heavy load (bug) | none | done, PR #4850 |
| TEST.318 | test_web_generate_size::test_the_line_is_the_estimate_only_output_for_the_same_values fails on untouched main: refused True vs False (bug) | none | done, PR #3271 |
| TEST.319 | test_datasets_real::test_the_catalogue_reports_nothing_missing fails when the ozone_uv file is not downloaded (bug) | none | done, PR #4784 |
| TEST.320 | test_db_batching::test_sector_rows_are_written_in_a_few_multi_row_inserts fails once in a full gate and passes alone (bug) | none | done, PR #4834 |
| TEST.321 | test_web_browser_tables: the jump box test flakes under load (bug) | none | done, PR #4850 |
| TEST.322 | test_no_todo_codes_shown fails on main: planetgen/db/point_columns.py:189 shows the item code DB.73 in a string the code shows (bug) | none | done, PR #2881 |
| TEST.323 | test_web_browser_fixture_maps.py: 41 tests time out waiting for .starmap-sr-list button or find nothing to click on the Galaxy Map (bug) | none | closed, no change (not reproduced: the file passes 103 of 103 alone on a clean four-core machine, Bug Hunt 7:38 AM EDT 2026-10-24; load-bound, see TEST.302) |
| TEST.324 | test_web_header_menus top-bar [1280x720-light] times out under load (bug) | none | done, PR #4852 |
| TEST.325 | test_migration_habitable_worlds: the v135 galaxy count test fails on main because it downgrades to v138 while the DB.73 v140 marker still reads 140 (bug) | none | done, PR #2881 |
| TEST.326 | test_systems.py::test_asteroid_belt_and_habitable_world_forced_together_both_succeed[M5V] fails about 1 run in 12: a forced asteroid belt is not always made (bug) | none | dropped (duplicate of TEST.313, TODO 4:07 AM EDT 2026-10-24) |
| TEST.327 | test_web_browser_tables::test_search_planet_rows_draw_their_habitability_symbols_with_and_without_scripts fails on main: it counts 0 a.help-link elements and expects 7 since UX.180 to UX.182 (bug) | none | done, PR #2892 |
| TEST.328 | Tests that downgrade the schema by hand need an undo step for every new migration: derive the undo from one helper instead of three hand lists | none | done, PR #3693 |
| TEST.329 | test_web_a11y::test_page_is_accessible_and_fits[web.system-*] fails on main: the planet list class links have 1.06:1 contrast and sit as focusable links inside a summary (bug) | none | done, PR #3011 |
| TEST.330 | test_web_formulas::test_no_page_shows_a_formula_that_is_not_written_out fails on (/classes/habitability, CO2) (bug) | none | done, PR #2850 |
| TEST.331 | test_web_browser_tables search_planet_rows_draw_their_habitability_symbols fails: no a.help-link in the search planet rows (bug) | none | done, PR #4797 |
| TEST.332 | test_object_rows::test_planets_moons_belts_and_comets_are_read_back_as_the_dicts_they_were_written_from fails on main: the comet is missing from the row-kind set (bug) | none | done, PR #4784 |
| TEST.333 | test_systems forced belt and habitable world together still fails for M5V about 1 trial in 15 after the TEST.313 fix (bug) | none | done, PR #4848 |
| TEST.334 | Queue and generation tests pass alone but hang or "DID NOT RAISE" in a full run on lane machines: test_gen_resume (7), test_gen_bright_scatter_edges (5), test_work_units (7 in sequence), test_worker_warm, test_work_queue parallel (bug) | none | dropped (Debug mode thread, 2:21 PM EDT 2026-10-24 as the lane reported: not red on main; its lane machine ran without PLANETGEN_TEST_REDIS_URL so real workers ran) |
| TEST.335 | test_order_independence::test_a_sector_reached_by_the_backfill_comes_out_the_same_in_either_order fails 3 runs in 8 on clean main (bug) | none | dropped (not reproduced on main by Lane 04, 8 of 8 pass, 7:14 PM EDT 2026-10-24 as the lane reported) |
| TEST.336 | test_migration_habitable_worlds::test_a_v135_galaxy_gets_its_counts_from_the_planets_and_moons_it_holds fails on main: 142 == 138 (bug) | none | done, PR #4788 |
| TEST.337 | test_gen_cell_resolution::test_a_cell_above_the_ceiling_is_filled_down_to_the_cap_and_no_further fails on unmodified main: minimum luminosity 5.4e28 against the required 1.9e29 (bug) | none | dropped (not reproduced on main by Bug Hunt, 10:41 AM EDT 2026-10-24 as the lane reported) |
| TEST.338 | test_bright_star_scatter::test_plan_scatter_stores_stars_and_fill_builds_their_systems fails on main: the built primary differs from the stored row in 2 of 7 systems (bug) | none | done, PR #2986 |
| TEST.339 | test_systems::test_asteroid_belt_forcing_is_reliable fails about 1 run in 4: 2 of 60 trials without a belt, not seeded (bug) | none | dropped (not reproduced on main by Bug Hunt, 10:41 AM EDT 2026-10-24 as the lane reported) |
| TEST.340 | Three more tests fail on clean main, likely the same cause as TEST.338: test_gen_stored_trees fill_builds_each_row, test_hosted_nebula_rows pre_placed_star, test_emission_members pre_placed_hot_star (bug) | none | done, PR #2986 |
| TEST.341 | A spatial-position test failed once with "no system matching" in the lane gate and passed on rerun (bug) | none | done, PR #4834 |
| TEST.342 | test_api::test_galaxy_tiles_carry_no_comets_rogue_planets_or_asteroid_fields fails on unmodified main (bug) | none | done, PR #3009 |
| TEST.343 | Three tests red on main since the habitable_systems table (MAP.220, #2945): point columns, parent-relative positions, and VALUES() in migration 0148 (bug) | none | done, PR #3071 |
| TEST.344 | Gate: browser and WebGL tests run as their own serial phase, with a worker cap by free memory | none | closed (built as stale; the measurement is folded into TEST.261) |
| TEST.345 | test_gen_stored_trees::test_a_fill_builds_each_row_from_its_stored_tree fails on main on a lane machine (bug) | none | done, PR #4018 |
| TEST.346 | web.system a11y variants (desktop and phone, light and dark) fail on lane machines of Lane 13 and Lane 15 but pass for Bug Hunt (bug) | none | done, PR #5097 |
| TEST.347 | test_admin_edits::test_system_page_regenerates_a_planet and ::test_system_page_changes_a_class fail alone on main: the system page lacks the 'Regenerated ...' and 'Change class' text (bug) | none | done, PR #3050 |
| TEST.348 | test_class_pages: test_phenomenon_page_links_its_class (5 cases) and test_phenomenon_unknown_class_stays_text fail on clean main (bug) | none | done, PR #3050 |
| TEST.349 | The browser phase of scripts/test.py changed fails in fixture setup with KeyError 'planets' before any test body runs, on every lane and on main (bug) | none | done, PR #3068 |
| TEST.350 | Tests red on clean main: test_web_facilities (18 tests), test_web_population (test_system_page_names_species_and_territory, test_real_population) and test_web_browser_controls test_every_plain_button_does_something[web.system] (bug) | none | done, PR #3077 |
| TEST.351 | test_property_sheet::test_every_column_is_on_the_sheet_or_says_why_it_is_not fails on main for planet and moon: GEN.699's columns internal_heat_flux_w_m2, mantle_activation_kj_mol and mantle_eta0_pa_s are neither on the sheet nor in NOT_SHOWN (bug) | none | done, PR #3059 |
| TEST.352 | test_db_column_round_trip::test_every_column_is_written fails on main: the star columns disk_kind, disk_mass_solar, disk_inner_au and disk_outer_au are now written, so they must leave NULL_IN_THIS_GALAXY (bug) | none | done, PR #3103 |
| TEST.353 | test_interior_heat::test_every_generated_rocky_body_stores_its_draws_and_an_urey_ratio_that_is_an_output is red on main: a generated body has urey_ratio 2.09 and the test caps it at 1.5 (bug) | none | done, PR #3103 |
| TEST.354 | test_api.py::test_the_description_splits_into_every_body is red on clean main: the facts section appears twice (facts, prose, composition, ratings, facts) (bug) | none | done, PR #3098 |
| TEST.355 | test_class_pages: the phenomenon link (nebula D) is red on clean main (bug) | none | done, PR #3098 |
| TEST.356 | test_web_search: the star result link is red on clean main (bug) | none | done, PR #3098 |
| TEST.357 | changes/map-unresolved-glow.minor.md has a '### Tests' heading, so bump_version.py --check-pr fails on main (bug) | none | done, PR #3103 |
| TEST.358 | test_property_sheet planet and moon "every column shown or excused" fails on main for the interior columns of GEN.642 and DB.89 (bug) | none | done, PR #3123 |
| TEST.359 | test_object_page_walk fixtures error on main: the system detail has no "stars" (bug) | none | done, PR #3118 |
| TEST.360 | test_nebula_blocks_db.py::test_a_plan_makes_the_totals fails on main (bug) | none | dropped (not reproduced on main by Lane 04, 6:35 PM EDT 2026-10-24 as the lane reported) |
| TEST.361 | test_no_todo_codes_shown.py fails on main: MAP.220 is named in a shown description in db/point_columns.py line 177 (bug) | none | dropped (not reproduced on main by Lane 04, 6:35 PM EDT 2026-10-24 as the lane reported) |
| TEST.362 | test_object_rows read-back fails on main with KeyError partial_pa (bug) | none | done, PR #3155 |
| TEST.363 | test_protection describer disagrees with habitability_explain on main (bug) | none | done, PR #3155 |
| TEST.364 | Clean up the unused imports, unused variables and redefinitions that ruff and vulture report (82 ruff F findings, 12 vulture hits) | none | done, PR #3154 |
| TEST.365 | Six phenomenon-page tests in test_class_pages.py fail on clean main (bug) | none | done, PR #3142 |
| TEST.366 | test_memwatch::test_a_step_that_holds_far_more_memory_than_its_budget_fails_the_smoke_run fails on clean main: it counts the host MySQL and returns three rows instead of one (bug) | none | dropped (passes 9 of 9 on main since #3125 changed the memory budgets, Lane 04, 7:20 PM EDT 2026-10-24 as the lane reported) |
| TEST.367 | Four admin-page tests fail on origin/main: two system-page edit tests and two admin-page redirect tests (bug) | none | done, PR #3291 |
| TEST.368 | A fixture galaxy with a dense filled region for the map browser tests: zoom, labels, picking and the system infobox (bug) | none | done, PR #3171 |
| TEST.369 | test_age_needs (two tests) and test_eta_estimator fail on clean main (bug) | none | done, PR #3155 |
| TEST.370 | test_web_pages in_process_transport fails: DatabaseLoginError, there is no planetgen database account on the lane machine (bug) | none | done, PR #3293 |
| TEST.371 | test_workers::a_worker_that_is_killed fails under load and passes alone (bug) | none | done, PR #3291 |
| TEST.372 | scripts/test.py and docs/reference/testing.md call `full` "the merge gate", which lanes read as a whole-suite gate for every merge (bug) | none | done, PR #3192 |
| TEST.373 | test_protection::test_there_is_one_describer_of_the_six_categories fails on main: habitability_explain.py exists again after GEN.445 (bug) | none | done, PR #3155 |
| TEST.374 | scripts/bump_version.py --check-pr fails on main-side change notes with a "### Tests" heading: gen398, gen691, gen719 (bug) | none | dropped (not reproduced on main: bump_version --check passes and the notes with "### Tests" were stamped out, Lane 04, 10:31 PM EDT 2026-10-24 as the lane reported) |
| TEST.375 | Tests Lane L reports red on clean main: test_api_auth_sweep (2), test_class_pages phenomenon links (6), test_db_column_round_trip, test_save_progress sector save, test_web_generate generate_anyway (2), test_memwatch smoke run (bug) | none | done, PR #3219 |
| TEST.376 | scripts/test.py checks MySQL, Redis and the test environment before and during every run, and restarts and resumes after a container kill | none | done, PR #3192 |
| TEST.377 | test_cache_warmup::test_a_big_unit_stops_part_way_when_the_cache_fills_and_counts_the_rest_as_left_out is red on clean main (bug) | none | done, PR #3291 |
| TEST.378 | test_no_todo_codes_shown fails on main: the composition_origin reason in describe/sheet.py names UX.202 in a shown string (bug) | none | done, PR #3196 |
| TEST.379 | Twelve unrelated tests fail on main: description_splits_into_every_body, eta_estimator queue page, protection describers, wheel scroll, web search star link (bug) | none | done, PR #3291 |
| TEST.380 | First live test pass of species, civilizations, polities and territories on a generated galaxy, before the 8.1 stamp | none | done (retired in the TODO docs pass of 2026-11-29) |
| TEST.381 | First live test pass of nations, cities and ports on a generated galaxy, before the 8.4 stamp | none | open |
| TEST.382 | First live test pass of the world population and the trade routes on a generated galaxy, before the 8.5 stamp | none | open |
| TEST.383 | test_web_browser_sector_reach::test_the_wheel_anchor_on_empty_space_is_where_the_column_of_stars_passes_the_threshold fails alone on main (bug) | none | done, PR #3385 |
| TEST.384 | Failures red on a clean copy of main: habitable_systems point columns and sheet tests, mantle columns, facilities pages, the VALUES() in migration 0148, test_prevalence binaries (bug) | none | closed, does not reproduce on main (Lane 04, 1:37 AM EDT 2026-10-25) |
| TEST.385 | Browser tests error at setup on the 50 per hour rate limit of the API fixture: 259 setup errors in one gate (bug) | none | done, PR #3273 |
| TEST.386 | First live test pass of the resource locations on a generated galaxy, before the 8.4 stamp | none | open |
| TEST.387 | test_db_column_round_trip::test_every_column_is_written fails when a random batch has no disk star: stars.disk_inner_au, disk_kind, disk_mass_solar and disk_outer_au are NULL in every row (bug) | none | done, PR #4788 |
| TEST.388 | test_reproducible_draws fails on math.hypot in physics/impact_history.py:140 and physics/iron_branch_tuning.py:79 (bug) | none | done, PR #3665 |
| TEST.389 | test_golden_seed one-versus-four-workers reports a sector-structure difference after epoch 101 (GEN.512); unconfirmed, the clean-main run timed out at 900 s (bug) | none | done, PR #5505 |
| TEST.390 | More tests red on a clean copy of main: runner self-tests (on_child), admin queue log route 403, cache warm-up, test_stages, test_web_fresh_after_cli, test_workers killed worker, phenomenon diagram zoom tests, test_web_browser_tables life scores (bug) | none | done, PR #3293 |
| TEST.391 | Two tests red on a clean main: the surface water a planet keeps (runaway_history) and the 95 percent abiotic oxygen bound (atmosphere_mixture_escape) (bug) | none | done, PR #4788 |
| TEST.392 | test_prevalence.py takes 66 minutes: it draws 2000 full systems per check and each check runs 4 to 12 minutes, the longest single block of any changed gate (bug) | none | done, PR #3528 |
| TEST.393 | Each gate leaves about 50 orphaned planetgen.cli.worker processes that can fill 16 GB of RAM and get mysqld OOM-killed: tests that start detached workers do not reap them (bug) | none | done, PR #3308 |
| TEST.394 | Six fixture-map browser tests are red on clean main (sector-click flow), and test_web_browser_fixture_maps.py is order-sensitive in one process because dense_site leaks extra worlds into the shared fixture (bug) | none | done, PR #3385 |
| TEST.395 | A planet distribution test with observed-rate bands, run after the class cut-over on the final classes and on galaxy-placed stars: giants and hot Jupiters per host mass, planets per mass bin, 1 to 20 Earth-mass planets per star, habitable-class bodies per star, and a rule for classes O, P and Q | none | done, PR #6203 (classes O, P and Q tested for possibility only, no target rate, per Boss 10-30 physics drives) |
| TEST.396 | test_fuzz_web_routes is red on main: the admin queue log route answers 302 where the test expects 403 (bug) | none | done, PR #3329 |
| TEST.397 | test_api_auth_sweep is red on main (bug) | none | done, PR #3418 |
| TEST.398 | The test preflight kills stale planetgen.cli.worker processes, which pick up the units of later runs (bug) | none | done, PR #3690 |
| TEST.399 | test_golden_seed::test_the_pinned_galaxy_is_made_at_one_worker_and_at_four is red on main: the pinned galaxy differs between one worker and four (bug) | none | done, PR #3504 |
| TEST.400 | test_habitability_fill::test_the_command_re_scores_every_system is red on main: Namespace has no attribute 'command' in generate.validate_fill_args (bug) | none | done, PR #3358 |
| TEST.401 | test_atmosphere_mixture_escape (abiotic oxygen) and test_atmosphere_mixture_rocky (delivered-water class) are red on main (bug) | none | done, PR #3381 |
| TEST.402 | test_db_column_round_trip fails once under load: the stars' disk columns read back NULL (bug) | none | done, PR #3689 |
| TEST.403 | Three scatter tests are far too slow: test_a_galaxy_with_no_scatter_still_rolls_its_own runs over 4.5 minutes, and two others hang for an hour under -n 4 (bug) | none | done, PR #4041 |
| TEST.404 | golden_update's first run wrote galaxy.json with the sector section made before the epoch bump, so test_golden_seed failed until a second run on the same tree (bug) | none | done, PR #3358 |
| TEST.405 | The system page tests and the migration 0148 habitable_systems test are red on main (bug) | none | done, PR #3689 |
| TEST.406 | Four tests are red on main: test_surface_air stored-partials sum (1e-9 relative) and test_resume_across_builds, test_progress_log (2), test_redis_cleanup fail with an unexpected keyword on_child (bug) | none | done, PR #3689 |
| TEST.407 | golden_update takes about 55 minutes because its pinned-galaxy test builds the galaxy twice (one worker, then four), so it blocks every generation merge (bug) | none | done, PR #3371 |
| TEST.408 | test_gen_fill_stages::test_a_saved_fill_stores_the_pulsar_systems_and_marks_every_scatter_row_built hangs more than 20 minutes at 98 percent CPU on clean main and the 900 second timeout does not stop it (bug) | none | done, PR #4797 |
| TEST.409 | test_web_population::test_real_population errors in setup: "could not generate a system with a civilization", 7.75 minutes, every run on clean main (bug) | none | done, PR #4797 |
| TEST.410 | test_planet_physics_fixes::test_class_p_is_colder_than_class_m times out at 900 s: it generates 600 planets at about 5 s each since 4c, 14 of 16 seconds in the air solve (bug) | none | done, PR #3405 |
| TEST.411 | Three map browser tests flake on a loaded 4-core box after a long run and pass alone: the indexeddb revisit test and two sector_reach double-click flight tests (bug) | none | done, PR #5133 |
| TEST.412 | src/tests/test_web_ui_fields.py hangs on a lane machine at test_a_bad_distance_is_shown_on_the_distance_field_not_above_the_form, on the nearby page, after 6 passes (bug) | none | done, PR #4797 |
| TEST.413 | test_property_sheet fails on main: the GEN.441 ground_*_fraction columns are not on the property sheet (bug) | none | done, PR #3499 |
| TEST.414 | test_habitability_end_to_end_browser errors: the database fixture times out at 900 s before any page loads (8 errors) (bug) | none | done, PR #4806 |
| TEST.415 | test_cache_warmup::test_a_big_unit_stops_part_way fails on unmodified main (bug) | none | done, PR #3418 |
| TEST.416 | test_habitability_explain fails ten tests on main: the tests still call the surface_content API as it was before GEN.441 (bug) | none | done, PR #3467 |
| TEST.417 | Whole-sector and whole-galaxy tests take 20 to 45 minutes: make them smaller or cached so a gate run finishes (bug) | none | done (PRs 7281 and 7297, merged 11-19: the heavy trio from about 150 to about 45 minutes) |
| TEST.418 | Seven map browser tests are red on clean main (bug) | none | done, PR #3690 |
| TEST.419 | test_opening_a_sector_is_one_continuous_view_with_a_filled_panel failed once in a full file run and passed on the next two (bug) | none | done, PR #3428 |
| TEST.420 | Runner self-tests and the limit-slider follow-again browser test are red on main (bug) | none | done, PR #3690 |
| TEST.421 | test_migration_habitable_worlds: the filled-sector test finds no system with a Blue or Green world in 120 seeds, its _fill_one_sector helper no longer draws one (bug) | none | done, PR #3467 |
| TEST.422 | test_generation_size_estimate (3 tests error in setup) and test_phenomenon_scatter (scatter_lists_each_shells_phenomena_by_kind, a_fill_builds_its_rows_at_their_stored_points) are red on clean main (bug) | none | done, PR #3665 |
| TEST.423 | test_admin_edits::test_recommended_class_change_saves_and_validates fails on clean main: the stand-in body has no eccentricity since migration 0163 (bug) | none | done, PR #3486 |
| TEST.424 | test_property_sheet::test_every_column_is_on_the_sheet_or_says_why_it_is_not[moon|planet] fails on main: the new ground_* columns have no sheet row or NOT_SHOWN excuse (bug) | none | done, PR #3499 |
| TEST.425 | test_wolf_rayet and test_field_units[RoguePlanet] are red on main (unit g/cm2 unknown) (bug) | none | done, PR #3525 |
| TEST.426 | test_galaxy_map_window_follows_the_browser_window_when_it_is_resized fails in long full-file runs and passes alone (bug) | none | done, PR #3687 |
| TEST.427 | Three column registry tests are red on main: aerosol_draw has no unit, tidal_flux_w_m2 is written but listed as NULL, host_eccentricity is not serializable (bug) | none | done, PR #3920 |
| TEST.428 | test_benchmark_suite (real run) and the test_work_units batch fills are red on main (bug) | none | done, PR #3665 |
| TEST.429 | Four test groups are red on clean main: three test_api_job_runs tests, and test_web_seo for web.galaxy_system_nearest (bug) | none | done, PR #3681 |
| TEST.430 | Class census: a standing seeded report of every planet and moon class share and overall colour per star type and zone, with stored expected ranges and anomaly flags | none | done, PR #5500 |
| TEST.431 | System census: full systems per star type with planets, moons, belts and comets per system, the zero-planet share, binary share, habitable-world share, and life stage and civilization shares (prevalence suite part B) | none | done, PR #3585 |
| TEST.432 | Star census: star type mix, white dwarfs, subgiants, giants, pre-main-sequence stars, brown dwarfs and multiplicity by type against RECONS and Kroupa (prevalence suite part C) | none | done, PR #3588 |
| TEST.433 | Phenomena census: black holes, neutron stars, magnetars, pulsars, Wolf-Rayet stars, planetary nebulae, supernova remnants, nebula classes, asteroid fields, clusters, rogue planets and interstellar comets against researched densities (prevalence suite part D) | none | done, PR #3621 |
| TEST.434 | Tests red on clean main after the habitable-world markers went on by default: the POI icons browser test, test_no_todo_codes_shown and seven node-JS test files (bug) | none | done, PR #3681 |
| TEST.435 | Prevalence tests for the life classes: the share of worlds in each life class and stage inside researched ranges | none | done, PR #4895 |
| TEST.436 | Prevalence tests for the chemistries, the adaptation traits and the animal routes: shares per chemistry per star letter, per route and per trait inside researched ranges | none | done, PR #5540 |
| TEST.437 | test_climate_draws test_every_class_stores_the_draws_its_temperature_is_made_of fails for 20 classes: the stored surface temperature differs from the draws' formula by 0.03 K (365.639 vs 365.607) (bug) | none | done, PR #3558 |
| TEST.438 | test_planet_classes test_only_the_known_writers_assign_a_class fails: db/interests.py is a new writer of planet_class and is not in CLASS_WRITERS (bug) | none | done, PR #3562 |
| TEST.439 | test_web_browser_map_perf.py fails on main: the climb moves stars over the buffer at up 1 and up 4, and teardown raises page errors on indexOf and scale (bug) | none | done, PR #3674 |
| TEST.440 | test_sector_map_arrow_keys_turn_the_view_and_keep_the_scale fails on main: the scale text reads 0.25 sectors where 2.5 is expected (bug) | none | done, PR #3571 |
| TEST.441 | Tests red on main from the albedo-greenhouse, moon-tidal-flux and mass-backfill migrations; the white dwarf models dataset is also missing on a fresh test machine (bug) | none | done, PR #3665 |
| TEST.442 | Browser map tests red on main: menu_filters_sit_side_by_side (2 tests), test_system_map_selection_drill_and_measure and test_a_star_in_a_sector_far_from_the_core_is_selectable (bug) | none | done, PR #3639 |
| TEST.443 | Reclassification after an edit: an edited planet or moon changes class when its conditions cross a rule, and keeps it when they do not | none | open |
| TEST.444 | Browser map tests still red on main after TEST.442: the sector_reach double-click tests and the POI icon key test (bug) | none | done, PR #3643 |
| TEST.445 | Four map browser tests in test_web_browser_fixture_maps.py red on main: point phenomena links, black hole markers toggle and legend, nebula click clears the selection, wide map card keeps the page edge (bug) | none | done, PR #3650 |
| TEST.446 | Two tests red on main: the generated config.schema.json out of date, and the batch-fill units listing rescore-habitability first (bug) | none | done, PR #3665 |
| TEST.448 | test_a_sector_is_coloured_by_its_habitable_worlds_and_the_legend_holds_the_stored_count is red on main: blocks show no tint in the new sector view (bug) | none | done, PR #3672 |
| TEST.449 | test_sheet_fill "no empty column that applies" is red on main: life_age_complex_cells_gyr is empty (bug) | none | done, PR #3681 |
| TEST.450 | test_web_browser_sector_open.py::test_opening_a_sector_is_one_continuous_view_with_a_filled_panel is red on main: 80 wheel ticks at a sector centre no longer reach open=1 (bug) | none | done, PR #3879 |
| TEST.451 | Ten reds Lane 15 saw on main at its PERF.172 merge (9:59 AM EDT 2026-10-29): re-run each on current main, close the ones already fixed, file the real ones (bug) | none | done, PR #3707 |
| TEST.452 | A sweep finds the life-capable conditions on every planet class and proves the generator lets life evolve there (a class-blind life test) | none | done, PR #3728 |
| TEST.453 | Five tests are red on a clean main: the query near test (NAV.61, expects exit 2), two item_pages planet-page tests, the moon tidal flux migration test, and the fuzz O-star timeout in gas_equilibrium (bug) | none | done, PR #3920 |
| TEST.454 | The observed star mass-function curve as data, with a per-bin harness that measures the generator against it (segments from 0.01 to 150 solar masses by object type) | none | done, PR #3764 |
| TEST.455 | A completeness gate: every numeric constant in the generation and physics modules has a stand-in registry row or is read from a table; the list of unregistered constants may only shrink | none | retired, replaced by TEST.715 (PR #5987) |
| TEST.456 | A test that the generated [X/Fe] abundances match the [R0535] table, not only its trend and scatter (low priority) | none | done, PR #3817 |
| TEST.457 | test_no_todo_codes_shown fails on main: util/settings.py shows the item code PERF.154 to users (bug) | none | done, PR #3761 |
| TEST.458 | test_sector_map_scale_line_follows_the_zoom fails on main (bug) | none | done, PR #3771 |
| TEST.459 | The point_phenomena links browser test is red on clean main (bug) | none | done, already green on main (repaired by MAP.349 and MAP.337 step 2) |
| TEST.460 | test_sweep_life has 5 setup errors on main: KeyError 'h' because tuning.PLANET_CLASSES has no class h since the class cut-over (bug) | none | dropped (Bug 2: the KeyError was fixed in PR 3747 at 6:00 PM EDT as the lane reported; a gate on an older base shows it, a rebase clears it) |
| TEST.461 | test_db_column_round_trip fails on planets.porosity: the column is never written (bug) | none | dropped, folded into TEST.666 |
| TEST.462 | test_planets_respect_their_stars_age_and_history fails in a batch run: a class E planet in the habitable list around a star under 0.1 Gy (bug) | none | done, PR #3794 |
| TEST.463 | Reds on main reported by Lane 15 at 10:33 PM EDT 2026-10-29: triage each one and fix or assign it (bug) | none | done, PR #4307 |
| TEST.464 | Cache band_fractions between calls so test_gen_component_pass and the whole-sphere census fixtures finish inside the gate (bug) | none | done, PR #4075 |
| TEST.465 | test_admin_script_cli: query_db exits 1 instead of 2 for an incomplete command line when the database is not reachable (bug) | none | done, PR #3932 |
| TEST.466 | test_generate_py_system_output_writes_a_file_and_no_database: the plain system output starts with a newline (bug) | none | done, PR #3932 |
| TEST.467 | Two tests red on the base branch seen by Star 1: the wide-binary planet-class check and the planet serialization allowlist (formation_distance_au, host_eccentricity) (bug) | none | dropped (Bug 2 rechecked on main c4b6bd167: the serialization fuzz and generation fuzz files pass and every wide-binary test passes; Star 1 named no failing test. Refile with the test name if it recurs after rebasing) |
| TEST.468 | test_work_units::test_the_batch_fills_are_units_of_id_ranges_recorded_as_their_commands and test_generation_stats::test_an_unmeasured_server_estimates_from_the_defaults are red on a clean main (bug) | none | done, PR #4425 |
| TEST.469 | test_interior_heat::test_a_generated_body_has_a_urey_ratio_above_one_only_while_its_mantle_is_still_warming fails on main: a generated body has urey_ratio 1.85 with a mantle that is no longer warming (bug) | none | done, already green on main |
| TEST.470 | test_orbit_elements fails on main: the moon-light test (relative error 6e-6) and the ellipse tests (a lunar-range problem) (bug) | none | done, already fixed on main (58714c8de, 80543090d) |
| TEST.471 | tests/test_near.py::test_the_command_line_asks_for_the_nearest_few fails: argparse exits with code 2 so the pytest.raises(SystemExit, match="--distance") never sees the text (bug) | none | done, PR #4019 |
| TEST.472 | Four migration tests are red on clean main: aerosols same-seed draws, albedo_greenhouse saved-system temperature, and two gas_tables tests (AsteroidBelt has no attribute moons) (bug) | none | done, PR #4421 |
| TEST.473 | test_star_census_raises_no_new_flag is red on main: G stars 2.90 percent against the 3.13 to 6.99 percent range, and the A0V companion rate 0.7456 against up to 0.7367 (bug) | none | done, PR #4031 |
| TEST.474 | tests/test_web_a11y.py::_add_bright_stars fails with pymysql 1136 "Column count doesn't match value count" and errors every site_app browser test in setup (bug) | none | done, PR #4023 |
| TEST.475 | tests/test_web_nearby.py: four of eight tests error in fixture setup at 900 s because the client fixture generates two sectors per test (bug) | none | done, PR #4049 |
| TEST.476 | A test that measures how often items are redrawn or regenerated to make them fit: stars in a tree, planets, moons and belts | none | done, PR #4199 |
| TEST.477 | The overlap verifier: audit() of a generated system and a seed-sweep test over forced triples, quadruples and ordinary systems (GEN.1006 P2) | none | done, PR #4071 |
| TEST.478 | tests/test_api.py _bright_row (and its row near line 1491) is one value short since GEN.846 added bright_stars.rotation_period_hours (bug) | none | done, PR #4056 |
| TEST.479 | test_radiative_convective_real::test_earth_sends_out_what_it_absorbs fails on the train 4 branch: the Earth tropopause temperature is 168.33 K against the test bound of 170 to 230 K (bug) | none | done, PR #4797 |
| TEST.480 | test_gen_builder_internals::test_slot_planet_honours_class_and_moon_count gets class J where it forced class I at a cold slot (bug) | none | done, already green on main (fixed by the class epochs) |
| TEST.481 | Three tests red on clean main: the Hill sphere moon drop, the halo evolutionary flux counts and the large component phenomena unit (bug) | none | done, PR #4096 |
| TEST.482 | test_stages::test_plan_is_the_skeleton_and_each_scatter_and_fill_is_one_stage_of_its_own is red on main: fill-map-luminosity lists the block-lights stage (bug) | none | done, PR #4093 |
| TEST.483 | test_disregard_missing_data (6 tests) and test_rq_time_limits::test_the_generate_pages_job_gets_a_limit_from_the_time_its_steps_are_recorded_to_take (3 params) are red on clean main (bug) | none | done, PR #4415 |
| TEST.484 | Four tests red on clean main: climate draws [c], habitability world scored consistently, life sweep class D "supports 3b, drew no life", and the moon-helper Hill sphere test (bug) | none | done, PR #4120 |
| TEST.485 | test_planets h-0: atmospheric_pressure 0.99999999993 sits under the 1.0 floor (bug) | none | done, PR #4136 |
| TEST.486 | test_planets c-2: a life class is kept but life_class_scores is None when no class scores above the line after the oxygen build (bug) | none | done, PR #4321 |
| TEST.487 | test_no_todo_codes_shown fails twice: a GEN.474 string and the PERF.203 help text show TODO codes to users (bug) | none | done, PR #4140 |
| TEST.488 | test_migration_albedo_greenhouse is red on clean main (bug) | none | dropped (duplicate of TEST.472 (albedo_greenhouse migration is named there)) |
| TEST.489 | Reds on clean main found by Lane 13: test_cache_warmup (nodes_to_warm, full_cache_leaves, nodes_family: insert_bright_stars column count mismatch), test_satellites (2), test_activity (stored field and exposure), test_sector_gen research rates per star (black-hole rate 0.00123 over the 0.0012 cap) (bug) | none | done, PR #4230 |
| TEST.490 | Oddity plausibility harness (src/tests/oddity_plausibility_cli.py): force each oddity on 200 bodies with a fixed seed and assert the general invariants (energy, structure, stability, air, class derived, no NaN) and each row's own | none | done, PR #4147 |
| TEST.491 | W21 audit: check end to end that M dwarf water loss can leave an oxygen air and that the life scores never read oxygen alone [R2769, R4771] | none | done, PR #4135 |
| TEST.492 | Census re-baseline for every oddity share and the prevalence suite rows (one pass after each of trains 12, 13 and 14) | none | open |
| TEST.493 | Giant oddity audit: the super-Jupiter mass ceiling (G9), the hot Neptune desert survivors (G7, LTT 9779 b), and which G rows are derived outputs only (G2 to G6, G8, G10, G11); file bugs for any that are not | none | done, PR #4138 |
| TEST.494 | Ring invariants in the plausibility harness: ring mass under 1e-4 of the planet, ring inside the Roche limit unless R4 names its resonance, optical depth an output, no ring inside 0.1 AU, ring plane in the equator | none | done, PR #4147 |
| TEST.495 | Designation for captured bodies: the belt-member designation `<belt ID>.<rank hex>` is kept with a parent link, outside-reservoir bodies print `<planet ID>.<rank hex>`; both pure and round-trip through parse_id | none | done, PR #4163 |
| TEST.496 | test_the_wheel_carries_the_map_from_the_whole_galaxy_into_a_system fails on main in its wheel-out leg (the URL keeps sector= after wheeling out) (bug) | none | done, PR #4444 |
| TEST.497 | test_planet_physical_properties e-3 fails on an unseeded star (air pressure 0.99999 Pa against a floor of 1.0), the same cause as TEST.486 (bug) | none | done, PR #4165 |
| TEST.498 | A rogue planet is functionally and programmatically identical to a bound planet: the same columns, the same moon and composition generation, the same classes, differing only in the rogue note and having no host star | none | done, PR #5264 |
| TEST.499 | RP9: rogue yield calibration against microlensing and the terrestrial scale: rogues per star against [R4254, R4255] (central 21, lower 1 sigma 8 over the probed range), the [R3191] Jupiter limit and [R0258]'s 2.5 terrestrial bodies per star | none | done, PR #5262 |
| TEST.500 | test_moon_composition::test_a_disk_moon_gains_ice_past_its_disks_ice_line fails on a clean main (reported by Aux 4 on PR #4184) (bug) | none | done, PR #4230 |
| TEST.501 | Order-independence test: chart region A then B and B then A and compare the union of real-donor objects and each sector's made-here digest; chart a region twice and nothing changes; the top-up checked as "same stored state in, same objects out" | none | done, PR #4725 |
| TEST.502 | test_orbital_motion::test_moon_having_planet_reflex_offset_matches_manual_formula fails on a clean main: settle_orbit moves captured moons without refreshing the planet offset (bug) | none | done, PR #4385 |
| TEST.503 | Four tests are red on a clean main: test_db_column_round_trip::test_every_column_is_written (moons.magnetopause_rp is NULL in every row), the test_object_rows star read-back (columns state and decay_age_yr), test_gen_hosting_wiring directed moon count, and test_reproducible_draws hypot/BLAS (bug) | none | done, PR #4385 |
| TEST.504 | test_runaway_history::test_the_surface_water_a_planet_keeps_is_what_its_class_gave_less_what_it_lost fails on main (the M3V case sees no loss) (bug) | none | done, PR #4283 |
| TEST.505 | test_greenhouse_table agreement with the model fails for the Venus and 5 bar CO2 airs (2 cases) on main, with and without the detmath swap (bug) | none | dropped (duplicate of GEN.1032) |
| TEST.506 | test_no_todo_codes_shown fails on main: GEN.1128 shows in the --help text of planetgen/cli/generate.py (line 696) and of the sectors and galaxy commands (bug) | none | done, PR #4333 |
| TEST.507 | Add Canes Venatici I (and decide on Canis Major) to the reference satellite table so it holds all 12 Milky Way satellites above 1e5 solar masses | none | done, PR #4387 |
| TEST.508 | Leo I fixture row in test_satellites has an age of 5 Gy so it forms gas; change the age or label it a stand-in | none | done, PR #4371 |
| TEST.509 | The climate sweep twin sits at 313 K, far above the 288 K of the Earth it stands for: make it a real Earth twin so the sweep tests the feedbacks where they act | none | done, PR #4376 |
| TEST.510 | test_no_new_hand_written_mass_conversion is red on main: new hand-written multiplies or divides by a mass constant in sheet.py, member_record, rogue, belt_mass, binding_energy, planet_architecture and tuning | none | done, PR #4403 |
| TEST.511 | test_every_column_is_on_the_sheet_or_says_why_it_is_not is red on main for belt and asteroid_field: chondrite_group (GEN.475) is neither on the sheet nor excused | none | done, PR #4410 |
| TEST.512 | test_rogue_planet_parity::test_the_gap_between_a_rogue_and_a_bound_planet_never_grows is red on main | none | done, PR #4405 |
| TEST.513 | test_strings_the_code_shows_have_no_todo_code is red on main: TODO codes in shown strings (sheet.py GEN.1142, small_body_composition.py GEN.475/GEN.473, surface_composition.py GEN.474 twice) | none | done, PR #4412 |
| TEST.514 | test_habitability_world::test_the_score_round_trips_and_a_cloud_rescores_the_dose is red on main: phi4_temperature 0.75 against 0.8075 after the cloud refresh (bug) | none | done, PR #4437 |
| TEST.515 | test_planet_zones::test_the_share_of_pair_nodes_with_a_p_type_window_is_the_measured_one is red on main for 2 and 7 stars after the dark members (GEN.1013) changed the tree draw (bug) | none | done, already fixed by PR #4442 (TEST.515 re-measure); not reproduced on main |
| TEST.516 | tests/test_readme_external_files.py has 3 failures on main: the README external-files section differs from the dataset catalogue (bug) | none | done, PR #4457 |
| TEST.517 | test_class_pages_show_the_constants is red on main: the brown dwarf mass range text on the class page differs from the test (bug) | none | done, PR #4458 |
| TEST.518 | test_a_body_with_a_stored_day_turns_at_the_shared_rate_and_a_tilted_one_turns_backwards fails in a whole-file run of test_web_browser_bodyview.py but passes alone (timing sensitive) (bug) | none | done, PR #4465 |
| TEST.519 | tests/test_web_a11y.py::test_page_is_accessible_and_fits[web.galaxy-*] fails the axe rule scrollable-region-focusable on .map-key-lines (all four size and theme runs) on clean main (bug) | none | done, PR #4531 |
| TEST.520 | Extend the wiring guard to stored columns and shadow functions, and wire, show or drop every column only the Details sheet reads | none | done, PR #4738 |
| TEST.521 | Wire, register or delete the 27 pure functions nothing calls in 13 modules (Lane 11's share of the TEST.520 shadow functions) | none | done, PR #4545 |
| TEST.522 | Wire, register or delete the 29 pure functions nothing calls in 21 modules (Lane 13's share of the TEST.520 shadow functions) | none | done, PR #4528 |
| TEST.523 | Wire, register or delete the 17 pure functions nothing calls in 12 modules (Star 2's share of the TEST.520 shadow functions) | none | done, PR #4519 |
| TEST.524 | Wire, register or delete the 38 pure functions nothing calls in 21 modules (Aux 4's share of the TEST.520 shadow functions) | none | done, PR #4537 |
| TEST.525 | Wire, register or delete the 26 pure functions nothing calls in 14 modules (Aux 3's share of the TEST.520 shadow functions) | none | done, PR #4533 |
| TEST.526 | Wire, register or delete the 8 pure functions nothing calls in 4 modules (Lane 23's share of the TEST.520 shadow functions) | none | done, PR #4613 |
| TEST.527 | Wire, register or delete the 12 pure functions nothing calls in 5 modules (Lane 04's share of the TEST.520 shadow functions) | none | done, PR #4546 |
| TEST.528 | tests/test_systemmap.py::test_a_planet_and_its_moon_glow_in_the_colour_of_their_air_under_their_own_star is red on main (bug) | none | done, PR #4520 |
| TEST.529 | test_the_job_strip_shows_the_running_job_on_every_admin_page fails on clean main (bug) | none | done, PR #4556 |
| TEST.530 | Three tests are red on clean main: two in test_roche_interaction (post-common-envelope classifier) and the tuning pair-order check (REFERENCE_BLACK_HOLE_DRAWS 0.55 against 0.5) (bug) | none | done, PR #4535 |
| TEST.531 | Delete the sector-settle queue chain that no route reaches any more (api_jobs.settle_sectors and the test helper queue_settle) | none | done, PR #4563 |
| TEST.532 | Give the bright-star backfill unit path (backfill_bright_stars_unit) its own direct tests, since the serial form the tests cover is no longer the path a run takes | none | done, PR #4566 |
| TEST.533 | test_disk_history::test_the_present_rate_over_the_mean_is_within_a_factor_of_two_of_the_milky_ways is red on main (0.505 against a bound of 0.393, 0.554 after GEN.999): the model's recent star formation rate over its mean is about 2.5 times the Milky Way's (bug) | none | done, PR #4575 |
| TEST.534 | test_near::test_the_search_counts_what_is_not_generated_yet_and_never_reads_the_sectors_to_search is red on clean main: its _scatter_rows insert fails with column count does not match value count (bug) | none | done, PR #4580 |
| TEST.535 | The two test_planet_zones P-type share tests are red on clean main (dark members) (bug) | none | done, already fixed by PR #4442 (TEST.515 re-measure); not reproduced on main |
| TEST.536 | test_deploy_scripts::test_scripts_only_name_repo_paths_that_exist is red on main (bug) | none | done, PR #4578 |
| TEST.537 | The stored-trees fill test counted dark members as star rows (red on main since GEN.1013) (bug) | none | done, PR #4592 |
| TEST.538 | test_atmosphere_standin_registry fails on main: stand-in rows AM28 and AM29 name a test that no longer exists (bug) | none | done, PR #4609 |
| TEST.539 | test_accreting_compact_binaries: the black-widow and redback spider cases fail on main (post-common-envelope against detached) (bug) | none | done, PR #4616 |
| TEST.540 | test_orbit_elements: an eccentric planet is as warm as a circular one, and a moon gets the light of its parent's orbit, both fail on main (bug) | none | done, PR #4618 |
| TEST.541 | Four star tests fail on clean main: the population model, the hot white dwarf classes O5VII and B0VII, and the forced subdwarf (bug) | none | done, PR #4704 |
| TEST.542 | The life sweep expects 20 class letters and the rules give 19, since GEN.1135 retired Class Q (bug) | none | done, PR #4677 |
| TEST.543 | The atmosphere sweep audit reads planetgen.physics.ozone.STRUCTURE_RANGE, which is now STRUCTURE_KNOTS, so three sweep tests fail (bug) | none | done, PR #4699 |
| TEST.544 | The class sweep finds five rocky bodies classed T, a gas class, so the totality test fails (bug) | none | done, PR #4677 |
| TEST.545 | The table sweep raises temperature must be positive for small-body-taxa/asteroid-field at 0 K, and two rows are never reached (bug) | none | done, PR #4714 |
| TEST.546 | The object timing test finds a unit saved with the kind star where it expects system (bug) | none | done, PR #4719 |
| TEST.547 | Dry-class carbon bracket test is red on main after GEN.1005 (bug) | none | done, PR #4701 |
| TEST.548 | Two phenomenon-scatter count tests fail on main: remnant counts moved past 1.5 times the model (bug) | none | done, PR #4771 |
| TEST.549 | test_star_population passes the removed bounds_only argument to _bright_table and is red on main (bug) | none | done, PR #4704 |
| TEST.550 | Five census tests stay red on main until the census re-tag for epochs 129 and 130 (bug) | none | done, PR #5500 |
| TEST.551 | test_burn_down_register::BR20 is red on main: row 6.95:BR20 has a line but is no longer L3 or L4 (bug) | none | done, PR #4710 |
| TEST.552 | test_plan_outline expects the outline crest at 3.32 times and the density model now gives 3.18 (bug) | none | done, PR #4726 |
| TEST.553 | test_every_author_year_citation_has_an_outcome in test_references.py is red on main (19 keys, bug) (bug) | none | done, PR #4744 |
| TEST.554 | test_web_old_urls_errors has no test value for the new route /help/life/<topic>, so the HEAD and OPTIONS route tests fail (bug) | none | done, PR #4750 |
| TEST.555 | Triage four undiagnosed full-suite failures: /search formulas not written out, CLI-placed sectors missing from the map, a sector run's forced fill, and the prevalence timeouts (bug) | none | done, PR #4774 |
| TEST.556 | test_db_column_round_trip fails on main: stars.nuclear_arrival_age_gy is NULL in every row of the test fixture (bug) | none | done, PR #4756 |
| TEST.557 | test_a_generated_system_stores_the_belt_dose_in_its_surface_dose fails on main: the stored belt dose reads 0 (bug) | none | done, PR #4767 |
| TEST.558 | test_the_spiral_written_as_components_gives_the_density_it_gave_before fails on main in 6 cases: the component density differs from the stored one by about 0.6 percent (bug) | none | done, PR #4782 |
| TEST.559 | test_the_forced_eccentricity_feeds_the_tide_as_it_does_for_a_moon fails on main: physics.tidal_heating has no molten_power_w (the tides chain removed it) (bug) | none | done, PR #4779 |
| TEST.560 | test_the_code_reads_no_variable_the_model_does_not_name fails on main: PLANETGEN_BAND_TABLE_CACHE and PLANETGEN_BATTERY_DIGEST_CACHE are read in code and not named in the settings model (bug) | none | done, PR #4779 |
| TEST.561 | Two pinned counts follow the star mass function and have moved: test_the_default_galaxy_holds_fewer_cells_than_the_study_counted (11,235,526,381 against the pinned 11,241,821,617) and test_the_halo_does_not_widen_the_outline (3418 against 3421) (bug) | none | done, PR #4809 |
| TEST.562 | test_a_member_in_a_decayed_group_is_built_from_the_hierarchy_and_marks_no_group fails on main: 1 star where 2 are expected (bug) | none | done, PR #5096 |
| TEST.563 | test_a_belt_is_at_its_star_with_no_vector_and_a_stated_zero_mass fails on main: the belt mass reads 1.86e19 kg where 0.0 is expected (bug) | none | done, PR #4796 |
| TEST.564 | test_a_directed_moon_count_still_goes_through_the_gate fails on main: moon counts vary 1 and 2 with a minimum of 0 where at least 1 and 80 percent at 2 are expected (bug) | none | done, PR #4788 |
| TEST.565 | test_an_update_in_progress_builds_in_the_request_too fails on main: it raises CacheRebuilding instead of building in the request (bug) | none | done, PR #4796 |
| TEST.566 | test_deploy_scripts fails on main: scripts/settle_references.py names src/crossref, which is not in the repo (bug) | none | done, PR #4815 |
| TEST.567 | Two tests red on main: test_helium_fractionation (0.29985 over 0.3) and test_disregard_missing_data (12 lines against 11) (bug) | none | done, PR #4818 |
| TEST.568 | test_page_shell::test_js_modules_import_siblings_with_their_own_version fails on main: boxfit.js has a static import (bug) | none | done, PR #4823 |
| TEST.569 | Red on main: the reproducibility guard (five call sites), the mass-conversion guard (two tests), the pinned galaxy and the sector panel test (bug) | none | done, PR #5500 |
| TEST.570 | test_life_text_consistency fails 49 times on main: the pace/timeline text says one thing and the body another (hyper-accelerated) (bug) | none | done, PR #4852 |
| TEST.571 | test_random_valid_configs_generate_sane_systems times out at 2900 s on main (bug) | none | done, PR #4886 |
| TEST.572 | Two reds on main from train 8: test_sheet_fill life_class_variant (1 of 30) and nuclear_arrival_age_gy NULL in every star row (bug) | none | done, PR #4898 |
| TEST.573 | Two galaxy map browser tests red on main: the class buttons count (19 against 20) and a halo black hole not picked on the whole-galaxy view (bug) | none | done, PR #4865 |
| TEST.574 | Two reds from GEN.1160 on main: a Class D case now scores C in test_class_fit, and a class composition text has no row in materials.json (bug) | none | done, PR #4869 |
| TEST.575 | 26 browser tests red on main on pixel positions and waits: test_web_browser_fixture_maps (19), test_web_browser_maps (5), test_map_region_labels_browser, test_web_browser_sector_reach (bug) | none | done, PR #5104 |
| TEST.576 | test_plain_words is red on main: its corpus is 1306 words against a 1500 floor (bug) | none | done, PR #4897 |
| TEST.577 | test_gen_scatter_tiers is red on main: the luminosity pass draws each band to its tier floor, and the weights count each band's own tier (bug) | none | dropped (did not reproduce: 26 of 26 pass on main, Lane 13) |
| TEST.578 | test_pre_main_sequence star page test is red on main: the page says 'toward' where the test expects 'towards' (bug) | none | done, PR #4866 |
| TEST.579 | Remeasure tuning.PREVALENCE_BASE_SHARES: asteroid_belt reads 0.662 on a 600-system draw against the constant 0.039, so test_measured_base_shares_still_hold and every belt prevalence case rest on a stale or wrong base (bug) | none | done, PR #5334 |
| TEST.580 | Four test groups are red on main: test_gen_cloud_at_generation (3), test_gen_kind_factors (halo versus disk planets), test_burn_down_register (6.170 rows for MAP.275), test_gen_magellanic_classes (supernova factor 0.92 not above 1.0) (bug) | none | done, PR #5356 |
| TEST.581 | test_maintenance::test_the_map_rebuild_that_cannot_reopen_the_site_fails_loudly fails on main with "Unknown database 'x'" (bug) | none | done, PR #5025 |
| TEST.582 | Temperature coverage sweep: set the Blue cut and the Green and Yellow edges on a sweep that includes cold-mean worlds with warm regions and hot-mean worlds with cool regions, then re-baseline the TEST.430 prevalence census | none | open |
| TEST.583 | Four tests red on main: test_settings (PLANETGEN_WARM_TIME_LIMIT_SECONDS is read in cli/warm.py but not in the settings model) and three in test_readme_external_files (bug) | none | done, PR #5025 |
| TEST.584 | test_api_thin_routes::test_deleting_a_sector_with_facilities fails on main with a 409 (bug) | none | done, PR #4993 |
| TEST.585 | Three more tests red on main: the accessibility sample_params error for /references/method/<area>, test_health_reports_the_reason_for_maintenance, and test_sweep_atmosphere (bug) | none | done, PR #5282 |
| TEST.586 | test_every_web_page_is_classified_on_purpose is red on main: nine web.references_* pages have no entry in the indexing matrix (bug) | none | done, PR #5055 |
| TEST.587 | Two more tests red on plain main: the bright-stars backfill block-path order test and the galaxy generation duplicate-address test (bug) | none | done, PR #5056 |
| TEST.588 | Five test_fuzz_web_routes cases are red on plain main: the nebula volume route and the /systems page numbers (bug) | none | done, PR #5058 |
| TEST.589 | test_no_todo_codes_shown is red on plain main: nebula_composition.py shows item codes (GEN.1269, GEN.1270, GEN.1271) in strings a person reads (bug) | none | done, PR #5045 |
| TEST.590 | test_a_fill_after_a_shell_failed_mid_scatter_builds_no_leftover_star fails on plain main with min() of an empty list in _nearest (bug) | none | done, PR #5051 |
| TEST.591 | test_number_guard (Oxford comma wording) and test_habitability_fill (life_microbial of a rescore differs from generation) are red on plain main (bug) | none | dropped, folded into GEN.1283 |
| TEST.592 | test_a_directed_moon_count_still_goes_through_the_gate is flaky on plain main: its sun_like star is built outside draw.bound, so it differs every run (bug) | none | done, PR #5073 |
| TEST.593 | test_web_page_toc.py::test_the_contents_menu_is_one_row_when_it_fits is red on plain main (bug) | none | done, PR #5079 |
| TEST.594 | tests/js/galaxymap.test.mjs fails on plain main (bug) | none | done, PR #5088 |
| TEST.595 | Three map browser tests are red on plain main: test_web_browser_map_card.py black hole at 1920x1080 and 390x844 (waits for a Fixture Maw button) and the gas giants and two-reasons info box test (misses Fixture Eden) (bug) | none | done, PR #5104 |
| TEST.596 | test_generation_mix (giants densities, zone mix) and test_fuzz_planet_inputs are red on plain main after train 10 (bug) | none | done, PR #5115 |
| TEST.597 | test_sector_map_names_its_systems_through_the_label_engine_with_the_system_names_switch is flaky on plain main: about 1 run in 3 a region label shows (bug) | none | done, PR #5106 |
| TEST.598 | test_fingerprint (its table list lacks designations and chart_ledger) and test_bring_to_epoch (its epoch counts) are red on plain main (bug) | none | done, PR #5334 |
| TEST.599 | test_web_a11y web.system-phone-light fails on main on a skip-link tab stop (bug) | none | done, PR #5148 |
| TEST.600 | Census re-tag and prevalence re-baseline after GEN.1275 and TEST.579 land (train 12) | none | done, PR #5418 |
| TEST.601 | Two tests still expect the British spelling neighbour after DOC.103: test_nav_course_diagram_draws_the_neighbours and test_the_page_says_a_link_is_a_neighbour_relation (bug) | none | done, PR #5121 |
| TEST.602 | test_fingerprint_tree.py::test_every_saved_sector_has_a_leaf_and_the_stored_nodes_are_the_tree is red on plain main: 24 sectors have a NULL leaf_digest (bug) | none | done, PR #5334 |
| TEST.603 | The Help menu test pinned the exact list of help pages and went red when VIEW.38 added one (bug) | none | done, PR #5137 |
| TEST.604 | A trace gas with no thermo data (CH3Cl) crashes instead of being handled, red on clean main (bug) | none | done, PR #5154 |
| TEST.605 | test_gas_table.py::test_the_data_file_is_what_the_builder_makes fails: scripts/build_gas_table.py:272 KeyError on the label 'H2O vapor (generic check only)' (bug) | none | done, PR #5154 |
| TEST.606 | The habitability re-score of a wide binary gives a different band1_day_hours than generation stored (18.487 against 18.297, planets row 6), so two re-score tests fail (bug) | none | done, PR #5338 |
| TEST.607 | Three cloud-placement tests find no cloud for a placed system (surrounding_cloud is None) (bug) | none | done, PR #5159 |
| TEST.608 | The web app imports numba: tests/test_install_python_deps.py::test_the_web_app_never_imports_numba fails (bug) | none | done, PR #5157 |
| TEST.609 | tests/test_precision.py::test_the_floor_of_every_table_with_a_position_is_the_documented_one fails: the table set has an extra belt_members (bug) | none | done, PR #5157 |
| TEST.610 | tests/test_api_job_runs.py::test_a_neighborhood_job_runs_its_sectors_through_the_wrapper counts 16 sectors where it expects 1 + 14 (bug) | none | done, PR #5157 |
| TEST.611 | tests/test_radiative_convective.py::test_a_gas_without_a_fit_takes_the_table_heat_capacities_held_at_the_ends gives 38.69 against 31.63 +- 0.03 (bug) | none | done, PR #5154 |
| TEST.612 | test_post_main_sequence.py::test_the_bright_pieces_are_exactly_the_ages_the_star_is_that_bright fails after test_bright_measure_exactness.py in one process (190 against 150 Gy) (bug) | none | done, PR #5165 |
| TEST.613 | tests/test_literal_insert.py (bright_stars_read_back_exactly_as_written, a_long_run_is_cut_into_statements) fail with pymysql 1136 Column count doesn't match value count (bug) | none | done, PR #5165 |
| TEST.614 | tests/test_prevalence.py::test_resolve_keeps_forced_flags_and_the_forcing_rules fails: HABITABLE_WORLD is True but the test expects None (bug) | none | done, PR #5283 |
| TEST.615 | tests/test_gen_fill_groups.py::test_a_member_in_a_decayed_group_is_built_from_the_hierarchy fails: a decayed group builds 1 star where at least 2 are expected (bug) | none | done, PR #5165 |
| TEST.616 | tests/test_sweep_atmosphere.py::test_every_body_of_the_sweep_obeys_every_rule: the mean-molar-mass and air-density rules miss by about 1e-8 relative on 4 bodies (bug) | none | done, PR #5282 |
| TEST.617 | tests/test_log_shell.py::test_update_sh_prints_its_own_lines_through_the_layer fails: update.sh echoes "The update steps are finished: waiting ..." without going through logrecord.sh (bug) | none | done, PR #5165 |
| TEST.618 | tests/test_deploy_scripts.py::test_scripts_only_name_repo_paths_that_exist fails: scripts/measure_tile_cache.py names db/nodes.py, which does not exist (bug) | none | done, PR #5165 |
| TEST.619 | tests/test_mass_conversions.py fails: galaxy/keepout.py and physics/remnant_composition.py each have one new mass multiply that does not go through the unit registry (bug) | none | done, PR #5182 |
| TEST.620 | tests/test_reproducible_draws.py fails: math.dist at db/field_clouds.py:51 and db/obstacles.py:158 must use detmath.dist (bug) | none | done, PR #5182 |
| TEST.621 | The non-browser test run hangs with every worker idle for hours; pytest-timeout's signal does not fire in a worker that holds a process pool (bug) | none | done, PR #5239 |
| TEST.622 | tests/test_parallel_names.py::test_two_passes_drawing_the_same_names_still_save_unique_ones fails alone on main (no species made) and passes in a whole-file run (bug) | none | done, PR #5182 |
| TEST.623 | Contrast and browser colour tests for all six look and theme combinations (cockpit, chart, phosphor, each in light and dark) | none | open |
| TEST.624 | Politics tests: determinism over 100 steps at different batchings, no flicker, a split, a locked case, and polity count and area in a sane range on a census galaxy | none | dropped, folded into POP.48 |
| TEST.625 | Ships and stations tests: position against the course planner, the arrival job, refused orbits, and determinism of generated traffic | none | open |
| TEST.626 | tests/test_db_web_reads.py::test_sector_and_system_pages_use_a_fixed_number_of_queries fails on plain main (4 of 4 runs) (bug) | none | done, PR #5219 |
| TEST.627 | Tests for the tabulated stellar potential: ring-sum agreement with the density model, the rotation curve, the cache, and the removed stand-ins GP1 to GP3 | none | done, PR #5338 |
| TEST.632 | A bulk `plan` command raises DataMissing for the MIST isochrones before the dataset gate refuses: test_datasets_gate and test_disregard_missing_data fail on clean main (bug) | none | done, PR #5265 |
| TEST.633 | tests/js/galaxynebulae.test.mjs fails on main: "a region's blob is the group's sphere in the colour of its dominant family, with a ring when it holds several" expects blob.ring true (bug) | none | done, PR #5269 |
| TEST.634 | test_web_browser_layout.py::test_controls_do_not_overlap[web.galaxy at 390, 600, 820 and 1280] fails: on /galaxy the Go to button and address input overlap the site search link, Help and Menu (bug) | none | done, PR #5500 |
| TEST.635 | test_web_system_nav_row.py::test_system_buttons_share_one_row fails at 390, 600, 820 and 1280: the system buttons sit on more than one row, two at negative y (bug) | none | done, PR #5278 |
| TEST.636 | test_web_ui_fields_browser.py::test_each_kind_of_field_is_filled_and_submitted fails on desktop and phone, light and dark: strict mode violation, details.search-more > summary resolves to 2 elements (bug) | none | done, PR #5279 |
| TEST.637 | test_web_page_toc.py::test_the_contents_menu_is_one_row_when_it_fits_and_the_grouped_list_when_it_does_not fails: assert True is False (bug) | none | done, PR #5285 |
| TEST.638 | test_web_admin_menu_fits.py fails for the laptop, phone, short and tablet sizes in light and dark: on web.sector the panel is not at its button, the button at negative y (bug) | none | done, PR #5281 |
| TEST.639 | tests/test_mass_conversions.py fails on main: physics/dust_model.py has two multiplies or divides by a mass constant that do not go through the unit registry (bug) | none | done, PR #5304 |
| TEST.640 | tests/test_object_list.py is flaky: the fixture galaxy sometimes has no moons (bug) | none | done, PR #5295 |
| TEST.641 | tests/test_sweep_atmosphere.py::test_the_sweep_holds_planets_of_many_classes_in_every_zone_and_some_moons finds 7 moons where it asks for at least 20 (bug) | none | done, PR #5311 |
| TEST.642 | tests/test_work_units.py: three tests start a second run in the same process and raise Busy from the ADM.136 guard (a run started inside a run would wait for itself for ever) (bug) | none | done, PR #5367 |
| TEST.643 | tests/test_work_units.py::test_a_galaxy_run_stores_each_of_its_stages_once_and_follows_its_sector_units fails: 36 'Saved sector' lines against 60 saved (bug) | none | done, PR #5292 |
| TEST.644 | Four more tests are red on main: test_web_fresh_after_cli (3), test_fingerprint every_table_is_compared, test_db_check (3) and test_galaxy_gen span_mode (bug) | none | done, PR #5308 |
| TEST.645 | tests/test_db_column_round_trip.py::test_every_column_is_written fails in a combined run and passes alone: moons.rogue_planet_id depends on which rogues the shared galaxy draws (bug) | none | done, PR #5298 |
| TEST.646 | More tests red on main beyond TEST.644: test_parallel_generation (6), test_deferred_sectors (3), test_habitability_fill (2), test_db_check_deep, test_generation_stats (4), test_materials_table, test_sectors_command (2), test_prevalence (asteroid_belt, large_star, habitable_world), test_benchmark_suite, test_estimate_sampling, test_run_job (scatter redraw), test_maintenance (map rebuild), test_no_todo_codes_shown, test_plain_words nav comma (bug) | none | done, PR #5319 |
| TEST.647 | The fingerprint leaves out the four rogue_planet child tables, so a change to them does not change a galaxy's digest (lock) | none | done, PR #5340 |
| TEST.648 | Four tests fail on a registry mismatch: test_solar_system_standin_rows (2) and test_calibration_fence (2) cannot match the SSR9 rows ('surface-ground-types', 'oxidised') and ('atmosphere-m', 'm1'/'m2') after the DOC.103 respelling to 'oxidized' (bug) | none | done, PR #5313 |
| TEST.650 | tests/test_gen_reach_groups.py case 3 fails on main: the expected star count is 873.8 where the test wants over 1000 (bug) | none | done, PR #5352 |
| TEST.653 | tests/test_web_seo.py::test_every_web_page_is_classified_on_purpose fails on main: web.sector_gravity (MAP.168) is missing from the indexing matrix in web/seo.py (bug) | none | done, PR #5354 |
| TEST.651 | tests/test_web_sector_nav.py::test_the_nav_page_says_how_the_course_goes_round fails on main: the page lacks the 'Leave on' course text (bug) | none | done, PR #5344 |
| TEST.652 | tests/test_wording_agrees_with_the_index.py::test_a_generated_body_claims_life fails on main: a timeline text on a body with phi_bio 0 (bug) | none | done, PR #5346 |
| TEST.649 | Five tests are red on clean main: test_api_link_ids, test_atmosphere_state (2) and test_gen_component_pass (2) (bug) | none | done, PR #5332 |
| TEST.654 | tests/test_sheet_fill.py::test_a_sample_has_no_empty_column_that_applies_and_is_not_filed fails on main: runner_up_class is empty for moons of class D and many planet classes (bug) | none | done, PR #5363 |
| TEST.655 | tests/test_ice_species.py: a Pluto-like body's ice_n2_mass_fraction reads 0.0 after a database round trip, expected 0.1455 (bug) | none | done, PR #5363 |
| TEST.656 | Class census after train 12: moon class shares sit outside the prevalence ranges at A0V, G2V, K5V and M2V cells (GEN.1082 to 1084 moved captured moons to irregulars), and the habitable_world-50 share reads 0.62 against 0.876 | none | done, PR #5418 |
| TEST.657 | Four tests fail on plain main 96a583511: test_moon_disk_zone.py::test_the_disk_moons_of_generated_giants_sit_inside_the_zone and three in test_moon_history.py ("no planet with moons in the sampled systems") | none | done, PR #5389 |
| TEST.658 | Train tooling: scripts/train_gate.py, scripts/train.py, scripts/lane_up.sh, the known-red list and gate durations (Lane 02) | none | done, PR #5376 |
| TEST.659 | Train tooling part 2: train.py renumber and golden conflict handling (Lane 02) | none | done, PR #5401 |
| TEST.660 | The moon class ranges are re-baselined with the real body counts after the last 8.1 train | none | open |
| TEST.661 | Six tests are red on clean main in the deploy and document checks: test_no_todo_codes_shown, the plain-words document test, three in test_install_python_deps and the bash4 ^^} check on deploy-common.sh (bug) | none | done, PR #5480 |
| TEST.662 | test_api_link_ids::test_every_get_endpoint_is_audited is red on main: api.object_belt_member_route (GEN.1070) is neither audited nor given a reason (bug) | none | done, PR #5450 |
| TEST.663 | test_reproducible_draws::test_no_version_or_library_dependent_maths_in_the_package is red on main: stellar_table.py uses the matrix operator @ and the sky files use math.dist, both outside the deterministic maths (bug) | none | done, PR #5447 |
| TEST.664 | test_an_oxygenic_world_past_its_delay_holds_oxygen_and_one_before_it_holds_none is red on main and takes 8 minutes (bug) | none | done, PR #5480 |
| TEST.665 | test_class_sample.py::test_a_forced_rare_class_is_in_the_system[P] is red on main: no system with a forced class P world in 24 tries (bug) | none | done, PR #5773 |
| TEST.666 | Three tests are red on main: test_db_column_round_trip (rogue surface_liquid_ammonia_wt is never written; irregular_moons is in NEVER_READ), test_object_rows (_Rows has no fetchone) and the brown dwarf case of test_rogue_habitability (temp_livable_share) (bug) | none | done, PR #5540 |
| TEST.667 | Four queue tests are red on clean main: test_api_jobs (test_a_quick_edit_answers_in_the_same_response, test_a_slow_edit_answers_202_with_the_job_id) and two in test_rq_time_limits (bug) | none | done, PR #5497 |
| TEST.668 | Two tests in test_update_database_step.py are red on clean main (bug) | none | done, PR #5497 |
| TEST.669 | 35 tests in test_web_sector_nav.py and test_web_pages.py are red on main: the sector page answers 404 on their fake ids (a public-ID change?) (bug) | none | done, PR #5490 |
| TEST.670 | test_parent_link fails on main: the delete-sector test hits the rogue planet foreign key, which is RESTRICT (bug) | none | done, PR #5521 |
| TEST.671 | test_citations_outside_the_registry fails on main: two sources are cited by name outside the registry (bug) | none | done, PR #5517 |
| TEST.672 | test_nebula_shape fails on main and differs by a different item each run (flaky, bug) | none | done, PR #5521 |
| TEST.674 | test_js_unit fails on main: tests/js/bodymarkers.test.mjs 'a letter that is not a class has no symbol' gets class-R, because R is now a class letter (bug) | none | done, PR #5521 |
| TEST.673 | test_unit_registry_js fails on main (bug) | none | done, PR #5517 |
| TEST.675 | test_api_version is red on main: routes were added without the API snapshot line (/api/admin/work/held GET, and an uncharted-systems generate POST was reported earlier) (bug) | none | done, PR #5530 |
| TEST.676 | Radius valley and rogue-envelope tests: a measured gate on the 1.5 to 2.0 Earth radii gap against the published valley, and a check that starless planets of 1 to 20 Earth masses keep the whole envelope and are classed like bound ones (GEN.1323 parts C and D) | none | done, PR #5572 |
| TEST.677 | test_habitability_end_to_end_browser fails on main after train 14: the moon list shows one body rated Red (bug) | none | done, PR #5545 |
| TEST.628 | A docs test fails when an item's Version line disagrees with the version file its row sits in | none | done, PR #5239 |
| TEST.629 | Browser test: every kind in the property sheet shows a Sensor view on its page and in the map info panel, with the readout line and the estimate label where an input is not stored | none | open |
| TEST.630 | Browser tests for the View menu: the existing controls keep working through the builder, search, reset, counts and keyboard use on the three maps | none | open |
| TEST.631 | test_density_components::test_the_spiral_written_as_components_gives_the_density_it_gave_before fails on main (6 cases) (bug) | none | done, PR #5239 |
| TEST.678 | Test failure on main: the forced-eccentricity tide test gives Io a tidal power of 6.1e13 W against its 5e13 W ceiling (test_resonant_chains.py, test_the_forced_eccentricity_feeds_the_tide_as_it_does_for_a_moon) (bug) | none | done, PR #5561 |
| TEST.679 | test_bring_to_epoch.py::test_a_sector_made_under_an_older_epoch_is_really_generated_again hangs on main: the hang guard kills it after 17 minutes alone (bug) | none | done, PR #5581 |
| TEST.680 | test_web_a11y.py: 20 cases fail axe link-in-text-block (link colour contrast 2.49 to 1) on the help index, the references pages and the account page (bug) | none | done, PR #5620 |
| TEST.681 | The train gate's file selection (scripts/train_gate.py files) misses tests/test_sheet_fill.py and tests/test_bring_to_epoch.py, which generation changes affect: widen the selection and add a test that holds it | none | done, PR #5574 |
| TEST.682 | test_cache_warmup.py::test_a_tiered_pass_travels_as_json_and_comes_back_equal fails on main (bug) | none | done, PR #5594 |
| TEST.683 | Three tests fail on main or in the wrong folder: test_deploy_scripts::test_set_permissions_keeps_both_config_files_when_both_exist, test_settings::test_the_code_reads_no_variable_the_model_does_not_name (names PLANETGEN_QUEUE_EXTRA_FUNCTIONS and PLANETGEN_WARM_OUTCOME_FILE), and test_warm_empty_galaxy (fails only when run from src, a relative path) (bug) | none | done, PR #5586 |
| TEST.684 | Three tests fail on main: a fuzz tuning case and two no-todo-code strings tests (bug) | none | done, PR #5620 |
| TEST.685 | Materials reachability test: every row of the materials table is drawn by some path or tagged vocabulary-only, and an unreferenced row fails the gate | none | done, PR #5603 |
| TEST.686 | Real-material closing gate: a composition census over a generated sample (each new element and mineral appears where physics says and nowhere it should not) and a check that every stand-in the set added has its GEN.725 row | GEN.1383, GEN.1377, GEN.1376, GEN.1375, GEN.1374, GEN.1370, GEN.1369 | open |
| TEST.687 | test_materials_table.py::test_every_class_composition_text_is_mapped_to_rows fails on main: the table has 14 class texts and the test expects 11 (bug) | none | done, PR #5620 |
| TEST.701 | The old-URL error tests have no test value for the belt route /object/<belt_ref>/belt | none | done, PR #5755 |
| TEST.702 | Boundary-value tests disagree with the new input checks: 1.797e308 and inf now raise ValueError for bulk_density_kg_m3 and polytrope_j | none | done, PR #5767 |
| TEST.703 | Multistar stand-in registry rows MS4 and MS6 name a test that no longer exists (test_gen_young_groups::test_a_group_is_one_node_of_flying_members_around_a_barycentre_at_rest) | none | done, PR #5755 |
| TEST.704 | test_class_sample[P] finds no class P planet in 24 tries after the class-last change | none | done, PR #5773 |
| TEST.705 | test_invalid_slot_type_and_unknown_planet_class_raise_value_error gets no ValueError after the class-last change | none | done, PR #5774 |
| TEST.706 | test_american_spelling fails on main: the British spelling "cancelled" in src/tests/test_steps.py lines 197, 214, 221 and 226 | none | done, PR #5765 |
| TEST.707 | test_no_todo_codes_shown fails on main: the string at planetgen/physics/surface_composition.py line 150 shows the code GEN.1366 to the visitor | none | done, PR #5765 |
| TEST.708 | test_references_method fails on main: the property sheet has a group named Dust that the area list in the test does not hold | none | done, PR #5765 |
| TEST.709 | test_api_life_air test_the_history_sums_every_class_stored_for_the_body_and_says_what_each_made is flaky: it draws unseeded systems in a 40-try loop and sometimes finds no methane row | none | done, PR #5758 |
| TEST.710 | Tests that the wiki link can never harm the map: wiki down or slow, wrong galaxy key, GM-only pages never listed, and no wiki text in MySQL | UX.296 | open |
| TEST.711 | A planet built with its climate deferred ends with 1 moon where the test expects 2 (planet class E): red on main (bug) | none | done, PR #5804 |
| TEST.712 | The unstable wide binary re-roll test no longer finds the expected re-rolled line in the console report: red on main (bug) | none | done, PR #5804 |
| TEST.713 | (bug) test_a_unit_survives_a_warm_that_outlasts_an_execution_record kills an xdist worker on every parallel run | none | done, PR #5894 |
| TEST.714 | Tests that pin a seed for a rare case find the case by searching seeds instead | none | done (PR 6898, Lane 14, merged 1:02 PM EST 11-16: the last two pinned rare-case seeds, test_circumbinary_light and test_refinish_rocky, search seeds with first_seed_with; the search-then-skip tests are TEST.737) |
| TEST.715 | The constants completeness gate: turn the GEN.945 census into a test with a committed baseline of unregistered constant names that may only shrink | none | done, PR #5987 |
| TEST.716 | The citation check's stop list ignores role words and time zones before a year ("Train Manager, 2026", "9:29 AM EST 2026") | none | done, PR #6053 |
| TEST.717 | (bug) test_math_gate and test_datasets_gate fail together on main: the status-command subprocess tests see /var/cache/planetgen/datasets from the machine instead of the test's own data directory | none | done, PR #6078 |
| TEST.718 | Release gate: zero unread items that are not marked by design, beside SEC.33 and TEST.261, so a version cannot be released with built physics that nothing reads | GEN.1559 | done, PR #6084 |
| TEST.719 | Make the class census a repeatable script (scripts/class_census.py from reports/class-census-2026-11-11/collect.py and report_tables.py), with forced-young and caps-off options, for GEN.1549 and every later train | none | done, PR #6090 |
| TEST.720 | Pre-gate quick lane (3 to 5 minutes) that the author runs before pushing and the gate runs before the long run: release note, pyflakes, spelling, own-log-format, citations, settings, wiring guard, constants, and merges cleanly with main | none | done, PR #6123 |
| TEST.721 | Stop committing generated files that conflict, or give them a merge step that regenerates them (docs/generated, stand-in-values.md, overview.json, stand-ins.json, the references files) | none | done, PR #6111 |
| TEST.722 | Re-run only the failed files after a fix, and pick tests from the changed modules with a stated time limit per PR (the rest left to the end-of-version run) | none | done (PR 7120 merged 8:00 PM EST 11-17: scripts/test.py failed reruns the last failures plus the tests changed picks, within --limit minutes) |
| TEST.723 | Fail loudly when database tests are skipped for no MySQL login, and run a short smoke test of main after each merge | none | done, PR #6111 |
| TEST.724 | Cut gate flakes: each shard machine gets its own Redis database and MySQL prefix, at most 3 test workers with nothing else running, and the rare unseeded failures go on scripts/data/known_reds.json | none | done (PR 7139 merged 9:05 PM EST 11-17: --slot N gives each gate on a shared machine its own Redis databases and stray-worker cleanup) |
| TEST.725 | Output-changing fixes found in a train gate ride the next train (unless they crash, lose data or change a visible page), with a known-issue line in the train PR and in the merge message, a cap near 1 percent of draws, and the fix first in the next train | none | done (already delivered, Gate check 9:07 PM EST 11-17: KNOWN ISSUE SHIP RULE in docs/plan/lanes.md, runbook step 14, the Known issues section of train.py pr-body, scripts/data/known_reds.json) |
| TEST.726 | Earth analog as a standing script: report the class shares (M, O, F), median surface temperature, nitrogen and CO2 of an exact Earth analog each train, so a regression shows before a census does | none | done, PR #6122 |
| TEST.727 | (bug) test_forced_star::test_a_subdwarf_is_an_old_metal_poor_star fails by draw on main: about 5 percent of forced K5VI draws come out classed V at about 4,400 K, and the test takes 10 draws | none | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| TEST.728 | (bug) A wide binary's second star reads young star when generated but M-type star after store and load, so test_describe::test_a_stored_system_is_described_like_the_generated_one fails with PYTHONHASHSEED=1 (its seed comes from hash(), so it flakes in gates) | none | done, PR #6184 |
| TEST.729 | Old-schema migration test keeps the baseline plus the newest 3 stored schemas; the other 109 fixtures go (about 1,350 s per full run) | none | done (PR 6888, Lane 15, merged 12:12 PM EST 11-16: the old-schema shape test runs from the baseline and the newest three schemas; 84 unused fixtures removed, the rest go with TEST.731 and TEST.733) |
| TEST.730 | Retire test_bughunt_sector_placement, covered by test_fuzz_sector_placement (about 1,100 s) | none | done (PR 6900, Lane 15, merged 1:06 PM EST 11-16: test_bughunt_sector_placement retired, about 1,150 s; its explicit-position check moved into test_fuzz_sector_placement) |
| TEST.731 | Retire the 29 shape-only downgrade-and-migrate migration tests, keeping each file's save-and-load round trip | TEST.729 | done (PR 6891, Lane 15, merged 12:31 PM EST 11-16: 28 shape-only migration tests retired, 12 files deleted, 16 keep their round trip, 14 more fixtures removed; test_migration_snow_line moves to TEST.733) |
| TEST.732 | (bug) test_isotope_record.py defines the same test name twice, so the first never runs | none | done, PR #6293 (11-13) |
| TEST.733 | Retire the 23 data-backfill migration tests (Boss: hard cut, no generation before 8.0 is compatible with 8.0 and above) | none | done (PR 6897, Lane 15, merged 1:01 PM EST 11-16: the backfill migration tests of migrations Boss's server has run are retired, 11 files deleted, and the fixtures TEST.729 took that downgrade_to still loaded are fixed; 25 fixtures remain, all loaded) |
| TEST.734 | Serialization fuzz cut from 20 seeds to 5 and its two identical tests folded into one (about 400 s) | none | done earlier (commit 805e6ae11e (with TEST.736); found in Lane 07's stale sweep, 11-16) |
| TEST.735 | Merge the duplicate registry and sweep rule checks into shared helpers or parametrised tests | none | done earlier (commit 805e6ae11e (with TEST.736); found in Lane 07's stale sweep, 11-16) |
| TEST.736 | One clean-up PR for removal guards and old-value comparisons, and the back-compat tests that guard a shim | none | done, PR #6350 (11-13) |
| TEST.737 | Seed-dependent skips (about 60) become fixed seeds known to produce the body, so no test silently skips | none | done (PR 7038, 4:31 AM EST 11-17: about 60 skips became fixed streams or clear failures with the tried count; assertion bounds unchanged; the oxygen-breather test builds its class 4a by hand) |
| TEST.738 | Pregate for every lock PR runs regenerate_generated.py so generated docs on the train head are never stale | none | done (PR 7140 merged 9:08 PM EST 11-17: pregate builds the merge with main and runs regenerate_generated.py --check there) |
| TEST.739 | (bug) scripts/earth_analog.py (TEST.726) runs the generation steps in the wrong order on one reused body, so its Class M figures (0.6 and 1.75 percent) are wrong; the generator's rate is 2.5 percent (20 of 800) | none | done earlier (PR 6452 (earth_analog.py runs the steps in order); found in Lane 07's stale sweep, 11-16) |
| TEST.740 | (bug) Main reds left after Train 26: fill_order, materials reachability, cli_edges, math lint in reproducible_draws, sql_portability, generation_stats, datasets_gaia_sources, web_generate_size and finish_run_generation | none | done (umbrella; parts cleared by PR 7270 and the 11-19 main-red sweep; old PR 6491 closed) |
| TEST.741 | (bug) After Train 27 the W20 same-inventory test is red at bistable key 155 | none | done, PR #6493 in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| TEST.742 | (bug) sweep_bulk's text-materials check holds a stale phrase after Train 27 | none | done, Lane 22 commit 1111b83fc in Train 28 PR #6546 (6:54 PM EST 11-14, epoch 150) |
| TEST.743 | (bug) test_galaxy_density_shape_serializes_the_stored_skeleton fails with KeyError abundance_tier after GEN.1704 | none | done, PR #6530 (3:56 PM EST 11-14) |
| TEST.744 | (bug) Five tests red on main after the 11-14 merges: test_no_sleep_in_commands (2), test_ticker::test_no_place_keeps_its_own_progress_clock, test_unit_reports::test_the_clearing_units_say_their_phase_and_report_the_steps, test_db_scatter_limits core baseline (19800 against 9900) | none | done, PRs #6527, #6529, #6531 (4:05 PM EST 11-14) |
| TEST.745 | Remove the stray root script m.py and guard the repo root against stray .py files | none | done, PR #6526 (3:30 PM EST 11-14) |
| TEST.746 | (bug) test_giant_class_words is red on main for gas dwarfs at seed 2001 | none | done, PR #6553 (7:26 PM EST 11-14) |
| TEST.747 | (bug) test_references is red on main: two references share an id (R5166 and R5164) | none | done, PR #6553 (7:26 PM EST 11-14) |
| TEST.748 | (bug) test_plain_words is red on main | none | done, PR #6553 (7:26 PM EST 11-14) |
| TEST.749 | (bug) test_galaxy_gen has two red tests on main | none | done, PR #6557 (8:00 PM EST 11-14) |
| TEST.750 | (bug) test_life_help is red on main | none | done, PR #6553 (7:26 PM EST 11-14) |
| TEST.751 | (bug) test_one_seed_gives_one_fingerprint_whatever_the_row_ids takes about 24 minutes on the cloud test machine, over pytest.ini's 900 s limit, so the hang guard ends the run with exit 70 and no traceback | none | done (PR 6863, Lane 15, merged 10:12 AM EST 11-16: the row-id fingerprint test generates two sectors a galaxy, 3 min 39 s under the 900 s limit; the hang guard line reaches the run output, also from xdist workers) |
| TEST.752 | (bug) scripts/earth_analog.py moves only planet.distance per trial, but the air is keyed on formation_distance_au (GEN.1547), so every trial shares one air draw; its baseline is stale | none | done, PR #6568 (8:51 PM EST 11-14) |
| TEST.753 | (bug) tests/data/civilized_pins.json went stale at epoch 150 (pins 432 and 516 no longer hold a civilization), so tests needing two or more civilized systems hunt for new ones for tens of minutes; test_the_pinned_civilized_seeds_still_qualify checks only the first pin | none | done, PR #6586 (10:02 PM EST 11-14) |
| TEST.754 | (bug) test_the_lists_draw_each_bodys_stored_rating[planet-planets] fails on main: its seeded system has no habitable planet | none | done, PR #6611 (2:11 AM EST 11-15) |
| TEST.755 | (bug) test_hand_formatted_units red on main: queue/units.py line 714 and queue/splitter.py format units by hand | none | done, PR #6613 (2:18 AM EST 11-15) |
| TEST.756 | (bug) test_run_record: a stage's finish line says "1487 MB" where the test expects "1.49 GB" | none | done, PR #6613 (2:18 AM EST 11-15) |
| TEST.757 | (bug) test_stage_worker_cap compares two peak_resident memory readings with no slack and fails under gate load | none | done, PR #6636 (4:52 AM EST 11-15) |
| TEST.758 | (bug) test_hand_formatted_units red on main: generation/run_galaxy.py line 1790 formats MB by hand (PERF.270's sector line) | none | done, PRs #6628 and #6630 (4:42 AM EST 11-15) |
| TEST.759 | (bug) test_stages: a failed stage's line says "failed after 4.48 ms" where five tests expect "0 s" | none | done, PR #6637 (4:57 AM EST 11-15) |
| TEST.760 | (bug) test_heartbeat_rules: same_rules_on_the_same_clock expects a 10 minute stall limit where beatjudge now says 5 minutes | none | done, PR #6658 (6:50 AM EST 11-15) |
| TEST.761 | (bug) test_rogue_planet_parity: 4 cases fail on main, private attributes _envelope_helium_y and _tidal_radius_km set on one side only | none | done, PR #6685 (11:15 AM EST 11-15) |
| TEST.762 | (bug) test_mass_conversions::test_no_new_hand_written_mass_conversion fails on main: 18 files over their allowance | none | done, PR #6681 (10:55 AM EST 11-15) |
| TEST.763 | test_work_units galaxy run case takes 21 minutes, so the suite's 900 s limit and hang guard cut it (exit 70) in any combined run | none | done, PR #6667 (9:29 AM EST 11-15) |
| TEST.764 | (bug) test_profile_claim: the queue page log test expects "1,000 MB" where the log now says "1 GB" | none | done, PR #6681 (10:55 AM EST 11-15) |
| TEST.765 | (bug) test_queue_commands::test_a_unit_that_fails_in_a_later_stage_fails_the_run is red on main | none | done, PR #6690 (11:41 AM EST 11-15): OPS.221 holds the run; the test now expects held |
| TEST.766 | (bug) test_step_registry is red on main: an unused step kind db-check | none | done, PR #6694 (12:00 PM EST 11-15) |
| TEST.767 | (bug) test_web_adminregistry is red on main: admin_queue_job and admin_queue_jobs are missing from PAGES or EXEMPT | none | done, PR #6694 (12:00 PM EST 11-15) |
| TEST.768 | (bug) test_constants_completeness is red on main: new constants in galaxy/nebula_*, ice_growth, starlight_aloft, run_galaxy and bright_stars have no registry row, tag or place in the constants module | none | done, PR #6692 (2:43 PM EST 11-15) |
| TEST.769 | (bug) Six test_web_generate system-page tests are red on main | none | done, PR #6728 (3:45 PM EST 11-15) |
| TEST.770 | (bug) test_splitter::test_a_stage_opened_with_a_decision_stores_it_in_its_plan_and_logs_it calls runrecord.read_plan, gone since OPS.216 | none | done, PR #6716 (2:35 PM EST 11-15) |
| TEST.771 | (bug) test_cache_warmup (20 tests) is red on main | none | done, PR #6716 (2:35 PM EST 11-15) |
| TEST.772 | (bug) test_belt_ondemand: a stored belt member made a planet gets no class | none | done, PR #6731 (3:59 PM EST 11-15) |
| TEST.773 | (bug) test_fuzz_cli: two galaxy tests fail in the whole-file run with "RunStopped: the run done before stage 1 was queued" and pass alone (order-dependent) | none | done, PR #6779 (11:17 PM EST 11-15) |
| TEST.774 | (bug) test_plan_outline::test_the_plan_says_where_its_time_went_step_by_step is red on main: the plan's timing table now prints HMS durations (UX.319, Boss rule) and the test still parses plain seconds | done (PR 6873, Lane 14, merged 10:49 AM EST 11-16: test_plan_outline reads the timing table in the clock form UX.319 prints, through a test-local inverse of format_duration_seconds) |
| TEST.775 | (bug) test_interior_heat::test_a_generated_body_has_a_urey_ratio_above_one_only_while_its_mantle_is_still_warming is red on main for seed 2: a 4.5 Earth-mass body with a 3,000 K surface has Urey ratio 0.13 against the test's floor of 0.2 | done (Train 37, PR 6829, merged 6:34 AM EST 11-16; PR 6807) |
| TEST.776 | (bug) test_photochemical_loss fails to collect on main: it reads photochemical_loss.YEAR_S, which PR 6718 removed as unused | done (PR 6839, Lane 14, merged 7:20 AM EST 11-16: the test reads the year from unit_registry) |
| TEST.777 | (bug) test_unit_registry_js::test_no_browser_script_declares_a_unit_factor is red on main: unitladder.js (UX.319 HMS formatter, PR 6764) declares YEAR_SECONDS and the 86400 and 3600 factors instead of reading them from unitregistry.js | done (PR 6839, Lane 14, merged 7:20 AM EST 11-16: unitladder.js reads year, day, hour and minute from unitregistry.js) |
| TEST.778 | (bug) test_haze_in_the_air::test_taking_the_haze_out_of_the_air_warms_the_ground_and_never_cools_it is red on main e22ff539e2 | done (PR 6847, Lane 03, merged 8:37 AM EST 11-16: red since GEN.1754 moved the first hazy body with ground to a 257 K body whose air does not settle; the test now replays from the body own draw state and asserts haze is present, 0.5 K bound untouched) |
| TEST.779 | (bug) test_body_state_fields::test_a_remake_after_an_orbit_change is red on main: the remade body's composition text differs | done (PR 6855, Lane 04, merged 9:31 AM EST 11-16: a belt member at a water share exactly on a level edge grows a trace air and its composition phrase is rewritten from its shares on purpose (GEN.430); the test now checks the phrase against the current shares and allows a change only within 1e-5 of an edge) |
| TEST.780 | (bug) test_mass_boundaries::test_the_generator_rows_read_the_table is red on main: it multiplies by a hard-coded 317.8 while tuning reads constants.JUPITER_MASS_EARTH (317.83) since GEN.1152 | done (PR 6860, Lane 15, merged 9:42 AM EST 11-16: the test reads constants.JUPITER_MASS_EARTH) |
| TEST.781 | (bug) test_api::test_update_and_delete_system gets 410 where it expects 404 after a delete, on main | done (PR 6895, Lane 14, merged 12:48 PM EST 11-16: the API is right, a deleted system is a tombstone that answers 410 Gone since GEN.1141; the stale test now expects 410 and keeps a 404 for an id nobody had) |
| TEST.782 | (bug) test_systems::test_validate_system_belt_overlap_correction_lands_exactly_past_the_belt gets 2.45 where it expects 2.25 on main | done (PR 6911, Lane 06, merged 2:10 PM EST 11-16: the generator is right since GEN.1592, a pushed belt keeps its width and its inner edge lands past the other belt; the test now asserts the inner edge, width and centre) |
| TEST.783 | (bug) test_star_composition_sweep and test_radius_valley_sweep: the filled-galaxy fixture runs past the hang guard (900 s, 1,500 s in gates) on a 4-core box, so the files error instead of testing | done (PRs 6925 and 6932, Lane 16, merged 5:23 and 8:30 PM EST 11-16: the composition sweep, valley sweep and census audit fill with forked workers; composition 1,538 s to 405 s, valley 795 s for 60 systems to 395 s for 120, wholesphere fixture 1,887 s to 642 s. test_census_representation is still 1,996 s for its fixture and is not in the gate lists) |
| TEST.784 | (bug) test_earth_analog::test_the_stored_baseline_is_well_formed_and_its_first_trials_redraw_the_same is red on main: a stored trial redraws hydrology 'brine seep' where the baseline says 'surface ocean' | done (PR 6912, Lane 03, merged 2:16 PM EST 11-16: GEN.1730 moved the first trials on purpose, brine seep to surface ocean; the Earth analog baseline is renewed on main) |
| TEST.785 | (bug) test_envelope_dial::test_at_share_one_no_candidate_keeps_an_envelope_and_the_others_are_not_made_late_cores is red on main: a candidate planet that moved into the ecosphere after the late-core draw keeps its envelope | done (PR 6907, Lane 04, merged 1:53 PM EST 11-16: generation is right, the dial is drawn once in the zone held then and a planet moved later keeps its decision; the test now counts only candidates whose zone did not change) |
| TEST.786 | (bug) Runaway-start test red: a wet body past the runaway limit keeps a surface ocean | done (green on main since GEN.1773, PR 7002) |
| TEST.787 | (bug) Main reds: test_class_after_bands (T for M) and test_gen_node_planets stream test | done (PR 6949, Lane 07, merged 8:23 PM EST 11-16; class_after_bands half moved to GEN.1774) |
| TEST.788 | Slow gate files (test_db_column_round_trip, test_full_matrix, test_order_independence, test_describe, test_tidal_spin) | done (measured by Lane 16, 2026-11-17) |
| TEST.789 | test_secular_exchange_generation fails under load: find the load-order effect | done (PR 7007, 1:49 AM EST 11-17: one test moved the shared systems; it now builds its own) |
| TEST.790 | A controlled greenhouse test: doubled infrared-active gases never lower the greenhouse | done (PR 7019, 2:41 AM EST 11-17; hydrogen-rich airs scoped out, see GEN.1781) |
| TEST.791 | Stale test reds on main (fill order, unit reports, readme, cut neutral, stats) | none | done (PR 7270, Lane 14, merged 8:40 AM EST 11-19: stale tests and README fixed; test_cut_neutral found a real web/warmup bug, a unit slice cached listing windows that depended on the cut, fixed) |
| TEST.792 | Main reds after Train 47: test_page_shell (galaxynebulae.js import) and test_user_agent (gaia_nearby.py not in OUTGOING) | none | done (PR 7237, Lane 16, merged 10:15 PM EST 11-18: galaxynebulae.js import with VERSION_QUERY; gaia_nearby.py listed in OUTGOING) |
| TEST.793 | (bug) test_atmosphere_standin_registry red on row AM104 (constant cell split on more than one dot) | none | done (PR 7261, Lane 02, merged 5:58 AM EST 11-19: the row names saturation.DATA_FILE) |
| TEST.794 | (bug) test_life_standin_registry red: habitability.GAS_ORDER has no row or reason | none | done (PR 7265, Lane 14, merged 8:40 AM EST 11-19) |
| TEST.795 | (bug) Engine-side main reds: hand-formatted units in five engine files, a quiet handler, the removed worker in the help list, the update order test | none | done (PR 7266, Lane 13, merged 7:25 AM EST 11-19) |
| TEST.796 | (bug) Generator-side main reds: four hand mass conversions, TODO codes in shown strings, two quiet handlers | none | done (PR 7269, Lane 14, merged 8:40 AM EST 11-19; output bit-identical on 600k samples) |
| TEST.797 | (bug) test_life_air reds: fixture fluxes fixed for a smaller air; oxygen check by the ledger's share | none | done (PR 7274, Lane 07, merged 9:25 AM EST 11-19) |
| TEST.798 | (bug) test_fuzz_planet_inputs KeyError composition (stale since GEN.1619) | none | done (PR 7276, Lane 14, merged 10:28 AM EST 11-19) |
| TEST.799 | (bug) Ten browser test files miss the sample_ledger_job fixture (OPS.271 side effect) | none | done (PR 7278, Lane 14, merged 10:45 AM EST 11-19) |
| TEST.800 | (bug) Cold and heat adaptation traits read the surface mean instead of the habitat temperature | none | done (PR 7298, Class M levers thread, Train 51, PR 7339, merged 11:26 PM EST 11-20) |
| TEST.801 | (bug) test_habitability_fill hangs: the test's inline pump swallowed a refused control login | none | done (PR 7291, Lane 13, merged 12:50 PM EST 11-19) |
| TEST.802 | (bug) bodymarkers.test.mjs looked for a capital letter that is not a class (all 26 are) | none | done (PR 7285, Lane 05, merged 11:38 AM EST 11-19) |
| TEST.803 | (bug) test_hydrosphere: a saturated halite sea's activity is outside the drawn chloride-brine range | none | done (PR 7289, Lane 07, merged 12:30 PM EST 11-19; radiation sweep gravity unit fixed in Train 50, PR 7293) |
| TEST.804 | (bug) test_stored_outputs: the belt's captured_mass_kg had no home line | none | done (PR 7296, Lane 06, merged 2:00 PM EST 11-19) |
| TEST.805 | (bug) surface_air.setting_of built a local closure that a process pool cannot pickle (test_describe and test_insolation red on main) | none | done (PR 7311, Lane 02, merged 8:42 PM EST 11-19) |
| TEST.806 | (bug) test_class_m_request_dial: a tier with no request share was expected to match science although sparse's other dials move planets | none | done (PR 7310, Lane 14, merged 8:10 PM EST 11-19) |
| TEST.807 | The rich galaxy is built once per machine and shared by the heavy DB tests | none | done (PR 7364, Lane 13, merged 10:13 AM EST 11-21) |
| TEST.808 | (bug) reset.py SIGTERM message over the log line limit | OPS.287 | done (PR 7328, Lane 13, merged 8:25 PM EST 11-20) |
| TEST.809 | (bug) The cosmic dust tests search seeds for a system with an acid cloud | none | done (PR 7330, Lane 07, merged 8:38 PM EST 11-20) |
| TEST.810 | (bug) The scored search sample stopped at six systems short of moons | none | done (PR 7337, Lane 14, merged 10:58 PM EST 11-20) |
| TEST.811 | (bug) hot_cloud_deck.TOLERANCE had no registry row | GEN.1577 | done (PR 7346, Lane 07, merged 2:25 AM EST 11-21; stand-in DA3) |
| TEST.812 | (bug) generate-sectors wrote rogue_planet_interior_layers undeclared | none | done (PR 7359, Lane 07, merged 6:04 AM EST 11-21) |
| TEST.813 | (bug) The promoted belt planet test compared ranks across belts | GEN.1510 | done (PR 7356, Lane 06, merged 5:12 AM EST 11-21) |
| TEST.814 | (bug) Job log durations under a second printed decimals | none | done (PR 7355, Lane 13, merged 5:12 AM EST 11-21) |
| TEST.815 | (bug) The update-pages step test read nine update.sh stages | OPS.286 | done (PR 7358, Lane 13, merged 6:03 AM EST 11-21) |
| TEST.816 | Stand-in section 6.316 joins the stand-in tag sections | none | done (Lane 02, PR 7373, 2026-11-21) |
| TEST.817 | Old-schema fixtures for v272 and v273 | none | done (Lane 13, Train 53, PR 7383, 2026-11-22) |
| TEST.818 | Hypergiant systems keep their bodies in orbital order | GEN.1151 | done (Lane 06, PR 7385, 2026-11-22) |
| TEST.819 | The Earth analog script runs the generator's order and its baseline is renewed | none | done (Lane 06, PR 7389, 2026-11-22) |
| TEST.820 | The Earth analog pins Earth's veneer, mantle and radiogenic heat | GEN.1829 | done (Lane 06, PR 7397, Train 57, 2026-11-22) |
| TEST.821 | test_full_matrix checks trojans against their giant | GEN.1151 | done (Lane 06, PR 7394, 2026-11-22) |
| TEST.822 | Job-engine tests red on main pass again | OPS.247 | open (unassigned, was Lane 13) |
| TEST.823 | The surface-air start-independence sample grows from 12 to 24 seeds | GEN.1493 | done (Lane 06, PR 7409, 2026-11-23; limit unchanged, test joins the gate sample tests) |
| TEST.824 | The fresh-after-CLI galaxy test marks its stamp check as just made after the slow run | none | done (Lane 06, PR 7413, 2026-11-23) |
| TEST.825 | The fresh-after-CLI tests plan a seeded galaxy | TEST.824 | done (Lane 16, PR 7417, 2026-11-23) |
| TEST.826 | The train gate runs both pre-gate set files; the no-TODO-codes guard joins the pre-gate set | none | done (Lane 01, PR 7416, 2026-11-23) |
| TEST.827 | (bug) The statement-timeout log test parsed a float | none | done (PR 7422) |
| TEST.828 | (bug) test_gen_resume band over its limit | none | done (PR 7458) |
| TEST.829 | The radius valley test | none | done (Lane 16, Train 61) |
| TEST.830 | (bug) test_radiation_sweep red on main | none | done (Train 58) |
| TEST.831 | (bug) test_moon_composition over its limit | PERF.289 | open (unassigned, was Lane 06; part 1 PR 7465) |
| TEST.832 | (bug) test_region_order_independence over its limit | PERF.289 | open (unassigned, was Lane 06, waits PERF.289) |
| TEST.833 | (bug) Sector exhaustion and placement fuzz red on main | none | done (PR 7477) |
| TEST.834 | (bug) Mass conversions and browser tables red on main | none | done (PR 7481) |
| TEST.835 | (bug) Browser tests hang and red on main | none | done (PR 7484) |
| TEST.836 | (bug) Controls looks red on main | none | done (PR 7485) |
| TEST.837 | (bug) Light-job time-limit wording | none | done (PR 7486) |
| TEST.838 | (bug) The zone-mix test counted belt members | none | done (PRs 7490, 7509, 7512) |
| TEST.839 | (bug) An order-dependent surface temperature test | none | done (PR 7502) |
| TEST.840 | (bug) The queue page phone accessibility check under load | none | open (unassigned, was Lane 13) |
| TEST.841 | (bug) White-dwarf fallback test under worksteal | none | done (Train 64) |
| TEST.842 | (bug) Giant tilt sweep red on main | none | done (PR 7505) |
| TEST.843 | (bug) 36-sector galaxy test over its limit | none | done (PR 7507) |
| TEST.844 | (bug) Order-dependent map browser tests | MAP.436 | done (PR 7566) |
| TEST.845 | (bug) Warm log test red alone | none | done (PR 7517) |
| TEST.846 | (bug) Cache warm-up follow test race | none | done (PR 7524) |
| TEST.847 | Gate stall watchdog | none | done (PR 7525) |
| TEST.848 | (bug) see PR 7536 | none | done (Lane 15, PR 7536) |
| TEST.849 | (bug) see PR 7527 | none | done (PR 7527) |
| TEST.850 | (bug) see PR 7528 | none | done (PR 7528) |
| TEST.851 | (bug) duplicate | TEST.822 | folded into TEST.822 |
| TEST.852 | Test database sweep of abandoned databases | none | done (PR 7529) |
| TEST.853 | A supported way to force a civilization into a test galaxy | none | open (9.2, Lane 15) |
| TEST.854 | (bug) see PR 7534 | none | done (PR 7534) |
| TEST.855 | (bug) see PR 7543 | none | done (PR 7543) |
| TEST.856 | see PR 7544 | none | done (PR 7544) |
| TEST.857 | (bug) Bubbles KeyError after GEN.392 | GEN.392 | done (Lane 06, PR 7548) |
| TEST.858 | (bug) Close pair stars both at the system center | GEN.640 | done (PR 7550, product fix) |
| TEST.859 | (bug) The calibration fence classifies every Solar System row | none | done (k7 in PR 7560; icy-intact needs no change after Train 66, Lane 15, 2026-11-29) |
| TEST.860 | The spatial position comet test is seeded | TEST.858 | done (Lane 15, PR 7561) |
| TEST.861 | JS test files red when run bare | none | closed (not a bug: wrong runner) |
| TEST.862 | (bug) The air record over its length limit | none | done (PR 7590) |
| TEST.863 | (bug) A belt reached the air history check | none | done (PR 7590) |
| TEST.864 | (bug) The galaxy speed at the Sun pin | GEN.618 | done (PR 7595) |
| TEST.865 | (bug) The life-class migration test met a belt | none | done (PR 7596) |
| TEST.866 | (bug) Two launcher tests fail together | none | done (PR 7606, 2026-11-29) |
| TEST.867 | (bug) test_radiation_sweep class N doubling corner | GEN.1781 | done (PR 7835, Train 74, 2026-12-10) |
| TEST.868 | (bug) test_oddities_wiring red since Train 65 | none | done (PR 7618, 2026-11-30) |
| TEST.869 | (bug) The Earth analog clears rings and oddities | GEN.1923 | done (PR 7624, 2026-11-30) |
| TEST.870 | (bug) Disk size test used binary units | none | done (PR 7631, 2026-11-30) |
| TEST.871 | (bug) models.py lacked migration 0284's indexes | PERF.294 | done (PR 7639, 2026-11-30) |
| TEST.872 | (bug) Region fill test stale after OPS.304 | OPS.304 | done (PR 7640, 2026-11-30) |
| TEST.873 | (bug) Interrupted galaxy run saved no sector | PERF.300 | done (PR 7642, 2026-12-01) |
| TEST.874 | (bug) class_domains import cycle | none | done (PR 7647, 2026-12-01) |
| TEST.875 | (bug) Engine kill launcher windows and abandoned test databases | none | done (PR 7763, 2026-12-10) |
| TEST.876 | (bug) finite_domain takes dicts and complex numbers | none | done (PR 7730, 2026-12-09) |
| TEST.877 | Four low finds of the bug hunt | none | done (merged on main, release note pending) |
| TEST.878 | (bug) Sheet fill audit misses magnetopause_rp | none | open (unassigned, was bug hunt) |
| TEST.879 | Class M census by tier on the Train 71 head | none | done (report, 2026-12-10) |
| TEST.880 | (bug) test_finish_run_generation cases miss 900 s alone | none | open (unassigned, was Lane 14) |
| TEST.881 | (bug) A stray supervisor from a test ended other tests' runs | none | done (PR 7665, 2026-12-02) |
| TEST.882 | (bug) Census sample fixture tests always hit 900 s when picked | none | open (unassigned, was Train Manager) |
| TEST.883 | (bug) Owner settings test expected "10 minutes" | none | done (PR 7661, 2026-12-01) |
| TEST.884 | (bug) Warm-up tests shared one database name | none | done (PR 7662, 2026-12-01) |
| TEST.885 | (bug) test_melt_sulfur's seed no longer drew a lava world | none | done (PR 7835, Train 74, 2026-12-10) |
| TEST.886 | (bug) test_hot_cloud_deck's seeds drew no giant | none | done (PR 7835, Train 74, 2026-12-10) |
| TEST.887 | (bug) The circumbinary light bound comes from the law | none | done (PR 7835, Train 74, 2026-12-10) |
| TEST.888 | Help texts tied to LIFE_SCORE_MAX and the rule file | none | done (PR 7732, 2026-12-09) |
| TEST.889 | (bug) leversliders.js rounds a number with toPrecision | none | open (unassigned, was bug hunt) |
| TEST.890 | (bug) The api51 page test reads AGE_KILL_THRESHOLD | none | done (PR 7703, 2026-12-03) |
| TEST.891 | (bug) test_web_generate's system test takes up to 98 s of 120 | none | open (unassigned, was Lane 14) |
| TEST.892 | (bug) The hostile fuzz galaxy test misses its cap | none | open (unassigned, was Lane 14) |
| TEST.893 | (bug) Abandoned test databases under scripts/test.py | none | closed (duplicate of TEST.875) |
| TEST.894 | (bug) The depmap test's child inherits PLANETGEN_PROGRESS_LOG | none | done (PR 7763, 2026-12-10) |
| TEST.895 | (bug) File-list gates always run the static guards | none | done (PR 7713, 2026-12-04) |
| TEST.896 | (bug) The uncharted star test seeds a galaxy shape | none | done (PR 7672, 2026-12-02) |
| TEST.897 | (bug) The wide binary helper asks for moons | none | done (PR 7688, 2026-12-02) |
| TEST.898 | (bug) The sector page fixture fakes get_containers | none | done (PR 7679, 2026-12-02) |
| TEST.899 | (bug) The inline queue's pump takes one turn at a time | none | done (PR 7682, 2026-12-02) |
| TEST.900 | The spelling guard reads the page scripts and compound words | none | done (PR 7739, 2026-12-09) |
| TEST.901 | (bug) Warm tests under workers | none | closed (not a defect: a concurrent session emptied Redis) |
| TEST.902 | (bug) runstore.py writes "10 s" by hand | none | done (PR 7715, 2026-12-04) |
| TEST.903 | (bug) Hand-written mass conversions in galactic_edge and topup_field | none | done (PR 7685, 2026-12-02) |
| TEST.904 | (bug) test_log_records expects "30 s" | none | closed (not red on main 2026-12-04; fixed elsewhere) |
| TEST.905 | (bug) A belt member page divided by a zero belt mass | none | done (Train 71, PR 7693, 2026-12-02) |
| TEST.906 | (bug) EquilibriumError in test_reproducible_draws | none | closed (false alarm: a 60 s cap; the error is the caught fallback) |
| TEST.907 | (bug) The stiff-moon tide test went vacuous after Train 71 | none | done (Train 73, PR 7721, 2026-12-05) |
| TEST.908 | (bug) Small bodies near B supergiants ask for 23,000 to 49,000 K | none | open (unassigned, was physics review) |
| TEST.909 | (bug) test_item_pages air history chart | none | closed (duplicate of TEST.890) |
| TEST.910 | (bug) test_db_batching counted 199 sector inserts against 80 | none | done (PR 7705, 2026-12-03) |
| TEST.911 | (bug) test_stored_outputs found plan_core_kg with no home | none | done (PR 7704, 2026-12-03) |
| TEST.912 | (bug) Fifteen whole-system tests over their limit alone | none | open (unassigned, was Lane 14) |
| TEST.913 | (bug) The moon ring test builds 60 systems over its limit | none | open (unassigned, was Lane 14) |
| TEST.914 | (bug) test_generation_mix's sample takes 6,366 s against 3,000 | none | open (unassigned, was Lane 14) |
| TEST.915 | (bug) The Trojan and mean-orbit belt columns were NULL in the rich galaxy | none | done (Train 72, PR 7711, 2026-12-04) |
| TEST.916 | (bug) The VY Canis Majoris case in test_examples is not seeded | none | open (unassigned) |
| TEST.917 | (bug) test_work_units galaxy-run test misses its limit | none | open (unassigned, was Lane 14) |
| TEST.918 | (bug) Pregate checks schema.sql's body tables and statement split | none | done (PR 7714, 2026-12-05) |
| TEST.919 | (bug) test_oddities_wiring read the machine's own config.json | none | done (PR 7709, 2026-12-05) |
| TEST.920 | (bug) Three broad excepts in clear_caches, tiles and runstore | none | done (PR 7715, 2026-12-04) |
| TEST.921 | (bug) runstore's upsert used VALUES() in ON DUPLICATE KEY | none | done (PR 7716, 2026-12-04) |
| TEST.922 | (bug) WATER_CRITICAL_K was held as a copy in radiative_convective.py | none | done (PR 7717, 2026-12-04) |
| TEST.923 | (bug) The habitability browser test's fixture has one rated moon | none | done (PR 7783, 2026-12-09) |
| TEST.924 | (bug) Hand mass multiplies in cai_zone.py and db/store.py | none | done (PR 7718, 2026-12-05) |
| TEST.925 | (bug) test_melt_sulfur's hot body reads 0 against 1000 | none | done with TEST.885 (release 8.0.5160, 2026-12-11) |
| TEST.926 | (bug) test_redraw_rates' harness depends on the machine's load | none | open (unassigned) |
| TEST.927 | (bug) Four test_web_browser_fixture_maps reds on main | none | done (PR 7720, 2026-12-05) |
| TEST.928 | (bug) circumbinary_light's close-pair factor falls below one | none | done with TEST.887 (release 8.0.5162, 2026-12-11) |
| TEST.929 | Every load_old_schema(N) in the tests has its fixture file | none | done (PR 7836, 2026-12-10) |
| TEST.930 | (bug) A killed generate command left its run running in worker Redis | none | done (PR 7727, 2026-12-09) |
| TEST.931 | (bug) The SQL tap read a multi-table DELETE as a read | none | done (PR 7733, 2026-12-09) |
| TEST.932 | Function tests of the job engine's small functions | none | open (unassigned, was bug hunt) |
| TEST.933 | Function tests of the job engine's judges | none | open (unassigned, was bug hunt) |
| TEST.934 | (bug) test_commands_touch_only_what_they_declare takes about 29 minutes against 900 s | none | done (PR 7742, 2026-12-09) |
| TEST.935 | (bug) 16 of 310 test names cited in stand-in-values.md do not exist | none | done (PR 7736, 2026-12-16) |
| TEST.936 | (bug) rich_galaxy_cache.key_of hashes comments and templates | none | open (unassigned) |
| TEST.937 | (bug) The site_db build takes 1,140 s against 900 s on a 4-core box | none | open (unassigned) |
| TEST.938 | (bug) test_near builds its galaxy per test from random sectors | none | open (unassigned) |
| TEST.939 | (bug) test_map_black.py is missing from guard_tests.txt | none | done (TODO docs pass PR, 2026-12-09) |
| TEST.940 | (bug) Two test_cache_warmup tests depended on order | none | done (PR 7740, 2026-12-09) |
| TEST.941 | (bug) test_work_units' galaxy run went past 3,840 s; its own 3,600 s limit did not stop it | none | open (unassigned) |
| TEST.942 | (bug) The deploy health wait checks its deadline before it prints | none | done (PR 7780, 2026-12-09) |
| TEST.943 | (bug) The missing job row test checks a code that PR 7415 removed | none | done (PR 7772, 2026-12-09) |
| TEST.944 | (bug) The SQL tap misses parameter locks sent through a cursor | none | open (unassigned, was bug hunt, PR 4) |
| TEST.945 | (bug) test_debug_mode's standalone list names the removed worker module | none | done (PR 7826, 2026-12-10) |
| TEST.946 | (bug) The gate's MySQL watchdog calls a slow-greeting server down at once | none | done (PR 7853, 2026-12-11) |
| TEST.947 | (bug) An in-process CLI run with --quiet leaves the planetgen logger at ERROR | none | done (PR 7834, 2026-12-10) |
| TEST.948 | Tests that call scripts/test.py main() unpatched reap other workers' queue processes | none | done (PR 7791, 2026-12-09) |
| TEST.949 | The pinned galaxy test runs past its cap alone | none | open (unassigned) |
| TEST.950 | Two forced-system tests run past 900 s | none | open (unassigned, was Lane 14) |
| TEST.951 | (bug) test_supervisor builds another start time that matches one run in ten | none | done (PR 7804, 2026-12-10) |
| TEST.952 | pick_tests matches env inside envelope | none | open (unassigned, was Lane 13) |
| TEST.953 | Failure reruns drop the run's pytest options | none | open (unassigned) |
| TEST.954 | test_search_values' helper cuts planets at 300 rows | none | done (PR 7835, Train 74, 2026-12-10) |
| TEST.955 | (bug) The interrupted-run test's first sector cannot land inside its wait | none | done (PR 7816, 2026-12-10) |
| TEST.956 | The thin-air locked planet seed search runs past the 900 s cap | none | open (unassigned) |
| TEST.957 | (bug) With no test Redis a test that runs a real plan writes to the product's Redis | none | open (unassigned, was bug hunt) |
| TEST.958 | (bug) The band table cache imported secrets inside the generation packages | none | done (PR 7819, 2026-12-10) |
| TEST.959 | (bug) The site galaxy fixture of test_web_a11y takes 4,797 s alone | none | open (unassigned) |
| TEST.960 | (bug) test_work_queue's parallel galaxy run goes past its hang guard | none | open (unassigned) |
| TEST.961 | (bug) The moons test's host star is an unseeded random star | none | done (PR 7828, 2026-12-10) |
| TEST.962 | (bug) The guard list misses test_old_schema_fixtures_kept | none | done (PR 7842, 2026-12-10) |
| TEST.963 | (bug) The world-requested redraw baseline is stale | none | open (unassigned) |
| TEST.964 | (bug) redraw_rates.unregistered_kinds misses kinds with no ceiling | none | open (unassigned) |
| TEST.965 | (bug) The hosted full suite does not finish and its slow files are skipped | none | open (unassigned) |
| TEST.966 | (bug) test_deploy_scripts and the linux-update job fail on non-root log folder warnings | none | open (unassigned) |
| TEST.967 | (bug) test_helium_fractionation is red on the hosted runner | none | open (unassigned) |
| TEST.968 | Rerun the 400-system Class M meter and the near-miss table after Trains 75 and 76 | none | open (unassigned) |
| TEST.969 | (bug) test_sweep_atmosphere's temperature rule is red on main | none | open (unassigned) |
| TEST.970 | Measure the air stack: default census and the Abundant meter on the PR 7868 branch | none | open (unassigned, before PR 7868 merges) |
| TEST.971 | Measure PR 7866: default census and a complex-cell count | none | open (unassigned, before PR 7866 merges) |
| TEST.972 | Run the paired lever harness for 400 systems after PR 7868 merges | none | open (unassigned, after PR 7868) |
| TEST.973 | The life baseline before anything in the removal plan moves (phase 2) | none | open (unassigned) |
| TEST.974 | Rebaseline the life stages and the prevalence bands after the removal plan (phase 8) | none | open (unassigned) |
| TEST.975 | Life cycles C8: close, census and rebaseline once at the end | none | open (unassigned) |
| TEST.976 | Long-horizon stability check: the N-body run extended to 1e6 to 1e8 years with moons, belts as sources and a binary's other star (gravity item G1) | none | open (unassigned) |
| TEST.977 | Integrator robustness tests: conservation, step-halving convergence and an eccentric close pass (gravity item G4) | none | open (unassigned) |
| TEST.978 | Gravity same-bits and conservation checks: a cell summary equals the sum of its members, and the force on a test body equals the full-member sum within the opening angle | none | open (unassigned) |
| USR.1.1 | USR.2 |
| USR.1.2 | USR.3 |
| USR.1.3 | USR.4 |
| USR.1.4 | USR.5 |
| USR.1.5 | USR.6 |
| USR.1.6 | USR.7 |
| UX.0.1 | UX.15 |
| UX.0.2 | UX.16 |
| UX.4.1 | UX.17 |
| UX.4.2 | UX.18 |
| VIEW.1.1 | VIEW.2 |
| VIEW.1.2 | VIEW.3 |
| VIEW.1.3 | VIEW.4 |

## Where old numbers are cited

Each citation below resolves to one item by its date.

### CHANGELOG.md

| Release | Text | New ID |
|---|---|---|
| 7.6.0 | "`docs/TODO.md` item 54 tracks the admin Generate page's POSIX-only job" | OPS.4 (written on the PR #115 branch at 20:48Z, where the item was 54; it became 55 on merge) |
| 7.6.1 | "TODO item 45" | GEN.20 |
| 7.9.1 | "TODO item 44" | GEN.19 |
| 7.13.1 | "TODO item 42" | GEN.17 |
| 7.16.1 | "TODO item 43" | GEN.18 |
| 7.18.1 | "TODO items 40 and 41" | GEN.15, GEN.16 |
| 5.46.34, 5.46.35 | describe the 2026-09-24 compaction and first numbering | (no item) |
| 7.49.0 | "Design: docs/design/habitability/population-and-politics.md (TODO 51-54)" | POP.1 to POP.4 |

### Commit and PR titles

| Citation | Date (UTC) | New ID |
|---|---|---|
| "item 1's cube-tile fetching" (commit 5a89ff4) | 2026-09-24 02:02Z | OPS.2 |
| "new item 8", "item 8" (commits 822f0ed, c26685a, 7605b86) | 2026-09-30 16:49Z to 17:59Z | MAP.36 |
| "item 14" (commit 5e3f9d4) | 2026-09-30 16:51Z | UX.10 |
| "TODO item 61" (commit d292b45) | 2026-09-30 20:03Z | UX.12 |
| "Windows jobs item becomes 55" (commit 6851fec) | 2026-09-30 20:48Z | OPS.4 |
| TODO 45 (PR #116) | 2026-09-30 21:29Z | GEN.20 |
| TODO 39b (PR #118), 39c (commit 51b3543, PR #119), 39a (PR #131) | 2026-09-30 21:37Z to 22:54Z | SEC.18, SEC.19, SEC.17 |
| TODO item 1 (PR #122) | 2026-09-30 21:38Z | UX.6 |
| TODO 20, TODO 14 (commits in PR #120) | 2026-09-30 21:40Z, 21:45Z | MAP.41, MAP.35 |
| TODO 34 (PR #121) | 2026-09-30 21:43Z | NAV.2 |
| TODO 44 (PR #123) | 2026-09-30 21:33Z | GEN.19 |
| TODO 55 (commit 2bf3ef3, PR #124) | 2026-09-30 21:43Z | OPS.4 |
| TODO 12 (PR #129), "local item 12" (commit 3d83a1b) | 2026-09-30 21:53Z, 22:18Z | MAP.33 |
| TODO 33 (PR #130) | 2026-09-30 21:47Z | NAV.1 |
| TODO 42 (PR #128) | 2026-09-30 21:39Z | GEN.17 |
| TODO 50 (commit 5d776ce, PR #125) | 2026-09-30 22:15Z | OPS.3 |
| TODO 2, 3, 48 (PR #126) | 2026-09-30 22:42Z | UX.7, UX.8, UX.12 |
| TODO 43 (PR #133) | 2026-09-30 21:43Z | GEN.18 |
| TODO 7 (PR #132) | 2026-09-30 23:07Z | GEN.3 |
| TODO 40, 41 (PR #137) | 2026-09-30 21:48Z | GEN.15, GEN.16 |
| TODO 13 (PR #134) | 2026-09-30 23:21Z | MAP.34 |
| TODO 5 and 6 (PR #136) | 2026-09-30 23:25Z | GEN.1, GEN.2 |
| TODO 28 and 31 (PR #138) | 2026-09-30 23:45Z | GEN.11, GEN.14 |
| TODO 29 (PR #140) | 2026-09-30 23:48Z | GEN.12 |
| TODO 15, 16 (PR #142) | 2026-10-01 00:34Z | MAP.36, MAP.38 |
| TODO 27 (PR #144, commits b2e4da3 and fa7655f, PR #153) | 2026-10-01 01:04Z to 02:35Z | GEN.10 |
| "add TODO 56" (commit e2f6d57) | 2026-10-01 01:19Z | UX.1 |
| items 57-61 (PR #146) | 2026-10-01 01:21Z | ADM.5 to ADM.8, SEC.1 |
| TODO 30 (PR #145) | 2026-10-01 01:29Z | GEN.13 |
| TODO 17 (PR #147) | 2026-10-01 01:48Z | MAP.39 |
| TODO 26 (PR #149, commit 92de010) | 2026-10-01 01:57Z | UX.18 (storage part) |
| items 62-63 (PR #150) | 2026-10-01 01:58Z | UX.2, MAP.3 |
| TODO 24 (PR #151) | 2026-10-01 02:10Z | ADM.3 |
| TODO 35 (PR #152) | 2026-10-01 02:22Z | DB.1 |
| DB.113 | The generate run stops at stage 7 (Scatter the massive stars) on a MySQL deadlock (error 1213) in unit 11, with 15 workers (bug) | none | done, PR #5408 |
| DB.114 | The backfill and sky-charting writes use the same Object ID step as the scatter writers with other writes in the same transaction and have no deadlock retry (follow-up to DB.113) | DB.113 | done, PR #5508 |
| DB.115 | A generation job stage fails with InterfaceError (0, '') after a dropped MySQL connection: find out why MySQL dropped the connection (the masking rollback and the sky-tier retry are fixed) (bug) | none | done, PR #5965 |
| DB.116 | Fictional materials part 4: the galaxy_fiction table and the plan write (the chosen settings are stored with the galaxy at generation time; migration) | GEN.1410 | open |
| DB.117 | Fictional materials part 10: the per-body rare-material table (migration) | GEN.1413 | open |
| DB.118 | Literal-insert path misses a newly added column: 'Column count doesn't match value count' in test_literal_insert (likely a real bug) | none | done, PR #5765 |
| DB.119 | SQL portability: a new VALUES() inside ON DUPLICATE KEY UPDATE and an unquoted reserved word | none | done, PR #5755 |
| DB.120 | The table holding sky_tier_draws is on neither LAYOUTS nor NOT_BODIES in db/point_columns.py | none | done, PR #5755 |
| DB.121 | Running galaxy totals and stored facet counts, updated by deltas in the sector save and delete: one totals row, and counts by sector and facet (class, type, life stage) (audit C9, F7, F9) | none | done, PR #5869 |
| DB.122 | (bug) A planet's collision_count is not stored, so a loaded planet reads 0 (101 planets had 1 or more) and physics/oddities.py (about line 343) loses the collision oddity | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| DB.123 | (bug) A moon's host_eccentricity is not stored, so a loaded moon reads 0.0 (40 moons) and re-solving its air (physics/planets.py about lines 649-650) gives a different temperature | none | done, PR #6445 (11-13) |
| DB.124 | (bug) Belt and comet makeup are not stored: drawn shares, porosity, density and albedo come back empty after load (the words and chondrite group are kept) | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| DB.125 | (bug) star_words of a wide binary pair come back empty after load (db/store.py about line 10089) | none | done, PR #6446 (11-13) |
| DB.126 | legacy/ script that bumps a pre-8.0 database to the 8.0 structure in one step | none | done (PR 7263, Lane 13, merged 7:10 AM EST 11-19, with OPS.177) |
| DB.127 | Hard cut at 8.0: remove the database version migrations and tests for anything before 8.0, and refuse to open a database whose structure is older than 8.0 (pointing to legacy/) | DB.126 | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| DB.128 | One kind-table registry: the twelve hand-written kind-table tuples in store, query, fingerprint and edits become groups of db/kind_tables.KIND_TABLES, and the ten black_holes/neutron_stars special cases become one anchored flag | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| DB.129 | SaveSession dataclass replaces the ten attributes stashed on the database connection during a save | none | done, Train 26 PR #6402 (10:56 PM EST 11-13, epoch 148) |
| DB.130 | system_summary REFRESH_SQL uses the deprecated VALUES() form in ON DUPLICATE KEY UPDATE | none | closed as finding (Fable scan): the VALUES() upserts are a tested choice; the alias form breaks MariaDB (tests/test_sql_portability.py) |
| DB.131 | (bug) New galaxy run fails in Stage 5 (Neighborhood): unit 67 hits IntegrityError 1062, duplicate star_systems.uq_star_systems_uid for a system of sector 75B000100861 | none | done, PR #6758 (9:07 PM EST 11-15) |
| DB.132 | (bug) A planet's forced eccentricity from a resonant chain (oddity_quantities, GEN.1459) is not stored, so a restored planet in a chain that is moved or edited loses the floor settle_orbit keeps | done (Train 39, PR 6909, merged 2:01 PM EST 11-16; item PR 6850, Lane 15, migration 0268) |
| DB.133 | (bug) Stars do not store initial_mass_sol and phase_end_age_gy (bright_stars does), so a restored star has None for both | done (Train 39, PR 6909, merged 2:01 PM EST 11-16; item PR 6850, Lane 15, migration 0268) |
| DB.134 | Extend the DB.101 stored-outputs test to belts, comets, phenomena tables and private attributes that outlive a build | done (PR 6853, Lane 15, merged 9:20 AM EST 11-16: the stored-outputs test covers belts, comets, rogue planets, interstellar comets, asteroid fields, black holes, neutron stars and private attributes; tilt_chaotic stays unstored with its reason) |
| DB.135 | A redraw may lose effect_ledger rows | DB.75b | done (PR 7060, 11-17) |
| DB.136 | (bug) A thrown-out rogue stores its mass class | none | done (Train 72, PR 7711, 2026-12-04) |
| DB.137 | (bug) The Phenomena table lists a rogue giant by body type | none | done (Train 72, PR 7711, 2026-12-04) |
| DB.138 | A system's stored location text | none | open (unassigned) |
| DB.139 | (bug) The store's schema splitter split inside comments | none | done (PR 7714, 2026-12-05) |
| DB.140 | (bug) countcache serves a too-old answer and ignores Redis after local memory | none | open (unassigned, was bug hunt) |
| DB.141 | (bug) stats.bright_star_counts overcounts after deletes | none | open (unassigned, was bug hunt) |
| DB.142 | (bug) A sector delete or regenerate leaves drifted sectors stale | none | done (PR 7777, 2026-12-10) |
| DB.143 | (bug) An orbit refile does not refresh the edited sectors | none | done (PR 7777, 2026-12-10) |
| DB.144 | (bug) replace_star_system_content does not refresh the system summary or sector figures | none | done (PR 7778, 2026-12-10) |
| DB.145 | (bug) parity.reconcile counts a CRC-failing group record as recomputed | none | done (PR 7779, 2026-12-10) |
| DB.146 | (bug) check-db's 'and N more' counts fetched rows | none | open (unassigned, was bug hunt) |
| DB.147 | (bug) Renames keep no former designation | none | open (unassigned, was bug hunt) |
| DB.148 | (bug) update_sector skips _require_unique_name | none | closed (duplicate of API.55, 2026-12-09) |
| DB.149 | (bug) The count cache serves an old count after the last change | none | open (unassigned, was bug hunt) |
| DB.150 | (bug) A count started in a job process leaves a 10-minute claim | none | open (unassigned, was bug hunt) |
| DB.151 | Migration 0132 cannot be rerun after stopping mid-fill | none | open (unassigned, was bug hunt) |
| DB.152 | (bug) Renaming a rogue planet's moon leaves its sector unmarked | none | done (PR 7813, 2026-12-10) |
| DB.153 | Drop the redundant secondary indexes of the phenomenon tables and the prefix duplicates elsewhere (migration only) | none | open (unassigned) |
| DB.154 | Drop the derivable columns of planets, moons and rogue_planets inside the DB.74 core-and-profile split | none | open (unassigned) |
| DB.155 | The cell gravity table: one point-mass record per occupied 0.25 pc cell of unplanned space, in the way of the stored block lights | none | open (unassigned) |
| items 64-69 (PR #154) | 2026-10-01 02:25Z | USR.2 to USR.7 |
| TODO 64-73 (PR #155, commit a18bc46) | 2026-10-01 02:24Z to 02:26Z | drill-down: 64 MAP.28, 65 MAP.29, 66 MAP.16, 67 MAP.20, 68 MAP.21, 69 MAP.22, 70 MAP.23, 71 MAP.24, 72 MAP.25, 73 MAP.27 (note 6) |
| "renumber the drill-down items to 70-79" (PR #156) | 2026-10-01 02:31Z | MAP.28, MAP.29, MAP.16 to MAP.27 |
| TODO 18 (PR #153, commit e9191ad) | 2026-10-01 02:04Z | MAP.40 |
| TODO 32 (PR #157) | 2026-10-01 02:35Z | GEN.6 |
| TODO 56 (PR #159) | 2026-10-01 02:41Z | GEN.22 (uncertain, note 2) |
| items 80-85 (PR #158), 81-82, 83-85, 80 (commits) | 2026-10-01 02:41Z to 02:56Z | DOC.1, DOC.2, DOC.3, VIEW.2 to VIEW.4 |
| "shipped items 33 and 50" (PR #162) | 2026-10-01 03:00Z | NAV.1, OPS.3 (note 4) |
| item 86 (PR #163) | 2026-10-01 03:16Z | PERF.3 |
| items 87-92 (PR #164), 89 (commit fac0da9) | 2026-10-01 03:26Z to 03:49Z | UX.3, PERF.4 to PERF.8 |
| TODO 70, 71 (PR #160) | 2026-10-01 03:58Z | MAP.28, MAP.29 |
| TODO 19 (PR #168) | 2026-10-01 04:16Z | MAP.1 (note 10) |
| TODO 51-54 (commit f352b1e, design doc; commit 084d875, PR #169) | 2026-10-01 04:09Z to 04:37Z | POP.1 to POP.4 |
| TODO 56 (commit 6199719, PR #167) | 2026-10-01 01:52Z | UX.1 (note 2) |
| TODO 26 (commit 76cff6f, PR #167) | 2026-10-01 02:05Z | UX.18 (pages) |
| TODO 36 (commit 5158d7e, PR #167) | 2026-10-01 02:42Z | UX.5 |
| "Delete shipped TODO 49" (commit 9c47d5d, PR #167) | 2026-10-01 04:06Z | MAP.4 (note 3) |
| TODO 25 (commit abd6965, PR #178) | 2026-10-01 04:15Z | UX.17 |
| TODO 37, 38 (PR #170) | 2026-10-01 04:24Z | API.1, API.2 |
| TODO 63 (commit 0889d91, PR #178) | 2026-10-01 04:21Z | MAP.3 |
| TODO 74 (commit 292540d, PR #178) | 2026-10-01 04:24Z | MAP.21 |
| TODO 8 (commit 75448bf, PR #178) | 2026-10-01 04:30Z | PERF.2 |
| TODO 72 (PR #171) | 2026-10-01 04:33Z | MAP.16 |
| TODO 77 (PR #172) | 2026-10-01 04:41Z | MAP.24 |
| item 93 (commit dcbf0fb, PR #175) | 2026-10-01 04:50Z | PERF.9 |
| TODO 79 (PR #176) | 2026-10-01 04:51Z | MAP.27 |
| TODO 73, map side (PR #177) | 2026-10-01 04:57Z | MAP.20 (part) |
| items 94, 95 (commit 907e4e4, PR #175) | 2026-10-01 04:58Z | PERF.10, PERF.11 |
| items 96-99 (merge commit 8767450), TODO 99 (commit 8bac5cb), PR #175 | 2026-10-01 05:15Z | MAP.43, MAP.47, MAP.48, MAP.37 (note 13) |
| item 100 (commit 83f1c98, PR #175) | 2026-10-01 05:22Z | MAP.17 |
| item 101 (commit bb62014, PR #175) | 2026-10-01 05:24Z | MAP.26 |
| items 102, 103 (commit b33b5b1, PR #175) | 2026-10-01 05:27Z | UX.13, UX.14 |

### Docs and code comments

| Where | Text | Date (UTC) | New ID |
|---|---|---|---|
| [navigation-frames.md](../design/orbits/navigation-frames.md) | "TODO items 33 and 34" (first written as "items 28 and 29" at 18:14Z) | 2026-09-30 18:39Z | NAV.1, NAV.2 |
| [interstellar-object-rates.md](../design/systems/interstellar-object-rates.md) | "TODO items 5 (rates) and 6", "TODO item 27" | 2026-09-30 20:27Z | GEN.1, GEN.2, GEN.10 |
| [nebula-and-asteroid-field-classes.md](../design/systems/nebula-and-asteroid-field-classes.md) | "items 27-31", "item 28" ... "item 31" | 2026-09-30 18:39Z | GEN.10 to GEN.14 |
| [galaxy-drilldown-navigation.md](../design/interface/galaxy-drilldown-navigation.md) | "items 64-73", then "items 70-79" and the build-order table; "TODO 19"; "TODO 63" | 2026-10-01 02:24Z, 02:27Z | MAP.16 to MAP.29; MAP.1; MAP.3 |
| Windows and macOS hosting guides | "item 50"; "item 54" | 2026-09-30 20:48Z to 20:50Z | OPS.3; OPS.4 |
| Installer scripts | "See docs/TODO.md item 50" | 2026-09-30 20:43Z | OPS.3 |
| `program_constants.py`, `generate.py` | "TODO item 28", "TODO item 31", "TODO item 27", "docs/TODO.md item 5" | 2026-09-30 18:14Z to 2026-10-01 01:04Z | GEN.11, GEN.14, GEN.10, GEN.1 |
| `utils.py`, `test_distance_format.py` | "docs/TODO.md item 1" | 2026-09-30 18:14Z to 21:38Z | UX.6 |
| `test_web_generate.py` | "docs/TODO.md item 39" | 2026-09-30 21:37Z | SEC.16 (SEC.18) |
| System page code and `test_web_system_phen.py` | "TODO items 2 and 48", "TODO 48" | 2026-09-30 22:42Z | UX.7, UX.12 |
| Galactic motion code and tests | "TODO item 32" | 2026-10-01 02:35Z | GEN.6 |
| `generate.py`, `cometData.py` | "TODO item 27", "TODO item 30" | 2026-10-01 01:04Z, 01:29Z | GEN.10, GEN.13 |
| `test_local_time.py` | "docs/TODO.md item 22" | 2026-10-01 00:07Z | UX.10 |
| `test_star_type_rendering.py` | "TODO 55" | 2026-10-01 00:08Z | MAP.13 (note 5) |
| `test_bright_star_sampling.py` | "TODO items 55 and 56" | 2026-09-30 23:46Z | GEN.21, GEN.22 (note 2) |
| [population-and-politics.md](../design/habitability/population-and-politics.md), `population.py`, `api/population.py`, `_db.py`, `schema.sql`, `program_constants.py`, `generate.py`, `test_population.py`, `docs/reference/database-schema.md` | "TODO 51-54", "TODO items 51-54" | 2026-10-01 04:09Z to 05:28Z | POP.1 to POP.4 |
| `lib/pagecache.py`, `web/__init__.py`, `test_page_cache.py` | "TODO 8" | 2026-10-01 04:30Z | PERF.2 |
| `lib/phenomenonrender.py`, `test_phenomenon_views.py` | "TODO 25" | 2026-10-01 04:15Z | UX.17 |
| `static/style.css` | "TODO 63" | 2026-10-01 04:21Z | MAP.3 |
| `test_web_sector_nav.py` | "TODO 74" | 2026-10-01 04:24Z | MAP.21 |
| `test_web_facilities.py` | "TODO 36" | 2026-10-01 02:42Z | UX.5 |
| UX.283 | Update the single-system generation interface (the individual system generator page) to match everything added since it was last touched | none | done, PRs #5403 and #6061; remaining gaps filed as UX.298 to UX.302 |
| UX.284 | The admin Update page log and the queue run log scroll to the end on load and on live refresh, pausing only when the reader scrolls up | none | done, PR #5485 |
| UX.285 | Settings option weirdness_dial: the oddity dial (default 1, 0 turns all oddities off) in the settings page and file, read through SystemConfig.WEIRDNESS_DIAL | none | done, PR #5688 |
| UX.286 | Sensor view: a dotted line through the middle of a planet, moon or star along its axis of rotation, read from the stored spin axis and axial tilt | none | open |
| UX.287 | Sensor view: magnetic field lines drawn for a planet, moon, star or neutron star from its stored field strength and dipole orientation, when it has a field | none | open |
| UX.294 | Seven JS files format numbers by hand (toLocaleString, toExponential, toPrecision): move them to numberformat.js and unitladder.js | none | done, PR #5755 |
| UX.295 | The class page Conditions line prints raw pascals and kelvins and ignores the visitor's unit setting | none | done, PR #6195 |
| UX.296 | The Wiki panel on object and phenomenon pages, the mark on system tree rows, and the Help menu and footer link | API.46 | open |
| UX.297 | A groundless body (sub-Neptune or gas dwarf) shows its pressure as a reference level, not a surface pressure, on the sheet, the page and the docs | none | done, PR #6005 |
| UX.298 | The single-system generator page cannot ask for a rogue planet or a starless result | UX.283 | done, PR #6140 |
| UX.299 | The single-system generator page has no weirdness dial or oddities control | UX.283 | done, PR #6144 |
| UX.300 | The single-system generator page has no debug-areas choice for the debug log | UX.283 | done, PR #6080 |
| UX.301 | Phone-width and accessibility check of the single-system generator page and its result document | UX.283 | done (measured clean by Lane 06, 2026-11-11) |
| UX.302 | The single-system generator page has no life-class, class-letter or fudge override on its form | UX.283 | done earlier (PR 6244 (class letter or life class on the one-off system page); found in Lane 07's stale sweep, 11-16) |
| UX.303 | Dose rates on the sheets use a unit ladder (nSv/yr to MSv/yr) instead of scientific notation, so "1.32 x 10^4 mSv/yr" reads "13.2 Sv/yr" | none | done, PR #6072 |
| UX.304 | Other rate rows still go scientific or lack a ladder: magnetic field in gauss (uT/mT), flare rates (1/yr), accretion rate (Msun/yr), 1/Gy rates (.4g) | UX.303 | done, PR #6100 |
| UX.305 | (bug) Search facet tooltips for planet classes are empty: db/query.py (about lines 7177 and 7317) reads PLANET_CLASSES[letter]["description"], removed in GEN.1212 | none | open |
| UX.306 | (bug) Class descriptions in physics/data/planet_classes.json break the plain-words guide: two too long, three missing the Oxford comma | none | done, PR #6345 |
| UX.307 | Generate page: the 15 number and length galaxy measures become sliders with a tick box, typed box and sticky Auto mark | none | done, PR 6357, 4:21 PM EST 11-13 |
| UX.308 | Planet mass table: add the Water row (water_mass_fraction) so the shares sum to 100 percent, and relabel Ice as non-water ices | none | done, PR #6372 (Lane 06 gate, 8:00 PM EST 11-13) |
| UX.309 | The V3 sulfur-cloud line (GEN.1425) lists only the gases actually above the floor, not all four | none | done, PR #6372 (8:00 PM EST 11-13) |
| UX.310 | "Longest stay indoors at the best site" is reworded when a site is never livable, instead of showing the whole orbit | none | done, PR #6372 (8:00 PM EST 11-13) |
| UX.311 | The best-site coldest-to-hottest range says it spans the whole orbit, not a day | none | done, PR #6372 (8:00 PM EST 11-13) |
| UX.312 | Fold the web duplicates: the neighbour ladder, two admin checks, shared nebula and remnant text, the life-air series lookup, the 3D map escape helpers and two star validators | none | done, PR #6510 (8:48 PM EST 11-14) |
| UX.313 | (bug) The system page command names its input file like the --output file | none | done, PR #6454 (11:25 PM EST 11-13) |
| UX.314 | (bug) A course inside a system raised NotFoundError and showed the 404 page (system_pages._course_in_system) | none | done, PR #6454 (11:25 PM EST 11-13) |
| UX.315 | Galaxy Generate page measures: a Default checkbox beside each text box (Auto when checked), the slider disabled at the default, help under a ? icon, the title above | UX.307 | done earlier (PR 6420 (Default tick box and help button); found in Lane 07's stale sweep, 11-16) |
| UX.316 | Generate page, all properties: Shape and Rogue planets get an Auto (default) checkbox beside their dropdown (no slider); Galaxy Shape, Neighborhood and the advanced star properties sit under collapsible headers (Neighborhood expanded by default); every property, advanced star scatter options included, has the Auto toggle and the ? help button | UX.315 | done, PR #6441 (9:09 PM EST 11-13) |
| UX.317 | (bug) The New galaxy page looks messy: units wrap inline beside property titles, and box tops and slider bars do not line up across a row (Shape and Rogue planets rows too) | UX.316 | done, PR #6459 (2:14 AM EST 11-14) |
| UX.318 | (bug) Every generation log, progress line, queue page and warning shows rates, durations, sizes and memory through the project's units code: a slow rate reads as time per item ("0.0 per s" becomes seconds per sector), and memory never mixes bytes, MB and GB by hand | none | done, PR #6574 (9:10 PM EST 11-14) |
| UX.319 | (bug) Every time output uses standard hours, minutes and seconds, never decimal hours, minutes or seconds ("1.25 minutes", "3.5 days", "seconds=12.3") | none | done, PR #6764 (9:38 PM EST 11-15) |
| UX.320 | Queue page lists waiting light jobs | OPS.230 | done (PR 7079, 11-17) |
| UX.321 | (bug) A concise mass extinction list | none | done (PR 7492) |
| UX.322 | (bug) The air chart explains itself | none | done (PR 7492) |
| UX.323 | (bug) Empty species and polities pages said the pass had not run | none | done (Lane 14, PR 7546) |
| UX.324 | Population summary line | none | open (9.2, Lane 15) |
| UX.325 | (bug) The Life and air chart key shows markup | none | open (unassigned, was bug hunt) |
| UX.326 | (bug) Field body counts use the shared formatter | none | open (unassigned, was bug hunt) |
| UX.327 | (bug) A gas rogue is drawn as a gas giant | none | open (unassigned, was bug hunt) |
| UX.328 | (bug) The Life and air table has one row per span | none | open (unassigned, was bug hunt) |
| UX.329 | (bug) Page texts never print raw exponents | none | open (unassigned, was bug hunt) |
| UX.330 | (bug) The Location block names the sector | none | open (unassigned, was bug hunt) |
| UX.331 | (bug) A facility in a sector's contents links to its page | none | open (unassigned, was bug hunt) |
| UX.332 | (bug) The Generate page's measure tick sits at its Auto mark | none | open (unassigned, was bug hunt) |
| UX.333 | (bug) Show more focuses the first new row | none | open (unassigned, was bug hunt) |
| UX.334 | (bug) A sector designation has 10 to 14 hex digits | none | done (PR 7732, 2026-12-09) |
| UX.335 | (bug) A system scene overtaken while loading is not failed | none | done (PR 7732, 2026-12-09) |
| UX.336 | (bug) "All shown" tells the listeners once | none | done (PR 7732, 2026-12-09) |
| UX.337 | (bug) The star mix fields total 99.98 | none | open (unassigned, was bug hunt) |
| UX.338 | (bug) Typed commands drop values silently | none | open (unassigned, was bug hunt) |
| UX.339 | (bug) Template find W38 | none | open (unassigned, was bug hunt) |
| UX.340 | (bug) Template find W39a | none | open (unassigned, was bug hunt) |
| UX.341 | (bug) Template find W39b | none | open (unassigned, was bug hunt) |
| UX.342 | (bug) Template find W40 | none | open (unassigned, was bug hunt) |
| UX.343 | (bug) Template find W41, the queue page's #history anchor | none | open (unassigned, was bug hunt) |
| UX.344 | (bug) Template find W42 | none | open (unassigned, was bug hunt) |
| UX.345 | (bug) Template find W45 | none | open (unassigned, was bug hunt) |
| UX.346 | (bug) Template find W48 | none | open (unassigned, was bug hunt) |
| UX.347 | (bug) Template find W49 | none | open (unassigned, was bug hunt) |
| UX.348 | (bug) search_values.value_text prints raw 4g numbers | none | open (unassigned, was bug hunt) |
| UX.349 | (bug) admin/stats flashes its success off-screen | none | open (unassigned, was bug hunt) |
| UX.350 | (bug) The preview card is written non-atomically | none | open (unassigned, was bug hunt) |
| UX.351 | (bug) The list jump box misses rows | none | open (unassigned, was bug hunt) |
| UX.352 | (bug) The References pages mark a star's type, a page number and a suspended hyphen as formulas | none | open (unassigned) |
| UX.353 | (bug) The planet page life summary is a list written as a paragraph | none | open (unassigned) |
| UX.354 | (bug) The life detail legend shows raw HTML as text | none | open (unassigned) |
| UX.355 | (bug) The life history lists are 37 lines of repeated text | none | open (unassigned) |
| UX.356 | Admin option to override the generation lock-out on any section | none | open (unassigned) |
| UX.357 | (bug) The gas giant page prints rows of zero | none | open (unassigned) |
| UX.358 | (bug) Stellar energy received shows the usable share, not the starlight | none | open (unassigned) |
| UX.359 | The job queue sits at the top of the Jobs page, with a better menu | none | open (unassigned) |
| UX.360 | A Machine data page: memory, timings, disk, Linux version, URLs | none | open (unassigned) |
| UX.361 | A DB data page: size, disk left small, space remaining large | none | open (unassigned) |
| UX.362 | A Generated stats page: a big table of every type created | none | open (unassigned) |
| UX.363 | The galaxy map zooms to the generated region at the closest zoom that shows it cleanly | none | open (unassigned) |
| UX.364 | Life cycles C7: a page and API field showing who feeds whom, with real counts | none | open (unassigned) |
| UX.365 | (bug) The class page lists only Class M's sweet spot and never the four alternatives (cold, dry, wet, hot), so a 335 K world reads "100 percent M" while the M page says 275 to 305 K | none | open (unassigned) |
| UX.366 | (bug) "Hours a person can be outside in a day" shows 24 hours as "1 day" on a locked world's terminator belt | none | open (unassigned) |
| UX.367 | (bug) The zone row calls the 1D inner habitable-zone edge "Hot Zone" while a locked world's sea is kept by the locked 3D limit | none | open (unassigned) |
| UX.368 | (bug) The class reference page and the planet page name the hothouse class: its list, its range and which end a body fits on, so M reads as the 275 to 305 K sweet spot | none | open (unassigned) |
| UX.369 | (bug) More contrast between the dots of an asteroid belt and the galaxy background in the 3D system view | none | done (retired in the TODO docs pass of 2026-12-22, PR 7917) |
| UX.370 | (bug) The sensor view paints a world with no solid surface as red ground with a blue limb glow (Elyumion I, a hydrogen and helium envelope at 1,355 K) | none | done (retired in the TODO docs pass of 2026-12-23, PR 7936) |
| UX.371 | (bug) The stage number is shown differently in the header, the run list and the log | none | open (unassigned) |
| UX.372 | (bug) The cloud chemistry row on the planet page reads as jargon and names Venus in its label and evidence tags | none | open (unassigned) |

### Code tags `TODO(<area> #N)`

Tags were renumbered along with the file, so read them by the date of the
commit that wrote them. Only the last row is still in the code.

| Written (UTC) | Tags | New IDs |
|---|---|---|
| 2026-09-30 16:44Z | galaxy-map #3 to #12 | #3 MAP.31, #4 MAP.32, #5 MAP.33, #6 MAP.34, #7 MAP.35, #8 MAP.38, #9 MAP.39, #10 MAP.40, #11 MAP.1, #12 MAP.41 |
| 2026-09-30 16:49Z to 16:58Z | galaxy-map #8 to #13 (#3 to #7 unchanged) | #8 MAP.36, #9 MAP.38, #10 MAP.39, #11 MAP.40, #12 MAP.1, #13 MAP.41 |
| 2026-09-30 18:14Z | galaxy-map #10 to #21 | #10 MAP.31, #11 MAP.32, #12 MAP.33, #13 MAP.34, #14 MAP.35, #15 MAP.36, #16 MAP.38, #17 MAP.39, #18 MAP.40, #19 MAP.1, #20 MAP.41, #21 MAP.42 |
| 2026-09-30 18:14Z | distances #1, system-list #2, site-header #3, search #4, phenomena #5 to #7, sector-map #23, #24, phenomena #25, #26 | UX.6, UX.7, UX.8, UX.9, GEN.1 to GEN.3, ADM.2, ADM.3, UX.17, UX.18 |
| 2026-09-30 18:14Z to 18:39Z | orbits #27, nav #28, nav #29, facilities #30, facilities #31 | GEN.6, NAV.1, NAV.2, DB.1, UX.5 |
| 2026-09-30 18:39Z | phenomena #27 to #31, orbits #32, nav #33, nav #34, facilities #35, facilities #36 | GEN.10 to GEN.14, GEN.6, NAV.1, NAV.2, DB.1, UX.5 |
| 2026-09-30 19:02Z to 20:07Z | security #39 to #52; physics #53 to #58 | SEC.3 to SEC.16; GEN.15 to GEN.20 |
| 2026-09-30 20:01Z to 20:08Z | web-pages #59 to #62 | UX.11, MAP.12, UX.12, MAP.4 |
| 2026-09-30 20:07Z | physics #40 to #45 | GEN.15 to GEN.20 |
| 2026-09-30 20:08Z | web-pages #46 to #49 | UX.11, MAP.12, UX.12, MAP.4 |
| 2026-09-30 20:43Z, 20:48Z | installers #50; windows #54, then #55 | OPS.3; OPS.4 |
| 2026-10-01 00:07Z | sector-map #55 | MAP.13 |
| MAP.402 | Index the uncharted sectors that scattered stars and other objects land in, during the scatter, as was done for rogue planets | none | done, PR #5620 |
| MAP.403 | Sector filter: charted sectors by default, with all sectors or uncharted only, on the Sectors list and in the search information | none | done, PR #5439 |
| MAP.404 | Uncharted sector pages show only what is known to be in the sector and display the sector map | none | done, PR #5406 |
| MAP.405 | The sector gravity page answers 502 on a galaxy that has no shape yet, because the API answers 409 "the galaxy has no shape yet": it should show "not computed yet" (bug) | none | done, PR #5482 |
| MAP.409 | Page error: wheel into a system throws "Cannot read properties of null (reading 'update')" about 60 times and the scene never fades in | none | done (passes on main, single and binary, checked by Lane 11 2026-11-12) |
| MAP.410 | Page error: editing the waypoints throws "Cannot read properties of null (reading 'textContent')" | none | done (passes on main, checked by Lane 11 2026-11-12) |
| MAP.411 | Map browser reds not yet split between page and test: black hole marker not found by hover, no tooltip for the neutron star, nebula group ring missing, close-star choices popup not shown, info card scrolls at short windows, flag drag lands 0.019 off, scale line unchanged after wheel, galaxy_closed | none | done, PR #5737 |
| MAP.412 | (bug) bodylook.member_look: a look record for a belt member | none | done, PR #5954 |
| MAP.413 | (bug) The belt member page draws its body | MAP.412 | done, PR #5958 |
| MAP.414 | (bug) The 3D system view draws the largest members of each belt as lumpy meshes | MAP.412 | done (Train 22 or earlier, 2026-11-11) |
| MAP.415 | Belt draw cap setting and a determinism test | MAP.414 | done (Train 22 or earlier, 2026-11-11) |
| MAP.416 | Census of cloud and haze data by class | none | done (Lane 05 census report, 11-19: reports/map416/map416-cloud-haze-census-2026-11-19.md) |
| MAP.417 | (bug) Opaque-deck worlds paint the cloud or haze deck as the surface | none | dropped, folded into MAP.280 |
| MAP.418 | (bug) Cloud and haze colour come from the dominant condensate or haze material | MAP.416 | done (PR 7280, Lane 05, merged 11:15 AM EST 11-19) |
| MAP.419 | Separate cloud sphere with a day and night terminator, near tier only | none | dropped, folded into MAP.280 |
| MAP.420 | Coloured haze shell and limb, sized from tau_haze | MAP.418 | done (PR 7282, Lane 05, merged 11:22 AM EST 11-19) |
| MAP.421 | Giants get a haze and cloud-deck tint | MAP.418 | done (PR 7283, Lane 05, merged 11:30 AM EST 11-19) |
| MAP.422 | The info panel line says which of cloud and haze were drawn, and from what | MAP.418 | done (PR 7284, Lane 05, merged 11:35 AM EST 11-19) |
| MAP.423 | (bug) Hot-star nebulae (emission, reflection, planetary, remnants) near the Sun and in the outer disk are effectively not drawn on the map | GEN.1267 | done, Train 25 PR 6236, 2:55 AM EST 11-13 |
| MAP.424 | (bug) The Galaxy Map's sector list query (GET /api/galaxy/sectors) hits the 10 s database statement timeout on Boss's server, so /galaxy returns 504 and the cache warm-up fails with QUERY_TIMEOUT | none | done earlier (PR 6055 (sector list counts from the stored-count cache); found in Lane 07's stale sweep, 11-16) |
| MAP.425 | (bug) On the 3D system view the highlighted orbit ring of a moon does not pass through the highlighted moon (the ring is drawn from inclination and node measured in the planet's equator, the moon from a state vector in the star's frame) | none | done, PR #6067 |
| MAP.426 | (bug) After the wheel carries the map from the whole galaxy into a system, the page URL still holds sector=, so test_the_wheel_carries_the_map_from_the_whole_galaxy_into_a_system fails on main | none | done, PR #6190 (the sector= fault; the wheel-in stall folded into TEST.696) |
| MAP.427 | Sector view: the wireframe stays fixed around the current focus sector, and the user moves to a neighbouring sector through a POI icon at the middle of each sector edge | none | done earlier (PR 6342, merged 4:06 AM EST 11-14; found stale by Lane 07, 6:55 AM EST 11-16) |
| MAP.428 | Wide binaries and multiples read as one system in the nav and sector views: a link line or ring around the group and one shared system label | none | done earlier (PR 6342, merged 4:06 AM EST 11-14: systemgroups.js; found stale by Lane 07, 6:55 AM EST 11-16) |
| MAP.429 | (bug) The Galaxy Map at galaxy scale is covered by an even lattice of round brown fuzzy blobs behind the stars: one soft round sprite per grid block holding any nebula, sized to the block's bounding sphere, strength from log10(count) only | none | done, PR #6588 (10:15 PM EST 11-14) |
| MAP.430 | At far zoom the Galaxy Map draws smooth gas and dust lanes from the model gas density (arms, inner disk) instead of one disc per block, handing over to the nebula volume layer as the camera comes in | MAP.429 | done, PR #6593 (11:04 PM EST 11-14) |
| MAP.431 | Map tile cache keyed on stage inputs, not the epoch | OPS.133 | done (PR 7183, Lane 16, merged 1:33 AM EST 11-18) |
| MAP.432 | (bug) The whole-galaxy block prisms pass the 10 kpc part extent: checked by the float32 precision rule instead | none | done (PR 7279, Lane 14, merged 10:50 AM EST 11-19) |
| MAP.433 | The 3D scene draws a trojan region as an arc around the giant's L4 or L5 point, not a ring | GEN.1150 | done (PR 7303, Lane 06, Train 52, PR 7368, merged 11:05 AM EST 11-21) |
| MAP.434 | (bug) The wheel stalled at the zoom floor | none | done (PR 7499) |
| MAP.435 | (bug) The wheel could not enter a neighbour block's star | none | done (PR 7499) |
| MAP.436 | (bug) The resize window test red on main | TEST.844 | done (PR 7566) |
| MAP.437 | (bug) An uncharted cell draws its hosted nebulae | none | open (unassigned, was bug hunt) |
| MAP.438 | (bug) systemview3d.js reads its year from unitregistry.js | none | done (PR 7716, 2026-12-04) |
| MAP.439 | (bug) The mini map strip is black | none | open (unassigned, was bug hunt) |
| MAP.440 | (bug) The 3D system view pans | none | open (unassigned, was bug hunt) |
| MAP.441 | (bug) The 3D system view stops watching for resizes | none | open (unassigned, was bug hunt) |
| MAP.442 | (bug) Two navy surfaces the black guard cannot read | none | done (PR 7732, 2026-12-09) |
| MAP.443 | The gravity map's local field outside generated sectors reads the cell summaries, so uncharted space adds its stars' mass at cell level | none | open (unassigned) |
| Still in the code at 7.40.0 | facilities #36, galaxy-map #19, installers #50 (a test asserting it is gone), phenomena #25, phenomena #26, web-pages #56 | UX.5, MAP.1, OPS.3, UX.17, UX.18, UX.1 |
| Still in the code at 7.58.2 | installers #50 only (the test asserting it is gone); the others left with their items | OPS.3 |

## Notes and ambiguities

1. **2026-09-24, two numberings at once.** From 01:57Z to 02:27Z the
   branch for PR #73 numbered its copy 1 OOM, 2 skeleton sphere, 3 cache,
   4 Measure path, 5 phenomena on the Sector Map, 6 Galaxy Map rework,
   7 and 8 the API items, 9 to 12 Population, while `main` still had the
   first numbering (1 OOM, 2 sphere marker, 3 orbit lines, 4 star glow,
   5 skeleton sphere, 6 cache ...). Both rows are in the table. The only
   citation from that window ("item 1") means OPS.2 in both.
2. **56 for pre-placed bright stars (uncertain).** PR #159 ("TODO 56"),
   its PR text ("TODO 56 and the population-ages item are removed") and
   `test_bright_star_sampling.py` ("TODO items 55 and 56") use 55 and 56
   for the star population work. `docs/TODO.md` never had a 56 for it:
   only 55 ("Use population ages at sector fill") was written there. The
   56 most likely came from the working thread's own plan. It is mapped
   to GEN.22. At the same time, another branch wrote 56 as "Class
   reference pages" (2026-10-01 01:19Z, on `main` from 03:54Z), which is
   UX.1; that branch's commit e2f6d57 ("add TODO 56") means UX.1.
3. **49, System Map names.** Shipped in 7.21.1 (PR #135, deleted at
   2026-10-01 00:07Z), then the item came back in PR #159's merge
   (02:41Z), almost certainly by accident. It was still open in TODO.md
   at 7.40.0. PR #167 deleted it as "shipped in #135" (commit 9c47d5d,
   on `main` at 2026-10-01 04:37Z), so MAP.4 is recorded as done in
   7.21.1.
4. **33 and 50 came back.** NAV.1 (33) shipped in 7.14.0 and OPS.3 (50)
   in 7.16.0, but stale merges in PR #157 (33) and PR #159 (50) put the
   items back, and PR #162 removed them again at 2026-10-01 03:00Z.
   Citations of 33 and 50 between 22:51Z on 2026-09-30 and 03:00Z on
   2026-10-01 still mean NAV.1 and OPS.3.
5. **55, three items.** 55 meant OPS.4 (Windows jobs, 2026-09-30 20:48Z
   to 22:14Z), then on 2026-10-01 both MAP.13 (star dots, from PR #135
   at 00:07Z until PR #143 at 01:00Z) and GEN.21 (population ages, from
   PR #141 at 00:13Z until PR #159 at 02:41Z). Between 00:13Z and 01:00Z
   `main` had two items numbered 55. Tell them apart by content: star
   dots or rendering means MAP.13; star population, ages or S7 means
   GEN.21. Earlier, during the security numbering (19:02Z to 20:07Z),
   55 was GEN.17.
6. **64 to 73 collision.** PR #154 put user accounts at 64 to 69 at
   02:25Z; PR #155 put the drill-down at 64 to 73 at 02:26Z, so `main`
   briefly had two 64s to 69s. PR #156 moved the drill-down to 70 to 79
   at 02:31Z. "64-73" in PR #155's title and in the design doc's first
   version means the drill-down; "64-69" in PR #154 means user accounts.
7. **The security numbering (2026-09-30 19:02Z to 20:23Z on `main`).**
   For about an hour, 39 to 51 were individual security findings, 52 was
   Hardening, 53 to 58 the generation bugs and 59 to 62 (then 63 to 66)
   Population. PR #112 fixed the findings and renumbered. Each finding
   has its own ID under SEC.2 so a citation from that hour still
   resolves; none is known outside the code tags.
8. **39a, 39b, 39c.** These letters were never in TODO.md. They are the
   three parts of item 39 (Hardening) as named in commit and PR titles:
   a = per-username login backoff, b = upper bounds on admin generation
   inputs, c = hashed lock file. The fourth part, HSTS, shipped with the
   security fixes in 7.5.0.
9. **2026-09-30 18:14Z to 18:39Z.** A numbering seen only on the branch
   for PR #109 (commit 885a21c), replaced 25 minutes later before it
   merged. In it, 27 was the correlative update, 28 courses, 29 warp
   speeds, 30 starbases, 31 facilities on the web, 32 and 33 the API
   items, 34 to 37 Population. Code tags and one design doc were written
   with these numbers.
10. **After the first snapshot (7.40.0).** PR #168 (04:16Z) finished
   TODO 19 (MAP.1), and PR #167 (04:37Z) finished 56 (UX.1), 26
   (UX.18) and 36 (UX.5) and deleted 49 (MAP.4). Both are now recorded
   as done.
11. **Item 4 and item 24 shipped in two parts.** UX.9 (tag search) was
   done by 7.22.1 and 7.29.0; ADM.3 (Generate buttons) by 7.27.0 for the
   Sector Map and 7.34.0 for the Galaxy Map, after its title changed to
   "Generate buttons on the Galaxy Map's unfilled sectors".
12. **The Galaxy Map rework (MAP.5).** The 2026-09-24 item "Rework the
   Galaxy Map" was not finished as such: on 2026-09-30 it was replaced by
   the Galaxy Map plan (MAP.31 to MAP.42, and MAP.1 for the
   follow-ups), so those are its subitems.

13. **93 to 103 (2026-10-01 04:50Z to 05:27Z).** All written on the
   PR #175 branch and merged to `main` at 05:27Z. 96 to 99 came in a
   merge commit (8767450, "Merge main; add Galaxy Map bugs"), not a
   plain commit, so `git log -S` on the item text misses them. They
   were never renumbered.
14. **73 is half done.** PR #177 ("TODO 73, map side") shipped the
   map's Generate buttons and the light-year radius dialog (7.53.0);
   the item stays open in TODO.md for Generate this layer or slab. A
   citation of 73 after 04:57Z means the remaining part.
15. **Population after 7.40.0.** 51 to 54 left TODO.md with PR #169
   (04:37Z), replaced by an unnumbered "Population and Politics" note
   that lists the pages (POP.5) and a Galaxy Map territory overlay as
   still open. The overlay shipped in 7.54.0 (PR #179) and is POP.6,
   but TODO.md at 7.58.2 still lists it as open. The pass became
   optional and off by default in 7.58.2 (PR #180). The Plan section
   of TODO.md also still says "Extend the cache (8)" though 8 shipped
   in 7.56.0.

## Notes for the renumbering run

New IDs created here for finished items, recorded here as taken (they
never appear in TODO.md, since finished items are deleted):

- New parents: MAP.5 (Galaxy Map rework, with MAP.31 to MAP.42),
  SEC.2 (security audit findings, with SEC.3 to SEC.16 and
  SEC.17 to SEC.19), GEN.4 (nebulae, remnants and asteroid
  fields, GEN.10 to GEN.14), GEN.5 (known generation bugs, GEN.15 to
  GEN.20), GEN.7 (star population and bright stars, GEN.21, GEN.22).
- Subitems under an open parent: MAP.28 (nested ladder geometry) and
  MAP.29 (stage contents API), the first two drill-down pieces. In the
  tree IDs they were MAP.2.9 and MAP.2.10, numbered after the open
  drill-down items that already had MAP.2.1 to MAP.2.8.
- Single items: UX.6 to UX.12, MAP.6 to MAP.13, GEN.1 to GEN.3, GEN.6,
  NAV.1, NAV.2, DB.1, ADM.2, ADM.3, OPS.2 to OPS.4.
- Added in the 7.58.2 update: MAP.14 (bright stars on the Galaxy Map,
  done, never numbered) as the parent of bugs MAP.47 and MAP.48;
  POP.5 (population pages, open) and POP.6 (territories overlay, done),
  both unnumbered in TODO.md; and bug subitems under finished items
  (MAP.17, MAP.37, MAP.43) and under an open one (MAP.26).
- Added in the renumbering run (after `main` at 05:54Z, PR #188): 104
  to 108 became MAP.45 and MAP.46 (bugs under the finished MAP.11),
  UX.15 (a bug with no open item it breaks), GEN.8 and MAP.15; OPS.1
  took item 80's version-scheme questions; DOC.1 to DOC.3 (80 to 82)
  finished in the docs-refresh PR; MAP.20 (73), MAP.25 (78) and POP.5
  finished after 7.58.2. Then 109 to 111 (after `main` at 05:56Z,
  PR #187) became MAP.30 (under the finished MAP.3), MAP.44 and
  MAP.18 (bugs).
- Added after the renumbering: UX.16 (bug, button spacing); MAP.19
  (bug, big wedge picks), GEN.9 (multiple galaxies plan) and ADM.4
  (collapsible Generate page sections).
- Added in the bugs-and-security plan (after PR #192): SEC.20 to SEC.27
  (login logging, the per-username backoff in the control database, a
  trusted-device cookie, the `/account` password-guessing bug, a password
  blocklist, hashing cost, two-factor sign-in and a fail2ban recipe),
  then MAP.49 (bug, planet orbits drawn inside an asteroid belt) and
  MAP.50 (bug, names running off the edge of the map), then UX.19,
  UX.20 and ADM.9 (bugs: belt rows, scientific notation, the facility
  form), then SEC.28 (the always-on log; SEC.20 moved under it).
- Flat IDs (after PR #190): every dotted ID above was replaced by the
  next number in its category (see "Tree IDs to flat IDs"). A bug with no
  open item it breaks is now a top-level "(bug)" item (UX.15, UX.16)
  instead of a child of a `.0` item.
- The next free IDs are in "Next free IDs" at the top of this document.
- Finished bugs got their own IDs (for example GEN.15 to GEN.20, MAP.6
  to MAP.9) so they can be cited.
- Notes 3 and 10 are settled: MAP.4 and MAP.1 are done. TODO.md's
  stale Population and Plan text (note 15) was rewritten with the IDs.
