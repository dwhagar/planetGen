# Version 8.3: The moving galaxy

Rebuilt on 2026-10-16 as a version map (Boss, 1:07 PM EDT: one version per headline, phases inside a version, blockers one phase earlier).
[docs/TODO.md](../../TODO.md) is the master file: it holds each item's full text, and its "Plan: versions" section indexes every version.
This file gives the version's goal, its phases and each phase's build threads with every item's prerequisites in order. A phase holds independent threads: an item's blockers sit in the same thread (earlier in the list) or in an earlier phase. Where the two disagree, TODO.md wins; when an item ships, it leaves TODO.md and its row here is deleted in the same PR (the progress ledger keeps its version). Research notes and judgment calls are in [notes.md](../notes.md); the headlines and the ideas not yet filed are in [release-roadmap.md](../release-roadmap.md).

Version: 8.3

Status: paused until 8.1 is complete (Boss, 7:44 PM EDT 2026-10-22: the five cores work 8.1 only; nothing in this version is started or owned until then, except the gates already running for UX.140, UX.128 and NAV.17).

## Goal

Replanned on 2026-12-23 (Boss, 1:06 AM EST 12-23, replan card answers: card 6, keep it small): the engine itself is 8.1 (bundles B9 to B12), so this version is **The moving galaxy, shown**: the maps and admin pages that show what the update moved and recorded (DB.57, GEN.1293, MAP.216, MAP.193, MAP.235, MAP.307, UX.132). OPS.16 and OPS.17 moved to 8.9 beside the nightly backup, GEN.111 to 8.1, VIEW.46 to 8.2 beside GEN.1292, and the population and resource items (POP.30, POP.31, GEN.799, MAP.312, API.50) to 8.4. The bundles are C8 to C10 in [8-2-onward-bundles-2026-12-23.md](../8-2-onward-bundles-2026-12-23.md).

The orbital update (GEN.105): every object moves on its orbit each day with n-body influence, collisions and ejections, built on one point-in-space object for every kind of object, with the gravity field evaluator, the Quantity class, long steps, events and the nightly run. The orbital motion update (four steps, forks F1 to F5) is approved to build (Boss, card taps of 2026-10-18, 5:30 to 5:33 PM EDT, as the coordinator reported them); the rest of the version is as proposed by the TODO thread.

## Phase 1: Positions and the nightly run

Every object as one SpatialPosition3D, the nightly schedule and the movement layers on the maps.

### Positions as one object

| ID | Item | Needs | Note |
|---|---|---|---|
| MAP.307 | Stations and facilities become points of interest: interest reasons for the map mark and its menu filter |  |  |

### Movement on the maps

| ID | Item | Needs | Note |
|---|---|---|---|
| MAP.193 | Show every object's axis of rotation, direction of rotation and axial tilt |  |  |
| MAP.235 | Superbubbles as a registered Galaxy Map layer: a toggle, a hover name and radius, and a key row |  | Split from the Galaxy Map key item. |

### Console look: buttons, form fields and tables

| ID | Item | Needs | Note |
|---|---|---|---|
| UX.132 | Console look for buttons, form fields and tables, by tokens only | UX.131 | Split from UX.43. |

## Phase 2: The update itself

N-body influence, collisions, encounters and the Quantity class.

## Phase 3: Events, long steps and the evaluator

The event records, the long-step rules and the gravity field evaluator the courses reuse.

Release gate (standing, Boss, 2026-10-21, 5:10 PM EDT): this version is not stamped until SEC.33 (the full security code audit) and TEST.261 (the full bug hunt audit) each have a dated report for it and no finding they mark blocking is open. Both are standing items: they stay open and are re-run for every major or minor version change (required whenever the major or minor version changes (8.1, 8.2 and on to 9.0 and 10.0), never for build numbers).

### Events and ejections

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.1293 | The orbital update runs registered steps: another domain (population, politics, trade) registers a step that receives the galaxy time step dt and a named draw stream, and the run calls them in a fixed order | GEN.105 |  |

### What moved in the last update

| ID | Item | Needs | Note |
|---|---|---|---|
| DB.57 | The update records what it moved: a replace-each-run table of previous and new positions | GEN.212 | Split from MAP.192. Lane 11 owns migrations. |
| MAP.216 | Admin page of the objects that moved in the last update, with the movement vector and a map ghost of the old position | DB.57 | Split from MAP.192. |
