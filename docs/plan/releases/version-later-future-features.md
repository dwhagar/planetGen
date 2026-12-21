# Version later: Future features (not scheduled)

Rebuilt on 2026-10-16 as a version map (Boss, 1:07 PM EDT: one version per headline, phases inside a version, blockers one phase earlier).
[docs/TODO.md](../../TODO.md) is the master file: it holds each item's full text, and its "Plan: versions" section indexes every version.
This file gives the version's goal, its phases and each phase's build threads with every item's prerequisites in order. A phase holds independent threads: an item's blockers sit in the same thread (earlier in the list) or in an earlier phase. Where the two disagree, TODO.md wins; when an item ships, it leaves TODO.md and its row here is deleted in the same PR (the progress ledger keeps its version). Research notes and judgment calls are in [notes.md](../notes.md); the headlines and the ideas not yet filed are in [release-roadmap.md](../release-roadmap.md).

Version: later

Status: paused until 8.1 is complete (Boss, 7:44 PM EDT 2026-10-22: the five cores work 8.1 only; nothing in this version is started or owned until then, except the gates already running for UX.140, UX.128 and NAV.17).

## Goal

Features that belong to no version yet, noted as possible future work: more than one galaxy in the database and the intergalactic frame (Boss, 2026-10-16: a possible future feature, not a headline).

## Phase 1: Multiple galaxies

Neighbour galaxies, more than one galaxy in the database and the intergalactic frame.

### Multiple galaxies

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.157 | The `neighbor_galaxies` table drawn from the seed (the real Local Group list is a test reference only, no shipped content) |  | Research: stage 1 of GEN.9. |
| GEN.1292 | The central molecular zone as a gas ring in the dust model: the ring of galaxy.core_gas (GEN.282) adds its extinction toward the galactic centre (later) | VIEW.46 |  |
| UX.282 | Named View presets (Simple, Habitable worlds, Civilizations) as a small drop-down at the top of the View menu | UX.281 |  |
| MAP.145 | A sky and Galaxy Map drawing rule for neighbour galaxies | GEN.157 | Research. |
| MAP.374 | Later: a brightness-versus-temperature chart (Hertzsprung-Russell style) linked to the Galaxy Map by selection |  | Later; no lane. |
| UX.260 | Later: an all-sky 'sky from this star' page: the whole sky seen from a chosen star, as a map of the celestial sphere |  | Later; no lane. |
| NAV.57 | The Intergalactic Frame in navigation-frames.md and `navigation.py` | GEN.157 | Research: stage 2 of GEN.9. |

## Phase 2: Waiting on other projects

Small clean-ups that wait for an upstream release; none is part of a version's build.

### Optional unit edge arithmetic

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.588 | Optional: operator arithmetic on Quantity for the edges (mass divided by volume gives a density), unscheduled |  | Optional; Boss chose R1 option 1, so nothing waits on it. |

### Paging audit

The leftover offset-paged queries, checked one by one; nothing in 8.1 waits on it.

| ID | Item | Needs | Note |
|---|---|---|---|

### Upstream follow-ups

| ID | Item | Needs | Note |
|---|---|---|---|
| TEST.222 | Remove the NumPy 2.5 deprecation filter around the skimage marching-cubes call once scikit-image stops raising it |  | Waits on a scikit-image release. Lane 15 found it. |

## Phase 3: Speed-ups that change generated values

Boss, 12:27 PM EDT 2026-10-23 (cards): not in 8.1; each needs a generator epoch and Boss's word before it starts.

### Value-changing speed-ups

| ID | Item | Needs | Note |
|---|---|---|---|
| PERF.162 | Member-tree drawing is 53 percent of a band unit, and speeding it changes values, so it needs a generator epoch and Boss's word |  | Boss: not in 8.1 (12:27 PM EDT 2026-10-23). |
| PERF.166 | The mean-system-mass lookup bisects per age (0.2 ms each); a faster form changes the last bits and needs an epoch and Boss's word (bug) |  | Boss: leave it (12:27 PM EDT 2026-10-23); build only if a measurement after PERF.165 says it is worth an epoch. |
| NAV.71 | Schematic route map part 7: many routes as lines through hubs (trade routes), with the octilinear look (layout L3) | POP.33, POP.34, DB.105 |  |
| USR.23 | Email notices: a request was submitted, decided or sent back | USR.17, USR.3 |  |
| USR.9 | `seo.privacy_note` text, "download my data" and "delete my account" on the account page | USR.7, USR.26 | Research suggestion; not requested. |

## Phase 4: After the wiki link

Features that wait for 9.1 (the wiki link, held until spakr has its public API).

### Account sync

| ID | Item | Needs | Note |
|---|---|---|---|
| USR.32 | Optional account sync between PlanetGen and the wiki site (spakr): one sign-in for both, as a later feature | SEC.47, USR.28 | Boss, 7:08 PM EST on 2026-11-08: separate accounts in 9.1, the sync later. Design note first. |

### Cluster dynamics (added 2026-12-21)

| ID | Item | Needs | Note |
|---|---|---|---|
| GEN.2171 | Cluster dynamics: design only, many stars bound together as an N-body system (engine item C7) | GEN.2159 | Multi-star orbit plan, section 11 (12-21). |
