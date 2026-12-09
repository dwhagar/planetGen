**Headline:** The address bar, the system scene, the All shown button, the map's black and the adjusted course are fixed, and the life help texts read the code.

### Fixed
- UX.334: the address bar takes only 10 to 14 hex digits as a sector designation (it took 7 to 14, so a name like "Bead" or a 7 to 9 digit catalog number got "There is no sector ...").
- UX.335: a system scene whose load another open overtook is no longer marked failed for good (its fade-in as the camera comes near no longer stops for the rest of the page's life); `openSystem` answers `undefined` for an overtaken open and `null` for no data, and the branch forgets the system's own load, not the sector scene.
- UX.336: "All shown" tells the listeners once for a layer that was hidden or forward, and not at all for one already shown.
- MAP.442: the mini map's square and the height strip are the map's black, not navies of their own (`0x05070d`, `rgba(8,12,28,...)`); the mini map strip's CSS background (`#05070d`, which the black guard already found red on main) is `var(--map-bg)`; the guard now reads every script of the site for the three spellings.
- API.57: `apiclient.get_population_status` asks `GET /api/population` only; the working-out from the species and polity lists on a 404 (a shim for a server without the endpoint) is gone.
- API.58: the adjusted course of `GET /api/nav` (whole, per hop and per leg) speaks printed IDs for the objects it goes round and through (`avoided`, `ignored_below_resolution`, `names`, `waypoints[].ref`, `passed_through[]`), as every other answer does.
- TEST.888: the life help pages and the habitability reference say the score top (`tuning.LIFE_SCORE_MAX`) and the number of life classes (`life_classes.CLASSES`) from the code, and a test holds them.

generation-affects: none
generation-output: unchanged
