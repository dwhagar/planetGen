**Headline:** The Galaxy Map's class marker list and the browser accessibility screenshots match the current classes and page lengths.

### Fixed
- **The Galaxy Map's World classes menu listed 26 class markers; there are 22 planet classes.** `PLANET_CLASS_LETTERS` in `galaxymarkers.js` now holds the letters of `tuning.PLANET_CLASSES` (H, O, P and R were folded into M, GEN.2084), so no marker offers a class that no planet has (`test_galaxy_map_class_markers_are_off_until_chosen...`).
- **The accessibility test failed on the two longest reference pages** (`references_papers_page`, `references_stand_ins`): Chromium cannot take a page picture taller than 16,384 px. The picture is only kept for people to look at, so a page that long now gets its top screen; every check on the page still runs.

**Generation affects:**
- nothing (map page and test only).
