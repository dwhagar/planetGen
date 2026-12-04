**Headline:** A system's stored location text is gone: the sector's name and the stored nearest systems are read with the system, and the system page's breadcrumb names the sector by its current name.

### Changed
- `star_systems.location` ("Sector -- nearest: A (4.2 ly), ...", DB.138) is dropped (migration 0287, a placeholder number). It was a copy of the sector's name and of the `nearest_systems` rows, written once at save and rewritten after a galactic motion, and it went stale when a neighbor got a name suffix or a sector or system was renamed. Every page and the API now read the sector's own name and the stored nearest systems; saving a sector no longer works out the neighbors of every system for it, and a galactic motion run loses its Locations step.
- The API is version 15: `GET /api/sectors/<id>` systems have no `location` (they keep `nearest`), and `GET /api/systems/<id>` has no `location` and no `sector_siblings` (it only served to link the names in `location`) and gains `sector_name`.

### Fixed
- UX.330: the system page's breadcrumb took the sector's name out of the stored text and fell back to "Sector"; it now shows the sector's current name, and so does the Location row.

generation-affects: none
api-version: changed
