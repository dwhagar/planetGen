**Headline:** The big-galaxy query budget now covers the nebula reads, and two of them no longer read a whole table for one tile.

### Added
- **The nebula reads are in the big-galaxy budget test (TEST.135).** The field table's clouds, the stored clouds, the scattered planetary nebulae, the joined list of the three tables and the stored cover of the top level and of one block are each held to 1,000 rows on a galaxy of 2,000,000 systems. The test's galaxy now also holds the nebulae (20,000 field clouds, 2,000 stored nebulae, 100,000 scattered planetary nebulae, their block aggregates) and the running system and star totals a built galaxy keeps.

### Fixed
- **Nodes of the Galaxy Map no longer read every nebula and every remnant for their margin (PERF.294).** `galaxy_clouds_in_box` found the widest radius by reading the whole `nebulae` and `supernova_remnants` tables on every request; an index on `radius_ly` (migration 0284) makes it one row.
- **A sparse tile no longer reads the whole scatter table for its planetary nebulae (PERF.295).** A box up to 700 pc of reach is now read through the cell key, as the field clouds are; a wider box keeps the id-ordered read, which stops early where the rows are many. No stored value changes.

generation-output: unchanged
generation-affects: none
