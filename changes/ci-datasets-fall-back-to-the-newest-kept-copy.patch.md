**Headline:** The CI jobs start from the newest kept copy of the datasets when the exact one is gone, so a down data host no longer fails the run.

### Fixed
- **Two full runs (12-24) were cancelled in their first job**: a change to the datasets code changed the cache key, the cold fetch asked warwick.ac.uk and mist.science, both timed out for six rounds, and the math check hit its 30 minute limit, which skipped every other job. The datasets cache now has `restore-keys: datasets-v1-`, so the newest earlier copy is restored and the fetch (which keeps every file it has) only asks for what is new.

**Generation affects:**
- nothing (CI workflow only).
