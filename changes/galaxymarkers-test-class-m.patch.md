**Headline:** The full-suite shards now load the shared test galaxy instead of timing out on a rebuild, and the class marker unit test uses class M.

### Fixed
- **test_js_unit (full run 12-24)**: the planet class marker test asked for the marker of class O, which has not existed since GEN.2084. It now uses class M.
- **The 32 shards of the full run (12-24) did not find the shared test galaxy**: they set `PLANETGEN_WORKERS=1`, the job that builds the galaxy sets none, and the dump's key counted it as a generator setting, so about 60 galaxy tests each tried a 1h45m build under their 25 minute limit and timed out. The number of workers is now left out of the key.

**Generation affects:**
- nothing (test only).
