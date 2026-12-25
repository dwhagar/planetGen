**Headline:** The full-suite shards now find their test galaxy: the warm-up job builds it as well as the browser job's.

### Fixed
- **The shards of the full run (12-25) found no shared test galaxy and timed out rebuilding it**: there are two galaxies (the browser job's tests build their own, every other file takes one through the `rich_galaxy` fixture) and the job that builds them in advance made only the first. It now builds both side by side, with a small test file for the second (`test_rich_galaxy_warmup.py`).

**Generation affects:**
- nothing (CI and test support only).
