**Headline:** A scatter unit no longer works out the share of bright stars of each band of its stage for itself: the first process keeps it and the others read it, which saves 2 to 19 seconds a unit.

### Fixed
- OPS.370: `star_population._bright_fraction` (the share of a population's living stars at least as bright as a threshold, born in a mass range) was worked out in every process by `_fraction_terms` and the bright measure of each cell's stars: 45 s for three passes on the 4,699-component galaxy, in each unit that asked, because a unit is forked from a template that holds only the floor's tables (OPS.369 measured it after the per-worker hook that built them was found unused). It is now kept across processes with the sampling tables (`band_table_cache.kept`, kind `fraction`): one process works it out, the others read it. The number is kept as the shortest text that reads back as the same float, so what a unit reads is exactly what it would have worked out; the new test compares them and checks that a second process works nothing out.
- Reuse: `band_table_cache.kept` and its lock, unchanged.
- One-time effect: `generation/star_population.py` is one of the files that key the kept star tables (`band_table_cache.INPUT_FILES`), so the first run after this update builds the tables again, as after any change to it.

generation-affects: none
generation-output: unchanged
