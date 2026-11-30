**Headline:** The whole-map tile build projects its size from what a sample of each level really takes, caps itself at half the drive, and sweeps what an earlier killed build left; `update.sh` now wipes the generated caches before it starts.

### Fixed
- OPS.325: the whole-map build charged every node 45 to 110 KB and refused Boss's galaxy with "projected at 798 GB (17,733,841 nodes)... 21.5 GB is free", while the live cache of the same galaxy held 299,454 files in 64.7 MB (about 216 bytes a file). It now builds 16 nodes spread over each level first, measures them on disk and projects each level at 1.5 times what its sample took (never more than the old figures, which stay for a level with no sample); the sample stays in the build.
- OPS.328: the nodes built ahead are outside the cache's budget, so their only bound was that projection. A projection over half the cache's drive now refuses the build (`--force` still builds), saying the figures.
- OPS.326: the staging folder (`.build`) of a build nobody continued for 7 days, a `.old-*` folder a killed swap left (after 10 minutes), and the cache folder of a database that no longer exists are removed when the next whole-map build starts, and each removal is a line of the build.

### Added
- OPS.329: `update.sh` runs `planetgen.cli.clear_caches` under the update's guard, before anything is migrated or built: it empties the map's node cache folder (nodes, skies, staging and leftover folders), the band tables, and the Redis keys `planetgen:page:*`, `planetgen:warmed:*` and `planetgen:estimate:*` (cached page answers, warm-up records, estimates). It never touches the raw datasets, numba's compiled code, the queue, the jobs, the locks or the sessions, and it follows no link. The update's warm-up fills the caches again, and the update's closing summary says how much was wiped. `python3 -m planetgen.cli.clear_caches --dry-run` says what it would remove.

generation-output: unchanged
