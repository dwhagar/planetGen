**Headline:** The disk controller also watches the tile cache, the datasets folder and the compiled-kernel folder, and the Server health table warns in words before their drive is full.

### Fixed
- **Nothing warned before the folders that grow on their own filled a drive (OPS.327).** The disk controller (OPS.288) watched only the database, Redis and the state folder, and the Server health table printed "N free on disk" for the tile cache with no sign of trouble. `queue/diskgate.py` now also measures the galaxy tile cache, the downloaded datasets folder and numba's compiled-kernel folder (`cache_places`), so a drive they fill holds the run and the lanes as the others do. The table shows the datasets folder and the compiled kernels (with their size and file count) beside the tile cache, each with the free space of its drive and a badge once the drive is low ("disk space low", caution) or nearly full ("disk almost full", error); the kernels also say so when they pass 512 MB. The numba cache cannot grow without bound in any way that matters: numba overwrites a changed function's entries in place, and only a function that moves lines (or a tree at a new path) leaves old files, kilobytes a release (14 files, 0.8 MB for a whole tree today), so it is watched and shown rather than pruned.

generation-affects: none
generation-output: unchanged
