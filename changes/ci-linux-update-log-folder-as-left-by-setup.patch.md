**Headline:** The install job starts with the log folder as an earlier setup leaves it.

### Fixed
- **`linux-update` still failed on the log folder (TEST.966).** Installing Apache first was not enough: stages 2 and 3 run planetGen as root and make `/var/log/planetgen` as `root:root` with an empty `error.log` in it, which stage 8 will not take over. The job makes the folder first as the setup leaves it (root, the web group, 2770).

**Generation affects:**
- nothing (workflow only).
