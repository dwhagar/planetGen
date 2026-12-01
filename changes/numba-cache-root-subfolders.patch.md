**Headline:** A galaxy job no longer fails with "cannot cache function: no locator available" after an update.

### Fixed
- The update's warm-up runs as root and made numba's subfolders (one per source folder) inside `/var/cache/planetgen/numba`, which belongs to the web user; that user's job then could not write them and the New galaxy run failed at stage 3, after its reset had wiped the galaxy. Root's runs now cache in `/var/cache/planetgen/numba-root`, a process finding a subfolder it cannot write in the web user's folder uses its private temporary folder instead, and `create-cache-dir.sh` (stage 7 of the update) gives the whole folder back to the web user. A test runs the kernel as another user over a root-made subfolder (it fails without the fix).

generation-output: unchanged
