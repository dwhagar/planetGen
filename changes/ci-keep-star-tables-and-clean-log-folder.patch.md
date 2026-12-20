**Headline:** The hosted test runs keep the star sampling tables between runs, and the install job starts with a clean log folder.

### Fixed
- **The hosted full-suite and a11y jobs timed out building the star sampling tables cold (TEST.965, TEST.936).** `test_fingerprint`, `test_ring_remnants` and the a11y site fixture ran to the 1500 s limit on a hosted runner. The tables are now restored from, and saved to, the Actions cache (`/tmp/planetgen-band-tables`, keyed by the package's code), which the tests already read through `PLANETGEN_BAND_TABLE_CACHE`; the code key inside the folder keeps other code's tables unread. The first run still builds them cold.
- **`linux-update` failed on the hosted image's own log folder (TEST.966).** `install.sh` does not take over a non-empty `/var/log/planetgen` it does not own, so the check for `/var/log/planetgen.log` failed; the job (a throwaway machine) removes the folder first, as a new server has it.

**Generation affects:**
- nothing (workflows only).
