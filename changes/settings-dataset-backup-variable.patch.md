**Headline:** The dataset backup variable is listed with the variables the settings model leaves out.

### Fixed
- **`test_settings`** lists `PLANETGEN_DATASET_BACKUP` (read at setup by `datasets/fetch.py`) with its reason, so the check that every variable the code reads is named passes again.

**Generation affects:**
- nothing (tests only).
