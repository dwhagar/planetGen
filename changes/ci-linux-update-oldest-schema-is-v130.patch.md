**Headline:** The linux-update job starts its migration test from the oldest schema that still exists, v130.

### Fixed
- **linux-update stopped at "update.sh on a database that needs migrating"**: it loaded `schema_v61.sql.gz`, which went when the migration history was re-baselined at v130 (DB.98), so the file was not there. Both steps that start from the oldest schema now use the v130 baseline and look for "is at schema v130".

**Generation affects:**
- nothing (CI workflow only).
