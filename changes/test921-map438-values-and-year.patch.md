**Headline:** The run store's record upsert no longer uses the deprecated `VALUES(col)`, and the 3D system view reads the length of a year from the unit registry.

### Fixed
- TEST.921: `queue/runstore.py` (PR 7628, OPS.314 and OPS.324) wrote its `engine_run_records` upsert with `VALUES(col)` in `ON DUPLICATE KEY UPDATE`, which `test_sql_portability` refuses for a new use (deprecated since MySQL 8.0.20; the row-alias form is a syntax error on MariaDB). It passes the three values again as parameters, which is the same on every server and adds nothing to the guard's allowed list.
- MAP.438: `systemview3d.js` (PR for MAP.433, the Trojan region arc) declared `SECONDS_PER_YEAR = 365.25 * 86400`, so `test_unit_registry_js` failed. It is now `convert(1, "yr", "s")` from `unitregistry.js`, the way `AU_KM` is read, with the same value (31,557,600 s).

generation-affects: none
generation-output: unchanged
