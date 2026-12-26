**Headline:** Three tests and the test preflight now give the code the inputs it asks for.

### Fixed
- **`test_hydrosphere`** and **`test_clathrate_wiring`** build their stand-in bodies with a star of age 4.6 Gyr, because the standing of surface ice reads the star's age and refuses a body with none. The test preflight takes an empty `PLANETGEN_TEST_MYSQL_PASSWORD` as a password (a stock MySQL has none, as in CI), so `test_progress_log` and `test_redis_cleanup`, which run `scripts/test.py`, no longer exit 2.

**Generation affects:**
- nothing (tests only).
