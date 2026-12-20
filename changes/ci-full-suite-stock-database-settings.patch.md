**Headline:** The full-suite job tells the program's own commands where its database and Redis are, as the PR check does.

### Fixed
- **Tests that run the program's own commands could not log in in the full-suite job.** `ci.yml`'s `full-suite` set only the test variables; the commands read the server from their default settings (`PLANETGEN_MYSQL_*`, the stock ports), so `test_web_generate_recipes`, `test_web_browser_map_card` and others got "Access denied for user 'planetgen'". The job sets them and `PLANETGEN_TEST_REDIS_URL` now, as `pr-tests.yml` does.

**Generation affects:**
- nothing (workflow only).
