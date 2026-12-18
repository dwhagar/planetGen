**Headline:** `scripts/run-full-suite.sh --production-db` runs the full suite on a test machine's own site MySQL, Redis and dataset folder.

### Added

- `scripts/run-full-suite.sh --production-db` (or `PGSUITE_PRODUCTION_DB=1`, default off): for a test machine or VM that already runs a planetGen site. It lifts the refusal for a machine whose MySQL holds a planetGen database, makes no `pgsuite` user and starts no Redis of its own: the tests use the site's MySQL login and Redis URL (from `config.json`, with `PLANETGEN_CONFIG_FILE` and the `PLANETGEN_MYSQL_*` and `PLANETGEN_REDIS_URL` variables over it) and the site's dataset folder. It prints one warning line and the servers it will use, never the password, and gives the site's MySQL user `ALL ON *.* WITH GRANT OPTION` when the tests need it. The tests still build and drop only their own `pgtest_*`, `planetgen_test_*`, `planetgen_a11y_*` and `planetgen_twice_*` databases; the site's `planetgen` and `planetgen_control` tables are never read or changed, and Redis databases 1 to 15 are emptied (database 0 is left alone). `docs/reference/testing.md` says what it cannot do.

generation-affects: none
generation-output: unchanged
