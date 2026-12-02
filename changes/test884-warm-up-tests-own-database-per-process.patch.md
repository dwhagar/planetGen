**Headline:** The cache warm-up tests no longer fail under parallel workers: each test process works in a database of its own instead of one name every worker shared.

### Fixed
- **A warm-up test failed with "Unknown database 'x'" under xdist and passed alone (TEST.884).** The warm-up tests work in a real, empty database, and it was named `x` for the whole server. Every xdist worker created it and dropped it when it finished the module, so the first worker to finish dropped it under the others, and `test_the_warm_up_a_change_started_does_not_run_during_generation` (a unit of the warm-up taking its attempt in the galaxy) found no database. A run of `test_cache_warmup.py` and `test_warm_phases.py` on three workers on main gave exactly that failure, and now passes three runs in a row (110 passed each). `--on-change` took the same name for the change's database. The database is `WARM_DATABASE = dbpool.owned_name("planetgen_test_warm_")`, one per process, which the abandoned-database sweep already knows. Test only; nothing in the product changes.

generation-affects: none
generation-output: unchanged
