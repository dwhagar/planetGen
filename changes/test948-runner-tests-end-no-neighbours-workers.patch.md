**Headline:** Tests that call the test runner no longer end the queue workers of the tests beside them, and the runner's times read in hours, minutes and seconds.

### Fixed

- TEST.948: `scripts/test.py main()` ends every queue worker and supervisor on test Redis databases 1 to 15 before and after a run. Four test files (`test_progress_log.py`, `test_lane_services.py`, `test_redis_cleanup.py`, `test_resume_across_builds.py`) call `main()` without patching that, so under xdist they ended their neighbours' queue processes ("HostError: the template ended before it answered"). The conftest now switches the sweep off for every test (`PLANETGEN_TEST_RUNNER_NO_REAP`); `test_stray_workers.py` tests the sweep itself.
- OPS.396: `scripts/test.py` printed `120.0 min 0.0 s` in the HUNG RUN line. Every time it prints is now in the standard form (`2h 0m 0s`, `55m 12s`).

generation-affects: none
generation-output: unchanged
