**Headline:** A test that runs the command line in its own process with `--quiet` no longer silences the program's log for the tests after it, so their checks of the program's lines no longer fail by the order the tests are dealt in.

### Fixed
- TEST.947 (bug): `tests/bughunt_support.run_cli`, the helper that runs `planetgen`'s `main()` in a test's own process, put back only `sys.argv` and the flavor settings. `main()` configures the program's log for its own command line, and `--quiet` leaves it at ERROR, so every later test of that pytest worker that read the program's INFO lines through `caplog` saw none: `test_cache_warmup.py`'s four phase-line tests failed after `test_web_fresh_after_cli.py` in one process, on main as on any branch, while the file alone passed. `run_cli` now puts the log back as the tests have it (`log.configure(log.NORMAL)`, as the log tests' fixtures do), and `test_web_fresh_after_cli.py` runs its commands through `run_cli` instead of a copy of it. New test in `tests/test_fuzz_cli.py`: after a quiet `run_cli`, the program's log is where it was and takes INFO lines; it fails before the fix.

generation-affects: none
generation-output: unchanged
