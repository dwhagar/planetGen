**Headline:** The test suite no longer reads the machine's own `config.json`, so a dial or limit a site named in it cannot change a test's answer from one box to another.

### Fixed
- TEST.919: `test_a_run_with_its_own_dial_uses_it_and_a_run_without_takes_the_tunings` failed on any box whose `config.json` named `generation.weirdness_dial`, even at its default 1.0: the file's dial rules over the tuning a test sets (`oddities.site_dial`, by design). `tests/conftest.py` now points `logpaths.CONFIG_PATH` at a throwaway folder before anything reads the settings, so the tests read no settings file unless they point it at their own (the settings tests already do). `tests/test_suite_reads_no_site_settings.py` pins it. The six settings-sensitive files (oddities wiring, settings, settings writer, cell cap, fuzz utils and config, the new test) give the same result with and without a `config.json` that names `weirdness_dial` and `cell_cap`: 227 passed, 1 skipped in both. One new variable, `PLANETGEN_CONFIG_FILE` (`util/logpaths.py`: the settings file's path when it is not `config.json` at the repo root; an install does not set it), carries the same empty file to a program a test starts as its own command (the generate CLI, a worker).

generation-affects: none
generation-output: unchanged
