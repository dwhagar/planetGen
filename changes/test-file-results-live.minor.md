**Headline:** The test script now prints each test file's result the moment its last test finishes, and keeps it in a results file as it goes.

### Added

- `scripts/test.py` (every command, with or without `--console`): a line such as `FILE src/tests/test_x.py: 12 passed, 1 failed, 2 skipped in 1m 5s (file 211 of 640)  FAILED: test_a` as soon as the last test of that file is done, in the console and in the run log. The time is the file's tests' own time added up, in `1h 23m 45s` form.
- Each of those lines, with the full report of every failure in the file, is also appended at once to `~/planetgen-suite/results/planetgen-suite-<host>-files-so-far.txt` (any `test.py` run keeps `.test-progress/<build>.files.txt`), so a stopped or crashed run leaves the results of every file that finished. The suite's result file lists the failing files from it.

generation-affects: none
generation-output: unchanged
