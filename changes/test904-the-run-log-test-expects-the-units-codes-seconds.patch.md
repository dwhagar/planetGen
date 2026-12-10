**Headline:** The test of a run's log file expects the time the units code writes ("30s"), and passes again.

### Fixed
- TEST.904 (bug): `tests/test_log_records.py::test_a_run_log_file_is_file_lines_and_the_admin_run_log_shows_the_same_lines` has been red on main since every time output went to hours, minutes and seconds (UX.319): it still expected "Stage 1 of 1 finished after 30 s", and the line reads "finished after 30s". The expectation follows, and so does the example in the docstring of `logrecord.stage_finish`. Nothing a run writes changes.

generation-affects: none
generation-output: unchanged
