**Headline:** The test of the log line for a job whose row is gone checks what the line says, not a TODO code.

### Fixed
- TEST.943: `test_a_missing_job_row_is_logged_once_per_step_with_where_and_that_the_cause_is_unknown` still asserted `"OPS.296"` in the job runner's line, which PR 7415 (no TODO codes in shown strings) removed, so it was red on main. It now asserts what the line says: the row id, where, that the row is gone, that the step runs on, and that what removed it is not known.

generation-affects: none
generation-output: unchanged
