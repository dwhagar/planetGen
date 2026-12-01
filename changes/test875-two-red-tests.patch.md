**Headline:** Two tests that were red on main pass again: the launcher window kill test and the abandoned test databases test.

### Fixed
- TEST.875 (bug): `tests/test_engine_kill_launcher_windows.py` failed wherever it ran. The last commit it counts is not a window's: it is the durable copy of the run record (`runstore.persist`, OPS.284), which the end of the test's run writes through the control connection the test counts, so the last kill landed in the test's own end of the run and passed out of the test. That commit is a kill point like the others now, and the test says what a kill there leaves: the run is over in Redis either way (its state, the machine freed, the keys' time to live), and the copy is whole, the one the run had (`running`, one change behind) when the kill came before the commit and the new one when it came after. The stage's rows are not touched by it.
- TEST.875 (bug): `tests/test_abandoned_test_databases.py::test_a_run_of_tests_that_use_no_database_leaves_none_behind` failed under `scripts/test.py`, which runs from the repository's root: its child pytest was given `tests/test_version_key.py` with no folder of its own. The child now starts in `src`.

generation-affects: none
generation-output: unchanged
