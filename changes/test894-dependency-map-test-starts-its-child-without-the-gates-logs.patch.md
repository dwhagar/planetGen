**Headline:** The dependency map test passes inside a run of `scripts/test.py` too; it failed in every gate whose file list held it.

### Fixed
- TEST.894 (bug): `tests/test_depmap.py::test_a_recorded_run_lists_the_files_the_test_used` starts a small pytest run of a project of its own and reads the map that run writes. Inside a run of `scripts/test.py` the child inherited `PLANETGEN_PROGRESS_LOG`, the gate's own log, and the recording plugin adds the passes that log carries to the map it writes (TEST.694), so the child's map held every test the gate had passed so far and the test failed. Run alone it passed. The child now starts without the gate's two log variables, and a second case of the test names such a log in the environment.

generation-affects: none
generation-output: unchanged
