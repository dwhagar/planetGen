**Headline:** The interrupted-galaxy-run test now passes in 4m 37s instead of failing after 25m, because its first sector is one system, not four.

### Fixed

- TEST.955: `test_interrupted_galaxy_run.py` failed all three signal cases with "no sector was saved" inside its own 480 s wait, on main as well as on the train. The cause is not the band tables (a measurement with the tables folder emptied built and kept all 581 in 88 s) but the first sector itself: four systems, each costing 4 to 9 minutes under a gate's load (the air history, PERF.300 and PERF.301), saved together in one transaction (985 s, then 2,187 s beside other runs). `NUM_SYSTEMS` is now 1. The 480 s wait is unchanged and all three cases still run. A sector and its systems are written in one transaction, and that all-or-nothing is proved by `test_db_sector_save_failure.py::test_a_save_failing_after_the_systems_leaves_nothing_behind`; this test keeps "no charted sector without its systems".

generation-affects: none
generation-output: unchanged
