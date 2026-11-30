**Headline:** A test of resumed pieces no longer leaves a ready job row in the process's control database for the next test's queue pump to hand out.

### Fixed
- TEST.866: `tests/test_checkpoints.py`'s `job` fixture added a ledger run (stage `s`, command `resume-test`) to the process's control database and never took it out, so a later test in the same process that pumped the queue (`tests/inline_queue.py` `run_ready_rows`: the stopped map luminosity fill run in the same file, and the bring-to-epoch redo) was handed that ready row and stopped with `LookupError: the stage 's' of ledger run N has no open row that names its run and index`; each passed alone, and the two files together failed on main. The fixture now deletes its run when the test ends.

generation-output: unchanged
