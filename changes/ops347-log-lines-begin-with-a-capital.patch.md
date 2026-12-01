**Headline:** Two log lines begin with a capital letter again, so the check of the log's message rules passes on main.

### Fixed
- OPS.347 (bug): `tests/test_no_own_log_formatting.py::test_every_log_message_follows_the_message_text_rules` was red on main for two lines that began with a lowercase letter, so `scripts/pregate.py` failed on every branch: the error of `planetgen check-steps` ("step 2 of the job ... is not valid", `cli/generate.py`, new with the check of a job's steps) and the hand-download hint of `planetgen.cli.datasets` ("to download it by hand ...", `cli/datasets.py`). Both begin with a capital now; nothing reads either text (`tests/test_check_steps.py` asserts the new words).

generation-affects: none
generation-output: unchanged
