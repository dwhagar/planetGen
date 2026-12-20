**Headline:** The suite script can stay on your terminal with `--console`, and `"test_install": true` marks a test machine.

### Added

- `bash scripts/run-full-suite.sh --console [COMMAND ...]` runs any `scripts/test.py` command (full by default) in the terminal with live progress instead of detaching.
- `test_install` setting (`config.json` or `PLANETGEN_TEST_INSTALL`): on a test install the suite script uses the site's servers like `--production-db` and no longer refuses the machine.

generation-affects: none
generation-output: unchanged
