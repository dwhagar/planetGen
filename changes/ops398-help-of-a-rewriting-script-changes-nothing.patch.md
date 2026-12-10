**Headline:** `--help` of the vendor, models and lock scripts prints the usage and no longer rewrites or empties files.

### Fixed
- OPS.398: `scripts/vendor_shoelace.py --help` took `--help` as its package folder and emptied `src/html/static/vendor/shoelace/` before it failed, `scripts/generate_db_models.py --help` ran in full and rewrote `db/models.py`, and `scripts/vendor_lock.py --help` (and any other argument, such as a typo of `--check`) rewrote `VENDORED.json`. Each script now reads its command line with `argparse`: `--help` and `-h` print the usage and exit, an unknown option is an error (exit 2) before anything is touched, and `vendor_shoelace.py` without its folder is an error.
- Tests: `test_script_help_changes_nothing.py` copies each script into a stand-in tree with a sentinel where it writes and checks that `--help` and `-h` leave it (8 tests; all 8 fail on the old scripts).

generation-affects: none
generation-output: unchanged
