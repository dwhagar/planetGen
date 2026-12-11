**Headline:** `--help` and a mistyped flag of nine scripts print the usage or an error instead of fetching and rewriting files.

### Fixed
- OPS.399: nine scripts looked for the one flag they knew in `sys.argv` and ran in full on anything else, so `build_body_tables.py --chek` rewrote `schema.sql` and `fit_kepler_recovery.py --help` fetched the archive and rewrote its data file. `build_atmosphere_recipes.py`, `build_body_tables.py`, `build_unit_ladders.py`, `build_unit_registry.py`, `constants_census.py`, `fit_comet_admission.py`, `fit_jwst_selection.py`, `fit_kepler_recovery.py` and `fit_mass_radius_sample.py` now read their command line with argparse (`--help` prints the usage; an unknown flag is an error with exit 2, before any fetch or write). `test_script_options_are_checked.py` copies each into a stand-in tree with a sentinel where it writes and runs it with `--help`, `-h` and a mistyped flag. The nine scripts that already stop on a wrong command line (a count or a keyword) are unchanged.

generation-affects: none
generation-output: unchanged
