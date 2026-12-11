**Headline:** The words the scripts and page builders write, print and record are in American spelling, and a test reads every one.

### Fixed
- DOC.126: the page builders (`build_references.py`, `build_stand_in_values.py`) wrote British words into the registry and reference pages ("catalogue", "organisation", "colour" and the like), and other scripts printed or recorded a few more (`atmosphere_recipes_data.py` and the recipe table it builds, `fit_greenhouse_table.py`, `nbody_spotcheck.py`, `readme_external_files.py`, `settle_references.py`, `validation_sweep_planets.py`). All are corrected and the pages rebuilt. `test_what_the_scripts_and_page_builders_write_is_in_american_spelling` reads the shown strings of every script and the TODO page templates (the names a source gives itself, and the reference-data script, stay as written). The words are documentation text only; no generated body changes.

generation-affects: none
generation-output: unchanged
