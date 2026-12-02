**Headline:** The galaxy's enclosed-mass table builds in 7 seconds instead of 60 where the box is a halo's size, with the same table to the last bit, so the hostile-numbers fuzz test, which builds one per example, stops running out its hang guard.

### Fixed
- TEST.892. `test_galaxy_runs_clean_with_hostile_numbers` was ended by the hang guard at 1,140 s when run alone on main. A profile put 81 percent of it in the enclosed-mass table: each of its 30 examples is a new galaxy seed, so each builds the table cold, and 4.4 of the 4.5 million columns it screens (`superbubble_field.empty_columns`) have a gas factor under 1e-17, where the column's `exp(-bound)` is exactly 1.0 and its first uniform (under 1) can never be above it. The screen seeded a stream for each of them all the same (about 10 microseconds each, most of the build). It now calls those columns empty with no draw, and counts each as worked out as before (OPS.332). The table is identical element for element (checked against the build with the limit switched off), as is the set of empty columns of a box (`test_superbubble_screen_exact.py`), so no galaxy's bubbles, no sector and no stored row change.
- Builds on the screen of GEN.1926 (PR 7644), which skipped the columns that draw no bubble; this skips the draw of the columns whose bound is too small for a draw to matter. The comment in `enclosed_mass.py` that still named GEN.1926 as open is corrected.

generation-output: unchanged
generation-affects: none
