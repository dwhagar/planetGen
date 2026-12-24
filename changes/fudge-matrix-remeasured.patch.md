**Headline:** The fudge matrix is measured again on the current generator, so the class edges are no longer widened by a 7-epoch-old sample.

### Changed
- **The fudge matrix and table were remeasured** (`scripts/stand_in_sensitivity.py screen --frozen`, three seeds of 40 systems each, the 34 stand-ins the old matrix measured, then `scripts/build_fudge_table.py --assemble`). The old matrix was measured at generator epoch 143; the new one carries the current epoch, so `update.sh` no longer prints the "measured at generator epoch 143; 7 epochs since" line. Most class-edge widths came out narrower (mean temperature 7.3 K to 3.9 K, hottest region 10.2 K to 4.8 K, coldest region 4.7 K to 2.3 K, night 4.5 K to 2.4 K, wet bulb 6.2 C to 2.9 C, ocean cover 0.026 to 0.015, pressure 0.46 to 0.31 in ln, CO2 2.7 Pa to 1.8 Pa); sulfur dioxide share widened (0.0019 to 0.0035); gravity and mass are unmeasured and keep their widths. A body near a class edge can take a different class.
- **The stand-in fudge ranking page** (`docs/design/research/stand-in-fudge-ranking.md`) was rebuilt from the new table.
- **`test_an_old_matrix_is_reported_with_the_epochs_that_change_the_fill_stage`** no longer ages with the matrix: it sets the matrix epoch five epochs back instead of reading it.
- **The pinned civilization worlds were replaced** (`tests/data/civilized_pins.json`, 39 and 648 to 609 and 801): with the new class edges neither old world got a species, so `test_the_same_world_gets_the_same_species_whatever_its_row_ids` failed; found with `python -m tests.civilized_pins refresh --hunt`.

generation-affects: fill
