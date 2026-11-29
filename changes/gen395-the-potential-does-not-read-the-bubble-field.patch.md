**Headline:** The galaxy's potential is built from the bubble-free shape, so a galaxy with superbubbles and an extreme disk finishes its table.

### Fixed
- **`potential.from_shape` and `potential.for_galaxy` drop the superbubble handle first (`density.bubble_free`).** The stellar table fit samples `density.total_density_array` on a grid whose size grows with the disk, and with the handle on the shape (GEN.395 attaches it where the shape is read) each residual evaluation read the bubble field: `tests/test_fuzz_cli.py::test_galaxy_runs_clean_with_hostile_numbers` did not finish (6,240 s alone, 2,087 s on Train 66; a thin disk of 1,000,000 pc). The potential is the galaxy's smooth mass; a bubble moves a few young stars inside its own radius, so the table is what it was before GEN.393. Test: `test_a_shape_with_the_superbubble_handle_has_the_potential_of_the_shape_without_it`.

generation-output: unchanged
generation-affects: none
