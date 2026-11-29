**Headline:** The galaxy's potential is built from the bubble-free shape, so a galaxy with superbubbles and an extreme disk finishes its table.

### Fixed
- **`potential.from_shape` and `potential.for_galaxy` drop the superbubble handle first (`density.bubble_free`).** The stellar table fit samples `density.total_density_array` on a grid whose size grows with the disk, and with the handle on the shape (GEN.395 attaches it where the shape is read) each residual evaluation read the bubble field: `tests/test_fuzz_cli.py::test_galaxy_runs_clean_with_hostile_numbers` did not finish (6,240 s alone, 2,087 s on Train 66; a thin disk of 1,000,000 pc). The potential is the galaxy's smooth mass; a bubble moves a few young stars inside its own radius, so the table is what it was before GEN.393 (Train 66). Measured on the default galaxy: the table with the handle took 1,074 s to build against 0.6 s, and its circular speed differs by 2e-5 relative at 1 kpc and 3.5e-7 at the Sun, so the stored galactic velocities of pair hosts, rogue yields and top-ups move by that much back to their Train 66 values. Test: `test_a_shape_with_the_superbubble_handle_has_the_potential_of_the_shape_without_it`.

generation-output: changed
generation-affects: scatter, fill
