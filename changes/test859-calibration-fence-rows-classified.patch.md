**Headline:** The two rows that failed the calibration fence are classified: the icy-body rock fraction is a flagged stand-in and the comet species row is reviewed (TEST.859).

### Fixed
- `test_sweep_tables` expected at least 33 registered tables; the generator has 32 (16 named tables and the 16 atmosphere letters) and the floor is now 32, which is red on main otherwise.
- `icy-body-rock-fraction:icy-intact` takes its center 0.70 from a fit to the 17 Kuiper belt objects of one system, so it is now a flagged stand-in (`stand-in` state, replaced by GEN.1903) and listed in `tests/data/solar_system_rows.json`.
- `atmosphere-k:k7` follows the comets measured since GEN.1021 and GEN.1022 and is no longer a one-comet stand-in, so it moves in `solar_system_rows.json` from the stand-in list to the reviewed list, with the registered stand-in rows it still uses named and its replacement item (GEN.1904).

generation-affects: none
generation-output: unchanged
