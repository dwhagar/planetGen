**Headline:** The comet species row that failed the calibration fence is classified as reviewed, and the sweep-table count floor matches the generator (TEST.859).

### Fixed
- `test_sweep_tables` expected at least 33 registered tables; the generator has 32 (16 named tables and the 16 atmosphere letters), so the floor is now 32.
- `atmosphere-k:k7` follows the comets measured since GEN.1021 and GEN.1022 and is no longer a one-comet stand-in, so it moves in `solar_system_rows.json` from the stand-in list to the reviewed list, with the registered stand-in rows it still uses named and its replacement item (GEN.1904).

generation-affects: none
generation-output: unchanged
