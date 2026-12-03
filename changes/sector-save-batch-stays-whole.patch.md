**Headline:** Saving a sector writes each system's thrown-out planetesimal mass in the system's own row instead of a follow-up UPDATE that cut the row batch short once per system.

### Fixed
- `insert_star_system` set `planetesimals_ejected_kg` (GEN.1918) with an UPDATE right after the system INSERT. Any UPDATE flushes the pending multi-row batches, so every system emitted its own set of INSERT statements and a sector save grew from about 77 statements to over 200 (TEST.910). The value is now one more column of the INSERT, and the batches flush once per sector again.

generation-affects: none
