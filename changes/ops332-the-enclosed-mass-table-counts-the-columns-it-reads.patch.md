**Headline:** The first build of the galaxy's enclosed-mass table counts the superbubble columns it works out, so the unit that waits for it no longer stands for 90 seconds with no count.

### Changed

- OPS.332: the build of the enclosed-mass table (`enclosed_mass._worked_out_stellar_table`, kept in the table folder since PERF.300) reads about a million superbubble columns (`superbubble_field.cell_bubbles`) with no total known, and showed no count for 90 s and more, so `test_longest_silence` failed for `generate-start-sector` against its 5 s budget (red on main 44d8c72c56). Each column worked out is now counted as the unit's second-level count ("Working out the galaxy's enclosed-mass table, superbubble columns read"), through a hook `cell_bubbles` calls only where it works a column out; the hook is set for the build alone and removed when it ends, by an error too. The table, its speed and generation are unchanged (a build takes the same 283 s test as before). Counting the rings in pieces was tried and rejected: the count moved but the build took three times as long, because pieces missed the column cache again.

generation-affects: none
