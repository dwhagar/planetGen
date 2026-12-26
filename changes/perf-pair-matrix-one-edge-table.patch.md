**Headline:** The far-wing band-pair matrix is built from one edge table, 2.4 times faster for each starlight-aloft call, with the same numbers to the last bit.

### Changed
- `co2_far_wing._pair_matrix` looks up the second integral of the wing once for each pair of band edges (the lower triangle of one symmetric table) and takes its four terms from that table, in place of four full (bands, bands) lookups. Every number is bit-identical; a call of `starlight_aloft.of_air` for a 1,076 bar carbon dioxide air falls from 0.48 s to 0.20 s. No new epoch: no output moves.
