**Headline:** The cold classical members of a belt now form pairs of near-equal bodies on a shared centre, as about a fifth of the observed cold classical bodies do.

### Added
- GEN.2004 slice b (Boss, 3:16 PM EST 12-09: pairs form among stored belt members too): `physics/belt_pairs.py` goes down the stored members of a belt, heaviest first, and makes a cold trans-neptunian member the heavier body of a pair with the chance of the hosting gate's share (22 percent of the objects). Its partner is the lighter member of the same population whose radius ratio is nearest a draw from the ratio law (0.575 to 1, `small_body_pairs`); the two rows take the heavier one's orbit as the centre they go round, and each carries `pair_rank`, `pair_separation_m`, `pair_period_s`, `pair_eccentricity` and `pair_offset_m` (the distance from the centre). A pair is two rows the belt already holds, so the ledger's masses are unchanged. The draws come from a stream of their own, so no other draw of the belt moves. `hosting_gate.population_of` is the one rule that names a body's population, now read by `planets.hosting_population` and the pair pass. Tests: `tests/test_belt_pairs.py`.

### Changed
- The lighter member of a pair of a belt now has its partner's orbit (distance, eccentricity, inclination, node, periapsis, anomaly) instead of its own draw, for the cold members that pair; the other members and every mass are as before. Storing the pair fields (a migration) and showing them on the pages follow in slice c.

generation-affects: fill
