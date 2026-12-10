**Headline:** A stored belt member now keeps the pair it is half of in the database and shows it on its page: its partner, their distance, their period, the eccentricity of their orbit and its own distance from their center of mass.

### Added
- GEN.2004 slice c: migration `0289_belt_member_pairs` (a placeholder revision, the train that merges it numbers it) adds `pair_rank`, `pair_separation_m`, `pair_period_s`, `pair_eccentricity` and `pair_offset_m` to `belt_members` (NULL for a body with no partner and for a belt made before). `store` writes them with the member and reads them back into the member dict; the belt page gives each body a `pair` block (`belt_page.pair_block`: the partner's rank and designation, the separation and offset in meters, the period in seconds, the eccentricity) and the member's page lists it under its facts. The column units registry declares the five columns, and the old-schema fixture `schema_v288.sql.gz` is added for the migration. Tests: `tests/test_belt_member_pairs_stored.py`.

generation-affects: none
