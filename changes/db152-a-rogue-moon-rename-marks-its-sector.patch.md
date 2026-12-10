**Headline:** Renaming or renumbering a moon of a rogue planet now marks the sector its rogue planet is filed in, so the sector reads as unprotected until the next seal and a repair from parity never puts the old name back.

### Fixed
- DB.152 (bug): a moon of a rogue planet has no system (DB.73), and the sector's storage checksum covers it through `rogue_planet_id`, but `storage_checksum.mark_rows` reached a moon's sector only through `star_systems`. Renaming such a moon (`PATCH /api/moons/<id>`, `store.rename_body`) or renumbering it (`designation_rows.renumber`) left a sealed sector unmarked, so `check_sector` said damaged instead of unprotected, the parity file was not touched, and a repair from parity would have written the old name back. `mark_rows` now also reaches a moon's sector through its rogue planet (`rogue_planets.sector_id`), and `rename_body` takes that sector's before-image and touches it when the moon has no system, so the edit is a parity delta like any other. New tests in `tests/test_storage_checksum.py` (rename, renumber and `mark_rows` of a rogue planet's moon, and the control for a system's moon) and `tests/test_parity.py` (the rename is a delta and the group a fresh encode).

generation-affects: none
generation-output: unchanged
