**Headline:** A short secret is masked whole in every log line: no secret shows more characters than it hides.

### Fixed
- **A short secret showed almost all of itself in a log (OPS.320).** The rule of SEC.48 (the first 4 characters, the last 2, X's between) was applied to every value of 7 characters or more, so a 7 character secret showed 6 of its 7 characters and a 10 character one showed 6 of its 10. A value of fewer than 12 characters is now all X's (`secrets_mask.MIN_PARTIAL`: from 12 on the X's between are as many as the 6 characters shown), and one of 12 or more is masked as before (`abcdXXXXXXkl`). Masking is still idempotent.
- **A bare local name that is not one hid every other error too (found with the red `test_every_broad_except_reraises_or_logs`).** `db/local_name_search.parts_of` caught `Exception` where the codec says `ValueError`; it catches `ValueError` now.

### Changed
- **Unused imports are out of the queue code (OPS.322).** `Ticket` in `queue/dispatch.py`, `time` in `queue/runstore.py` and `commandgaps`, `unitrates` and `unitwatch` in `queue/wrapper.py` (none has an effect at import, and each is still imported where it is used).

generation-affects: none
generation-output: unchanged
