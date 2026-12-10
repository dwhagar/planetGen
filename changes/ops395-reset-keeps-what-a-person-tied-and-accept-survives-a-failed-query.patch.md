**Headline:** Resetting the reference search no longer unties the probables a person accepted, and accepting no longer loses a batch to one failed query.

### Fixed
- OPS.395: `scripts/settle_references.py reset` untied every key whose evidence began like a reason of `accept` ("the only record ..."), which is also the text `accept` writes when a person ties a probable by hand, so a reset threw that hand work away. A key marked `hand` (the `accept` command, a PICK, a hand-identified title) is now left as it is, with its record and its `tried` list.
- OPS.395: `cmd_accept` called Crossref without catching `SearchFailed`; one query that failed all seven tries stopped the command before the cache was saved and lost the ties made earlier in the batch. A key whose query fails now stays on the review list, the command goes on, and it says which keys it did not reach.
- Tests: `test_settle_references_hand_ties.py` (both fail on the old script).

generation-affects: none
generation-output: unchanged
