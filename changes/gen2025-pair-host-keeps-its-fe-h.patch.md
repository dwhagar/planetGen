**Headline:** A close pair read back from the database keeps its [Fe/H], so the rogue planets the top-up throws out of it and the belt bodies made around it on demand have the metals of their star.

### Fixed
- GEN.2025 (bug): a close pair's host (`PairHost`) takes its primary's [Fe/H] when it is made (both formed in one cloud), but the value is not stored, and `PairHost.from_dict`, which `store.load_star_system` reads every close pair through, never took it again. A pair read back had none, so every reader went down its no-value branch: a metal share of 1 (a remnant's, `bulk_draw.metal_ratio_to_solar`; a G2V pair's own was 0.68), the galaxy's mean aluminium-26 in place of the pair's own draw (`belt.star_al26_ratio`; 1.1e-5 against the pair's 3.8e-9) and no host offset for the radiogenic draws. Two places build bodies on a pair read back: the rogue top-up of a region run (`topup_stage`; a rogue's `StarlessHost` reads its donor's [Fe/H]) and the bodies of a belt round a close pair made on demand (`belt_ondemand`), which did not match the stored members of the same belt. `from_dict` now takes the primary's [Fe/H] beside the snow line it already works out again, as `__init__` does.
- Reuse: `PairHost.__init__`'s rule for the pair's [Fe/H]. `tests/test_serialization.py` gains `test_binary_star_proxy_round_trip_keeps_the_primarys_fe_h` beside the pair's round-trip test (it failed before the fix: the [Fe/H] read back was None).

generation-output: changed
generation-affects: fill
