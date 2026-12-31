**Headline:** The envelope conversion of the giant composition module now refuses an impossible star metallicity or a negative enrichment.

### Changed
- `giant_composition.envelope_z_of` raises on a star Z outside 0 to 1 (1 itself, a remnant disk, gives an all-heavy envelope) or a negative enrichment instead of returning a meaningless number.
