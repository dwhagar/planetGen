**Headline:** A system regenerated in place now keeps its stored sums and its sector's figures right.

### Fixed
- DB.144: a system regenerated in place (`PATCH /api/systems/<id>` with a recipe, and the wide binary re-roll) swapped its bodies but never wrote its `system_summary` row again for the kept system (the stand-in row's was deleted with it) or restated its sector's figures, so the summary, `sector_stats`, the block totals and the galaxy's counts kept the old system's sums (a system of 1 star and 11 planets listed as 2 stars and 14 planets). The swap now ends as every other edit of a system's content does: summary, cloud doses, and the sector's figures.

generation-affects: none
