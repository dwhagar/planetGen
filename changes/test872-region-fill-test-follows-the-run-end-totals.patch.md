**Headline:** The one-anchor region fill test now expects what a `sectors` run does since OPS.304: the region is charted when the run ends.

### Fixed
- TEST.872: `test_a_finished_fill_of_one_anchor_sphere_is_charted_and_named` asserted that no region row was stored after the run, until the block totals were made again by hand. A `sectors` run has ended with the stage "Update the map's block totals" since OPS.304, which stores the region, so the test failed on `main` (line 182) and in Train 70; the product was right and the test's expectation was stale. The test now expects the region row, with the sector count of the sectors that hold a system, as soon as the run is over, and that making the totals again changes nothing.

generation-affects: none
generation-output: unchanged
