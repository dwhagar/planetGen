**Headline:** The Systems table by name reads a page's worth of rows at any depth and for a common star type, not millions.

### Fixed
- **A deep page of the Systems table by name no longer reads `offset` rows (PERF.297).** `OFFSET 20,000` read 40,364 rows and an `OFFSET` of half the table read it all, sorting on disk until the temporary space ran out. The name order now has stored marks (the last system of every 1,000 in name order, `system_name_marks`, made by one walk of the name index and kept by the stored counts under the galaxy's content stamp). A page at an offset of 1,000 or more starts after the nearest mark and counts the rest, under 1,000 rows: 20,000 and 500,000 read about the same as page 1 on the 2,000,000-system test galaxy. While the marks are being made, after the galaxy has changed, or with the stored counts off, the page is read as it was.
- **The Systems table by name with a common star type no longer sorts millions of stars (PERF.297).** A star type that more than 1,000 stars carry (counted from the star type index, stopped at 1,001) is read by walking the name index and testing each system for a star of the type with a subquery the server cannot turn into a materialised semi-join, so the page is found after a few dozen systems. A rarer type keeps the join and the sort of its few systems. Both read the same rows.
- The big-galaxy budget runs the deep-page cases with the stored counts on (as the Sectors pages do) and no longer marks any Systems page case as known to read too much; the budgets are unchanged.

generation-output: unchanged
generation-affects: none
