**Headline:** Five reds that merges made without CI left on main are fixed: the new References page is classed for search engines, the Add sectors count uses the number rule, and three tests follow the code.

### Fixed
- **`test_every_web_page_is_classified_on_purpose`**: the References "Inspirations" page is in the indexing matrix with the other References pages.
- **`test_a_script_does_not_round_or_group_a_measurement_itself`**: the Add sectors estimate (`generatesystems.js`) groups its count with `formatNumber` of `numberformat.js` instead of `toLocaleString`; the slider bar's four-digit rounding (`leversliders.js`) is listed as the form-field rounding it is.
- **`test_every_writer_of_a_covered_table_is_accounted_for`**: `insert_belt_members` is listed as an INSERT the connection marks.
- **`test_a_white_dwarf_row_is_never_a_runaway_by_the_catalogue`** builds a white dwarf of 1 solar mass, not an impossible 20, which the abundance table now refuses.

**Generation affects:**
- nothing (a page's search class, a count's grouping and tests).
