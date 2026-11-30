**Headline:** The total count of systems no longer reads every system and star of the galaxy to find the few that lie outside the stored sector counts.

### Fixed
- **The "outside" count of the sector counts no longer reads the whole galaxy (PERF.296).** `counts_in(conn, "outside")` found the systems no sector row holds with `sector_id NOT IN (the sectors that hold rows)`, which read every system and every star (10,000,047 rows on a galaxy of 2,000,000 systems) for an answer that is nearly always zero. It now reads the few sectors that hold no rows first and looks the systems up by `idx_star_systems_sector_id`; a galaxy whose sectors mostly hold none (one built before the table) keeps the old condition. The counts are unchanged, and the unfiltered system count is back inside the big-galaxy budget.

generation-output: unchanged
generation-affects: none
