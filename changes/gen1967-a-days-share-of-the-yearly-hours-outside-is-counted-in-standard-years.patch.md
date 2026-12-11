**Headline:** The hours a person can be outside in a day no longer depend on how long the world's own year is.

### Fixed
- **A day's share of the yearly radiation allowance was counted in the wrong year** (GEN.1967, bug). The hours outside a year that the listed suit allows are counted over a standard year of 8,766 hours, the year every dose is counted in. The work days they were shared among were the days of the body's own orbit. A world with a year of 30 days and a day of 24 hours shared a standard year's hours among 30 days, twelve times what the dose allows; a world with a year of a century shared them among 36,525 days, a hundredth of it.
- `outside_hours.work_days_per_year` now counts the local solar days of a standard year, from the solar day the body stores (`solar_day_hours`, the day its stored daylight hours were counted in). A world whose star stands still, or a row with no solar day, counts 24-hour shifts as before, 365.25 of them. The body's own year no longer enters.
- The stored solar day is the one `daylight` works out with the direction of the spin, so a world that turns backwards has its real day here too (the old count worked the day out again as if every world turned forward).
- Census of 200 systems (seeds 7000 to 7199): the hours outside in a day (`outside_hours_day`) change on 251 values; no class changes.

Reuse: the stored `solar_day_hours` (`daylight.solar_day_hours`, GEN.767) in place of a second formula for the solar day.

generation-affects: fill
generation-output: changed
