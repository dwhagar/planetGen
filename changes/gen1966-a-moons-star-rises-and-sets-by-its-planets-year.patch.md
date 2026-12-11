**Headline:** A moon held by its planet has days and nights: its regions, its seasons and its hours outside follow the year of its planet, not its own month.

### Fixed
- **The climate read a moon's month as the year of its star** (GEN.1966, bug). Whether "the star stands still in the sky" was tested with the body's own orbit, which for a moon is its orbit of its planet. A moon that turns once a month, as most do, was taken for a world locked to its star: its seven regions were stored as the rings of a permanent day side and night side, with no hours of day or night, and the hours a person can be outside were those of a terminator belt. Its own day and night columns said all along that its star rises and sets. A moon that turns on its own had its seasons counted in its month: a moon of 62 days round a planet whose year is 329 years stored a polar day of 31 days.
- One function now gives the year a body's star is seen through (`regional_temperature.star_year_hours`: the body's own orbit, or for a moon its planet's year, the stored solar day times the stored days in a year) and one says whether the star stands still (`star_stands_still`). The seven bands (`latitude_bands.compute`), the hours outside (`outside_hours.for_body`) and the property sheet's daylight rows (`describe/sheet.py`) read them, as the temperature map already did (`temperature_coverage`). The drawing of a body's spin keeps the lock to what the body orbits, which is right for it.
- A moon held by its planet now has the seven bands of latitude from pole to pole, its hours of day and night, a polar day of half its planet's year, and the outside hours of a world with days.
- Census of 200 systems (seeds 7000 to 7199): the band fields of moons change, 238 values each; no class changes.

Reuse: the year `temperature_coverage._inputs` already took for the map (it now calls the one function); `daylight`'s stored `solar_day_hours` and `days_per_year`; `regional_temperature.is_locked`.

generation-affects: fill
generation-output: changed
