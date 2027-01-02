**Headline:** The engine's nightly upkeep now runs only in the service (`planetgen engine run --calendar`), and a calendar seen for the first time starts nothing.

### Fixed
- An engine started by a test or the soak test ran orbits, tiles and smoke at once on every database of the server, which broke tests that start an engine (and would have run the monthly upkeep at the first start of a real host). The calendar is now opt-in (the service unit passes `--calendar`), and the first look at a piece of upkeep only records it: it runs at its next time, as a timer that never ran does.
