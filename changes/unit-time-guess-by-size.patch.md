**Headline:** The time guess for a stage nothing has timed now scales with the size of its units.

### Fixed
- **The guess for an untimed stage took the median unit of earlier samples, whatever the size of this run's units** (OPS.424, job-20261220-174625-033a): it said 38m 6s for sector units that took 13h 6m 42s each. When the profile knows the seconds an item takes, the guess is that figure times the unit's predicted cost (`roughtime.stage_seconds`, `Stage.item_seconds`); the median unit stays where there is no item figure. Once a unit finishes, the run's own measured rate leads, as before. The guess only sets the stage's first ETA (`runeta`): it does not feed the memory gate or the fair-share scheduler, so it was not what held units back (PERF.306).
- **The self-tuning line says durations as hours, minutes and seconds** (`expected unit seconds of unit:generate-neighborhood was 10m 2s, now 38m 6s`), not as bare numbers.

generation-affects: none
