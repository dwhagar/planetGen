**Headline:** The memory record keeps the minute a supervisor stopped in, and the queue's messages say what happened.

### Fixed
- OPS.355: the memory controller's act that lets admission go again named "the host" for the database's and the disk's controllers as well; it now says what was pressed ("the database has been calm for ...", "the disk has been calm for ...").
- OPS.360: a unit found stuck once that could not be stopped failed its run with "was stuck twice"; the run's error and the error log now say "stuck once and could not be stopped" for it, and "stuck twice" only for a unit stuck a second time.
- OPS.365: the memory record (`pressure_minutes`) now writes the open minute when the supervisor ends (a stopped host, a stop-all lost it), and the purge of old minutes runs on the first write of each day, not only on the minute 00:00 UTC (a supervisor that was down then skipped the day).

generation-affects: none
generation-output: unchanged
