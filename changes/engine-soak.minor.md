**Headline:** `planetgen engine soak` tests the job engine under semi-real conditions, with faults fired at it, and writes a report.

### Added
- `planetgen engine soak` (`--quick` for minutes, the default for hours): a private Redis, MySQL and engine, the same real jobs run twice (left alone, and with a seeded schedule of faults: a job killed, the engine killed, Redis and MySQL restarted, an update-style drain), the results compared with the undisturbed run, and a written report that names each fault, the work redone, any unit finished twice and the memory gate's holds.
- `PLANETGEN_MEMORY_LIMIT_MB` makes the engine's memory gate see a smaller machine, so an operator (or the soak) can keep the engine to part of a shared box.

### Changed
- The galaxy digest the engine's kill tests use moved from the tests into the product (`planetgen/db/galaxy_digest.py`) so the soak compares galaxies with the same code.
