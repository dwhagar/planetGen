**Headline:** `planetgen engine soak --matrix` fires each engine fault alone and says whether the engine held.

### Added
- `python3 -m planetgen.cli.engine soak --matrix` (OPS.438): the twin world is left alone; then each fault of the soak (a job killed, the engine killed, Redis restarted, MySQL restarted, a drain restart) is fired once, alone, about ten seconds into the same small mix of real jobs in a world of its own. The report has a line for each fault: held, or not held with the reason (a command did not end well, a unit finished twice, a light job's result differs from the twin's, the fault never fired, the world ran out of time). Exit code 0 only when every fault was held.

### Fixed
- A command that asked for a run (`runline.start_when_free`) died with a raw Redis connection error when Redis stopped while it asked; it now waits Redis out as the engine does and asks again from the moment Redis is back.
- A light job that had done its work lost its result when Redis restarted as it wrote its end; it now waits for Redis (up to ten minutes) and writes the end it has.
- The soak's `kill-worker` fault now aims at a unit (a process the ledger says runs), since a light job has no ledger row and is not handed out again; it fails with the words for how it died, as it should.
