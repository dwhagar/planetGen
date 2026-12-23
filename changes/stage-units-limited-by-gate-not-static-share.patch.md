**Headline:** A generation stage runs as many units at once as the memory gate allows, not two.

### Fixed
- **The Neighborhood stage ran 2 of its 15 units at once for 13 hours** (PERF.306, job-20261220-174625-033a): the launcher held every stage to half the host's memory divided by the unit's worst-case figure (3,050 MB for a sector, so 2 on a 16 GB host) while 8 GB were free, 7 cores were idle and each worker held 1.8 GB. The launcher now holds a stage only to its run's own workers setting; what memory allows is the gate's to say, unit by unit, from the claims held.
- **The stall line names what holds a stage back.** Its line now ends with `Held back: ...`: the stage's own limit, or the gate's reason for the units that wait (the supervisor writes it at every turn to Redis, `runrecord.limit_key`).

generation-affects: none
