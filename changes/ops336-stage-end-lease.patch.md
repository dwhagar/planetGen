**Headline:** A stage whose end was cut short by a killed process is carried on at once instead of standing for up to 30 minutes.

### Fixed
- OPS.336 (bug): the process that ends a stage holds a lease for it (`runrecord.ending_key`, 1,800 s). A process killed in the end (out of memory, a restart) left its lease behind, and nothing freed it: the unit's retry and the supervisor's reconciler both found the lease held and left the stage, so the run stood until the lease ran out. Meanwhile the retry answered that it had carried the end on (`resumed`) with exit code 0, which the launcher read as a failure with no attempt used, so it handed the same unit out again at every turn (a new process every 1 to 2 seconds for up to 30 minutes).
- The lease now names its holder: host, process id and the process's start (`runrecord.lease_token`, with `process.start_identity` as in the supervisor's own claim, OPS.319). A lease whose holder is a process of this host that is gone, or whose id another process has now, is taken over at once by the next attempt (`runrecord.take_lease`, one Redis script, so of two that find the holder gone only one takes it); a holder on another host, or a value that names nobody, is waited out as before. The reconciler skips a stage only while a process that may still be running holds its lease (`runrecord.ending_held`).
- The lease is given back only by the process that holds it (`runrecord.release_lease`): the end of a stage used to delete the key whoever held it, so an attempt whose lease had run out could delete the lease of the attempt that took over.
- A unit that finds its work done and carries the end of its stage on is settled like one that had nothing to do (`canceled`, as a unit found already done always was) and is not handed out again.
- The comment of `units.ENDING_LEASE_SECONDS` named `horse_killed`, a function that OPS.235 removed; it now says what frees the lease.

generation-affects: none
generation-output: unchanged
