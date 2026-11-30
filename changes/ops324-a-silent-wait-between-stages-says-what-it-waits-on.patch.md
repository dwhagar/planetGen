**Headline:** A run that waits for a stage's plan or conclusion now says every 5 minutes what it waits on, and says when the ledger does not answer, instead of staying silent for hours.

### Fixed
- OPS.324: Boss's "Generate sectors around a random start" run (radius 24 pc, started 5:37 PM EST 11-29) printed "Starting sector: 1 of 1 done" at 6:09 PM EST and nothing after, for 12 hours: no Stage 3 line, no progress. The wait between a stage's last unit and the next stage's plan (and for the stage's conclusion) was a loop with no output and no limit. Every 5 minutes it now says how long it has waited and for what ("the plan of stage 3", "the conclusion of stage 2"), with what the ledger says of the wait: the failed, running or ready jobs of the run, how long each has stood and why (a held job's reason, a failed job's first error line), or how many jobs wait on others when none can start. If the ledger does not answer within 10 seconds (a lock held on `engine_jobs`, a database that is down) the line says that.

generation-output: unchanged
