**Headline:** A generation run that had finished is no longer shown as failed after a restart of the machine takes its record away.

### Fixed
- OPS.340 (bug): the durable copy of a run's record is written after each change, best effort, so a process killed in that write left the copy `running` for a run that had ended. When Redis then lost the run (a restart of the machine), `runstore.settle_lost` put it back live and ended it `failed` with "the machine restarted and took the run's process away before the run ended": a generation that had ended done was shown failed, and `finish-run` took it for the run to carry on. The ledger's run row is written before the copy and says how the run stood (`runstore.ledger_verdict`); the record now says the same: `done` with the time it ended, `failed` when a job of it failed and `canceled` otherwise (with words that say the run had ended), or held with the ledger's reason. The ledger's rows are left as they stand. A ledger that cannot be read leaves the old behavior.
- OPS.340 (bug): a run that came back over or held had no lifetime in Redis any more, so after one restart of Redis every finished run of the last 30 days stood there, and on the Queue page, until somebody cleared it. It is given what is left of the 30 days (at least an hour).

generation-affects: none
generation-output: unchanged
