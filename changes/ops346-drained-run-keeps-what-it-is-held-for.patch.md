**Headline:** A run stopped for an update is carried on at the end of the update even when the machine restarted in between, and a run a person carried on is no longer retried by the next update.

### Fixed
- OPS.346 (bug): an update holds the running generation "stopped for update" and its end carries on every run whose record says it is held for the update. The record got that mark after the hold, and the hold is what writes the run's durable copy, so the copy never had it. When the machine restarted in the middle of an update, the run came back from its copy held for nothing and stood held until somebody pressed Retry held. The mark is now written before the hold, so the copy carries it, and the update's own stop of the job that follows the run can no longer fall between the hold and the mark.
- OPS.346 (bug): the end of an update looked only at the runs Redis still had. It now puts back the runs Redis lost first (as `finish-run` does), so a drained run that was lost with a restart is found and carried on. When the control database cannot be read, the runs Redis has are carried on as before.
- OPS.346 (bug): Retry held on a run stopped for an update (after an update that ended badly, or under a changed generator) left the mark on the record. If a job of that run failed for good later, the end of the next update took that hold for its own and retried the run by itself, though a failed job waits for a person to look. A run that goes on now forgets what it was held for, whoever carries it on. The same holds for a run held for a full disk.

generation-affects: none
generation-output: unchanged
