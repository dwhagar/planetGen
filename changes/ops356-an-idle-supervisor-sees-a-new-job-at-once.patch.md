**Headline:** A job no longer waits up to 30 seconds to start when the supervisor is already running with nothing to do: a new run, a Generate page job and Retry held start at the supervisor's next turn.

### Fixed
- OPS.356 (bug): the supervisor's launcher keeps one connection to the control database for its whole life, and that connection does not commit by itself. A turn that found no job ready read the job ledger and committed nothing, so its read stayed open and every later turn saw the ledger as it stood at that moment. That lasted until a job the launcher had started ended, or until its 30 second check for lost jobs. A job another process made ready in that time (the first job of a new run, the first step of a Generate page job, the jobs of Retry held, the jobs queued again at the end of an update) was therefore handed out up to 30 seconds late, whenever the supervisor was alive with nothing running. Every turn now begins with a new look at the ledger.
- The same open read held a shared lock on the ledger's tables between turns, the lock OPS.323 removed from the database probe. It is now given up at every turn.

generation-affects: none
generation-output: unchanged
