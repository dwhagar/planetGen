**Headline:** A generation run no longer stands still and then fails whole when one of its jobs is killed twice: the job is held, the rest of the run goes on, and Retry held runs the job again.

### Fixed
- OPS.349 (bug): a job whose process died without ending its work (killed by the kernel for memory, killed by hand, crashed, or gone without a word) is handed out once more. When it died a second time the launcher marked its row failed and told nobody. The run stayed running with a unit that would never end, it was never held, so the Queue page had no Retry held for it, and the stuck-run rule failed the whole run later. The launcher now holds what it fails: the unit joins its stage's held units with how its process ended, the rest of the stage goes on, the run is held when nothing more can run, and Retry held hands the unit out again. A run whose process was ended by a signal says so on its record, as it did before the launcher handed the units out.
- OPS.349 (bug): the same holds for a job found gone after the supervisor that started it ended, and for the job that cuts a stage into its units: with no retry left, the run is held at once with "stage N could not be opened" and why, and Retry held queues the cut again.
- OPS.349 (bug): a job that was lost with its supervisor had its tries counted by the attempt number alone, so a unit that had been asked once to stop and give memory back had no try left. Its tries are now counted as they are for a job that dies under a living supervisor: a stop for memory is not one of them.
- A run that is over, or that Redis no longer has, is written nothing when one of its jobs dies for good: the failed row is its history.

generation-affects: none
generation-output: unchanged
