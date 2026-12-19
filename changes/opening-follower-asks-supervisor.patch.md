**Headline:** A generation run no longer waits for ever for a stage whose opening died with its supervisor, and the Queue page can clear every run, held ones too.

### Fixed

- A generation run no longer waits for ever at "Waiting for the plan of stage N: job opening of stage ... is running" after the opening of a stage dies with its supervisor. The follower had stopped asking for a supervisor while a stage was marked as being opened, so nothing ever started one to settle the dead opening; it asks every few seconds now, and a supervisor that settles a dead opening takes the mark off the run.
- The opening of a stage says how far it is while it works: the cluster field's parts done out of all (every 15 seconds) and when it starts reading the stored galaxy, where it said nothing for as long as it took.
- A warm-up page that answers 503 because a generation run is changing the galaxy waits for the run to end (polling every 15 seconds) and asks again, instead of being counted as a failed page.
- A stage has one number: the run record, the run list and the log all count it in the command's whole list (23 stages, not 20 queued plus 3 inline).

### Added

- The Queue page has "Clear ALL runs (held ones too)": it cancels every run that is not over, held ones included, and deletes every run's record (`POST /api/admin/work/clear-all`). "Clear finished runs" leaves live and held runs behind.
