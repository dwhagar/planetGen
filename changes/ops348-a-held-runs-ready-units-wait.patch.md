**Headline:** A generation run that is stopped for an update, or held for a full disk, no longer loses the units that were waiting to start: they run when the run goes on.

### Fixed
- OPS.348 (bug): while a run was held, its units that were queued and not yet started stayed ready in the job ledger. A supervisor that turned in that time (the one the update's own warm-up starts, or the one that goes on once a full disk has room again) handed them out; each found its run held and did nothing, and the launcher then ended its row as canceled. The end of the update, and Retry held, queue again only the rows that are not done or canceled, so those units were never run: the run went on, its stage could not finish, and it stood until the stuck-run rule failed it. A held run's ready rows are now left where they are until the run goes on.
- OPS.348 (bug): a unit that was handed out in the moment the hold came is no longer canceled either. It goes back to waiting, and it is queued again when the run goes on. If the run was carried on before the launcher looked, the unit is ready again at once. A unit that did nothing because its run is over, or because another process had already done it, ends canceled as before.
- OPS.348 (bug): Retry held took a unit off the held list after it had shown the unit's row ready, so a launcher that looked in between handed the unit out, the unit saw itself still held, and its row was ended. The unit now leaves the held list before its row is shown ready.

generation-affects: none
generation-output: unchanged
