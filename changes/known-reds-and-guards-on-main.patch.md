**Headline:** A pull request's check is red only for the reds its own change brings, and a guard red on main is reported the day it lands.

### Added
- **`train_gate.py refresh` and the `known-reds` job of `ci.yml`.** After a full suite run on `main` the known-red list (`scripts/data/known_reds.json`) is rewritten from its results (files that failed are added, files that passed are taken off, files the run did not reach stay) and a pull request with it is opened.
- **`main-guards.yml`.** The pre-gate lane runs on every push to `main`; when it is red one issue, "Guard red on main", names the failing files and the push, and it is closed by the next green push.

### Changed
- **The pre-gate lane's test set** now holds the repo-wide registry guards whose reds lingered on main for days (no sleeping waits in commands, the plain-words guide, plan rows outside the registry tables, star age readers, checksummed tables, clathrate wiring, TODO tags, the update guard, the guard list), and a guard red that main already has (the known-red list) no longer fails it.
- `test_stand_in_tags.py` is listed as red on main (plan rows 4771 to 4779 outside the registry tables) until the rows are fixed.
