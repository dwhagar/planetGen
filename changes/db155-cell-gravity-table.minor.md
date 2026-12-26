**Headline:** Space nothing has been built in now has a stored pull: one point mass for each 0.25 pc cell that holds a massive object.

### Added
- `galaxy_cell_gravity` (migration 0294, DB.155): for each 0.25 pc cell (the Morton `cell_key` the object tables already hold) the count of unbuilt massive objects of each kind (neutron star, black hole, other), their summed mass, their mass-weighted center and the epoch the positions hold at. `db/cell_gravity.py` makes it from the scatter and the bright stars (`rebuild`), checks it against them (`check`) and reads a row as the `CellSummary` the field evaluator uses (`summary_of`). No scatter row changes.

### Changed
- The cell gravity table is kept in step (GEN.2207): building a sector (its bright stars and scattered phenomena), deleting a sector, deleting a cell's unbuilt stars and pruning an unfinished band each bring only the cells they touch back to what the object tables hold, and a clear of the scatter ends by making the table again. The scatter stage that makes the block light totals (`refresh-block-lights`, `fill-block-totals`) ends by making the table from the finished scatter, with a progress line and its time in hours, minutes and seconds. Nothing reads the table yet (GEN.2208).
