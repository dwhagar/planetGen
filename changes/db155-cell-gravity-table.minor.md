**Headline:** Space nothing has been built in now has a stored pull: one point mass for each 0.25 pc cell that holds a massive object.

### Added
- `galaxy_cell_gravity` (migration 0294, DB.155): for each 0.25 pc cell (the Morton `cell_key` the object tables already hold) the count of unbuilt massive objects of each kind (neutron star, black hole, other), their summed mass, their mass-weighted center and the epoch the positions hold at. `db/cell_gravity.py` makes it from the scatter and the bright stars (`rebuild`), checks it against them (`check`) and reads a row as the `CellSummary` the field evaluator uses (`summary_of`). Nothing writes it as the scatter is drawn yet (GEN.2207), and no scatter row changes.
