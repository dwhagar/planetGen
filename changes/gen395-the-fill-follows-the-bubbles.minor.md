**Headline:** The superbubbles shape the stars of a galaxy: the handle is attached where the shape is read and planned, a cell is filled by the mean of the bubbles' factor over it, young stars and young phenomena lie by the factor inside their cells, and the profile shows the cell mean.

### Added

- GEN.395: `db.store.get_galaxy_shape` and `generation.plan_outline.build` attach the bubble handle (`GalaxyShape.bubbles`), so the factor of GEN.393 is live. The bright-star backfill (`bright_stars._cell_means`: the Poisson count, the candidate path's rate and the object-first capacity) fills a cell with the mean of the factor over it (`density_modulation.cell_young_scale`, `BubbleField.cell_mean_young_factor`, 27 points of a midpoint rule, only where a bubble reaches the cell), and a young star's place inside its cell is drawn by the factor (`_young_point_in_cell`, kept with the chance `factor / bound`). A shape with no handle, and a cell no bubble reaches, are filled exactly as before. Reuse: the cell bound is `BubbleField.max_young_factor` of GEN.392, the row bound is `region_bounds` of GEN.394, and the bubbles come from the same `bubbles_in_box` cut as the density.
- GEN.395: `galaxy.profile.profile_at` shows the cell mean: the young stars of the profile's mix and its density change by the same amount where the cell is cut by a bubble's edge.
- GEN.394 (part 2): the phenomena scatter counts a young-star class at the bubble-free density times the certified factor of the band and keeps each object with the chance `factor / bound` of its place (`phenomenon_scatter._young_bound_of_bands`), so the class keeps its total and its objects lie thinner in a cavity and thicker on a shell. The bright-star row bound (`bright_stars.row_bound_terms`) carries the certified factor of its ring.
- Tests: `test_gen395_cell_fill.py` and `test_gen394_phenomena_thinning.py`; the design is in `docs/design/galaxy/superbubble-density.md` section 8.

generation-output: changed
generation-affects: scatter, fill
