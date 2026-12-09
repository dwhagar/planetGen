**Headline:** The neighborhood fill of the Sector page and the Generate page now gives the sky around the whole filled sphere its bright stars, as `planetgen galaxy --center-sector` and the block fill already did.

### Fixed
- GEN.2022: the bright-star backfill after `run_galaxy.generate_sector_neighborhood` (`POST /api/sectors/<id>/generate-neighborhood`) went out from the one sector the request named (`_api_fill`, `_generate_batch_as_runs(..., center_pc=center)`), so with the default 12 pc sphere only the 30 or so cells just past its edge got stars and the rest of the sphere's edge got no 1 solar mass ring. `planetgen galaxy --center-sector ID --radius-pc 12` and `generate_block` backfill out from every new sector. All three doors now do: `_api_fill` and `_generate_batch_as_runs` no longer take a center, so the backfill stage takes the centers of every sector created since the fill began. Sector contents are unchanged (GEN.633 takes a sector to the deepest floor before its fill); only the unfilled sky around the fill is.
- `docs/design/generation/mass-backfill.md` and the docstrings of `tuning.DEFAULT_GENERATE_RADIUS_PC` and `generate_sector_neighborhood` now say it one way.
- Tests in `src/tests/test_api_fill_backfill.py`: the one path of an API fill asks the backfill stage with no center and then settles; a fill that made no sector runs neither stage.

generation-affects: none
generation-output: unchanged
