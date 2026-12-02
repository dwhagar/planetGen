**Headline:** The tests that scatter stars into a bare database now store the galaxy's shape first, so charting a star alone finds it.

### Fixed
- TEST.896: `tests/test_api.py::test_generating_an_uncharted_star_builds_a_standalone_system_and_takes_it_off_the_list` got 400 "the galaxy has no stored shape" since GEN.1929, because its `_scatter_stars` helper stored only `bright_stars` rows, and charting a star alone now builds it in its sector's galaxy (the stored shape and seed). A real galaxy always has a stored shape, so the helper seeds one with `tests/test_bright_star_scatter._seed_galaxy` (reused); the route is unchanged. The other users of `_scatter_stars` (`tests/test_count_cache.py`, the other uncharted-list tests in `tests/test_api.py`) pass with it.

generation-affects: none
generation-output: unchanged
