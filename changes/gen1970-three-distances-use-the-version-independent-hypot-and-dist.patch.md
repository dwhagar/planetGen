**Headline:** The galactic tide's radius, the bright-star scatter's reach and the scattered-nebula reach now use the version-independent `detmath.hypot` and `detmath.dist`, so they come out the same on any Python.

### Fixed
- GEN.1970: `tests/test_reproducible_draws.py` holds generation and read code to `planetgen.util.detmath` for `hypot` and `dist` (Python's `math.hypot` and `math.dist` change their last bit between versions). Three places still used the `math` ones: `galaxy/galactic_tide.py` (`tide_at`: the radius in the plane, GEN.1466 slice 1), `generation/bright_stars.py` (the reach of a sector's young-star factor) and `db/query.py` (`galaxy_scattered_nebulae_in_box`: half the box's diagonal, a read path). All three now use `detmath`, which adds the squares left to right. The two generator ones can move the last bit of a value (about one in six of random inputs differs in the last bit), so the note says the output changed.

generation-affects: fill
generation-output: changed
