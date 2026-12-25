**Headline:** The integrator no longer stalls when two bodies close: its step tolerance stays above the rounding floor of the positions.

### Fixed
- The IAS15-class pass (GEN.343) asked for an error smaller than the arithmetic could confirm once two bodies were within about 30,000 km of each other 1 AU from the origin, and its step shrank to nothing. The tolerance is now at least four times the rounding floor of the closest pair, so a close pass reaches its contact in a few hundred steps whatever the machine's rounding.
- The new libraries sum with `detmath` (the same bits on every machine) instead of BLAS, `math.hypot` and `numpy.dot`, and convert masses with the unit registry.
