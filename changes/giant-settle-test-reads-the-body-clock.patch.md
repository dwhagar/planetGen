**Headline:** The close-in planet circularisation test reads the planet's own age instead of its star's.

### Fixed
- `test_giant_settle` compared a settled eccentricity with the star's 13.8 Gyr; the planet is settled at its own age (GEN.2142), which is the star's less the time its disk and its assembly took, so the test asks the body clock.
