**Headline:** The test that pins the model galaxy's speed at the Sun now follows the lighter spiral halo of GEN.618.

### Fixed
- **`test_the_whole_galaxy_turns_at_the_sun_at_the_speed_the_model_gives` was red on main (TEST.864).** The pin was 215.8 km/s; GEN.618 (Train 61) bent a spiral's halo onto the largest spirals' halos, so the test galaxy's halo is 2.24e12 solar masses, not 3.18e12, and its pull at the Sun is 132.49 km/s, not 139.95. The whole is 211.0 km/s (the stars' 164.2 and the halo's 132.5 in quadrature) and the stars-and-halo figure 193.5; the tolerance stays 3. The star formation coefficient change (GEN.1202) moves nothing here. No generator change.

generation-affects: none
generation-output: unchanged
