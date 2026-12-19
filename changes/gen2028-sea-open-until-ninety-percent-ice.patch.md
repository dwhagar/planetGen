**Headline:** A sea counts as frozen over only when the albedo law's ice covers 90 percent of the world (about 242 K mean), not at the first degree under 273.15 K, so cold worlds with an open belt keep an open ocean.

### Fixed
- **A world at 260 K was a frozen ball while its own albedo law gave it 30 to 45 percent ice (GEN.2028).** The sea branch of `hydrosphere._generate_surface` took the whole sea as ice at any mean temperature under the melting point, though the climate law of the same world already leaves the lowest latitudes open until the ice share passes 90 percent. One meaning of frozen now: the sea has open water above `hydrosphere.frozen_over_below_k()` (the law's 90 percent point, `FROZEN_OVER_ICE_SHARE`; the open part is at the melting point at least). Brine and concentrated-salt seas keep the cold branch. Sourced: the glacial Earth was open at the equator with 30 to 45 percent ice; waterbelt states of the 3D studies are open-sea worlds. Tier: educated guess from physics, tweak L1 (TODO's ruling 12-10, option 1 of three).

**Generation affects:**
- the hydrosphere state, ocean fraction and the water layer of every body with a mean temperature between about 242 and 273 K; the seeds change, no epoch is claimed here.
