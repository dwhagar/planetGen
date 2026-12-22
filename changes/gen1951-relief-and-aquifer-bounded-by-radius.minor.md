**Headline:** The sea relief and the water layer of a small body no longer reach deeper than the body is wide.

### Fixed
- `hydrosphere.relief_scale` bounds the relief (1 / g) so the deepest basin or highest ground is no farther than the body's radius (GEN.1951): water-rich small bodies had land and water columns deeper than the body. `ocean_fraction` and its four readers pass the radius.
- `aquifers.layer_km` ends the water layer at the body's radius (GEN.1952, merged into GEN.1951): nine class D bodies had a layer below their centre.
Small water-rich bodies change: a paired census and an epoch (cloud).
