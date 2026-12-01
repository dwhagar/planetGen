**Headline:** The web app starts again: the galaxy's mass-table modules no longer import each other in a circle.

### Fixed
- Release 8.0.4973 failed at the update's last stage with a circular import (`galactic_orbit`, `potential`, `enclosed_mass`, `superbubble_field`, `nebula_field`, the nebula module, back to `galactic_orbit`). `galactic_orbit` now imports `potential` where it is used `enclosed_mass` imports `superbubble_field` where it counts columns (the update imported them first through the nebula field, the sector module, the asteroid field and `mass_object`), and a test imports each of these modules first in a fresh process.

generation-output: unchanged
