**Headline:** The Earth analog script no longer inherits a ring or an oddity from the generated system its planet is taken from, so its class M counts cannot swing with a ring the Earth does not have.

### Fixed
- **The Earth analog kept the ring of the planet it was built from (TEST.869, GEN.1923).** `scripts/earth_analog.py` takes its planet from the generated system of seed 4001 and overwrites only mass, radius, orbit, day length and tilt. On main that planet carried a narrow ring of a disrupted moon (optical depth 0.40), which shades the surface and held the Earth-water row's cold extreme over class M's bound; when GEN.1911 reshuffled that system the ring went and the class M count fell from 53 to 38 of 140 (64 to 50 of 800 sampled). `_clear_inherited` now clears every `ring_` field and the oddities (a tilt row W1 in the same draw), so the analog has none whatever seed 4001 gives; a test builds the planet and checks it. The baseline does not change (the renewed baseline of Train 69 already has no ring; a paired run of the first 30 trials shows no trial changing).

generation-affects: none
