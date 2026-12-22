**Headline:** A planet or moon can now be labeled by the kind of orbit it holds, from S-type and P-type to chaotic band, marginal, hopper and unstable.

### Added
- `physics/orbit_regime.py` (GEN.2138): `classify(OrbitContext)` returns a `Regime(label, x, era_orbits)`. It reads the Holman and Wiegert S-type and circumbinary limits, the trojan stability test and the restricted three-body L1 gate, splits tadpole from horseshoe, and gives the chaotic band `X_LOW` to 1 of the limit an era length falling from 100 to 3 orbits. Stand-ins (`X_LOW`, `RETROGRADE_EDGE_FACTOR`, era lengths) carry lowercase tier tags and are replaced by the GEN.2139 calibration when it lands. Nothing reads it yet (reader GEN.2158).
