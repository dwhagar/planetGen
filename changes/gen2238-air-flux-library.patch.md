**Headline:** The flux library of the epoch-stepped air model: escape per species, photolysis, outgassing, weathering and delivery on the ledger (slice E2, nothing wired).

### Added
- **`physics/air_fluxes.py`** (GEN.2238, E2 of the epoch-stepped air design): each flux of the design as a pure function of the state and the numbers its law reads, returning a ledger flux. Thermal escape of every species from the exobase, then the XUV energy-limited mass handed lightest first, each species held to what the rest of the air can carry up to it; water photolysis; outgassing as mantle species moved to air under a speciation the ledger must accept; silicate weathering at the absolute GP20 rate (no Earth identity, no net burial share); oxidative weathering of crustal iron; delivery from outside. `EARTH_ANCHORS` lists the Earth-levelled values the library does not use and why each is still open. Nothing reads the module yet.
- **`physics/air_state.py`**: silicon dioxide and calcium silicate as species of the ledger.

**Generation affects:**
- nothing (a module and its tests; nothing wired).
