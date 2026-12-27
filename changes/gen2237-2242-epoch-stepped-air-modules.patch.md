**Headline:** The first six modules of the epoch-stepped air model: ledger, fluxes, nitrogen and argon, integrator, life coupling and the flame-temperature oxygen limit, none wired yet.

### Added
- **`physics/air_state.py`, `air_fluxes.py`, `air_nitrogen.py`, `air_integrator.py`, `air_life.py`, `flame_limit.py`** (GEN.2237 to GEN.2242, slices E1 to E6 of `docs/design/composition/epoch-stepped-air.md`): the state and conservation ledger (every element and the reducing equivalents, over air, ocean, crust, mantle, core, melt, space and delivery), the flux laws on it (escape per species lightest first, photolysis, outgassing, silicate and oxidative weathering, phase changes, delivery), the nitrogen sinks and the 40Ar clock, an implicit integrator, a class's carbon fixed as gas changes in the order the reagents allow, and the oxygen cap from flame temperature for any diluent. Nothing reads these modules yet; the swap is slice E7.

**Generation affects:**
- nothing (new modules and their tests; nothing wired).
