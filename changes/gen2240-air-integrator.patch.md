**Headline:** The implicit integrator of the epoch-stepped air model: laws, events and fast species stepped through a body's ages (slice E4, nothing wired).

### Added
- **`physics/air_integrator.py`** (GEN.2240, E4 of the epoch-stepped air design): backward Euler on the ledger state with a damped Newton solve and a finite-difference Jacobian, so no reservoir can go below nothing and a short lifetime cannot overshoot; steps halved when the solve fails or a reservoir moves too far and lengthened when the air is quiet; every step checked for the conservation of every element and the reducing equivalents; event pulses applied at their age; a `settle` hook for fast species; a deterministic run with a cost ceiling test. Nothing reads the module yet.

### Changed
- **`physics/air_state.py`, `air_fluxes.py`, `air_nitrogen.py`**: a flux is held to what a reservoir held at the start of the step (`AirState.held`), so the implicit solve is not truncated by its own iterate.

**Generation affects:**
- nothing (a module and its tests; nothing wired).
