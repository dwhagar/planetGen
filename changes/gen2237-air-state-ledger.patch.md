**Headline:** The state and conservation ledger of the epoch-stepped air model (slice E1, no flux yet).

### Added
- **`physics/air_state.py`** (GEN.2237, E1 of the epoch-stepped air design): the moles of every species in every reservoir (air, ocean, crust, mantle, core, lost to space, delivered from outside), a ledger that counts each element and the reducing equivalents (electrons) over all places, `check_balanced` and `apply` that refuse a flux that drops an atom or an electron or empties a reservoir below zero, and `read`, the labels (dominant gas, partial pressures at the body's gravity and radius, reduced or oxidized) computed from the finished state. No gas is the inert one. Nothing reads the module yet, so no stored output moves.

**Generation affects:**
- nothing (a module and its tests; no flux law, nothing wired).
