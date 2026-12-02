**Headline:** The tidal radius and the stand-in light-field budget convert masses with the unit registry, and the mass conversion test is green again.

### Fixed
- TEST.903: two hand multiplies by a mass constant that GEN.1913 added (`physics/galactic_edge.py`, `physics/topup_field.py`) go through `unit_registry.converter`, in the same order of operations, so every generated number stays the same to the last bit. `test_mass_conversions.py` passes again.

generation-affects: none
generation-output: unchanged
