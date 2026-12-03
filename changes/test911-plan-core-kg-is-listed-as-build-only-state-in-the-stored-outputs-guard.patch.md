**Headline:** The stored-outputs guard says why a giant's plan core is not stored, and is green again.

### Fixed
- TEST.911: GEN.1925 carried the giant's heavy-element core on `Planet.plan_core_kg` so the system's ejected planetesimals can be held to the giants' cores while the system is built. `test_stored_outputs.py` found a public attribute of a planet with no column and no `HOMES` line. The attribute is build-time state: its result (`star_systems.planetesimals_ejected_kg`) is stored, and a giant read back is never built again, so it gets a `HOMES` line that says so, in the way `plan_slot` and `primary_mass_kg` do. No guard exception, no column, no generation change.

generation-affects: none
generation-output: unchanged
