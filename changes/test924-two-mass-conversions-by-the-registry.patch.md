**Headline:** The two last hand-written mass multiplies go through the unit registry, with no generated number moved.

### Fixed
- TEST.924: `test_mass_conversions` was red on main for two hand multiplies by a mass constant: the gap-opening giant's mass floor in the refractory-inclusion zone law (`physics/cai_zone.py`, GEN.1992) and the rogue planet's mass bin in the store (`db/store.py`, DB.136). Both now use `unit_registry.converter`, which is bit for bit the hand multiply and divide, so nothing generated changes.

generation-affects: none
generation-output: unchanged
