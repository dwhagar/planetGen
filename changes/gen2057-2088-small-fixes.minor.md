**Headline:** A request for a phase quantity of no family is refused by name, and the Class M meter now draws at the galaxy's Life energy default.

### Fixed
- `planet_classes.quantity_entry` accepted `phase_<anything>` as a request quantity that nothing could meet (GEN.2057). It now refuses a phase quantity that names none of the five families (`phase_gate.FAMILIES`), and a request that names one gets the same message as any unknown quantity.

### Changed
- The `sunlike` sample of `scripts/class_census.py` that the Class M meter draws sets `LIFE_ENERGY` to `tuning.LIFE_ENERGY_DEFAULT` (+0.7), as a generated sector does (GEN.2088). The meter read 42.5 per 1,000 at energy 0 and about 51 at the default, so every later number now compares with the default's. Stored output does not change; the baseline is to be rerun once on the cloud box (a cloud job).
