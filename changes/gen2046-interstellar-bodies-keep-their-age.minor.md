**Headline:** An interstellar comet and an asteroid field now keep the age of their material, so their isotope lines no longer assume the Earth's 4.5 billion years.

### Added

- GEN.2046: `interstellar_comets` and `asteroid_fields` gain `age_gy` (migration 0291, NULL for a row made before, nothing backfilled). The age is drawn as a rogue planet's parent age is (`rogue_age.draw_age`, from the galaxy's age law of the sector's population, else the rogues' flat 0.1 to 10 Gyr window) on a stream of the body's own, so no other body, draw or stored number moves.

### Changed

- The sheet's isotope lines of an interstellar comet or a field work at the stored age; a body with no age (a row made before 0289) prints no isotope lines. `ROGUE_EARTH_REFERENCE_AGE_GY` is now read only by the rogue giant's cooling scale (GEN.1956 left it in `describe/sheet.py` as a named stopgap).

generation-affects: fill
generation-output: changed
