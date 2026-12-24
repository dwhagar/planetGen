**Headline:** Surface ice and the tidal lock estimate no longer take a made-up star age when a body has none.

### Fixed
- **`test_no_law_takes_the_rogue_reference_age_for_a_missing_one` was red on main** (CI 12-23): `hydrosphere._surface_ice_stands` (GEN.2029) and `runaway_history.is_locked` read `star.age or tuning.ROGUE_EARTH_REFERENCE_AGE_GY`, the silent 4.5 Gyr GEN.1956 removed from every other law. The ice law now reads `star_age.of_body` (a body with no age is refused, like the interior heat laws), and `is_locked` answers False for a star with no age, as its docstring already said for a body with no star, age or distance. The test's list of holders no longer demands that `rogue_surface` still holds the constant (GEN.1982 took it out); no other file may.

**Generation affects:**
- nothing for bodies that carry their star's age (all generated ones).
