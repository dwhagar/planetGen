**Headline:** Four tests that still named retired or changed things now match the code.

### Fixed
- **`test_system_interests`** builds its systems with class M instead of the retired class O; **`test_galaxy_shape_density_settings`** expects the arm contrast default of 0.7 that GEN.2085 set; **`test_web_browser_slow_pages`** expects "about 5s left" as the page writes it; **`test_no_sleep_in_commands`** lists the two pauses of the engine's wait to start and of the server-wait retry, both with their reasons.

**Generation affects:**
- nothing (tests only).
