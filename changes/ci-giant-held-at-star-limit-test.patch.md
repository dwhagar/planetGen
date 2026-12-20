**Headline:** The test that reads a giant's stored temperature back from its air now knows a giant held at its star's limit.

### Fixed
- **`test_every_generated_body_stores_the_density_scale_height_and_greenhouse_its_mixture_gives` was red on main.** A giant whose air asks for more than its star can give is held at the star's limit (GEN.1957); its stored greenhouse factor is the one at the held temperature, as for a surface held at the moist limit (GEN.1579), and the test expected the unheld warming. It checks the stored factor against the held temperature now. No generator change.

**Generation affects:**
- nothing (test only).
