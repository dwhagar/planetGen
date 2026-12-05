**Headline:** A small body that the satellite-share table says is a binary now gets its satellite, from one lightest-moon rule that the hosting gate and the moon generator share.

### Fixed
- GEN.1996 (bug): `planets.generate_moons` held every parent to a fixed lightest moon of `tuning.MOON_MIN_MASS_KG` (1e20 kg), so a body under about 1e21 kg that the hosting gate's `satellite-share` table drew as a binary (5.5 to 22 percent) was given no moon: 0 of 322 small bodies in a census of 120 systems against 18 expected, while the gate itself held bodies to a 10 m satellite (two rules for one question). `hosting_gate.lightest_satellite_kg` is now the one rule: a small body's lightest satellite is `tuning.SMALL_BODY_MOON_MIN_MASS_RATIO` (1e-3) of its own mass, never under the floor-sized satellite; any other host keeps `MOON_MIN_MASS_KG`. `can_host` (the fit, the stable zone's inner edge) and `generate_moons` (through `planet_kind.draw_moon_mass_kg(min_kg=)`) both read it, and a small body takes one satellite. Stand-in row SBM1 (6.344). Named gaps: the size ratio of real small-body binaries (GEN.1997), triples, the moon rate of large trans-neptunian bodies (GEN.1998). Tests: `tests/test_small_body_moons.py`.

generation-affects: fill
generation-output: changed
