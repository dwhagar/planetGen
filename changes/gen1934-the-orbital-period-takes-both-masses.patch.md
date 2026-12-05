**Headline:** A planet or a moon goes round in the time the two masses together give, where it was the primary's mass alone.

### Fixed
- **The stored orbital period left out the body's own mass** (GEN.1934, bug). `planets.calculate_orbital_period_years` is Kepler's third law for two bodies, `T = sqrt(a^3 / (M + m))`, and a planet or a moon passes its own mass (`Planet._draw_body`, `validation.reconcile_moved_planet`, `validation.refresh_moon_orbit`, `planets.move_orbit`). The distance a body stores is the size of its orbit about its primary, and that orbit turns at the rate of both masses: a moon with 7 to 9 percent of its planet's mass was stored with a period 3.5 to 4.5 percent long, a giant of 3 Jupiter masses round a tenth of a solar mass 1.4 percent long, an Earth round a Sun by 1.5 parts in a million. The state vector and the motion along the orbit take their gravitational parameter from the stored period (`Planet.orbit_mu_au3_per_year2`), so they follow. A comet or a station, whose mass is nothing beside its primary's, calls the law as before.
- Checks of the law on measured pairs (checks, not inputs): two bodies of 1.303e22 kg and 1.586e21 kg 19,596 km apart go round in 6.387 days (the primary alone gives 6.77), and a planet and moon of 5.9722e24 kg and 7.342e22 kg at 384,399 km in 27.28 days, within the 0.2 percent by which a star's pull lengthens the measured 27.32 (the primary alone gives 27.45).

generation-affects: fill
generation-output: changed
