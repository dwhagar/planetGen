**Headline:** A moon the size rule dropped no longer comes back, bare, when the integration of its planet's moon history fails

### Fixed
- GEN.2065 (bug): when no integrator finished the history of a planet's moons (`moon_orbits.IntegrationFailed`, TM8 of GEN.1816: the moons are read at birth and the inspiral times decide), `moon_history.apply` put every born moon back, without the size rule `_settle` holds the moons that stay to (`planets.moon_size_limits`). A moon `planets.drop_unstable_moons` had taken out for being too big for its planet returned with no air, class or spin (seed 3 of `test_dropped_moon_stays_dropped`, the impact moon of a 0.15 Earth-mass planet: 6.2e22 kg against a limit of a tenth of the planet's mass after the planet was made smaller). The born moons that no longer fit the planet are now left out on that path as they are on the other (GEN.1856 guarded only the integrated path).

generation-affects: fill
generation-output: changed
