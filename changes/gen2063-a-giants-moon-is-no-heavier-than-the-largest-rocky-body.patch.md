**Headline:** A giant of over 500 Earth masses no longer draws a captured moon heavier than the largest rocky body the model builds, which crashed the build.

### Fixed
- GEN.2063 (bug): `planets.moon_size_limits` allowed a moon of a tenth of its parent's mass, and a giant's captured moon of planet size (`planet_moons.draw_exchange_moon`, held to that limit) is built as a terrestrial, whose structure solver takes at most `bulk_structure.SOLVER_MASS_EARTH` (50 Earth masses): a seeded system gave a moon of 56.7 Earth masses and the build raised `OutsideRange`. The mass limit is now the smaller of the tenth and that solver limit (a body over it would have held gas, so it is the model's largest rocky body, not a tuning). It moves the captured-moon draw only for a parent over about 500 Earth masses (1.6 Jupiter masses); every other body is as before.

generation-affects: fill
generation-output: changed
