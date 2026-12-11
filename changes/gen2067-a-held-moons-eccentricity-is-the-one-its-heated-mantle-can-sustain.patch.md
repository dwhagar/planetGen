**Headline:** A moon the evection resonance holds is held at the eccentricity its own heated mantle can sustain, not at one whose tide would boil its surface

### Fixed
- GEN.2067 (bug): the eccentricity at which the evection resonance holds a moon (GEN.1750) is the one its heated mantle can sustain. The share of the resonance's growth the tide takes back was read from the moon's cold `k2/Q` alone, so a rocky impact moon of 2,185 km at 5.9 radii of a 0.635 Earth-mass planet was held at 0.323 and dissipated 145 kW per m2, which asked for 36,201 K and tripped the ionization ceiling (`CeilingReached` in `test_moon_composition`, seen on the Train 75 head). `evection.held_state` now takes the larger of the cold rate and the rate the power of `interior_heat.eccentricity_tide_w` at the held eccentricity gives (the one `orbit_elements.settled_eccentricity` uses), and holds the eccentricity where the two agree; `moon_orbits.Moon` gains `heated_damping_rate_s` and `moon_history` fills it. A moon whose tide is no hotter than the cold rate says is held as before.

generation-affects: fill
generation-output: changed
