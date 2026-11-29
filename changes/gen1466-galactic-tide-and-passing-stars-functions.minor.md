**Headline:** The galaxy's tide and the stars that pass are now worked out as functions, ready to set a system's outer edge.

### Added
- **GEN.1466 slice 0: `physics/galactic_edge.py`.** The tidal radius of a star or a wide pair from the galaxy's tidal stretch and the star's angular speed about the galactic center (the Jacobi radius, which for a point-mass galaxy is the Hill sphere the system uses now), and the passing stars: their rate through a distance with gravitational focusing, the distance of the closest pass in an age, and the orbit size the passes' summed kicks shake out of a system (`ENCOUNTER_KICK_OVER_ORBIT_SPEED`, registry row TD1 of 6.341, tuned so a pair of 2 solar masses keeps its separations inside 0.1 parsec in 10 Gyr). Nothing reads them yet: slice 1 wires them into the system's ceiling, the comet cloud and the stability of very wide companions. `test_galactic_edge.py` holds the functions to their closed forms and to the Hill sphere.
- Two references added: [R5381] (the galactic tide on a star's comet cloud) and [R5382] (the dynamical fate of wide binaries).

generation-affects: none
generation-output: unchanged
