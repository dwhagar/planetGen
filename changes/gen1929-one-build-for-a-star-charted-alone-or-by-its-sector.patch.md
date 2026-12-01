**Headline:** A scattered star charted on its own now gets the same system its sector's fill would build for it.

### Fixed
- GEN.1929: `POST /api/uncharted-systems/<id>/generate` built the star's system from a bare recipe (its population and its cluster's history), while the sector fill built the same row from the run's arguments with the place's terms (`PLACE_TERMS`: how far the passing stars let a planet, a wide companion or a comet orbit) and marked a pre-placed O or B star a runaway when its seed says so. Away from the Sun's neighbourhood the single-star route used the solar neighbourhood's terms instead (on the test galaxy's star: a planet limit of 1013 AU against the sector's 256 AU, a comet cloud edge 160 times wider), so the two routes drew different planets and comets for one row. Both now call one build, `run_sector.build_bright_star_system`: the single-star route builds over a fill context of the star's own sector (its profile, stored tree and cluster), under the galaxy's seed and shape and at the sector's distance from the galactic center. Charting a star alone and charting its sector now give the same system (`tests/test_gen1929_one_chart_config.py`). The sector fill's own output is unchanged.

generation-affects: none
generation-output: unchanged
