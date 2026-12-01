**Headline:** The galaxy's mass table is worked out once and kept, so a sector no longer waits a minute and a half for it before its first star.

### Fixed
- Every unit a worker forked worked out the galaxy's enclosed-mass table again before its first system (85 seconds on the lane's box since the superbubbles' young factor entered the density, GEN.395), so the first sector of a run, and each sector a new worker took, waited for it. It is now worked out once for the shape and the code and kept in the table folder beside the star tables (`band_table_cache.kept_by_code`), one process building it while the others wait for it. The numbers are the same to the last bit (TEST.873: the interrupted-run test saved no sector in 480 seconds).
- The interrupted-run test (TEST.873) used 16 systems a sector, which took 8 minutes for the first sector (the workers solve each system's air), and left the supervisor its run started alive, so the next case's jobs were held behind a supervisor reading a dropped database. It uses 4 systems and ends the supervisor and its templates at the end of each case.

generation-output: unchanged
