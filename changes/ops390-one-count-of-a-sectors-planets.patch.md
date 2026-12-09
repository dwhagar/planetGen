**Headline:** The per-sector cost line and the sector's generation summary now count a sector's planets the same way: every host's planets, belts apart.

### Fixed
- OPS.390: `run_sector.sector_planet_count` (the "N planets" of the per-sector cost line, `run_galaxy.timing_line`) counted only the planets of each system's primary host, while `sector_generation_summary_lines` wrote `len(star_system.all_planets)`, every host's planets and its belts, so a binary or multiple system's sector said two different numbers. Both now read `sector_planet_count`, which counts the planets of every host (`StarSystem.all_planets`: the primary's, a wide secondary's, each member star's and each inner pair node's) and leaves the belts out. Log text only: nothing generated or stored changes.
- Tests in `src/tests/test_sector_timing_line.py`: the count leaves out belts, and for a drawn binary system with planets round a second host and a belt it is every host's planets and fewer than the bodies listed.

generation-affects: none
generation-output: unchanged
