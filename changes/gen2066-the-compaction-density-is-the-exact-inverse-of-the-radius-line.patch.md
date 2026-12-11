**Headline:** The density of a small body of a given radius is now exactly the one its mass and radius imply, so a moon built from the one and checked against the other agrees

### Fixed
- GEN.2066 (bug): `compaction.compacted_density_kg_m3` is now the exact inverse of `compacted_radius_km`: the mass the table's radius-by-mass line gives for a radius, over its volume. The table's own density column, interpolated separately, was up to 0.6 percent off the radius line just under 1e20 kg (where the porosity taper starts), so a moon of 8.7e19 kg built from the one and checked against the other came out 0.55 percent light; the large trans-Neptunian moons that GEN.2049 places at the floor mass of 8.7e19 kg made such moons common enough for the 0.5 percent test of `test_moon_composition` to fail on the Train 75 head. A body drawn by radius (a moon of `bulk_draw`, a belt member's density) now has a mass that differs from before by under 1e-5 over almost all of the table and by up to 0.9 percent for a body of about 300 km at the icier rock fractions; a body drawn by mass keeps its radius. The round-trip test is tightened from 1 percent to 1e-9.

generation-affects: fill
generation-output: changed
