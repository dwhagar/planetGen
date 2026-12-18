**Headline:** The dose a moon takes in the radiation belts of its planet now follows the planet's field where the belts peak, so a giant whose belts the wind limits no longer has belts thousands of times Earth's.

### Fixed
- **The peak dose of a belt scaled with the dipole moment wherever the belt sat** (GEN.1975, bug). `radiation_belts.belts_for` took Earth's peak dose times `(moment / Earth's)^0.8`. A belt the wind limits sits at a distance that grows as the cube root of the moment, so the field at its peak, `mu0 M / (4 pi R^3 L^3)`, does not grow with the moment: it is set by the wind's pressure. A giant of 5.74 Jupiter masses at 0.75 AU (a census body, 7090 planet 1) has its belts' peak at L 17 in a field of 380 nT, like Earth's outer belt (340 nT at L 4.5), and the moment gave it 7,560 times Earth's dose: its moon at 15.6 radii stored 8.0e9 mSv/yr.
- The peak dose is Earth's times `(B_pk / B_pk_earth)^3.4`, the field at the belt's own peak against Earth's at the peak of the same belt (`peak_field_t`, `EARTH_OUTER_PEAK_FIELD_T`, `EARTH_INNER_PEAK_FIELD_T`). The exponent keeps Earth at 3,000 Gy per year and Jupiter at some 2,450 times that (it was 2,700), inside the 1e2 to 1e5 of the Galileo and Juno records; that fit to Earth and Jupiter is the whole of the calibration (row RB6, tier T6, tweak L3, changed in place). The census giant has about 2.7 times Earth's peak dose. The categories of lethal doses do not change for the bodies the belts reach strongly; the number shown for a wind-limited giant's moons falls by 3 to 4 orders of magnitude.
- A stronger field no longer raises a wind-limited belt's dose (it holds it further out); a stronger wind does.

Reuse: `magnetism.VACUUM_PERMEABILITY`, `EARTH_MOMENT_A_M2`, `EARTH_STANDOFF_RP`, and `radiation_belts.WIND_PEAK_FRACTION`, `WIND_EDGE_FRACTION`, `INNER_PEAK_FRACTION` give Earth's peak distances; `belts_for`, `profile` and the moon exposure are unchanged. No new stand-in: RB6 is changed in place.

generation-affects: fill
generation-output: changed
