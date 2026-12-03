**Headline:** A planet that spins backwards (a tilt over 90 degrees) no longer reads its own corotating moon as raising a tide at twice the spin rate, so no moon heats a planet by a hundred petawatts out of a sign mismatch.

### Fixed
- GEN.1999 (bug): `tidal_heating.moon_tides_of` signed the planet's spin against its orbit round the star (a tilt over 90 degrees makes it negative) but the moon's rate against the planet's spin (the `retrograde` flag), so a prograde moon of a backward-spinning planet had the opposite sign to the spin: a moon at corotation was read as out of step by twice the spin rate. The stored planet of TEST.907 (7.27e24 kg, 92 hour backward spin, a moon of 1.12e23 kg at 111,000 km, at corotation) was heated by 9.85e16 W from that one moon, against a spin energy of 2e28 J. The moon's rate now takes the sign of the spin it is measured against, so the tide of a moon at corotation is zero at every tilt and a moon that goes round against the spin is still out of step by twice the rate. No clamp: the rate was wrong, not its size. Tests: `tests/test_moon_tide_against_a_retrograde_spin.py`, which builds the stored planet from its numbers so no draw change can empty it (TEST.907).

generation-affects: fill
generation-output: changed
