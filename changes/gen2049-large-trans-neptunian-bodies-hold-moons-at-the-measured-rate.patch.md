**Headline:** The large bodies of a star's trans-Neptunian belt, the dwarf planets, now hold a moon about 85 times in 100, as the large trans-Neptunian objects of the Solar System do, not 1 time in 12.

### Fixed
- GEN.2049 (bug): a body of 500 to 1,500 km radius past 10 snow lines of its star, a dwarf planet of the belt, took the giant-impact chance of a terrestrial planet (1 in 12) for its moon: 36 of 542 such bodies in 88 systems had one. Six of the six trans-Neptunian objects over about 1,000 km across have a known satellite (Pluto 5, Haumea 2, Eris, Makemake, Gonggong and Quaoar 1 each; Sedna, at the size cut, has none found). `hosting_gate.impact_moon_chances` gives such a body the first moon with the chance `tuning.LARGE_TNO_MOON_CHANCE` (0.85) and each further moon with `tuning.LARGE_TNO_FURTHER_MOON_CHANCE` (1 in 3, two of the six hosts have more than one); every other body keeps the terrestrial chance. The moon's mass and orbit are the existing draw's. Stand-ins LT1 to LT3 of section 6.346 of the gap-filling plan; sources [R5411], [R5412] and [R5413]. New tests in `tests/test_large_tno_moons.py`.

generation-affects: fill
generation-output: changed
