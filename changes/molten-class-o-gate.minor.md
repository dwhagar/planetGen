**Headline:** Class O is the molten world: a body whose stored surface lava covers at least half of it.

### Changed
- A new hard `molten` gate in `planet_class_fit.json` (true for O, false for every other terrestrial row, null for giants), read from the new `lava_surface` quantity; a molten body is O and never N, Q, Z, A, S, C or D (GEN.2288).
- The letter O leaves `reserve`; the class text, the quantity and the tests are added. The two `test_web_generate` tests that used the retired class O ask for class F.
- Moves the letter of every molten body (about 0.13 percent of rocky bodies); a derived refill of stored classes and the paired census come with the 8.1 rebaseline.
