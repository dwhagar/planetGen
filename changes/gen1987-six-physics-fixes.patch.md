**Headline:** A white dwarf's radius now comes from the one integrated Chandrasekhar table, and six smaller physics and label errors are gone.

### Fixed
- **GEN.1987: a white dwarf's radius had two formulas.** `white_dwarf_radius_km` now reads the integrated Chandrasekhar table (`stellar_abundances.white_dwarf_radius_solar`); the old mass-radius constants are removed.
- **GEN.1949: a starless body's cosmic-ray dose drew a random solar modulation.** With no star there is no solar wind to shield it, so it takes the quietest-Sun modulation (the top of the range).
- **GEN.2017: a "rogue planet" is always a brown dwarf.** The labels (system page, the `--type rogue-planet` text) now say "free-floating brown dwarf"; the option value is unchanged.
- **GEN.2018: a supernova remnant's black hole core ignored its age and mass class.** It is now built as a stellar-mass black hole with the remnant's age.
- **GEN.2019: `cloud.py` held its own parsec in centimetres.** It reads `constants.PARSEC_M`.
- **GEN.2020: `clusters.py` held three literals.** They are tuning constants GC2, GC3 and GC4 in the registry (bulge distance spread 0.3 dex, inner limit divisor 3, radius growth floor 1000 pc).

generation-affects: fill
