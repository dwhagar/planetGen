**Headline:** A planet's moon history run again now gives the same moons, and a stored interstellar body's sheet shows its age

### Fixed
- The moon history of a planet read each moon's tide (its damping rates) from the moon as the first run left it, and a hot moon held in a resonance flipped between two places run after run (a moon at 2.5e-5 au went to 1.1e-4 au and back). The rates are now read from the moon as it was the first time the history ran, kept in its build record, so a planet made again (a moved planet, a restored system) gets the moons it was born with.
- A star's-limit log line is kept once per body in the build record, not in a private attribute of the planet that the stored-output guard has no home for.
- The sheets of an interstellar comet and an asteroid field show the age of their material, which GEN.2046 stored without a row for it, and the fudge ranking page was rebuilt.

generation-affects: fill
generation-output: changed
