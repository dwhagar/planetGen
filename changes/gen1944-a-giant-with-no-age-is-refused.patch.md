**Headline:** A giant's heat is never worked for an age borrowed from one known planetary system.

### Fixed
- **The heat of a giant fell back to 4.6 Gyr when its star had no age** (GEN.1944, bug). `giant_heat.of` took that age, the age of one known system, for a body whose host carried none. No generated body reaches the line: a planet's star always has an age, and a planet with no star carries its own age on its host. That was traced on the five systems of the 120-system census that hold gas giants (38 calls), on 12 more of its systems (no call: a body that is no giant never asks) and on 16 planets with no star built at four masses (96 calls): 134 calls for a giant's heat, none of them with no age. The fallback is removed and a giant with no age is refused by name, so a caller that loses the age is found and is not handed a number that looks right. Generated output does not change.

generation-affects: none
