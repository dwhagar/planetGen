**Headline:** A black hole, neutron star or planetary nebula that has companion stars now has them in the galaxy.

### Fixed
generation-affects: scatter, fill, population, derived
- **A scattered remnant's companions were drawn and thrown away (GEN.1893).** A black hole, neutron star or planetary nebula row stored a tree of companion stars at scatter time, but its sector's fill built the remnant alone and never read the tree. The fill now builds the remnant as the head of its tree: its companion stars hang in the stored orbit nodes, are made at the age and [Fe/H] the tree was drawn at (the birth [Fe/H] of the row's place), and the build spends the row's stored members and nodes. A remnant that missed its planet roll keeps no bodies of its own while its companions keep theirs, and the companions' bodies see the remnant's light, wind and a pulsar's spin-down power through the radiation field. Retires GEN.315 and GEN.264.

### Changed
- `scatter_members` gains `tree_age_yr` and `tree_fe_h` (schema v283).
