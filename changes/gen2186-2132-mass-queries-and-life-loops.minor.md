**Headline:** Every mass object now answers where it will be, what it weighs, its Hill radius, its Roche limit and what point of mass it is, and the life ledger's loops can be read.

### Added
- `MassObject.position_at(seconds)`, `mass_at`, `hill_radius_m` (at the axis or the pericentre), `roche_limit_m`, `gravity_source` (GEN.2186, GEN.2184): the questions every body answers the same way, from the smallest asteroid to the biggest black hole. They read the body's own state vector and its primary's pull; nothing is drawn and nothing is stored.
- `physics/life_loops.py` (GEN.2132, C5): the feeding links between the ledger's reactions, the loops they close with their gain and a sign the climate sets (1 until GEN.2094), the reactions that compete for a species, and the share of reactions in the biggest loop.

### Changed
- One Hill formula (GEN.2186): `scatter.hill_radius_au`, `body_status.hill_radius_au` and `orbits.calculate_hill_sphere` now call `relations.hill_radius`. The first two had left the body's own mass out of the denominator, which is 0.03 percent for a Jupiter; where a screen lands within that of its threshold the result can move, so the change needs a paired census and an epoch with the rest of bundle B9.
