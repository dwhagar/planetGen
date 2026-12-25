**Headline:** What pulls on a body comes from one rule at every level, from a moon to a star system.

### Added
- `physics/gravity_sources.py` (GEN.2210, the gravity library of GEN.2209): `sources(root, body)` lists the point masses that pull on a body of a tree of groups, from its own host's members up the chain to the top (a member with members of its own is one point, each mass is counted once, the body's own members move with it), with the cell summaries of `gravity_tree` as extra points; `pull` sums them exactly through `gravity_field`. The propagator and the cluster state read it when the engine is wired (GEN.2208, GEN.2160).
