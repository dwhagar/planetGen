**Headline:** The heaviest body is first and a change of parent moves nobody, in one place for every caller.

### Added
- `physics/system_chain.py` (GEN.581, GEN.583, the pure half of GEN.576): `primary_first` orders a group heaviest first (equal masses by identifier, the same answer in any listing order), `barycentre` and `offsets` give the mass-weighted centre and each body's state about it (exact sums in identifier order, the same bits in any order), `reparent` and `re_primary` re-express states about a new parent with no body moving, `orbits_about` hands each member's state to `orbit_value.Orbit` with the pair's central parameter, and `check` reads a group as a system. The four copies of the swap retire to it with the pair builder and `populate(host)` (B9, B10).
