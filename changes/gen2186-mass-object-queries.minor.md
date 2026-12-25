**Headline:** Every mass object answers where it will be, what it weighs, its Hill radius, its Roche limit and what point of mass it is.

### Added
- `MassObject.position_at(seconds)`, `mass_at`, `hill_radius_m` (at the axis or the pericentre), `roche_limit_m`, `gravity_source` (GEN.2186, GEN.2184): the questions every body answers the same way, from the smallest asteroid to the biggest black hole. They read the body's own state vector and its primary's pull (`kepler.universal_step`, `relations.hill_radius`, `relations.roche_limit`); nothing is drawn, nothing is stored and nothing in generation calls them yet. The three live Hill sites (`scatter`, `body_status`, `orbits`) move onto the one formula in the physics PR, which needs the paired census.
