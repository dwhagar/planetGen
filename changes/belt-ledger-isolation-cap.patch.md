**Headline:** A metal-poor star's belt no longer turns into hundreds of tiny planets.

### Fixed
- A metal-poor star's belt no longer holds hundreds of bodies heavier than the isolation mass of its stretch, so it no longer turns them into planets (one system held 194 planets of about a fifth of Ceres' mass). The belt's ledger now stores no body over that mass (`belt_ledger.max_body_kg`); the mass the size law put above it stays in the belt's remainder. This replaces the rule that every member over the oligarch mass is made a planet (GEN.1561), so at most the ten heaviest round members are promoted.
