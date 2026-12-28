**Headline:** A chemical class's production is no longer cut a second time by its share of Earth's fuel supply.

### Changed
- **Fuel supplies (GEN.2225).** `h2_supply`, `donor_supply` and `radiolytic_h2_supply` still gate whether a class is supported, but no longer multiply its production, which already counts the fuel's electrons. Class 2's `npp_per_unit` is removed.
