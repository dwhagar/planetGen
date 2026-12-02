**Headline:** A rogue planet's page now names the mass class of its mass, and a transitional rogue giant lists as a gas giant in the Phenomena table.

### Fixed
- **Every ejected rogue planet read "Mass Class: Terrestrial" (DB.136).** `store.insert_rogue_body` never wrote `mass_bin`, so the column's default stood for all of them, a 300 Earth mass giant too. The row now carries the bin of its mass, from `rogue_topup.mass_bin_of`, the one function the top-up's rogues use (a body lighter than the lightest bin is `terrestrial`).
- **A transitional rogue giant listed as terrestrial in the Phenomena table (DB.137).** The descriptor, and `idx_rogue_planets_descriptor_name` that serves its sort, told a gas giant by `planet_type = 'gas'`; it now uses the page's rule, `body_type = 'g'`. Migration 0285 builds the index again (schema v285); no stored value changes.

generation-affects: fill
generation-output: changed
