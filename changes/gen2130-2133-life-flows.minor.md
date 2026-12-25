**Headline:** A world's life flows can be checked for closure of carbon, nitrogen, sulfur, iron and charge, and its production can be carried up the food chain.

### Added
- `physics/life_flows.py` (GEN.2130 closure, GEN.2133 ladder): `species_balance` and `residuals` give the net of every species and element for a set of reaction fluxes against what leaves the cycle, with an acid-base pair as one pool; `ladder` and `steps_above` carry a production up the food chain at `TROPHIC_TRANSFER_EFFICIENCY` (0.10, a stand-in at tier T2, tweak L1). Nothing reads it yet; the class code that fills the fluxes is the rest of GEN.2129 and GEN.2130, which move output.
