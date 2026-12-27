# The interface the air loss law must fit (E7d, GEN.2213 and GEN.2204; note of 12-26)

The loss law is built by its own thread. It plugs into the epoch-stepped air through `physics/air_fluxes.py` (PR 8004) and the ledger of `physics/air_state.py`; this note is what it may rely on and what it must give back.

**Reservoir names** (`air_state`): places `AIR`, `OCEAN`, `CRUST`, `MANTLE`, `CORE`, `MELT`, `LOST` (what has left for good), `DELIVERED` (the negative of what fell on the body). Species are formula strings of `air_state.SPECIES`; an air holds only `GAS_SPECIES`. Nothing is the "inert" gas.

**What the law returns.** A function that, given the step's numbers, returns the moles lost per species over the step as `{species: mol}`; `air_fluxes.escape_flux(state, losses_mol)` turns it into the ledger flux (held to what the air has, `AIR` to `LOST`, balanced by construction). The integrator calls laws as `law(state, years) -> Flux`, so the loss law is wrapped as `lambda state, years: escape_flux(state, losses(state, years))`.

**Pieces already there to reuse, not rebuild:** `air_fluxes.jeans_rate_mol_yr(species, number_density_m3, exobase_k, gravity_m_s2, exobase_radius_m)`; `air_fluxes.diffusion_cap_mol_yr(species, fractions, gravity_m_s2, temperature_k, area_m2)`; `air_fluxes.hydrodynamic_loss_mol(mass_budget_kg, caps_mol, fractions, moles_held)` (the XUV energy-limited mass handed to the species lightest first, each held to its diffusion cap and its inventory). The loss thread supplies the inputs (XUV and wind at the age, exobase temperature from the air's own composition, the star's pull, giants over 20 Earth masses) and any extra mechanism (ion and pickup, Roche overflow later), each as more entries of the same `{species: mol}`.

**Rules.** Rates in SI; no Earth share; a law reads the state's `get` for its rates and `held` for what it may take (the implicit step in `air_integrator` depends on that split); a new species goes into `air_state.SPECIES` with its oxidation numbers, which `reducing_equivalents` checks are neutral. Tests: the law's flux must pass `air_state.check_balanced`. Ask for a change to this interface through the coordinator.
