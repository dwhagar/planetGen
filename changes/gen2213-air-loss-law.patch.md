**Headline:** The one air-loss law, per species and for every body mass: star pull, hydrodynamic outflow and Jeans escape summed, hydrogen and helium kept apart (slice E7d, nothing wired).

### Added
- **`physics/air_loss.py`** (GEN.2213 and GEN.2204, E7d of the epoch-stepped air plan): a pure module on `air_fluxes` and `thermosphere`. The star's tide divides the XUV energy-limited mass by the Hill-sphere factor and sends the gas over a filled lobe out on the dynamical time; the energy-limited mass goes to the lightest species first and drags every lighter-than-crossover species with it (so helium leaves with hydrogen only while hydrogen carries it); thermal Jeans loss of every species at its own density at the exobase, held to the diffusion cap; one energy budget for all three. No mass cut and no XUV ceiling: a giant above 20 Earth masses loses gas by the same law. `escape` hands the integrator the ledger flux of one step; `integrate` gives the share kept as what the integral leaves (kept plus lost is the starting inventory), with no draw. Stand-ins AL1 to AL4 (registry section 6.353). Nothing reads the module yet.

**Generation affects:**
- nothing (a module and its tests; nothing wired).
