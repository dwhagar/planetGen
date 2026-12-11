**Headline:** A star whose aluminium-26 melts the ice of its bodies but cannot bring the rock to its solidus now alters its hydrated belt bodies a little, where they were altered almost fully.

### Fixed
- **The degree of alteration started at 1 for every star that melts ice** (GEN.2009, bug). `aqueous_alteration.degrees` held the start of the falling line at `max(ln(R0 / R_ice) - ln(R_melt / R_ice), 0)`. For a star whose 26Al/27Al lies between the ice-melting ratio (4.55e-6) and the rock-melting ratio (1.075e-5) the unclamped value is below 0: no body reaches degree 1, and the body accreted first is altered `ln(R0 / R_ice) / ln(R_melt / R_ice)`, which is under 1. The clamp put the line's start at 1 anyway. At a ratio of 5e-6 the code gave a C degree of 0.937 and a B degree of 0.992 against the law's 0.046 and 0.101. About 9.2 percent of stars lie in that band. Their hydrated belt grains (taxa C and B, `dry_oxidation.belt_dry`) carried far too much serpentine and magnetite and too little olivine, pyroxene and metal.
- The clamp is gone. `_mean_degree` already takes a start below 0 (the line then starts below 1 and no part of the span is at degree 1). The degrees are continuous where the ratio reaches the rock-melting ratio, where the clamp did not matter, and they do not change for a star above it, so the 5.2e-5 solar value and every ratio above 1.075e-5 give what they gave. The registered law (stand-in DO7, `ln(R / R_ice) / ln(R_melt / R_ice)`) is unchanged.
- New tests compare the degrees with a count over bodies accreted at even times for seven ratios, four of them in the band, pin the 5e-6 values, and check that the degrees are continuous and never fall as the aluminium-26 rises.

Reuse: `_mean_degree` and `taxon_kernel.melting_ratio` / `ACCRETION_SPREAD_MYR` / `ALUMINIUM_26_MEAN_LIFE_MYR` are used as they were; no new constant or stand-in.

generation-affects: fill
generation-output: changed
