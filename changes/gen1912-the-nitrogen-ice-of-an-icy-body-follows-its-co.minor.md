**Headline:** The nitrogen ice of an icy body that formed colder than N2 condenses is now the comets' N2 per CO over the body's own CO, with the comets' spread, instead of a trapping range read off comet 67P and a model of Pluto.

### Changed
- GEN.1912: `bulk_draw._with_nitrogen_ice` takes the N2 of the ice from `comet_ice_formation.latent_log10("N2", CO / H2O of the body, n_over_c)` (row CY6: `N2_PER_CO`, the geometric mean of the two comets that measured it, scaled by the host's nitrogen per carbon) and a draw of the comets' spread (`residual_dex("N2")`, 0.15 dex). The cold-zone test stays (`nitrogen_ice.zone_is_cold`, the disk temperature of the one law of GEN.1911 against N2's condensation temperature, row GN2). `nitrogen_ice.TRAPPING_EFFICIENCY_RANGE`, `SOLAR_N2_PER_WATER` and `percent_of_water` and the stand-in row GN1 are gone; nothing else read them.
- Reuse: `comet_ice_formation.latent_log10` and `residual_dex`, `bulk_draw.disk_volatile_ratios` and `ice_forming_ratios` (the host's N and C), `nitrogen_ice.zone_is_cold`, all as written.
- Not done: row k7 has no generator caller. The comets the generator makes use `comet_population`, which holds no noble gas, and no generated body draws a coma mixture, so there is nothing to pass `disk_formation_temperature_k` to yet; GEN.1915 draws the noble gases of generated comets and icy bodies from their formation zone, and the wiring register line names it.
- Size: the same order as before (old range 0.011 to 0.139 percent of the water; now about 0.07 percent at the median CO of 1.4 percent, 0.15 dex wide), so the move is a redraw of the same small quantity in the icy bodies formed under 28.7 K.

generation-output: changed
generation-affects: fill
