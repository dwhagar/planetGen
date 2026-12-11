**Headline:** The vapor over a molten surface is worked over the body's own rock, not over Earth's mantle with a random scatter.

### Fixed
- **The lava family took Earth's melt for every body** (GEN.1986, bug). `mixture_lava.vapor_mixture` takes the melt's oxides from its `oxides_wt_percent`, but its one caller (`mixture_draw._draw_family`) never passed them, though every silicate body stores its rock (FeO, Al2O3, seven minor oxides and Mg/Si). The vapor was worked over the bulk silicate Earth with 0.15 dex of scatter in each oxide, 8 draws, so a sodium-poor or iron-rich rock had the vapor of Earth's mantle. `mixture_subject.quantities_of_body` now carries the body's oxides (`rock_oxides_wt_percent`, from `surface_composition._rock_oxides_of`, the rock of the stored record) and `_draw_family` passes them. Only a body that stores no rock (carbon rock, or a row from before GEN.1362) keeps Earth's melt and its scatter; registry row AM11 says so.
- Census of 200 systems (seeds 7000 to 7199): 197 of 199 systems that built before and after are identical and no body changes class. No census body takes the lava family (0 of 1,893 in the earlier census), so the wiring test covers it; the two other systems, seeds 7045 and 7195, raised a KeyError in the standing air's total (GEN.1933) until its unknown-gas fix and now build.

Reuse: `surface_composition._rock_oxides_of` (the stored rock the exosphere and the surface composition already read), `mixture_lava.melt_composition` (which already took a stored rock and had no caller that gave one).

generation-affects: fill
generation-output: changed
