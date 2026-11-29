**Headline:** The N2, argon, krypton and xenon of a comet's ice now follow the temperature the ice formed at, from the host's own nebula, instead of the values of 67P, Halley, Hale-Bopp and C/2016 R2.

### Changed
- GEN.1904: `physics/comet_ice_formation.py` is rebuilt. Each of CO, N2, argon, krypton and xenon holds a share of its nebular amount in the ice, `ln share` linear in `1/T` from the share 67P holds at 47.5 K (where a clathrate of the nebula matches 67P, [R5385]) to the whole at the species' pure line (`disk_condensation.LINES_K`, reused as written, plus one registered line of 22.5 K for the three noble gases). The temperature is the disk's at the comet's formation distance (`comet_ice_budget.disk_temperature_k`, reused as written, so a comet of a dim star is colder and richer in N2 and argon) when the caller gives `formation_temperature_k`, else the one its CO/H2O implies. The Halley anchor and the two-ended brackets of 67P, Hale-Bopp and C/2016 R2 are gone from `comet_species.py` (its OCS, SO2 and O2 ranges stay, registered CB1).
- The comets measured are now tests: Hale-Bopp's argon, C/2016 R2's N2 per CO and Hale-Bopp's CO/H2O run back through the law give 24, 32 and 29 K, within 8 K of one another and 15 K or more colder than 67P; Halley's CO gives 46 K. Stand-in rows CY1 to CY4 (section 6.59); design in `docs/design/composition/comet-species-model.md` section 5.
- Row k7 reads one new optional quantity, `formation_temperature_k` (unset by default). The comets the generator makes use `comet_population`, which does not read row k7, so no generated output changes.

generation-output: unchanged
generation-affects: none
