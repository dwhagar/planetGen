**Headline:** The argon, krypton, xenon and N2 of a comet's ice now come from clathrate trapping at the temperature the ice formed at and from the CO, with no value taken from 67P, Halley, Hale-Bopp or C/2016 R2.

### Changed
- GEN.1904: `physics/comet_ice_formation.py` is rebuilt. Argon, krypton and xenon are held in the cages of a water-ice hydrate below their clathrate lines (`disk_condensation.LINES_K`, [R2726: Table 8], reused as written): the cages per water (8 of 46) over the guests the nebular gas offers, about 8 percent of each guest, falling above the line with a registered hydrate-enthalpy slope (CY3) and whole below the pure line (22.5 K, [R5385]). CO is trapped in amorphous ice from the repo's 7.5 percent at the CO2 line (`comet_ice_budget.TRAPPED_FRACTION`, reused as written) with Bar-Nun's slope; a caller's `formation_temperature_k` (the disk's at the formation distance, `comet_ice_budget.disk_temperature_k`) replaces the temperature read off the CO/H2O. N2 per CO is one registered number for the population, the geometric mean of the two comets that measured it (CY6, tweak L2).
- The Halley anchor, the two-ended brackets of 67P, Hale-Bopp and C/2016 R2 and the 67P ratios of krypton and xenon (`comet_species`, row CB2) are gone; OCS, SO2 and O2 keep their registered ranges (CB1). Rows CY1 to CY6 (section 6.59), design in `docs/design/composition/comet-species-model.md` section 5.
- The comets measured are tests and the test prints how far each lands: 67P N2 +0.25, Ar +0.01, Kr -0.22, Xe -0.19, Hale-Bopp Ar -0.59, C/2016 R2 N2 per CO -0.25 decades. 67P's argon is not independent: the hydrate slope was set inside its range after seeing what argon wants.
- Row k7 reads one new optional quantity, `formation_temperature_k` (unset by default); nothing passes it yet (GEN.1912). The comets the generator makes use `comet_population`, which does not read row k7, so no generated output changes.

generation-output: unchanged
generation-affects: none
