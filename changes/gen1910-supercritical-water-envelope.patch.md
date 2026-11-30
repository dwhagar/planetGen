**Headline:** A body whose water would be a steam air of more than 1,000 bar is now a water world with a supercritical envelope (class X): its stored air is the 1,000 bar level, where the greenhouse table is fitted, not an adiabat carried up to 16 GPa.

### Changed
- **Deep steam airs are the top of a supercritical water envelope (GEN.1910).** Over its critical point water has no gas and no liquid, so an air of 1 to 16 GPa of steam over a rocky ground is not a thing the model can make: bodies past the runaway limit whose steam would stand over 1,000 bar (the top of the fitted greenhouse table, and the pressure a steam atmosphere is connected to the hydrosphere at) are stored at the 1,000 bar level of the same mixture (`tuning.ENVELOPE_START_PA`, `ENVELOPE_WATER_SHARE`; registry rows IR23 and IR24), with the table's temperature there. The seeded keys that stood at 2,000 to 3,500 K on the ideal-gas adiabat of IR16 now stand at 800 to 1,800 K; a body whose 1,000 bar level is under the critical temperature of water settles on its cool air with its ocean instead (key 114: 309 K).
- **Class X is "Water world".** The ammonia-water worlds stay X; a body whose stored air is a hot, steam-dominated 1,000 bar level is X too (`class_domains.water_envelope`, read from the stored pressure, steam share and temperature, no new column; `FitClass.alternatives` lets a class be fitted in more than one way). The class page and the class sentence say both.

### Added
- **Design note** `docs/design/composition/supercritical-envelope.md`: the sources, the rule, what it does not model.

generation-affects: fill
