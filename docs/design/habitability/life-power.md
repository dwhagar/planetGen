# The life power budget (GEN.2225)

Boss, 12-26: run life's energy by physics, chemistry and math, never by comparison to Earth. This replaces the old net primary production, a class's share of Earth's, with the carbon it fixes a year per square metre (`physics/life_power.py`, numbers in `physics/data/life_power.json`, registry PW1 to PW9 in `gap-filling-plan.md` 6.351).

## What it is now

* **Light classes** (1a, 1b, 1c): the star's power in the class's band that the surface takes, `S (1 - A) / 4 x f_band`, times the class efficiency and a net light efficiency, over the energy of a mole of carbon (479 kJ). Uncapped: twice the light gives twice the carbon.
* **Chemical classes** (3 to 9): the electrons the body's heat gives its fuel a year (hydrogen, donors, radiolysis; a rate per joule of heat, water contact and redox), times the carbon a mole of electrons buys through the class's couple: `growth_efficiency x |dG per electron| / (479 / 4)`. A sealed ocean takes the smaller of that and the reductants of its floor.
* **Class 2:** the smaller of its light and its donor (four electrons a carbon).
* The power budget, W/m2, is the carbon times 479 kJ a mole over a year. The class's energy term is a log scale of it between a floor and a full power (PW6). The Life energy setting (GEN.2074) scales both.
* The complexity index is the carbon over a unit (`ocean_production_mol_c_m2_yr`, 11.5), so the thresholds of `tuning.LIFE_COMPLEXITY` keep their meaning until GEN.2107, 2109 and 2110 replace them with energy per genome.

## What it removed

`LIFE_NPP["chemosynthesis_share"]` (1e-3 of Earth's ocean), `light_ratio_max` (3), the heat cap `heat_share_max` in the production path, the share-of-Earth electrons of the burial in `carbon_burial`, the oxygen source's light clamp (0 to 2), its 1.3 cover cap and its 343 K hot edge (GEN.2226).

## What is still Earth-tuned (and filed)

The one calibrated efficiency PW1 and the two electron rates per joule PW3 are set on a measured body (a test point, not a divisor); the supply layer (`life_supply.supplies`, `heat_share_max`, `ocean_oxygen.sink`) and the habitability index's own `L_ener` are still shares of Earth's; classes 5, 7 and 9 use placeholders (PW8); the thresholds are Earth-fitted (GEN.2107, 2109, 2110). The epoch-stepped air model (docs/design/composition/epoch-stepped-air.md) reads `life_power.class_flux` as its `class_fluxes` and takes the nitrogen sink of `life_power.nitrogen_burial_mol_yr`.

## Effect

A hydrogen-eating vent world is about 50 times lower than the old 1e-3 share (hydrogen is a small flux); a class that burns donors with oxygen (4a) is about the old 1e-3. Both follow from the free energy of the couple, not a constant. Stored output moves (epoch when Boss says go; no census yet).
