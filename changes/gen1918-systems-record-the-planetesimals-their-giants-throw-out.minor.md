**Headline:** Each generated system now records the planetesimals its giants throw out of their chaotic zones, beside what its outer disks ejected, and the light fields of a sector are made of that record.

### Changed
- GEN.1918: `physics/planetesimal_ejection.py` counts, for each giant of a system, the planetesimals of its chaotic zone that no belt's stretch holds (the zone was in no ledger: an outer disk starts past it), less the giant's own isolation core (`planet_mass.oligarch_core_kg`, the planetary budget of [R3679] section 3.2), times the share its Safronov number throws out (`swept_hand_on.ejected_share`, the scatter step's rule SX3). A stretch inside a belt or an earlier giant's zone is counted once.
- Each `StarSystem` keeps `planetesimals_ejected_kg`: that mass plus the debris of what its outer disks ejected (the two-giant scattering stays in `scatter_fates`, `disk_ejection.disk_debris_kg`, less the bodies of rogue mass). Stored in the new column `star_systems.planetesimals_ejected_kg` (migration 0285, a placeholder the train renumbers to 0286; NULL before it counts as 0) and carried through `to_dict`.
- `topup_stage.field_budget_kg` reads the sum of the column over the sector's systems (`store.sector_planetesimals_ejected_kg`, replacing `sector_ejected_disk_kg`); a sector with no generated system still takes the stand-in TF5.
- Reuse (named): `belt_origin.planetesimals_earth` (new, the count a belt starts with, now one function that `_trace` also calls), `belt_origin.chaotic_half_width_au`, `swept_hand_on.ejected_share` and the Safronov number of `scatter`, `planet_mass.oligarch_core_kg`, `disk_ejection.debris_kg`, the two-giant `belt_origin.scattering_loss_share` (unchanged, its ejected share is still in each disk's `scatter_fates`).
- Measured, not tuned: a Jupiter at 5.2 AU of a solar-mass star throws out 0.14 Earth masses, a 7 Jupiter-mass giant at 5.8 AU 0.8, a Neptune at 30 AU 0.4, a Saturn none (its core takes the zone's planetesimals); [R3679] has 0.1 to 10 Earth masses per solar mass as a check only. The generated systems' own number stays (TODO 11-30), see `reports/gen1918/report.md`. Passing stars are not here (GEN.1466 holds them; their mass should feed this column).
- Not changed: the run's draws (the new term takes no draw), the belts, the rogue planets.

generation-output: changed
generation-affects: fill
