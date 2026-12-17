**Headline:** A cold body whose air is left as radicals alone stores no air, so its stored air and its aerosols agree

### Fixed
- GEN.2075 (bug): after the escape of GEN.1933 and the freeze-out, three bodies of the `test_sweep_atmosphere` sweep (14 to 19 K) kept an air of chlorine, hydroxyl and nitric oxide only (2 Pa of Cl at 14.4 K), gases with no Rayleigh cross section. The stored air is read back as a column (`air_column.partials_pa`), which leaves such gases out, so the column was none, `generate_aerosols` made nothing and the rule "an air has aerosols" failed. `surface_air._standing_column` now leaves an air with no gas of a column as no air (reusing the column's own definition of the gases it is made of); an air with any column gas keeps its radicals as before.

generation-affects: fill
generation-output: changed
