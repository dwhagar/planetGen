**Headline:** A cold body whose air is left as radicals alone ends airless, so its stored air and its aerosols agree

### Fixed
- GEN.2075 (bug): three bodies of the `test_sweep_atmosphere` sweep (14 to 19 K, one an icy class D body with 2 Pa of chlorine at 14.4 K) ended with an air of chlorine, hydroxyl and nitric oxide only. Those gases have no Rayleigh cross section, so the column read back from the stored air (`air_column.partials_pa`) is none, `generate_aerosols` made nothing, and the rule "an air has aerosols" failed. `air_final.make` now takes an air with no gas of a column (`air_final.has_column_gas`, the column's own test) as no air, the same ending as a body that keeps none (the airless temperature and albedo, no partials); an air with any column gas keeps its radicals as before.

generation-affects: fill
generation-output: changed
