**Headline:** The check of the melt's sulfur in the air solver builds the hot worlds it needs, and no longer fails on `main`.

### Fixed
- TEST.885: `test_a_hot_body_in_the_solver_keeps_less_sulfur_gas_with_the_melt_than_without` read one body of seed 137, a lava world at 2,860 K whose sulfur gases stood at 30,000 kPa without the melt. The generator no longer draws that body there (the first planet of the seed is an airless body at 926 K), so the test failed on `main` with 0.0 kPa on both sides; the product was not at fault. The check now builds three hot worlds under thick airs (one Earth mass at 0.2, 0.13 and 0.09 AU of a G2V star) and holds the statement where it is made: every step of the solver asks the sulfur balance with the capacity of the molten layer under that step's own surface, and once the volcanoes give more than the crust holds, the balance of such a step leaves less sulfur in the air with the melt than without, by what the melt took. A solver that passes no capacity, or the capacity of another temperature, fails it.

generation-affects: none
generation-output: unchanged
