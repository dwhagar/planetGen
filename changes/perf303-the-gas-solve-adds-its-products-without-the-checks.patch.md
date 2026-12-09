**Headline:** The gas equilibrium solve, which the air history calls about 47,000 times for a slow system, does its sums of products in one numpy call instead of through the checks of `detmath.matmul`: about 11% less time in the solve, every bit of the result the same.

### Changed
- PERF.303, first part: the solve (`gas_equilibrium._solve_fresh`) adds the products of its matrix products left to right with `numpy.add.accumulate` directly (`_row_sums_of_products` and the Gram matrix), which is what `detmath.matmul` does for these shapes, without its type checks and conversions in each of about 45 iterations of each solve. `detmath.matmul` itself takes two float arrays as they are, without the conversions. The profile of a 557 s system shows 46,930 solves of 45 iterations each, so the cost is numpy's own overhead on arrays of about 8 by 50; a larger saving without changing a bit needs the solver's iteration count or its arithmetic changed, which this does not.
- How it was checked: 4,000 real solves of a system are compared before and after (result digest equal), and three whole systems (seeds 3, 4 and 5, excluding the effect ledger and the lost reservoirs, whose digests differ from one run to the next on main too) have the same digest on main and here.

generation-affects: none
generation-output: unchanged
