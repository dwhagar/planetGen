**Headline:** A body with a molten surface gives its sulfur to the melt first, and its crust holds no sulfate or sulfide.

### Fixed
- GEN.1959 (bug): `sulfur_balance.balance` filled the crust's sulfate and sulfide sinks (one calcium or iron per sulfur) first and let the melt (`melt_sulfur`) take only the rest, at a surface of 1,862 K. A molten surface has no solid crust to hold either salt. A body with a melt now has crust sinks of 0, the melt dissolves the sulfur up to its capacity and the rest stays in the air; a body with no melt is as before. The balance still conserves sulfur and no longer leaves a tiny negative melt from rounding. The registry row MS4 and the module texts say so.

generation-affects: fill
generation-output: changed
