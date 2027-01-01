# E7 (GEN.2243): the swap, read and sliced (build plan, 12-26)

Written 7:30 PM EST 12-26 after reading the end-only path, to say what the swap touches and to cut it into pieces that each merge without moving output until the last. E1 to E6 are in PR 8004 (modules nothing reads). Nothing here is built yet.

## What the end-only path is today

* `air_final.make` (219 lines) solves one air at the star's present age: it calls `surface_air.solve(setting, start_k)` once, then, for an air of 500 Pa or more, `air_history.follow` (GEN.1921) to pick the steady state its own history reaches, keeps `air_replay`, `air_input`, `retention_cap_pa` and `co2_sink` on the planet for the life stage, applies an oddity's air (`air_branches`) and stores the greenhouse factor.
* `surface_air._solve` (about 300 lines, `surface_air.py` 1433 in all) is a balance, not a history: each step takes `_shares` (the share of each delivered element the surface holds at the step's temperature: `surface_pressure.degassed_share` times an efficiency per element), the late accretion (`_late_accretion`), freeze-out (`freeze_out`), dissolution (`_dissolve`), hydrate holding, photolysis (`_photolysed`), weathering and the carbon sink, then the greenhouse table (`atmosphere_state`) for the temperature, and repeats damped to a fixed point.
* The life stage then adds to that air after the fact: `biogenic_oxygen.apply` (oxygen, capped at 35.5 kPa by the fire limit), `life_air.apply_gases` (the ledger gases), `biogenic_oxygen.rebalance_co2` (the carbon balance again at the new temperature).
* `air_history` already holds the clocks (E0 of the old plan), the temperature path, an oxygen trajectory and a ledger-gas trajectory, read by nothing but tests.

## What the swap replaces, and what it keeps

Keep: `surface_air.Setting`, the greenhouse table and `atmosphere_state` (the temperature of a given gas set and light), `gas_equilibrium` (speciation), `air_branches` (oddities, a label of the final state), the `Planet` fields the air is stored in. Replace: the **gas inventory** (which gases, how much), which today is the balance of `_shares` and the post-hoc life stage, with the end state of the epoch history of `air_integrator` over the laws of `air_fluxes`, `air_nitrogen` and `air_life`. The final climate solve stays and reads the history's last state.

## Slices (each merges alone; only E7e moves output)

| Slice | What | Output |
|---|---|---|
| E7a | `air_epoch.initial_state(body, setting)`: the formation inventory of a body as an `AirState` (mantle volatiles from `mixture_rocky.rocky_inventory`, the nebula inheritance and the late accretion as `delivery_flux` pulses, the core's nitrogen share from `nitrogen_budget`); test: the element totals equal the present path's inventory | none |
| E7b | `air_epoch.laws(body, setting, steps)`: the laws of a body at each step from its clocks (`air_history.Step`): outgassing share from `interior_heat`, escape from `thermosphere` through `air_fluxes`, weathering at the step's temperature, photolysis, and the class fluxes of `life_power.class_flux` through `air_life` once GEN.2226 and 2228 are merged; temperatures from the anchored solves of `air_history.temperatures` | none |
| E7c | **The comparison harness** (`scripts/air_epoch_compare.py`, no stored change): for N generated systems run the history beside the present path and report, per body, the dominant gas, N2, O2, CO2, Ar partials and the element balance of each; this is E0 and the 200-system check of E2 in one tool, and it is the meter the mini loops read | none |
| E7d | Loss law (GEN.2213, GEN.2204) as one per-species module on `air_fluxes.escape_flux`, called by E7b | none until E7e |
| E7e | The swap: `air_final.make` takes the history's last state as the air before the climate solve; remove `life._build_oxygen`'s counterpart `biogenic_oxygen.apply` cap path, `life_air.apply_gases`, the backwards `air_history`, the Earth levelling (`EARTH_ANCHORS` of `air_fluxes`: `rate_over_modern`, the net burial share, `EARTH_REDUCTANT_MOL_YR`, `HEAT_FLUX_EARTH_W_M2` as divisor, the cycle-share dial of GEN.1720), the 0.35 atm cap for `flame_limit`, the class edge test; store the history (GEN.1745 slice 4); new epoch | **moves everything about an air** |

## Prerequisites, from the census plan

GEN.2226 and GEN.2228 (life power's oxygen source and nitrogen fluxes, PRs 7997 and 8000), GEN.2203 (the class label reads the finished body), GEN.2145 and the clock items on the shared branch, the loss law module (GEN.2213) for E7d. The Earth anchors above each need a registered stand-in with its tier before E7e (`air_fluxes.EARTH_ANCHORS` names them).

## Cost and risk

`air_final.make` calls the solver once; the history calls the greenhouse table at the anchored steps (at most `air_history.MAX_ANCHORS` full solves, 60 to 600 ms each) and the integrator between them. The design's ceiling (1.5 s median, 10 s worst per body) is the test of E7b; the thick-air slowness of the census plan (seed 50045) must be fixed first or the history will multiply it. The riskiest piece is the temperature coupling inside a Newton step: E7b reads the temperature from the anchored path (as `air_history.temperatures` does) and does not solve the greenhouse inside the integrator.
