# An epoch-stepped coupled air model: the dominant gas comes out of the balances (design, 12-26)

**Status: plan, for Boss's approval (12-26); nothing built.** Asked by Boss 3:18 PM EST 12-26. Read-only reading of main at 7771f60 (shallow clone). Items: E1 to E9 are GEN.2237 to GEN.2245 (E0 is a report-only measure, filed with the paired census, no number yet). File references are under `src/planetgen/`. Source tiers as in GEN.725 (V verified, C confident, M marginal, G guess); numbers I give from memory are marked "recalled" and must be read before anything is built on them.

## 1. The short answer

1. **The air today is solved once, at the star's present age, and its dominant gas is decided by a draw plus one inert bookkeeping rule.** Nitrogen is a mantle inventory times a degassing share (`mixture_rocky.rocky_inventory`, `nitrogen_budget`); nothing ever takes it away afterwards except the core partition and escape; argon is radiogenic 40Ar from a drawn potassium content; CO2 is pulled to a weathering balance; oxygen is put on top by the life law at a pressure that does not depend on what the rest of the air is. The "Earth order" is therefore not a list anywhere, it is the *shape* of the pipeline: outgas, solve climate and CO2 balance, then life adds O2, then a 35.5 kPa fire cap. A world that cannot take that path (little nitrogen, a lot of argon, no nitrogen cycle) cannot be made.
2. **The pieces of a forward model already exist and are not wired.** `physics/air_history.py` (GEN.1745 slices 1 and 2a/2b) already gives the step schedule, the star's light and XUV, the interior's heat, the reductant ratio, the water lost, a temperature path, an oxygen trajectory and a ledger-gas trajectory. Nothing reads it yet except its tests: the swap (slice 2c) was never made. This design **extends that module into the coupled model rather than starting beside it** (the coordinator's instruction; section 7).
3. **Recommended model:** per body, a small set of element and gas reservoirs (section 4.1) stepped forward in time (section 5) by fluxes that are each a physical law of the body's own light, heat, gravity, chemistry and life, with *every coupling written as a flux that reads another reservoir* (section 4.3). No Earth share, Earth ratio, or Earth-order regime appears in the model; Earth, Venus, Mars and Titan become **test points the result is checked against** (section 12), not inputs.
4. **Argon (or any gas) as the dominant gas needs three things the code lacks:** a nitrogen sink (fixation and burial, denitrification, nitrogen escape: all absent today, the audit's rows 16 and 17), a time-resolved 40Ar source (a clock, so it needs epochs), and an oxygen law that does not assume nitrogen is the diluent (the fire limit, row 13). My arithmetic (section 3.2) says K40 argon alone gives at most a few tens of kPa on an Earth-mass body at the top of today's potassium bracket, so an argon-dominant breathable air is a *massive, old, potassium-rich, nitrogen-poor* world, which is exactly the kind of case a coupled model finds and a fixed pipeline never can. It is a prediction to measure, not a promise.

## 2. Boss's principle, and what it rules out

Boss, 12-26: run all of this by physics, chemistry and math, not by comparison to Earth. In the model that means:

* **No Earth-share unit.** Fluxes are mol/yr, W/m2, Pa, K. `EARTH_BURIAL_MOL_YR`, `EARTH_STORE_MOL`, `HEAT_FLUX_EARTH_W_M2` as a divisor, the weathering "Earth identity", `EARTH_NET_BURIAL_SHARE` and the like are not used in the new path. Where a law today is *levelled* to the Earth (continental weathering; the 7.81e6 J/kg processing energy; the 0.36 degassed share) the level must instead come from the law's own constants (the weathering law of GP20 has them, but its Table 1 is 0.36 of the modern flux, section 2.2 of `continental_weathering.py`), or the gap is a registered stand-in with a tier and a tweak level (GEN.725), never "make the Earth balance".
* **No fixed regime order.** The labels "anoxic", "plateau", "oxygenated", "snowball" exist only as readings of the state (section 6). Nothing is entered by a schedule.
* **No fixed diluent.** No gas is "the inert one". Every gas has sources, sinks, escape and a partial pressure; the largest is the dominant gas.
* **Earth is a check, not a target.** Section 12 lists the checks. A model that matches Earth only because it was levelled to Earth fails the rule; one that gets about 78 kPa of N2 from inventory, core partition and burial, with no Earth number inside, passes it.

## 3. Why the dominant gas is nitrogen today, and what else could be

### 3.1 The path of each major gas now

| Gas | Source today | Sink today | What fixes it near Earth's answer |
|---|---|---|---|
| N2 | mantle N inventory (`nitrogen_per_carbon` bracket 0.012 to 0.23 times mantle carbon), times `1/(1+D_N x)` metal retention (`nitrogen_budget`), times the degassed share and the N efficiency 0.3 to 0.55; late impacts | none in the air path; nitrogen ice below 28.7 K in the disk; escape by the retention rows | no biological N cycle at all (the N2O and fixation numbers in `life_ledger.json` are read by no code) |
| Ar | 40K decay: potassium wt% bracket 0.005 to 0.1, branch 0.104, degassed share 0.05 to 0.7 (`mixture_rocky`) | escape (heavy, held) | one end-state evaluation; no time dependence in the air itself |
| CO2 | outgassing, impacts | weathering balance (`surface_pressure.balance_root_bar` with `continental_weathering`), seafloor sink, burial rows for life classes 1 to 4, a 0.5 Pa floor | levelled to Earth (net burial share, weathering identity) |
| O2 | life classes 1a to 1c: Earth burial 1e13 mol/yr times area, cover (cap 1.3), light (square root, cap 2), temperature window 258 to 343 K | reductant flux R, oxidative weathering, fire limit 0.35 atm | Earth's burial and store |
| H2O | delivered water, outgassing | freeze-out, runaway loss | physics, with the runaway limit |

So the "Earth path" is: outgassed N2 stays, CO2 falls to the balance, life adds O2 by Earth's burial. A world whose O2 is made another way, or whose diluent is another gas, is not a different physical outcome of this pipeline; it is an input the pipeline has no door for.

### 3.2 How much argon is possible (my arithmetic, to be measured)

40Ar made by age t from mantle potassium: `n_Ar = n_K x (40K/K at formation) x 0.104 x (1 - exp(-lambda t))`, with the 1.248 Gyr half-life of 40K already in `mixture_rocky.K40_DECAY_PER_GY`. For a 4.0e24 kg mantle:

| K in the mantle (wt%) | Ar made by 4.5 Gyr, mol | after the degassed share 0.05 to 0.7 |
|---|---|---|
| 0.005 (bottom of the bracket) | 7e17 | 3.5e16 to 4.9e17 |
| 0.024 (the bulk silicate Earth) | 3.3e18 | 1.7e17 to 2.3e18 |
| 0.1 (top of the bracket) | 1.4e19 | 7e17 to 9.7e18 |

An Earth-mass body at the top of the bracket and a full degassing holds about 1e19 mol of argon, which is about 8 kPa at 1 g (`P = n m g / A`). Pressure from a given mantle fraction grows roughly as mass to the 1.5 (more mantle per area, higher g), so a 5 Earth-mass body reaches tens of kPa. **Pure K40 argon makes an argon-dominant air only on massive, K-rich, old, nitrogen-poor bodies.** Two more argon sources are physical and not in the model: primordial 36Ar and 38Ar captured from the nebula (a thin inheritance, the envelope the body once had), and delivery by impactors. Argon is also *passive*: it has no sink but escape, so over epochs it only accumulates, and its share rises exactly as the other gases are consumed. That is the mechanism by which an argon-dominant air arises: **remove nitrogen and carbon dioxide, and the argon is what is left.**

Nitrogen can be removed by (a) the core (already, `nitrogen_budget`, more for an oxidised magma ocean); (b) nitrate and ammonium burial and denitrification by life (absent); (c) nitrogen escape: N2 is lighter than Ar, and the ion and photochemical escape of N (`ion_escape`, `thermosphere`) acts on it and not on argon (present for the thermal part, not coupled to the epoch history); (d) nitrogen ice on cold bodies (present, disk-formation only, not the surface); (e) dissolution in a magma ocean and in a deep ocean (N2 is poorly soluble, recalled, to verify). Items (b) and (c) are the new physics.

### 3.3 Other non-nitrogen dominants the model should be able to produce

| Dominant gas | Physical route | Exists now? |
|---|---|---|
| CO2 | outgassing outruns a weak sink (no ocean, a stagnant lid, a cold weathering law) | yes as Venus-like `j1` and the weathering balance, but chosen by a recipe row |
| O2 | water photolysis and hydrogen escape outrun reductants, no life needed | yes as abiotic `j5`, capped 0.95 |
| CH4 or N2 with CH4 | cold body, photochemistry cannot destroy methane fast (Titan-like) | `j3` row |
| H2 or H2 and He | an envelope kept | `e2` row |
| H2O | steam air past the runaway limit | yes |
| Ar | section 3.2 | only as a trace today |
| SO2, CO | volcanic, no ocean, no sink (hot, dry, or oxidised-poor) | trace |

Today most of these are *recipe rows chosen by a draw*; the coupled model derives them from state, so a row is a description and not an input.

## 4. The model

### 4.1 State per body (moles unless said)

Reservoirs are per body, not per Earth area.

* **Air gases:** H2, He, Ne, N2, O2, Ar, CO2, CO, CH4, NH3, N2O, H2O (vapour), H2S, SO2, plus the rest of the gas table as trace diagnostics (they are computed by the existing equilibrium and trace modules at each recorded step, not carried as state).
* **Surface and ocean:** water (ocean, ice, vapour), dissolved inorganic carbon with its carbonate buffer (`carbonate_buffer.py`), dissolved nitrogen and oxygen (Henry), ocean sulfate and iron (the reductant store B of `biogenic_oxygen`).
* **Solid:** carbonate carbon in crust, buried organic carbon, buried nitrogen (sediment), mantle volatiles (C, N, S, H, 40K, mantle fO2), core nitrogen (a fixed fraction after formation; not exchanged later).
* **Lost:** cumulative loss per species (so conservation is testable: inventory = air + solid + dissolved + lost).
* **Clocks (read-only per step, from existing code):** star light and spectrum, XUV and wind (`runaway_history.light_at`, `activity.coronal_xuv_at`); interior heat flow and released heat (`interior_heat`); mass, radius, g, escape velocity, exobase (`thermosphere`); rotation and tidal state; impact flux (`impact_history`, `air_events`); magnetic closure (`ion_escape`).
* **Life, per class present:** a power budget in W/m2 and the flux of each of its reactions in mol/yr (the interface of GEN.2225 to 2228, section 7).

Conserved by construction: each element (H, C, N, O, S, Ar, He, Ne, Fe as redox) and electrons (an explicit oxidation state ledger: `life_ledger.json` already requires every reaction to balance atoms; the new test adds electrons).

### 4.2 Fluxes (each one a law of the body's own state)

| Flux | Law (existing code to reuse in brackets) | Reads |
|---|---|---|
| Outgassing | mantle volatiles times the melt fraction processed, from the interior's released heat (`surface_pressure.degassed_share`, `interior_heat.released_by`); speciated by `gas_equilibrium` at the mantle's fO2 and the surface pressure at that step (`mixture_rocky.volcanic_gas`) | heat, mantle fO2, surface P and T |
| Mantle redox | evolves with hydrogen escape, FeO disproportionation, subduction of oxidant (`oxygen_fugacity`, `magma_ocean_redox`) | escape, tectonic regime |
| Delivery and erosion | late accretion and shocks (`impact_history`, `air_events`) | impact flux, g, air mass |
| Escape per species | Jeans, hydrodynamic, energy-limited XUV, ion and pickup, Roche; one law, per species (the one-loss-law of GEN.2204 and giant design section 8) (`thermosphere.kept_shares`, `mixture_escape`, `ion_escape`, `envelope_escape`, `atmosphere_retention`) | XUV and wind at age, exobase T from the air's own composition, g, field |
| Photochemistry | NH3 to N2 and H2; CH4 to haze and H2; CO2 to CO and O; H2O to H and O (the net oxidant source when H escapes); O2 to O3 shielding that slows the rest (`atmospheric_radiation`, `life_air`, GEN.1732 loss term) | UV at the top of the air at that age, the air's own opacity |
| Silicate weathering and seafloor sink | the GP20 land law and the basalt sink, **with no Earth identity**; the carbonate buffer sets pH and the carbon that can be held (`continental_weathering`, `waterworld_carbon`, `carbonate_buffer`) | T, pCO2, runoff, land fraction, tectonic supply of fresh rock |
| Oxidative weathering | rate of O2 per fresh reductant surface, with the exponent range 0.5 to 1 now a stand-in (`biogenic_oxygen.OXIDATIVE_WEATHERING_EXPONENT`) | pO2, tectonic uplift, land |
| Reductant sources | volcanic reduced gas and ferrous iron, from heat and mantle fO2 (`biogenic_oxygen.reductant_flux`) | heat, redox |
| Life: carbon fixation, O2, N cycle, S cycle, CH4, H2 | per class from GEN.2225 to 2228: flux = min(power available / energy per mole of the class's reaction, supply of limiting reagent in the local air and sea) | the air itself (reagents), light and heat, T |
| Condensation and freeze-out | saturation of H2O, CO2, N2, CH4, NH3 at the surface and cold-trap temperatures (`air_final.freeze_out_at`, `nitrogen_ice`) | T, P |
| Dissolution | Henry's law for each gas in the ocean at its T and salinity, a reservoir with its own turnover | ocean mass, T, P |

### 4.3 The couplings, written out (what reads what)

This is the part the present pipeline lacks. Each row is a feedback that must exist as a term, not as a pass order.

| From | To | Mechanism |
|---|---|---|
| Light (star age, spectrum) | surface T | greenhouse table with the air's own gases (`atmosphere_state`) |
| Surface T | weathering, evaporation, cold trap, Henry, biological rates | each law above |
| Weathering | CO2, then T | the carbon-silicate thermostat falls out; no Earth identity |
| CO2 and other gases | greenhouse and **pressure broadening** | mean air and diluent change the table's input, so the diluent matters for the greenhouse (the table already takes the mixture) |
| Total P and mean molar mass | scale height, exobase height, column mass | `P = g M_air / (4 pi R^2)`; with g from the body |
| Gravity | pressure for a given inventory, escape velocity, Jeans parameter, convective lapse, buoyancy of a hydrosphere | one `g` per body, read by every row |
| Heat flow (radiogenic, tidal, secular) | outgassing, tectonic regime, reductant flux, chemical energy for life, volcanic S and CO2 | interior model |
| Chemical energy of the ground | life classes 3 to 9 power budget | the Gibbs energy of the couples that the *current* air and ocean offer, times supply flux |
| Air composition | which chemical classes can run | a class that needs an oxidant (O2, sulfate, nitrate) has none until photochemistry or life makes it: the order of life stages falls out of availability, not a list |
| Life flux | air composition | all gas changes of life enter the same flux sum |
| O2 | UV shield (ozone), CH4 lifetime, oxidative weathering, aerobic energy yield, fire | O2 sets the photochemistry above it and the loss of reduced gases |
| H2 and H escape | mantle and ocean redox | hydrogen leaving oxidises the body: net O gain per H lost |
| N2 | greenhouse (broadening), Rayleigh and albedo, `INERT` diluent for fire, N cycle | N2 is a gas like others; no inert rule |
| Fire and O2 limit | cap on O2 | from the flame's energy against the diluent's heat capacity, not 0.35 atm (section 4.5) |
| Spin and tides | day length, transport, Rossby/dust, circulation | per epoch from the existing spin laws (GEN.2202) |

### 4.4 Energy, light and chemistry: the three budgets and how they close

* **Light.** At each age, light on the surface (`light_ledger`, `runaway_history.light_at`) minus what clouds and ozone and haze remove. Feeds the temperature and the photosynthetic budget (GEN.2225: photons in the class's band times quantum yield).
* **Heat.** `interior_heat.heat_at(body, age)` plus tidal heat: drives outgassing, tectonics, reductants and the chemical budget.
* **Chemical energy.** For each class and each epoch: `P_class = flux_of_limiting_reagent x |delta G(T, P, activities)|` where the activities are the *current* gas partial pressures and ocean concentrations, so a class's power budget is a function of the air the model has just built (the closing of the loop that Boss asked for). `gas_equilibrium` and `species_thermo` already hold the thermodynamic data for delta G.

### 4.5 The oxygen and fire limit without a fixed diluent

Row 13 of the audit (`BIOTIC_O2_PRESSURE_MAX_PA` 0.35 atm, `ABIOTIC_O2_MAX` 0.95) is Earth combustion chemistry. The model replaces it by a **flame-temperature criterion**: the adiabatic flame temperature of the commonest fuel at the air's O2 and diluent. A diluent with a lower molar heat capacity (monatomic argon, 20.8 J/mol/K, against N2 at 29.1; recalled textbook values) gives a hotter flame at the same oxygen pressure, so the limit in an argon air is *lower* in O2 pressure than in a nitrogen air. The limit is then a number per air, and Class M's own oxygen window (16 to 35.5 kPa, a label of human physiology) is decoupled from it (the audit's filing 4; `tests/test_oxygen_edge_clear_of_cap.py` currently couples them and must be rewritten with the change).

## 5. Time stepping

* **Schedule.** Reuse `air_history.schedule`: logarithmic from 10 kyr to 1 Gyr (4 steps per decade), then at most 0.25 Gyr, cut at the life stage ages, the oxygen rises and every event. The first stage of a young body (magma ocean, envelope boil-off) needs finer steps than the log schedule gives: add an adaptive rule, shorten a step when the largest relative change of any carried reservoir passes a tolerance, lengthen when it is under a tenth of it.
* **Stiff and fast species** (radicals, water vapour at the saturation, CH4 under an O2 air, NH3 under UV) are *quasi-steady*: their abundance is the algebraic balance of their sources and sinks at the step's state (lifetime form, as `life_air.standing_methane_mol` already does). Long-lived inventories (N2, Ar, carbonate carbon, mantle volatiles, water, the reductant store) are integrated.
* **Method.** One backward-Euler step per interval with a Newton solve on the carried reservoirs (about 10 to 14 unknowns), a damped Jacobian by finite differences, the same damping rule as `gas_equilibrium`. Backward Euler keeps the sign of every reservoir and cannot overshoot on a short lifetime. A step that does not converge is halved, never forced. Conservation of each element is checked at every step.
* **Temperature.** A step reads the greenhouse table (`atmosphere_state`) at the step's gases and the star's light; the 12 anchored full solves of `air_history.temperatures` remain the way to keep that cheap and accurate (within 1 K on average, 5 K at most from 100 Myr on, per the slice 1b measure; the first 100 Myr need their own law, steam and magma ocean, up to 20 K error today).
* **Events** (flood basalts, large impacts, snowball onset; `air_events`): applied as a pulse of the fluxes above at their age, with the step cut at the event. They are draws on the body's own stream, so the run's stream does not move.
* **Determinism.** All draws before the integration, on body-keyed streams; the integrator itself uses no random numbers, so a body gives the same history whenever it is made again.

## 6. How this replaces the Earth-order progression

The present path is a *sequence of modules*. The coupled path is *one state advanced by many fluxes*. What was a sequence becomes an outcome:

| Today | In the coupled model |
|---|---|
| "Outgas, then climate, then CO2 balance, then life adds O2, then cap" | all fluxes act in every step; the order observed in the history is whatever the balances do |
| Life class chosen at the end, with an air checked against it | life is *in* the history: a class begins when its reagents and energy exist at the step (GEN.1745 and the 11-15 rule of Boss: class assigned last, from the finished body) |
| O2 plateau at 600 Pa then second rise | the reductant sink and the source evolve; a plateau, if there is one, appears as a balance |
| N2 inert | N2 has a cycle (fixation, burial, denitrification, escape) |
| 0.5 Pa CO2 floor, hand caps on CH4, H2, H2S | limits from kinetics and the compensation point of the class, or from escape and photochemistry |
| 0.35 atm fire limit | flame criterion (4.5) |
| 255 to 395 K life windows etc. | stay with GEN.2108 and its items; the model asks the class's window as an input |

**Readings (labels computed from the finished state, never entered):** dominant gas, "reduced" or "oxidised" (net electron inventory), "hazy" (CH4/CO2 ratio), "snowball" (ice branch), "steam", "stripped". The history stores these as readings.

### Worked cases the model should produce (to be checked, not promised)

* **Argon-dominant, breathable.** A 3 to 5 Earth-mass body, old star, K-rich mantle, oxidised magma ocean (large core partition, little N), a biosphere that fixes carbon and buries nitrogen: N2 falls, argon accumulates, oxygenic life adds O2 to about the flame limit of an argon air. Total pressure 50 to 150 kPa, argon the largest component. Requires GEN.E3, E4, E6.
* **CO2-sealed.** Stagnant lid, no weathering of fresh rock, CO2 outgassing wins: CO2 dominant for ever. Already possible; becomes derived.
* **Oxygen from water loss, no life.** H escape outruns reductants: an O2-rich air with no biosphere, with the cap from the flame law.
* **Methane–nitrogen cold air.** Photochemistry too slow to destroy CH4: derived, no row.
* **A world that stays steam, or loses everything.** Same law at the end of its path.

## 7. Alignment with the other threads

* **GEN.1745 (air history).** Slices 1, 1b, 2a, 2b are in (`air_history.py`). The coupled model is the generalisation of 2b: `gas_trajectory` becomes the carried state; 2c's "swap the end-only paths for the history's final step" becomes the *final step of this model*. The plans of GEN.1745 slices 2c to 4 (storage, class last, events) are kept and become slices of this one (section 11); no duplicated module.
* **GEN.1746 (events and life ages).** Events enter as flux pulses (section 5); life ages are the intervals between kills over the threshold already decided (30 percent, GEN.1746 LA1).
* **GEN.2225 to 2229 (life energy build, other thread).** Interface contract, to be confirmed with that thread: `class_fluxes(body, epoch_state, class) -> dict[formula, mol/yr]` with the power budget `P_class` in W/m2 and the limiting reagent named, for the O2 source (2226), the C sinks and sources (2227) and the N, CH4, H2 and H2S cycle (2228), all **reading the epoch state's partial pressures and concentrations as the activities** so the energy follows the air. The epoch model owns the integration, the state, the escape, outgassing, weathering and the coupling; that thread owns what each class does with an energy budget. A class that has no row in the ledger is a gap in the ledger, not in the model.
* **GEN.2204 / the loss thread (decided 12-26: one loss law for all masses, with GEN.2204, riding epoch 8 of bundle B7 with the light series).** The loss flux of section 4.2 *is* that law, called at each step per species; the two ride the same epoch.
* **GEN.2203 (class letter reads the finished body only).** Unchanged and required: the model never reads a class letter.
* **Audit filings** (`reports/earth-tuned-values-audit-2026-12-26.md`): 3 (plate tectonics from the interior model) is read by the weathering and outgassing rows; 4 (fire limit) is section 4.5; 5, 6 and 7 are the energy thread's. The model needs 3 and 4 as their own items.

## 8. What to read before building (sources, tier)

I read none of these papers for this note; the first block is from the register and from the earlier GEN.1739 research, the second block is new and must be read.

* **Already in the register:** R0693 ([R0693]; Archean air, V), R0692 ([R0692], diffusion-limited escape, C), R5252 (Alcott (paper not yet registered) oxygen plateau), R2488 and R2491 (Krissansen-Totton (paper not yet registered), 2021: coupled climate–carbon–redox model of Earth's history, the structural precedent), R5259 (Hoffman (paper not yet registered)), R4861 (Zahnle (paper not yet registered), reduced impact transients), R3378 (volatile inventories), R5317 and R5318 (nitrogen partition), Lenton, Daines and Mills (paper not yet registered) COPSE (model structure), Ozaki and Reinhard (paper not yet registered) (stochastic oxygen).
* **To find and read (new):**
  1. Nitrogen cycle over geological time and abiotic N2 budgets: Goldblatt, Lenton and Watson (paper not yet registered) (Nature Geoscience, bistability of atmospheric oxygen and the Great Oxidation) for the structure; [R2171] (nitrogen budget of the Earth, already used by `nitrogen_budget`) for reservoir sizes; Stüeken et al. on biological N fixation and the N isotope record for the fixation and burial rates (recalled).
  2. Argon in planetary atmospheres: Pujol et al. on Ar in Earth's atmosphere and the mantle; the Mars and Venus Ar/N ratios (recalled), for the *validation* only.
  3. Nitrogen escape: Lichtenegger et al. and Airapetian on N2 loss from young Earth and Mars (non-thermal, XUV; recalled).
  4. Flammability limit versus diluent: Lewis and von Elbe, *Combustion, Flames and Explosives of Gases*, for the dependence of the lower and upper flammability limit and flame temperature on the diluent heat capacity, and the "Earth atmosphere fire limit" papers behind GEN.1320 (Watson (paper not yet registered); Belcher et al. (paper not yet registered), recalled).
  5. Chemical energy for life: Amend and Shock (paper not yet registered) (Gibbs energy of reactions in hydrothermal systems); LaRowe and Amend (paper not yet registered) (power per cell); both recalled; this is the energy thread's, listed because the interface reads it.
  6. Rate laws for the carbonate–silicate cycle without an Earth identity: [R2628] (GP20, already used); [R1660, R2488].
  7. Hydrodynamic and Jeans hand-off per species: Volkov et al., Johnson et al.; already partly in `thermosphere`.
* **Papers Boss cannot reach** are not re-listed (`boss-cannot-access-papers`); use the secondhand route where a paper is on that list.

## 9. Cost

Measured numbers from the GEN.1739 note, same machine class: a full `surface_air.solve` is 191 ms; a prototype history with N2 and CO2 took a median 142 ms for 6 to 39 steps (max 811 ms), 5 to 15 ms a step; generation costs about 4 s per system and 2.9 bodies per system have an air (+20 percent for the prototype). **Estimate for this model (not measured):** 12 reservoirs and a Newton solve of about 5 iterations per step, with the greenhouse read from the anchored table, should cost 30 to 80 ms a step, so 100 to 300 steps is 3 to 24 s a body unoptimised: far too much. Levers, in order: (1) only bodies with 500 Pa of air or more get the history, as Boss ruled for GEN.1745 (11-16); (2) steady-state algebra for the fast species and *long* steps while nothing moves (an Earth-like quiet Gyr is 4 steps, not 40); (3) a first-order extrapolation and a Newton start from the last step (1 to 2 iterations); (4) vectorised flux evaluation; (5) nothing is memoised across bodies (they differ). Target to be proven in slice 3: **under 1.5 s a body at the median, under 10 s at the worst**, measured on the 20 default systems of `timing.py`; if it misses, the fallback is the coarse schedule of `air_history` with the quasi-steady species only. Storage is the packed column of GEN.1745 (3 to 5 KB a system, 1 KB where restricted); no change here beyond more gases per step.

## 10. What moves stored output

Everything about an air, and so everything downstream of it:

* final gases of every body with an air (dominant gas, partials, pressure, temperature, greenhouse, albedo), Class M and every class read from the air, life ages and scores, habitability, sky colour, the map layers that colour by air;
* new stored data: the history (GEN.1745 slice 4) and its readings;
* draws: the new body-keyed streams do not move the run's stream; the model draws nothing from the ambient stream, so no other draw shifts. Epoch and golden: **any slice that changes stored output may take its own new epoch** (Boss, 12-26: nothing is in production until 8.1 is released and the generator fixes are in). Slices E1 to E6 are written to change nothing; the swap (E7) is the large one; a later slice that must move output takes an epoch rather than being held back. No census or epoch run until Boss says go.
* Class M counts and tiers: the 8.1 meter must be re-read after the swap; the abundance tiers (1 in 10 and the others) are *outputs* to be checked, and the tier dials of GEN.1720 (cycle share) and the hand dials in the air path go (they are Earth-nudges).
* The API's `life-air` route and the Life and air chart read the stored history (UX.237) and drop the backwards rebuild.

No census is run for this design (Boss, 12-26). The measure of slice 0 (section 11) needs the paired census window Boss has set after the 8.1 build.

## 11. Slice plan (each its own item and PR, one thread at a time, Sonnet 5.5)

| Slice | What | Output change | Depends on |
|---|---|---|---|
| E0 | **Measure first (report only):** dominant-gas table of the stored airs of the next paired census (all bodies with an air, and of the worlds with O2 16 to 35.5 kPa: which diluent), and the conservation gaps of the present path (element balance of each body's final air against its inventory) | none | Boss's census window |
| E1 (GEN.2237) | **BUILT 12-26 (shared branch):** **State and ledger:** `air_state.py`: the reservoir dataclass, the element and electron ledger, the conservation test (atoms and electrons per flux), gas table readings. No flux yet | none | none |
| E2 (GEN.2238) | **Flux library, no coupling:** each flux of 4.2 as a function of the body and the step state, each checked against the end-state of the present path on 200 generated systems (outgassing, delivery, escape per species, photochemistry, weathering, oxidative weathering, reductant flux). The Earth identities are listed and replaced here, each with its stand-in | none (tests) | E1, GEN.2204 loss design |
| E3 (GEN.2239) | **Nitrogen and argon:** the N cycle fluxes (fixation, burial, denitrification, nitrogen escape) as functions of the class fluxes of GEN.2228, and the time-resolved 40Ar source with the primordial noble gas inheritance | none (module) | E2, GEN.2228 |
| E4 (GEN.2240) | **The integrator:** adaptive implicit stepping, quasi-steady fast species, events as pulses, determinism, cost target; replaces the `gas_trajectory` of GEN.1745 2b and runs beside the present end-only path for comparison | none (comparison harness) | E2, E3 |
| E5 (GEN.2241) | **Life coupling:** classes' fluxes read the epoch state's activities and give back gas changes (the interface of section 7), including the life stages beginning when reagents and energy exist | none | E4, GEN.2225 to 2228 |
| E6 (GEN.2242) | **Oxygen limit from flame physics:** the flame criterion for any diluent; decouple the Class M oxygen edge from it; rewrite the guard test | none until E8 | E4 (GEN.2240) |
| E7 (GEN.2243) | **The swap (new epoch):** the final step of the history is the stored air; the end-only paths (`life._build_oxygen`, `life_air.apply_gases`, the backwards `air_history`, the Earth levelling, the cycle-share dial) are removed with no shim; class assigned last; storage of the history and API | **yes: new epoch**; later slices may add more | E4 to E6, GEN.1745 4, 2203 |
| E8 (GEN.2244) | **Measure and census:** pair the new epoch's dominant-gas table with E0's; re-read Class M tiers; fix what the checks (section 12) find | report | E7 (GEN.2243) |
| E9 (GEN.2245) | Docs, stand-ins in GEN.725, release note, test cleanup | none | E7 (GEN.2243) |

E1 to E6 can merge one by one with no stored change, in line with the TEST GATE (changed files only). E7 is the one that needs Boss's go.

## 12. Tests and validation points

* **Conservation:** every flux conserves atoms and electrons; per body, inventory = air + dissolved + solid + lost at every step, to 1e-9.
* **Limits:** with life off, an Earth-mass body at 1 AU of a Sun-like star must reach *some* balance without an Earth number inside (it is allowed to be wrong in kind, e.g. thick CO2, since there is no life); with each flux zeroed the model must reduce to the one it was (turn off escape: no loss).
* **Known cases as checks, never inputs (NO FIXED CONTENT rule respected):** Venus-like (CO2, 90 bar, no ocean), Mars-like (thin CO2 with the measured Ar/N and escape, V/M), Titan-like (N2 and CH4 at 1.5 bar), the Earth twin (78 kPa N2 from its inventory and core, 0.93 percent Ar, 21 kPa O2 once oxygenic life exists, the Archean CO2 and CH4 ranges of R0693). A miss is a finding for a stand-in or a flux, not a tweak to match.
* **Mutation checks:** change the nitrogen sink off; argon share must rise as N2 and CO2 are removed; nothing else moves in that direction.
* **Determinism:** the same body twice gives the same history; the stream positions are unchanged outside the history.
* **Performance guard:** the E4 cost target as a test with a ceiling.
* **Meter:** E8's dominant-gas table; the claim "argon-dominant Class M exists" is true only if the table shows it.

## 13. Risks

1. **The recalled numbers** (section 8) may change the picture; the design does not rest on any single one.
2. **Cost** (section 9) is the largest risk; the fallback is the coarse schedule.
3. **A coupled model is easy to make unstable.** Backward Euler, conservation checks and the quasi-steady split are the defence; E4 must include a stiffness test set (a young hot body, a snowball, a runaway).
4. **It reveals other Earth anchors.** The weathering levelling and the processing energy are two; expect more from E2's comparisons. Each gets a stand-in line with a tier, as Boss's rule says, not a hidden tweak.
5. **Class M may not widen as much as hoped.** Whether the label's narrowness comes from the generator or from the label's own window (O2 16 to 35.5 kPa, CO2 under 1 kPa, 50 to 250 kPa total) is what E0 measures: the label does not name nitrogen, so the diluent can already be argon if the air makes it; the narrowness may be in what the air can make (the two O2 caps and the absent N sink), in the temperature and water, or elsewhere. I could not tell from the code alone and have not run a census.

## 14. Decisions for Boss (cards)

Answered 12-26 3:2x PM EST: (1) the **full coupled model, E1 to E9**; (2) **Class M allows any non-toxic inert diluent** (nitrogen, argon or both, any share). Open: 3.

1. **Scope:** build the full coupled model (E1 to E9, new epochs wherever a slice moves output, E7 first), or only the part that lets the diluent and oxygen vary (E3, E6 and a nitrogen and argon history), leaving the rest of the pipeline.
2. **Class M and the diluent:** keep the Class M label as "human-breathable oxygen window and no toxic gas", with argon and nitrogen both allowed as the diluent at any share (recommended), or require nitrogen to be the largest diluent.
3. **Order:** start with E0 and E1 now (no stored change), or wait for the 8.1 build to finish.
