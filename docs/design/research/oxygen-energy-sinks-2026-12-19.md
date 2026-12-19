# Oxygen, life energy and the oxygen sink (GEN.2085 to GEN.2089 study, 12-19)

Boss asked (12-19): would a higher Life energy default give more oxygen-making and carbon-cycle life; can that life be made more robust and what does the air history do; and which geological processes make the oxygen sink less of an issue. This is the measured answer. No generator code changed: none of the three levers moves Class M in the sample, for the reasons below. Method, scripts and raw records: `reports/oxygen-energy-sinks-2026-12-19/` in the project files.

## Short answer

**The biggest problem for Class M is frozen seas, not oxygen:** 102 of 227 candidates have an ice-covered ocean and 7 more are frozen solid; 20 more have seas outside the producers' temperature span. With the 1 kPa CO2 limit, a mild sea exists only close to the inner edge of the ecosphere (GEN.2028, GEN.2029, `class-m-diagnosis-2026-12-09`). The lever is the greenhouse and ice-cover physics (the air stack), not energy or the sink.

1. **The Life energy default is already worth most of what energy can give.** Same 157 Sun-like Abundant systems, same planets, three settings. Class M worlds: 15 at 0, 18 at +0.4 (today's default), 18 at +1.0. Fauna: 71, 74, 87. Flora 243, 248, 252. Civilizations 0, 0, 1. Oxygen on the sea worlds that could hold it: 61, 67, 68. More energy mostly buys fauna and a slightly earlier oxygen rise, not more Class M. The class meter runs at setting 0, so its 42.5 per 1,000 (12-18) reads low for a galaxy at the default: +0.4 is 18 against 15 worlds, about 51 per 1,000.
2. **More carbon-cycle life does not mean more oxygen, because oxygen is already over-supplied where it forms.** Of 102 sea worlds whose oxygen rose, 31 sit at the 35.5 kPa fire cap. Scaling the oxygen source with energy (x1.15 at +0.4, x1.41 at +1.0, the same square-root law the light already uses) would move worlds from the 16 to 35.4 kPa window onto the cap: 49 in the window today, 39 and 30 with the scaling. It was drafted and not built.
3. **The oxygen sink is already small in generated worlds, and today's value is the best one for Class M.** Measured combined sink factor over 172 rocky bodies: median 0.2 of Earth's heat-scaled value (most mantles are oxidized and sit on the floor of the 0.2 to 5 range, plus the one-third factor of quiet interiors). Multiply the sink by 0.5, 1, 1.5, 2, 3 or 6 and the window count is 45, 49, 47, 45, 41, 31. A smaller sink only adds worlds at the cap; a larger one removes oxygen.
4. **What keeps sea worlds out of Class M is not oxygen.** 227 candidates (rocky, 0.4 to 6 Earth masses, 0.75 to 2 g, in the ecosphere, with ground): 102 have an ice-covered ocean, 8 are dry, 7 frozen. Of the 110 with a surface ocean at +1.0: 61 hold 1 kPa or more of oxygen, 20 are outside the producers' temperature span (12 cold at 258 to 269 K, 8 hot at 350 to 430 K, so the source is nearly zero), 17 have no oxygenic producers (7 where class 3 won, 5 young stars at the abiogenesis step, 4 lifeless, 1 class 6), 12 rose late or hold under 1 kPa.
5. **The class 3 takeovers are mostly not life draining its own carbon.** On 4 of the 7 worlds where class 3 holds a temperate sea, the air carries 0.01 to 0.8 Pa of CO2 and the oxygen class is not even among the classes the world supports (the 0.5 Pa floor of GEN.1736); the air stack branch (GEN.2031, GEN.2034, the refit) leaves 3 of those 4 as they were (the fourth turned into a cold class 4 world). That is the 1 kPa CO2 limit and the weathering law drawing the abiotic CO2 to nothing on some worlds, a separate item (GEN.2087).

## Life energy, measured

Seeds and star types as the 12-18 meter (`class_m_meter`, Abundant, seed 30000, rotation F7V to K2V); only the 161 systems holding a rocky planet of 0.4 to 6 Earth masses and 0.75 to 2 g in the ecosphere with ground were redrawn (they hold every Class M world of the 12-18 run, 16 of 16). The setting was set on the config (`LIFE_ENERGY`); the planets and names match one to one across settings (the life draws use their own streams).

| setting | Class M worlds | sea worlds with 1 kPa O2 or more | O2 inside 16 to 35.6 kPa | bodies with flora | with fauna | with a civilization | microbial |
|---|---|---|---|---|---|---|---|
| 0 | 15 | 61 | 39 | 243 | 71 | 0 | 1,173 |
| +0.4 | 18 | 67 | 44 | 248 | 74 | 0 | 1,191 |
| +1.0 | 18 | 68 | 44 | 252 | 87 | 1 | 1,205 |

(157 systems common to the three runs; the +1.0 run on all 161: Class M 16 to 19, fauna 73 to 90.) The effect is gentle and runs through the pace of the five hard steps only: oxygen rises at a median age of 0.96 Gyr at +0.4 and 0.81 Gyr at +1.0 on 110 bodies (0.09 Gyr earlier on the 109 paired). Recommendation: keep +0.4 for Class M; going to +0.7 or +1.0 buys fauna (+4 percent, +18 percent over +0.4) and the first civilization, which is Boss's call. **Decision (Boss, 3:47 PM EST 12-19): the default is now +0.7** (`tuning.LIFE_ENERGY_DEFAULT`, the Life Abundance dial's Auto, registry row LE2); it was not run itself, it sits between the two measured settings.

## What the oxygen law does with more energy

`biogenic_oxygen.productivity` gives the source S as Earth's burial times sea cover over 0.55, times the active light to the 0.5, times a temperature factor. The Life energy factor reaches the pace of the steps and the net primary production of the class (GEN.2074) but not S. Making S follow it (the factor times the light inside the same square root, no new constant) was drafted. Recomputing the balance pressure from the stored S and R of the 102 sea worlds whose oxygen rose (cap 35.5 kPa, no re-generation):

| change | in window 16 to 35.4 kPa | at the cap | under 16 kPa | no oxygen |
|---|---|---|---|---|
| none | 49 | 31 | 22 | 0 |
| S x1.15 (energy +0.4) | 39 | 44 | 19 | 0 |
| S x1.41 (energy +1.0) | 30 | 59 | 13 | 0 |

Burial that follows energy puts more worlds above the window, not in it. Not built; a decision to raise the cap or the source stays with Boss.

## The oxygen sink: processes and sources

R is the reductant flux (registry BO2, BO8; 3e12 mol O2 a year on Earth, scaled by the interior's heat and the mantle's redox). The sources disagree on its size and history; the table gives each with tier (T1 read in the source, T3 one model or a bracket) and where it sits in the model.

| Process | Effect on the sink | Size | Tier | Source | In the model |
|---|---|---|---|---|---|
| Mantle oxidizes with time: upper mantle fO2 up about 1.3 to 1.5 log units since the early Archean; volcanic H2 over H2O goes as fO2 to the minus one half (3.2 times per log unit, 4.5 over the rise) | R falls with age | oxic transition 2.48 Ga in the standard case; none with the mantle held at FMQ minus 2 to FMQ | T1 (equation read), T3 (history) | [R5421] | BO8 has 0.25 per log unit (T7, L3). The sourced slope is 0.5. Not changed: the worlds sit on the floor of BO8's range |
| The basalt Cr/V record shows the mantle within 0.3 log units since 3.5 Ga (about 3 would be needed) | disputes the row above | n/a | T3 (two readings) | [R5425] | recorded in BO8's evidence; the two readings span 0.3 to 1.5 and the clamp covers both |
| Degassing pressure: subaerial gas is richer in H2 (about 6 percent at 1 bar) than submarine; the shift to subaerial volcanism at 2.7 to 2.45 Ga sends more reductant to escape | moves the sink to space, not to oxygen | n/a | T3 (one model; kinetics limit it) | [R5422] | not modelled (H escape belongs with GEN.2016) |
| Mafic crust serpentinizes and releases H2, H2S, CH4; the shift to andesitic continents between 3.0 and 2.4 Ga (a 500 to 700 Myr transition) cut that source | R falls as the crust matures | n/a | T3 (abstract read, full text paywalled) | [R5423] | not modelled; an age or tectonic-regime factor on R would carry it (a stagnant-lid world keeps its mafic crust). Candidate row |
| Hydrogen escape from a methane-rich Archean air oxidizes the crust: about 7e12 mol O2-equivalent a year over 0.4 Gyr, 2.8e21 mol, against a reduced-carbon deficit of 1.3e21 mol | shrinks the store B (the delay), not R | 2.5e21 mol crustal excess | T3 (plausible, debated) | [R5425] | BO3's store (2.4e21, T3, L1) stands for it; `standing_methane_mol` adds the life's methane |
| Subduction recycling of ferric iron and sulfate: gross redox influx to the mantle about 1.2e13 mol O2-equivalent a year, net about 3e12 (uncertain by 1.5e13); no evidence of ancient influxes large enough to offset outgassing | slow mantle oxidation (gigayears) | see left | T1 (table read), T3 (reading) | [R5424] | not modelled; it feeds the first row over gigayears only |
| Seafloor ferrous iron and low seawater sulfate: shallower ridges raise hydrothermal Fe2+ | raises the sink | 1.2 Tmol O2 a year of the 6.6 | T3 (speculative) | [R5425] | inside R |
| Today's non-weathering sinks sum to 6.6 Tmol O2 a year (volcanic 1.5, metamorphic 3.1, submarine 0.8, seafloor Fe2+ 1.2) | sets R at Earth | 6.6 against BO2's 3 | T1 (sum), T3 (split) | [R5425] against [R5300] | BO2 uses 3 (range 1 to 5); the two sources span 3 to 6.6. Kept: the window count peaks at today's value |

Registered: no new stand-in, because no value moved. Existing rows BO2 and BO8 carry the two sources, the measured median factor and the window counts (`gap-filling-plan.md` section 6.21, `stand-in-values.md` regenerated). If Boss later wants a lever for the sink, the age-and-crust factor in the fourth row is the one with a mechanism, a source and room: it would lower R on old, felsic-crust worlds and leave stagnant-lid worlds high.

## Air history under more carbon-cycle life

On the 109 paired oxygen rises, +0.4 to +1.0 moves the rise 0.09 Gyr earlier at the median (the median rise age falls from 0.97 to 0.79 Gyr); the delay of the store (`Profile.delay_gyr`) does not move, only the start of the producers does. Burial (GEN.2031) and CO2 do not move with energy because S does not; their effects were not measured separately.

## Items (numbers reserved 12-19: GEN.2085 to GEN.2089)

- **GEN.2085** Life energy default and the oxygen source: measured, source scaling drafted and rejected by the numbers, BO2 and BO8 evidence rows updated (this PR).
- **GEN.2086** Sink research: the table above; candidate row for an age and crust-maturity factor on R (not built; no gain in this sample).
- **GEN.2087** (bug) Four of the seven temperate sea worlds that take class 3 in the sample hold 0.01 to 0.8 Pa of CO2 before life acts; the air stack does not change that. Needs the CO2 draw-down law (the 1 kPa limit and the weathering law) read for worlds that end near zero.
- **GEN.2088** The class meter should read the galaxy's Life energy default (it draws at 0, 15 against 18 Class M worlds here).
- **GEN.2089** spare.
