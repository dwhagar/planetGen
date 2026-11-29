# The comet species model (GEN.1005, k7)

Status: module, rows and flip, written 2026-10-30 (as the lane reported) by the Aux 3 lane. Section 4 (GEN.1021) is wired: row k7 draws the seven species log-uniform between the comets measured (the 67P calibration, rows CK1, CK2, CK5 and CK6, is retired). Section 5 (GEN.1022, rebuilt by GEN.1904) is wired too: row k5 stores its draw as `co_over_h2o` and row k7 draws N2, Ar, Kr and Xe about the ice formation temperature, which a caller that knows the formation distance takes from the disk and one that does not reads off the CO/H2O. `src/planetgen/physics/comet_species.py`; tests in `src/tests/test_comet_species.py`; registry rows CK1 to CK6 (section 6.59 of the gap-filling plan); the row is `atmosphere-k:k7`, no longer a stand-in since GEN.1021.

## 1. What replaces what

Row k7 drew N2, O2, OCS, SO2, Ar, Kr and Xe of a comet as log-normals about the values of 67P [R3835], with a design width of 0.6 dex. Those seven species have a population of one comet, so no median can be taken from a population; the other four species of the row (CH4, C2H6, H2CO, H2S, 9 to 18 comets each) are unchanged.

For N2, Ar, OCS and SO2 the median is now a chain: the molecules of the species per CO in the nebula of the comet's host (its own N/C, Ar/C and S/C over the proto-solar ones, new subject quantities `n_over_c`, `ar_over_c`, `s_over_c`, 1 for a host of solar composition), times the share of that which is in the ice, times the population's median CO/H2O (10^-1.602, row k5). The carbon in CO is the 1.5 per 10^4 hydrogen of [R3322] over the proto-solar carbon (0.52). O2, Kr and Xe have no host ratio here and keep the value of 67P. The width of every species is 0.4 dex.

| Species | Nebular, per CO (solar host) | Share in the ice (CK1, CK2) | Median per water | 67P (calibration) |
|---|---|---|---|---|
| N2 | 0.225 | 0.158 | 8.9e-4 | 8.9e-4 |
| Ar | 0.016 | 0.0145 | 5.8e-6 | 5.8e-6 |
| OCS | 0.088 | 0.187 | 4.1e-4 | 4.1e-4 |
| SO2 | 0.088 | 0.592 | 1.3e-3 | 1.3e-3 |

## 2. What this is and is not

It makes the seven species depend on the star: a host with twice the nitrogen per carbon gives twice the N2. It does not remove 67P as the anchor: the four shares and the three unscaled values are tuned to the one comet measured, so the test that the chain gives 67P at a solar host is the calibration, not a check. They are registered stand-ins (tier T7, tweak L3), with GEN.1021 to replace them with a second comet or a laboratory table of trapping by formation temperature. Bar-Nun (NASA N90-16610: the trapped gas drops six decades between 25 and 100 K; CO at 3.5 percent needs 48 +/- 5 K) says the share depends on a temperature the generator does not carry per comet; the NTRS text had no per-species tables.

The width 0.4 dex is Bar-Nun's 5 K at a decade per 12 K (CK6, T6, L1), against the old design 0.6; the four species a population measures scatter 0.33 to 0.39 dex.

## 3. Limits

- The sulfur of OCS and SO2 (0.78 of the CO-scaled nebular sulfur) plus the population's H2S exceeds what the chain allows: the sulfur is not conserved across rows.
- Krypton and xenon are not in the abundance table of the generator (`tuning.STELLAR_SOLAR_LOG_EPS` stops at the metals the star draw carries), so they keep one value.
- The star's ratios are quantities the subject must carry (`required_inputs('comet')` now lists them); `mixture_subject.subject_of_body` builds planets and moons, and a comet's subject is built by its caller until the generator draws comets (the recipes are not yet read by it). A caller with no star composition passes 1.

## 4. The brackets between the comets measured (GEN.1021, `comet_species.bracket_over_h2o`)

The 67P calibration is replaced by the range between the comets measured (the widest range where two sources are in question). Report: `reports/gen1021-comet-species-second-comet-2026-10-30.md`.

| Species | Low end | High end | Width | Sources |
|---|---|---|---|---|
| OCS (per water) | 5e-4 | 4e-3, never above the nebular sulfur | 0.64 dex | range of the comets, 46P paper Table 7 |
| SO2 (per water) | 3e-4 | 2.3e-3, never above the nebular sulfur | 0.86 dex | the same |
| O2 (per water) | 0.020 | 0.0465 | 0.37 dex | Halley R3836 to 67P R0386, by their errors |

GEN.1904 took N2, argon, krypton and xenon out of this section: they follow the formation temperature (section 5) and the two-ended brackets of 67P, Hale-Bopp and C/2016 R2 are gone. What stays here is the range of the comets for OCS, SO2 and O2, which no temperature law is known for (registered CB1). The sulfur ends scale with the host's `s_over_c`. Rows retired when this was wired: CK1, CK2, CK5, CK6 (CK3 stays for the nebular amounts, CK4 is row k5). Row CB2 (the 67P noble-gas ratios, T2, L1) stays as part of the reference comet of section 5.

## 5. The temperature the ice formed at (GEN.1022, rebuilt by GEN.1904, `comet_ice_formation`)

The data say the species move together: the two CO-rich comets are argon-rich and nitrogen-rich per CO and 67P is poor in all of them, and Bar-Nun's trapped gas falls six decades from 25 to 100 K. Independent brackets would allow a CO-poor, argon-rich comet, which the data do not show. So a comet has one latent, the temperature its ice formed at. GEN.1022 read it off CO/H2O through a laboratory law anchored on Halley and took the two ends of every species from single comets (67P, Hale-Bopp, C/2016 R2). The measure-first report (`reports/gen1904/report.md`) found the two models of the generator disagreeing: for a comet at 2 to 30 AU round a Sun-like star the disk is 24 to 130 K and the latent read off the zone's CO/H2O said 41 K for all of it. GEN.1904 replaced both with one chain in which only one comet is an input.

1. **The share.** Each species holds a share of its nebular amount (the host's own, `nebular_over_h2o`): `ln share` is linear in `1/T` from the share 67P holds at 47.5 K (CY1; the middle of the 44 to 50 K at which a clathrate of the nebula matches 67P's N2 and Ar per CO, [R5385] Mousis and others 2016, second-hand, which is also the disk at 10 AU round a Sun-like star) to 1 at the line where the species' pure ice forms (`disk_condensation.LINES_K` for CO 20 K and N2 22 K; 22.5 K for argon, krypton and xenon, CY4), never above 1. A colder ice holds more. This is a stand-in shape (CY3), not a clathrate calculation: Mousis's model gives guest ratios, and its Kr and Xe curves are in figures only.
2. **The temperature.** A caller that knows where the comet formed gives `formation_temperature_k`, the disk's temperature there (`comet_ice_budget.disk_temperature_k`, reused as written; it is colder round a dimmer star). A caller that gives none has row k7 read the temperature that its CO/H2O (row k5) implies: the share law of CO inverted (between CO's line and the water line). Row k5 keeps its own spread, so the population is unchanged and a comet is still only as CO-rich as k5 drew it.
3. **The species.** N2 is the nebular N2 per CO times the ratio of the N2 and CO shares, so per water it also follows the comet's own CO/H2O; argon, krypton and xenon are the nebular amount per water times their share. Each takes a residual of its own, the part the temperature does not explain (CY2: N2 0.05 dex, argon 0.4 dex from 67P's own season, krypton and xenon 0.15 dex from the lab's 40 percent). Krypton moves with the argon drawn just before it (the argon's residual carries) and xenon with the krypton.
4. **What the temperature does not drive.** OCS, SO2 and O2 keep their section 4 brackets (log-uniform).

The comets measured are tests, never inputs. Run back through the share law, Hale-Bopp's argon (8.7e-3 per water) implies 24 K, C/2016 R2's N2 per CO (0.09) 32 K, Hale-Bopp's CO/H2O (0.2) 29 K and Halley's (0.035) 46 K: three independent measurements within 8 K of one another, colder than 67P by 15 K or more, and the disk of a Sun-like star is 31 to 22 K at 20 to 35 AU. Halley's old anchor (48 K) is not an input and its CO lies where it was. A comet at 10 AU round a tenth of a solar luminosity forms at 27 K, 21 K colder than at 10 AU round the Sun, and holds 340 times the argon. The share law gives argon 4.7 decades between 25 and 100 K (Bar-Nun: up to six), N2 3.2 and CO 1.8; the CO is the shallow one, and its inversion is why the CO/H2O of a comet read for temperature is only a rough guide.

Limits. The temperature is a latent: Ciesla and others 2018 show that the trapping also depends on the deposition rate and the partial pressure. The shape of the share between the reference and the pure line is a stand-in. Row k7 is read by the recipe and mixture-coma path; the comets the generator makes use `comet_population`, which does not read it, so the generated output does not change. The sulfur of OCS and SO2 plus the population's H2S is still not conserved across rows.

Wiring (GEN.1022, GEN.1904): row k5 `sets` `co_over_h2o`; row k7 draws N2 and Ar log-normal about `comet_ice_formation.latent_log10('N2' or 'Ar', co_over_h2o, formation_temperature_k, ...)` with `residual_dex` as the width, krypton about the argon drawn just before it (`comet_tie_log10('Kr', draw_Ar, co_over_h2o, formation_temperature_k, ...)`) and xenon about the krypton, and OCS, SO2 and O2 log-uniform between their brackets (GEN.1021). A species of a row with several reads the ones drawn before it as `draw_<name>`. The draw count is unchanged. `formation_temperature_k` is an optional quantity (default unset); a caller that drew no k5 leaves `co_over_h2o` at the population median.
