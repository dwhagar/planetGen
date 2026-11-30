# The comet species model (GEN.1005, k7)

Status: module, rows and flip, written 2026-10-30 (as the lane reported) by the Aux 3 lane. Section 4 (GEN.1021) is wired: row k7 draws the seven species log-uniform between the comets measured (the 67P calibration, rows CK1, CK2, CK5 and CK6, is retired). Section 5 (GEN.1022, rebuilt by GEN.1904) is wired too: row k5 stores its draw as `co_over_h2o` and row k7 draws N2 about the comet's CO and Ar, Kr and Xe about their clathrate trapping at the ice formation temperature, which a caller that knows the formation distance takes from the disk and one that does not reads off the CO/H2O. `src/planetgen/physics/comet_species.py`; tests in `src/tests/test_comet_species.py`; registry rows CK1 to CK6 (section 6.59 of the gap-filling plan); the row is `atmosphere-k:k7`, no longer a stand-in since GEN.1021.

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

GEN.1904 took N2, argon, krypton and xenon out of this section (section 5) and the two-ended brackets of 67P, Hale-Bopp and C/2016 R2 and the 67P ratios of krypton and xenon (row CB2) are gone. What stays here is the range of the comets for OCS, SO2 and O2, which no temperature law is known for (registered CB1). The sulfur ends scale with the host's `s_over_c`. Rows retired when this was wired: CK1, CK2, CK5, CK6, CB2 (CK3 stays for the nebular amounts, CK4 is row k5).

## 5. The temperature the ice formed at (GEN.1022, rebuilt by GEN.1904, `comet_ice_formation`)

The data say the species move together: the two CO-rich comets are argon-rich and nitrogen-rich per CO and 67P is poor in all of them. Independent brackets would allow a CO-poor, argon-rich comet, which the data do not show. So a comet has one latent, the temperature its ice formed at. GEN.1022 read it off CO/H2O through a laboratory law anchored on Halley and took the two ends of every species from single comets (67P, Hale-Bopp, C/2016 R2). The measure-first report (`reports/gen1904/report.md`) found the two models of the generator disagreeing: for a comet at 2 to 30 AU round a Sun-like star the disk is 24 to 130 K and the latent read off the zone's CO/H2O said 41 K for all of it. GEN.1904 replaced both. The first rebuild put 67P in as the one reference comet; TODO ruled that no comet is an anchor (no fixed Solar System content), so the second, below, takes no value from a comet but N2 per CO, a statistic of the two that measured it.

1. **Argon, krypton and xenon are clathrate-trapped.** Water ice that formed below a noble gas's clathrate line (`disk_condensation.LINES_K`: Xe 69, Kr 53, Ar 48 K, [R2726: Table 8]) holds it in the cages of a hydrate, as many as the cages take: `cage_share`, the cages per water (8 of 46, structure I, CY5) over the guests the nebular gas offers per water (CO 1.7, N2 0.4, the noble gases 0.03), about 8 percent of each guest's nebular amount. Above the line the share falls with the Clausius-Clapeyron slope of the dissociation pressure, `exp(-slope (1/T_line - 1/T))` with the hydrate's enthalpy over R of 2300 K (CY3), and below 22.5 K (CY4, [R5385]) the pure ice holds all of it.
2. **CO is trapped in amorphous ice**, since its clathrate line (20 K) lies far below where comets formed. The repo's own 7.5 percent trapped ([R1336], `comet_ice_budget.TRAPPED_FRACTION`, at the CO2 line, 47 K) rises as the ice forms colder with Bar-Nun's six decades between 25 and 100 K (CY1, [R0267]), to the whole at CO's line. A caller that gives no temperature has it read from the comet's CO/H2O by inverting this law.
3. **N2 per CO is one number for the population**, 0.051, the geometric mean of the two comets that measured it (CY6, tweak L2, a statistic), with a spread (CY2). No source gives the depletion of N2 against CO: it is amorphous-ice trapping too, the equilibrium lines put N2 on the wrong side of CO.
4. **OCS, SO2 and O2** are not driven by the temperature and keep their section 4 ranges.

The temperature a caller gives is the disk's at the comet's formation distance (`comet_ice_budget.disk_temperature_k`, reused as written, colder round a dimmer star). Row k5 keeps its own spread, so the population is unchanged.

**The comets measured are tests, never inputs** (`tests/test_comet_ice_formation.py::test_how_far_each_comet_measured_lands` prints these). Each comet's CO/H2O gives its temperature and the law gives the rest; the miss is predicted over measured, in decades:

| Comet | Quantity | Measured | Law | Miss (dex) |
|---|---|---|---|---|
| 67P (54.8 K from its CO/H2O 0.031) | N2 per water | 8.9e-4 | 1.6e-3 | +0.25 |
| | Ar per water | 5.8e-6 | 5.9e-6 | +0.01 |
| | Kr per water | 4.9e-7 | 3.0e-7 | -0.22 |
| | Xe per water | 2.4e-7 | 1.6e-7 | -0.19 |
| Hale-Bopp (44.8 K from its CO/H2O 0.2) | Ar per water | 8.7e-3 | 2.2e-3 | -0.59 |
| C/2016 R2 | N2 per CO | 0.09 | 0.051 | -0.25 |
| Halley (54.0 K from its CO/H2O 0.035) | none measured | | | |

Read it honestly: the hydrate slope (CY3) was set inside its range (15 to 35 kJ/mol) after seeing that argon wants about 19 to 21 kJ/mol, so 67P's argon is not an independent check; the others (Kr, Xe, Hale-Bopp's argon, N2) are within 0.6 dex without any tuning, and 67P's krypton and xenon sit near the cage-limited share that the lines and the cage count give with nothing fitted (3 and 13 percent of the nebular amounts held, 8 percent computed). The equilibrium lines alone do not work for CO (a share of 1e-6 where comets hold 2 percent) or for N2 (they put N2 on the wrong side of CO), which is why those two are amorphous-ice laws and a statistic.

Limits. The temperature is a latent: Ciesla and others 2018 show that the trapping also depends on the deposition rate and the partial pressure. Krypton and xenon are cage-limited in most comets (their lines, 53 and 69 K, lie above most ice), so they move little with the temperature; the argon is the species that does. The disk temperature a caller gives is `comet_ice_budget`'s (48 K at 10 AU, 24 K at 30 AU); `bulk_draw.formation_temperature_k` is a second law twice as warm at the same distances (GEN.1911 settles which). Row k7 is read by the recipe and mixture-coma path; the comets the generator makes use `comet_population`, which does not read it, so no generated output changes; GEN.1912 passes the formation temperature from the builders. The sulfur of OCS and SO2 plus the population's H2S is still not conserved across rows.

Wiring (GEN.1022, GEN.1904): row k5 `sets` `co_over_h2o`; row k7 draws N2, Ar, Kr and Xe log-normal about `comet_ice_formation.latent_log10(species, co_over_h2o, formation_temperature_k, ...)` with `residual_dex` as the width, and OCS, SO2 and O2 log-uniform between their ranges (GEN.1021). The draw count is unchanged. `formation_temperature_k` is an optional quantity (default unset); a caller that drew no k5 leaves `co_over_h2o` at the population median.
