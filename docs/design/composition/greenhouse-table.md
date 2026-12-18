# The greenhouse table: the radiative-convective model in front of the fixed point (GEN.850, GEN.851)

Modules: `src/planetgen/physics/greenhouse_table.py` (the table), `physics/radiative_convective.py` and `physics/line_opacity.py` (the model it is fitted to,
`line-opacity.md`), `physics/aerosols.py` (the haze it reads), `physics/surface_air.py` (the caller). Fit: `scripts/fit_greenhouse_table.py`. File:
`physics/data/greenhouse_table.json`. Tests: `src/tests/test_greenhouse_table.py`, `test_haze_in_the_air.py`, `test_aerosols.py`,
`test_radiative_convective.py` and `test_radiative_convective_real.py`. Lane Air 1, 2026-10-30.

## What it does

`surface_air.solve` finds an air and its surface temperature together: it asks for the greenhouse of the air it has five to ten times a body. The model that
knows the answer (`radiative_convective.warming`: 40 layers, 130 bands by 10 g points of the ExoMolOP correlated-k tables of water, carbon dioxide and methane,
the HITRAN collision-induced pairs, the MT_CKD water continuum) takes one to twelve seconds a call and up to a few minutes for a dense air, so the
generator reads a table fitted to it:

    ln(T_s / T_e) = net(features)          T_e = (F / sigma)^(1/4), F the absorbed flux, G = (T_s / T_e)^4 - 1

`net` is a network of two tanh layers; its weights are the file. The grey closure of GEN.703 (`infrared_opacity.py`, Robinson and Catling's closure in
`greenhouse.py`) is deleted. The downloaded line data (1.4 GB) are still downloaded at setup, because the table is fitted to them and checked against them:
the file carries a digest of the dataset pieces it was fitted to (`data_digest`), and `greenhouse_table.table()` refuses it when they differ ("fit it again").

## The features

Twenty-one numbers describe an air (`greenhouse_table.FEATURE_NAMES`): the logarithms of the effective temperature, the gravity and the surface pressure; of the mole
fractions of H2O, CO2, CH4, NH3, SO2, H2S, CO, HCN (GEN.852), N2, O2, H2 and He (an absent gas sits at `FRACTION_FLOOR`); of the share of the other infrared-active gases (those the gas table flags
`ir`) and of the weak ones (`weak`), which the model gives stand-in bands (IR1, IR2); of the mean molar mass; the heat-capacity ratio at `T_e`; and the share of the
absorbed sunlight a haze takes aloft with the logarithm of the pressure it takes it at over the surface pressure (GEN.851 below). A feature outside the fitted range is
held at its edge, as the k-tables hold their edge beyond 100 K and 100 bar; the table is fitted up to a surface pressure of 1e8 Pa (1000 bar), above which the model
does not converge. The model's surface stops at 4000 K, so the fit ends there; since GEN.1580 the table no longer clamps its output at 4000 K: above it the warming is the same
log ratio of the air and the flux, an extrapolation (registry IR18), and the surface of an air stops where its main gas is half ionized (`ionization.ceiling_k`, CC7).
Under a star the starlight's part of a surface's heat also stops at the temperature of the hottest star that lights the body (`surface_air.star_limit_k`, GEN.1957, CC19): the table lays all the
absorbed light at the ground, and above its top pressure the deep-air rise (IR16) would carry a thick air's ground past the star that warms it, which no starlight can do. A body's own heat keeps
the whole blanket. How deep the light reaches in a thick air, and so where that rise starts, is GEN.1964.

## The fit

`scripts/fit_greenhouse_table.py` (steps `sample`, `designed`, `solve`, `fit`; the work folder is outside the repository):

- **The airs.** The greenhouse calls of the generator over seeds 1000 to 1800 (27,000 calls, 14,900 distinct airs, haze included since GEN.851), one perturbed copy of each (the
  pressure scaled by up to a factor of e, every gas by up to about 1.5, the gravity by 1.35, the flux by 2.2, and in one in five a haze share log-uniform from 0.003 to 0.9
  at a pressure between 3e-6 and a tenth of the surface's), and 8,000 designed airs of four families the generator seldom makes but the table must be right for
  (terrestrial, carbon-dioxide, cold methane-nitrogen, hydrogen-helium; since GEN.852 also cold ammonia, volcanic sulphur and reducing carbon-monoxide airs, and the hydrogen family with hydrogen sulphide and carbon monoxide).
- **The solves.** The model on each air, in parallel and resumable; airs the model does not converge on are dropped.
- **The loss.** The error of `ln(T_s / T_e)` weighted by `1 / (0.004 + 0.03 y)^2` (a few percent of the warming, with a floor), so a thin air is fitted as closely in
  absolute terms and a thick one in relative; L-BFGS-B on numpy; the validation is on fresh seeds the fit never saw.
- **The file** holds the weights, the feature ranges, the digest and the measured error (`summary`). `tests/test_greenhouse_table.py::test_the_file_states_an_accuracy_the_fit_reached` holds the file to the
  accuracy it states.

Fitting again is needed when the model or its data change (the digest says so): `python scripts/fit_greenhouse_table.py sample|designed|solve|fit /path/to/work`.

## Accuracy

The network has three hidden layers (128, 128, 64 tanh units) and was fitted in two rounds: the first on the generator's airs and the designed families, the second adding airs the first table's own fixed point visits
(DAgger-style, so the table is right where it will be asked). Airs where the model "converged" to a surface colder than its effective temperature (a numerical artefact of dense hot airs) are dropped. The validation is
1,306 airs from seeds the fit never saw (`validation2`, taken under the fitted table); the error is the relative error of `T_s` and the error in kelvin:

| Surface temperature | Airs | Median error | 90th percentile | 99th percentile |
|---|---|---|---|---|
| 0 to 300 K | 635 | 0.6 K (0.37 %) | 7.0 K (3.0 %) | 17.4 K (7.0 %) |
| 300 to 500 K | 274 | 6.5 K (1.9 %) | 32.3 K (8.2 %) | 117 K (28 %) |
| 500 to 1000 K | 73 | 20.5 K (3.5 %) | 98 K (15 %) | 188 K (32 %) |
| over 1000 K | 34 | 48.9 K (4.7 %) | 180 K (15 %) | 257 K (18 %) |
| all | 1,016 | 1.7 K (0.74 %) | 22.1 K (5.6 %) | 162 K (18 %) |

(GEN.852: the figures above are for the table fitted again to eight tabled gases and the line lists of GEN.852; the validation is 1,016 airs from seeds 5000 to 5100 the fit never saw, a larger share of them with the sulphur, carbon-monoxide and ammonia airs the older table did not carry. The table fitted before it read 0.54 K, 16.8 K and 170 K on 1,306 airs of the model before the line lists changed; the two sets are not the same airs, and the old table on the 570 first airs of this set read 5.7 K median and 52 K at the 90th percentile, because the model moved under it.) The third fit round added 1,805 airs around the airs the checks use (the Earth grid of 225 to 255 W/m2 and 600 to 4,000 Pa of vapour, a carbon-dioxide sweep from 100 to 2,400 ppm, Mars, Venus, a 5 bar carbon-dioxide air, Titan clear and under haze, a cold nitrogen-methane air, hydrogen-helium, and Jupiter, Uranus and Neptune from 0.03 to 10 bar, each three times over), because the first six fits, which saw only the generator's airs and the designed families, each missed one of those checks by 5 to 40 percent. Against the model on the checks the file stands within 2 K on the Earth-like grid, 0.2 K on Titan, 14 K (2 percent) warm on Venus and within 5 K on the three giants. A carbon-dioxide doubling gives +0.70 to +0.99 K in the table and +0.86 K in the model.

The table was fitted for GEN.1030 and GEN.1032, on the model with the methane pseudo-adiabat, the ortho-para heat capacity of cold hydrogen (IR14, IR15) and the sourced far wings of carbon dioxide (GEN.1019): about 22,000 training airs. Against the model it stands, in a clear-sky carbon dioxide and nitrogen air at Venus's gravity, 2 to 8 percent warm from 5 to 92 bar (336 K against 329 K at 5 bar and 160 W/m2; 20 bar and 300 W/m2 is the worst, 509 K against 475 K), on the Earth-like airs between 225 and 255 W/m2 within about 3 K, and 1 to 2 percent warm on the three giants at their measured effective temperatures. It is blind to the methane share of a hydrogen air: the model cools by 7 percent as methane goes from 0.5 to 4 percent of a Uranus-like air (condensation shallows the lapse rate), and the table by under 1, so a drawn ice giant with a few percent of methane is read about 5 percent warm. A further round with 3,000 designed one-bar hydrogen and methane airs did not teach it, and it moved the Earth-like airs 5 to 8 K cold (a fit of this size is sensitive to its seed there), so it was not shipped. The 500 to 1000 K row is dominated by a few dense steam and carbon dioxide airs at 10 to 200 bar; the table is weakest there.

The loss weights (an error floor of 0.003 on `ln(T_s/T_e)` and a relative term of 0.025) make the fit follow the cool airs the habitability and the life read; the hot dense airs (over 500 K: runaway greenhouses and
Venus-like airs) are the model's own weakest and the table's: a hot dense air is right to the first tens of kelvin, not to the degree. The weights are stated in `scripts/fit_greenhouse_table.py` (`NOISE_FLOOR`, `RELATIVE_ERROR`).

## The refit for the temperate wet branch (GEN.1304)

GEN.852 part 3 left the table 12 K cold on the branch an Earth-like world stands on: the Earth twin of the fixed point (1 bar nitrogen, 40 Pa of carbon dioxide, vapor at
0.77 of saturation, 239 W/m2 absorbed) sat at 276.0 K where the model puts it at 288.0 K, and the runaway sweep at 255 and 285 W/m2 read 282.8 K and 295.7 K against the model's 294.9 K
and 307.7 K, which is why `test_atmosphere_state.py` was red on main. The table sat under the model by 4.8 K at 400 Pa of vapor, 8.2 K at 1,200 Pa and 10.3 K at 2,000 Pa at 239 W/m2:
it underweighted the feedback of the vapor, and `test_greenhouse_table.py` did not see it because its Earth air (1,000 Pa of vapor) was one anchor in 22,000.

The work folder of the GEN.852 fit was not kept (hours of model time), so the table was not fitted from the beginning. `scripts/fit_greenhouse_table.py` gained the steps of a refit from the file:

- **`wet`** draws temperate nitrogen-oxygen airs with their vapor free (100 Pa to 3e4 Pa), 20 kPa to 400 kPa, gravity 4 to 16, 150 to 400 W/m2 absorbed, carbon dioxide from 10 ppm to 2 percent,
  a third of them near one bar and the Earth's gravity with 100 to 3,000 ppm (the airs the checks use), and a third with no oxygen or no argon. 10,000 airs, all solved by the model.
- **`solve --cool-below 340`** runs the model only on the airs the file puts under 340 K (about half a second to ten seconds an air), in a random order, so any prefix is a fair sample. 12,388 airs of the generator
  (seeds 1000 to 1300 and perturbed copies, 7,388 of them random and 5,000 drawn from the hazy and hydrogen-chloride-bearing ones, because the first 7,000 left those the weakest) were solved.
- **`fit --start --distill --hold anchors`** begins from the weights and the standardisation of the file, takes the model's answer for every solved air, takes the file's own answer for the hot airs
  the model was not asked about (over 340 K, minutes an air), and holds 2,500 copies of the airs the tests hold the table to (Mars, Venus from 5 to 92 bar, a 5 bar carbon dioxide air, Titan clear and
  hazy, a cold nitrogen-methane air, hydrogen-helium, the three giants; not solved, held at the old answers) so the correction does not move them. A temperate wet air that the generator made is not
  held at the old answer (it is in the fit only where the model solved it).

Result against the model: the Earth twin 287.7 K (model 288.0), 255 W/m2 at 294.5 K (294.9), 285 W/m2 at 307.0 K (307.7); at 239 W/m2 the air with 400, 1,200, 2,000 and 5,000 Pa of vapor reads 279.4, 287.3, 290.4 and
293.5 K (model 279.3, 287.3, 291.9, 294.0). On the 10,000 wet airs of the fit the median error is 0.5 K and the 99th percentile 3.4 K (the GEN.852 file: 3.8 K and 20 K, and 2.8 K cold on average).

The validation is 1,081 airs of the model's own answers from seeds 5000 to 5100 of today's generator, which the fit never saw (all of them solved by the model, hot and dense included):

| Surface temperature | Airs | Median error | 90th percentile | 99th percentile |
|---|---|---|---|---|
| 0 to 300 K | 773 | 0.7 K (0.45 %) | 10.5 K (6.1 %) | 88 K (35 %) |
| 300 to 500 K | 243 | 13.9 K (3.9 %) | 169 K (42 %) | 428 K (93 %) |
| 500 to 1000 K | 53 | 29.9 K (4.7 %) | 170 K (23 %) | 487 K (79 %) |
| over 1000 K | 12 | 40.2 K (3.6 %) | 132 K (11 %) | 1,564 K (66 %) |
| all | 1,081 | 2.0 K (0.97 %) | 45.7 K (12.6 %) | 271 K (69 %) |

The cool airs by class (`cool_by_class` in the file; the classes are read from the features: haze is any sunlight taken aloft, `other_infrared_gases` is 1 percent or more of gases that have only stand-in bands,
hydrogen chloride and fluoride among them):

| Cool airs (under 300 K) | Airs | Median error | 90th percentile | 99th percentile |
|---|---|---|---|---|
| clear | 262 | 0.6 K (0.40 %) | 5.3 K (2.6 %) | 17.8 K (11 %) |
| other infrared gases | 144 | 1.0 K (0.62 %) | 10.5 K (5.2 %) | 128 K (52 %) |
| haze | 367 | 0.6 K (0.48 %) | 16.1 K (9.0 %) | 92 K (35 %) |

The GEN.852 file on the same airs read, for the cool airs, 2.4 K (1.5 %) median and 32.7 K (16 %) at the 90th percentile; for the clear ones 1.6 K, 9.5 K and 39.7 K. **The accuracy the GEN.852 file stated
(0.37 % median, 3 % at the 90th percentile of the cool airs) was true of the airs the generator made when it was fitted. The generator now makes many airs it never saw**: hazy ones with up to 95 percent
of the sunlight taken aloft (47 percent of the cool airs of this set) and ones rich in hydrogen chloride and fluoride (19 percent held 1 percent or more of gases with only stand-in bands). The table is weaker there, and `test_the_file_states_an_accuracy_the_fit_reached`
now holds the clear-sky airs to the old figures and the other two classes to what they reached.

**Not changed, and open:** the airs over 300 K are held at the GEN.852 answers where the model was not asked (the hot dense airs: 13.9 K median and 169 K at the 90th percentile in 300 to 500 K), and the hazy and
hydrogen-chloride-bearing airs need several tens of thousands more model solves (the generator makes them at 5 to 10 seconds an air). A refit of those is a separate item.

## The refit for hazy and hot dense airs (GEN.1310)

GEN.1304 left two open: the airs the file put at 300 to 500 K (median 3.9 %, 90th percentile 42 %) were held at the GEN.852 answers where the model had not been asked, and the hazy airs read 9.0 % at the 90th percentile. GEN.1310 solved them with the radiative-convective model (`solve`, resumable, about 3 s an air per 4 cores): 6,012 hot dense airs the GEN.1304 file puts at 300 to 520 K, and 8,644 hazy ones, both drawn in a random order so any prefix is a fair sample. They were added to the GEN.1304 training set and the file was fitted again from the GEN.1304 weights (`fit --start --distill --hold anchors`, 12,000 iterations, 128-128-64). Hot and hazy airs the model did not finish in the time allowed were dropped from the fit; a first fit that kept them pinned to the old answer did less well on the 90th percentile of 300 to 500 K (33 % against 31 %) and of the cool hazy airs (7.4 % against 5.5 %), so the second fit leaves them out.

Validation (the same 1,081 airs of seeds 5000 to 5100; the GEN.1304 file in brackets):

| Surface temperature | Airs | Median error | 90th percentile | 99th percentile |
|---|---|---|---|---|
| 0 to 300 K | 773 | 0.6 K (0.41 %) [0.45 %] | 8.3 K (4.3 %) [6.1 %] | 25 K (13 %) [35 %] |
| 300 to 500 K | 243 | 7.5 K (2.3 %) [3.9 %] | 130 K (31 %) [42 %] | 426 K (93 %) [93 %] |
| 500 to 1000 K | 53 | 27 K (3.9 %) [4.7 %] | 246 K (27 %) [23 %] | 510 K (83 %) [79 %] |
| over 1000 K | 12 | 71 K (4.6 %) [3.6 %] | 136 K (10 %) [11 %] | 1,621 K (68 %) [66 %] |
| all | 1,081 | 1.4 K (0.69 %) [0.97 %] | 28.7 K (9.3 %) [12.6 %] | 296 K (66 %) [69 %] |

| Cool airs (under 300 K) | Airs | Median error | 90th percentile | 99th percentile |
|---|---|---|---|---|
| clear | 262 | 0.6 K (0.47 %) | 4.9 K (2.7 %) | 18 K (9 %) |
| other infrared gases | 144 | 0.7 K (0.40 %) | 5.3 K (2.6 %) [5.2 %] | 26 K (14 %) |
| haze | 367 | 0.5 K (0.37 %) | 12.3 K (5.5 %) [9.0 %] | 27 K (14 %) |

`test_greenhouse_table.py` passes unchanged: the anchors (Mars, Venus, 5 bar carbon dioxide, Titan, hydrogen-helium, the giants, the Earth grid) stay within their tolerances.

**Not done, and open:** the GEN.1189 ensemble of three seeds (members fitted from scratch, not from the shipped file) was not built; one longer fit shipped. The 300 to 500 K airs still have a 90th percentile of 31 % and a bias of 32 K cold: the worst are thick steam-rich and hazy airs the table overshoots (model 450 K, table 600 to 850 K), and the 99th percentile there did not move. The airs over 500 K have too few validation airs (65) to say more than "about as accurate as before". A model run that converges for the hot-hazy corner is the next step, not more fitting.

## The guards (stand-in IR11)

The network was fitted on airs that always hold an absorber and are at least 10 Pa thick, and left alone it gave a noble-gas air a greenhouse of 0.4. Two guards multiply `ln(T_s / T_e)`: a surface pressure under
`THIN_AIR_PA` (10 Pa) scales it by `P / 10 Pa` (an optically thin air warms with its column), and a share of gases that absorb or collide in the infrared (everything the gas table does not flag `none`) under
`ABSORBER_SHARE_MIN` (1 percent) scales it by the share over that. Both are registry row IR11 (tier T5, tweak L0).

## The cloud (stand-in IR12)

The model is a clear-sky one and a body's albedo is its all-sky one, so a world that keeps the Earth's clouds would lose their longwave warming (26.5 W/m2 of the 266 W/m2
the clear-sky Earth sends out, CERES EBAF, 0.10). The sky sends out `(1 - s) * clear`, `s = CLOUD_LONGWAVE_SHARE * h / 0.77` for a surface relative humidity `h` (at most 1.3
times), nil without water vapour. A first version put the cloud into the column as a grey layer; it hid the whole of the vapour's feedback (the doubling of carbon dioxide
went from +1.72 to +0.99 K), so the cloud is a share of the flux, which masks forcing and feedback alike by a tenth. The CERES share leaves the Earth twin of the fixed point at 284.6 K
(the clear-sky model's own bias of 3 K); 0.13 puts it at the measured 288 K (tier T9, tweak L3 in the registry). The cloud falls with the surface humidity, so a world whose vapour
is held while it warms loses cloud: the fixed point's vapour follows the temperature and does not.

## The haze (GEN.851, stand-in IR13)

The aerosols were made after the air, from its final temperature. They are part of it now. The three haze draws (K_zz, yield, grain radius) come from a stream of the body's
own (`aerosols.haze_stream_of`, seeded by the mass, radius and distance, which are fixed before the air), carried in the `Setting`; at each step `surface_air.solve` reads
`aerosols.haze_of` for the air it has: the depth at 550 nm from the CH4/CO2 gate, the diffusion-limited supply and the fall integral, the share of the absorbed sunlight the haze takes
(the tholin's absorption at each wavelength over the star's blackbody, on a slant path of 2) and the pressure where half of it is taken from the top, in the haze's mass profile. Those two
go to the table. `generate_aerosols` makes the same haze of the final air (the life stage may have changed the air since, and the stored depth then follows the air, not the temperature).
A hazy air is cooler at the ground than the same air clear (the anti-greenhouse of Titan): `test_haze_in_the_air.py`.

## Minor gases (GEN.1588, GEN.1621)

The fit of GEN.1304 was made on airs whose minor gases are absent or at least a few parts in a hundred thousand of the air, so between the two the network invented a slope: ten parts per million of hydrogen cyanide added 76 K to Earth's air, a part in a hundred million of ozone 10 K, a trace of helium up to 100 K, and a trace of ammonia or hydrogen took the greenhouse away. GEN.1588 stopped that at run time by counting each gas under a part in a thousand by its share over that share (the optically thin limit), which counted the Earth's own nitrous oxide and ozone (parts per billion of its air) at almost nothing where the model finds about 3 K from them with the methane, so Earth's full air read 286.5 K against the model's 289.0 K.

GEN.1621 retires that rule and fits the network on the minor gases themselves. Two changes:

- **Each measured gas by its strength.** The table has one input for the infrared-active gases that have no input of their own: the sum of their mole shares. That summed N2O (1.8 K of warming in Earth's air at a share of 1e-6) as if it were SO2 (4.0 K). The sum is now weighted: each gas whose warming Earth's air shows counts by the moles of SO2 that warm Earth's air as much as one mole of it, measured once against the model (`scripts/measure_infrared_strength.py` writes `physics/data/infrared_strength.json`; registry rows IS1 and IS2, section 6.316). Twelve gases are weighed (O3 0.33, N2O 0.13, C2H6 0.29, CH3Cl 0.46, OCS 0.73, C2H4 0.56 and the others in the file); the other 68, the gases whose band the model reads as the stand-in of `line_opacity` (a plateau per kilogram, which weighs a heavy molecule 1e5 times SO2) and HCl and HF (no measurable warming of Earth's air), keep the weight 1 they had, until GEN.1803 gives them bands (a first fit with their weights read the hydrogen envelopes at a median error of 19 percent against 4.4, and was dropped). The table records the digest of the weights file and is refused when it was fitted to other weights.
- **Airs with minor gases.** The fit adds 3,000 airs (temperate, cold and carbon dioxide airs) with one to three minor gases at shares from a part in a billion up to 3 parts in a thousand (`traces`), 900 Earth-like airs with the methane, nitrous oxide, ozone and the like at the shares the Earth has them (`earthtraces`), 400 airs of Earth's own composition with those gases and the carbon dioxide and water varied by a factor of 2 (`earthfull`), and 15,076 airs of the class census with the gases they carry (`census`; 10,836 solved, the hot ones held at the table of GEN.1796), each solved by the model, with the sets of the refit of GEN.1796 (dense hot carbon dioxide, cold hydrogen chloride, cold dense nitrogen and the envelopes). The airs the table of GEN.1796 held at its own answer (the hot dense ones the model does not solve in seconds, the hydrogen airs and every air over 10 bar) stay held at it; the low-pressure airs with a trace gas are not held, since the answer the old rule gave them is what this item replaces.

The answer on Earth's full air is 289.3 K against the model's 289.0 (the refit of GEN.1796 read it 286.5 K); on 200 Earth-like trace airs the fit never saw the median error is 0.6 K (90th percentile 1.8 K, 99th 2.7 K). On the validation sets of the refit of GEN.1796 (`valB`, 2,281 non-hydrogen airs, and 2,526 envelope airs) the figures hold: clear K 99th percentile 44.3 (bound 50), clear relative 90th percentile 0.095, haze 0.035 and 0.188, other infrared gases 0.026 and 0.142, envelopes 0.018, 0.123 and 0.298. The fit starts from round 14 of GEN.1796 (the twin airs of the climate tests) and adds the 700 Earth-like airs of the light sweep (`earthsweep`) and 3,500 held-out airs (`heldlow`), so the climate sweep reads 0.693, 0.665, 0.600 and 0.564 K per W/m2 over its four intervals against the published bound of 0.541. Where the fit is still weak: one gas alone added to Earth's air reads high for nitrous oxide and ozone (at shares of 1e-6 to 1e-4 the table gives 1.5 to 2 times the model's 1.8 to 10.9 K for nitrous oxide and 1.2 to 1.6 times its 3.3 to 17.3 K for ozone, and 1 K for the carbon monoxide that warms the model by 0.04 to 0.23 K); Earth's own shares (parts per billion) and the generator's airs hold none of that much, and it is the cost of one network answering for the hundred airs that held still. The dense hot carbon dioxide airs read a median 23 K off on the 150 held-out `denseval` airs.

## The slope in the minor infrared gases (GEN.1854)

`test_radiation_sweep.py::test_doubling_the_infrared_active_gases_never_cools_the_ground` found a body (a class G world of 4.3 MPa, 29.9 W/m2 absorbed, carbon dioxide with carbonyl sulfide, sulfur dioxide, carbon monoxide and vapor at 1e-5 to 1e-3 of the air) where the table read 310.6 K for the model's 361.0 K and cooled the ground for twice the carbonyl sulfide (18.5 K), the sulfur dioxide (8.9 K), the carbon monoxide (6.5 K) and the vapor (5.2 K), where the model warms it. The cause is the fit, not the physics: the training airs held little of dense carbon dioxide under faint light with these gases, and the network's slope there was whatever the nearest airs gave.

The refit (`scripts/fit_greenhouse_table.py slope`, `slope --near`) starts from the file and adds the model's answer for 750 carbon dioxide and nitrogen airs (0.002 to 20 MPa, 5 to 600 W/m2 absorbed, two to six of thirteen minor gases at 1e-9 to 1e-2 of the air) and 300 airs around the body above (each gas at a log-normal factor, the light from a third to three times), each with two twins, one with every infrared-active gas doubled and one with a single minor gas doubled, solved by the model too (2,100 twins). The model reads all but one of the 2,100 twins no colder than its air by 0.2 K (the one is 0.17 percent colder). The fit holds a twin to read no lower than its air (a penalty on the part under a fifth of a kelvin, `PAIR_SLACK`, at twenty times the weight of the air's own error), and the airs of the earlier sets, the hydrogen envelopes, the hot airs and the anchors (Mars, Venus, Titan, five bar of carbon dioxide) are held at the answers of the file before, as in the earlier refits.

The body reads 361.4 K (model 361.0), doubling every infrared gas 407.9 K (409.3), carbonyl sulfide alone 367.0 K (366.7), and no single gas cools the ground at all (the least is a warming of 0.0 to 0.2 K). On 100 airs around the body that the fit never saw (with their twins, 300 airs) the median error is 2.3 K (90th percentile 5.6 K), and none of their 200 twins sits more than 0.3 percent under its air. On a set drawn from the whole family (the 13 gases at random shares, over hot and cold dense airs; 100 airs with twins, never seen) the median error is 18 K and 8 of 200 twins sit under their air, by 2.3 percent at worst: the table is as good as its airs, and an unusual air is the network's extrapolation.

The refit also brings the table back to the airs of today's generator, which it had drifted off (the first version of this refit, on the sulfur airs and the pinned airs alone, cost accuracy on them, and was not kept). The fit takes the model's answers for about 1,800 cool airs of the generator drawn on seeds 6000 to 6100 (the validation set is seeds 5000 to 5060, never fitted), and holds the airs three tests of the repository read (the climate sensitivity floor of the sweep, the Venus-mass twins that must hold steam at 1 bar on a saturation edge, the Earth anchor of 289.0 K) at the model's answer. On the validation set the file before read 2.49 percent (median error, all airs) and 1.75 percent (clear cool airs; 99th percentile 33 K); this one reads 1.72 and 1.03 percent (99th percentile 40 K), the hazy airs 1.7 against 2.9 percent, the other infrared gases 1.6 against 2.3, the envelope airs 4.4 against 3.3 (their 90th percentile improves, 12.5 against 23 percent). The validation airs are kept in the repository (`tests/fixtures/greenhouse_validation.json.gz`, written by `fit_greenhouse_table.py fixture`) and `test_greenhouse_validation.py` reads the table on them live, so that the table cannot drift off today's airs unseen again.

## The corners of GEN.1894

The radiation sweep's doubling test (`test_radiation_sweep.py`, the same air with every infrared-active gas at twice its pressure never cools the ground by more than 1 percent) went red on the head of Train 65 on a class W world of 3.1 MPa carbon dioxide, 192 kPa sulfur dioxide and 55 kPa carbonyl sulfide (1.45 g, 49.9 W/m2 absorbed): the radiative-convective model gives 460.7, 495.1, 520.6 and 558.6 K for 1, 1.5, 2 and 3 times the infrared-active gases, the table gave 278.6, 268.5, 264.4 and 265.7 K. The test draws a seeded sample of bodies that moves with every change of the generator, so it finds a fault of the table by luck. A map of the table against the model on the airs of ten seeds (`reports/gen1894-greenhouse-map-2026-11-28/`) found four kinds of air wrong: carbonyl sulfide with carbon dioxide or nitrogen (100 to 250 K cold), carbon monoxide in a cold thin air (the model's rise is a fraction of a kelvin, the table's noise was larger), the hot dense water, carbon dioxide and carbon monoxide air (15 percent warm) and hydrogen fluoride and chloride in a steam air; of 370 airs, 10 cooled for twice the gas.

The fix is in the table, never a clamp on its output: `scripts/fit_greenhouse_table.py slope --near-file` draws airs around a list of centers (the failing airs, and round-number airs in the regions the validation flagged: cold low-gravity carbon dioxide with carbon monoxide, hydrogen sulfide and carbonyl sulfide, a thick nitrogen air with traces, a steam air with hydrogen fluoride), each with its doubled twins, the model solves them, and `fit` starts from the file with the twins held above their base airs (the pair penalty of GEN.1854). The fit holds 1,521 airs of the model for this (399 with carbonyl sulfide, 119 with carbon monoxide, 164 dense hot, 839 around the failing airs). The dip air now reads 446.5, 482.6, 507.6 and 537.9 K; none of the 370 airs of the first ten sweep seeds, nor of the 626 airs of 20 seeds the test keeps (`tests/fixtures/greenhouse_validation.json.gz`, `test_greenhouse_validation.py`), cools the ground for twice the gas. The validation on the generator's own airs keeps its bounds (clear cool airs 0.99 percent median, 99th percentile 33 K).

Limits, stated: the model does not converge above 100 MPa, so the table above it is the adiabat of the file's top edge as before; the hot dense airs (10 bar and more, over 500 W/m2 absorbed) stay the weakest corner, 15.7 percent median error on 40 airs the fit never saw (18.3 before), and the doubling of their gases cannot be fitted more tightly than the network reads them; the validation sets of the thick airs (`ocsxv`, `coxv`, `hotdv`) were drawn from the same families as the fit's but on other seeds, and the round-number centers of the last round were chosen after seeing which regions of the validation set were wrong, so the unseen figures for those regions are slightly optimistic.

## The five bodies of TEST.867

The doubling rule (`test_radiation_sweep.py`, the same air with every infrared-active gas at twice its pressure never cools the ground by more than 1 percent) stayed red on five bodies after GEN.1894: Osuebi II (Train 68, a class N steam and carbon dioxide air, 478.4 to 465.6 K), Ilpekkos A III, Otanis Racyon IIIb and Alalgiebas IV (Train 71, dense carbon dioxide with carbon monoxide: 721.4 to 643.4 K, 185.7 to 166.9 K, 87.0 to 85.8 K) and Almiiz Ananar VIII (Train 74, a class W air of 22 kPa hydrogen chloride and 19 kPa hydrogen fluoride in 55 kPa: 258.2 to 245.9 K, the model gives 255.2 to 257.4 K). The fix is the table, never a clamp: `scripts/fit_greenhouse_table.py slope --near-file` draws airs around each body (and around the airs the later fits showed to break), the model solves them with their doubled twins, and `fit --start --distill` holds each twin to read no lower than its air.

Each round of the fit moved something else, and none of the older bounds was loosened, so the training set grew until all held: the hot dense carbon monoxide airs of `coxv` (the model's answer for 7.6 MPa at 2,550 W/m2 with 30 percent steam and carbon monoxide and the dissociation products, which the first fits read 60 percent hot, needed airs of that kind: `cold --hotco` and `--hotcor`), the dense hot airs of `hotdv` (`cold --dense` again with another seed), 560 Earth airs with one of eight trace gases (the ammonia check), 1,196 hydrogen envelope and giant airs (the envelope median), 240 hydrogen and helium airs (the hydrogen-helium check air) and airs at the model's top edge around the one 5 GPa air of the sweep that the extension above 1,000 bar read 1 percent low. The new `near6v` set (67 airs the fit never saw, around the five bodies) has a bound of 6 percent median and 30 at the 90th percentile; the table reads 4.7 and 14.7 on it (main 14.7 and 20.7). Of 703 kept airs of the sweep (`tests/fixtures/greenhouse_validation.json.gz`) 29 broke the rule on the table of main and none does now (worst 0.74 percent).

What it costs: on the 1,822 clear and haze airs of the generator the median error is 1.66 percent (1.45), the 90th percentile 10.9 (8.5), the 99th 33.9 (40.8); the airs of 300 to 500 K read 3.8 percent median (2.8). Against the table of main, 3,179 airs of the generator move by 2.3 K median (90th percentile 21 K, 99th 114 K) and 35 percent by more than 5 K.

## What moves

Every planet and moon with an air: the surface temperature, and with it the class, the habitability and the life draw. 28 percent of the airs the generator makes shift by more than 5 K against the
grey closure, the dense ones by 60 to 190 K (the closure was too cold); the worlds with a haze are cooler. The Earth twin of the fixed point stays at 288 K (287.7 K since GEN.1304; it read 276.0 K between GEN.852 part 3 and GEN.1304). Airs above 1000 bar (the pressure the table and the model stop at) rise past the table's top value by the adiabat, `ln(T_s / T_e)` gaining `(1 - 1/gamma) ln(P / P_top)` with the air's own heat-capacity ratio (GEN.1240, stand-in IR16): a convective air is as warm as its adiabat takes it from a radiating level the opacity sets and the column does not move, so a steam air of 1e5 bar reads 1,800 K where the held table read 700 K. It is not fitted to the model, which does not converge there, and the solver's own ceiling (2,000 K) still bounds it.

## Limits

- The table is as good as its training airs: an air of a kind the generator and the designed families never made is the network's extrapolation, held at the feature ranges' edge.
- The derivative of the temperature with the flux (the climate sensitivity of GEN.972 to GEN.974) is smooth but not exact: the table's slope error is a few hundredths of the slope.
- The line data are the ones of GEN.715; the stand-ins of the model (IR1 to IR13) are in the table with it.
