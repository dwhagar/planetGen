# The rock fraction of an icy body (GEN.522, row T19)

Status: built 2026-11-24 (builder B14 of [tunable-gaps.md](tunable-gaps.md), row T19; the moon rows T17 and T18 went to the design-flag registry, GEN.525). Code `src/planetgen/physics/small_body_composition.py` (`intact_rock_center`, `INTACT_SPREAD`, `stripped_rock_fraction`, `ICY_TABLE`), targets `t19-dwarf-rock-mean`, `t19-dwarf-rock-sd` and `t19-kbo-density-share` in `physics/data/tuning_targets.json`, test `src/tests/test_kbo_rock_fraction.py`, stand-ins CP5 and CP6 of [stand-in-values.md](../research/stand-in-values.md). The data are read in [tunable-gaps-sources/group5-small-bodies-moons.md](tunable-gaps-sources/group5-small-bodies-moons.md) section 2.4 and now in full from the author copy of Bierson and Nimmo ([R0390], Table A.2 of 17 diameters and densities, the porosity model and the fit).

## 1. What was asked and what the data allow

The row was a seeded bracket (0.58 to 0.82) that the draw already replaced by a truncated normal (`icy-intact`: N(0.70, 0.08) on [0.45, 0.95]; `icy-stripped`: N(0.88, 0.05) on [0.75, 0.98]), with open weights. The item asks for the knobs to be tuned to published statistics. Every statistic there is of one system's bodies: 17 binary Kuiper belt objects, and seven dwarf planets. The rule of tunable-gaps.md section 5 (NO FIXED CONTENT: the densities of the Kuiper belt objects and the dwarf planets are a Solar System-only constraint) applies, so none of the three statistics is a target to tune to. Each is a **test point** (`role` test-point with the reason in `solar_system`, `Target.tunes` false): the draw is simulated, compared within 2 sigma and reported, and a failure is a finding and never a reason to move a knob to the value.

## 2. What the comparison shows (one draw per seed, `simulate_and_compare`)

| Test point | Published | Simulated | z |
|---|---|---|---|
| `t19-dwarf-rock-mean`: rock fraction of the seven dwarf planets (a dwarf planet takes either row at a half) | 0.78, standard error 0.045 (0.82 SD 0.12 at 2700 kg/m3 rock, 0.74 SD 0.10 at 3500) | 0.790 | 0.2 |
| `t19-dwarf-rock-sd`: its spread | 0.12, standard error 0.035 | 0.109 | -0.3 |
| `t19-kbo-density-share`: the covered objects within 2 sigma of the drawn density | 14 of 17 (0.82; Wilson interval 0.60 to 0.93) | 0.880 | 0.8 |

The density is the compaction law's (`compaction.compacted_density_kg_m3`, the tapered brittle law) at the radius of each object and a rock fraction drawn from the row, against the published density with its error carried from the diameter alone (the paper's own reading: the radius dominates, the mass comes from the binary's orbit). The law ends at 1e21 kg (the structure solver decides above it), so the test covers the nine objects up to 705 km across (radius 61 to 353 km); the eight larger ones are outside what the law covers and are flagged. At the row's center (0.70) the covered objects sit within 1.5 sigma except one: the 652 km object (820 kg/m3) is 13 sigma under it. That object is reached only at the row's lower limit, 0.45 (the law gives 819.7 kg/m3 there), which matches the published fit (about 0.5) and is more than 3 sigma under the center of the draw, so the limit stays at 0.45 and the width at 0.08.

## 3. What changed in the rows

Nothing a draw reads. The rows were open (no weight, no source); they now carry the state the data support:

- **`icy-intact`** (Kuiper belt objects, class D bodies and half the dwarf planets): partly verified. The center 0.70 is [R0390] (a constant 70 percent matches 14 of 17 within 2 sigma and 10 of 17 within 1 sigma, with the porosity of the compaction law doing the work in the small objects). The limit text says it is a fit to one system's objects and that the width 0.08 and the limits are the repository's (stand-in CP5, tier T3, tweak L0). Its weight for a dwarf planet is a half, as the open share was.
- **`icy-stripped`** (a dwarf planet whose ice a collision removed): a stand-in (CP6, tier T4, tweak L0), weight a half. The draw's mean and spread match the seven dwarf planets because a half takes the mean from 0.70 to 0.79; the weight rests on no count outside one system (two of the seven, the densest, are the collisional ones, which is also inside 0.3 to 0.6).

`Table.digest` changes (the states and weights are part of it); the draws do not: a dwarf planet drew the two rows at a half before (open rows share what the sourced rows leave), and the other kinds have the one row. No generator epoch bump.

## 4. What the data do not decide

- The two readings of the 17 densities (rock fraction rising with size, against a constant 70 percent with porosity doing the work) cannot be told apart from the table; the row keeps the second, which is the paper's and the compaction law's.
- The small bodies' porosity-free rock fraction is 0.3 to 0.45 (tunable-gaps.md section 3.5); it is a different quantity from the rock fraction of a body at its density with its porosity, and nothing here uses it.
- The width 0.08 and the lower limit 0.45 are the repository's; the three objects the constant 70 percent misses (the two densest, which the law does not cover, and the 652 km object) say the lower tail matters and the upper does not. Neither is tuned to.
- No extrasolar icy-body density exists. Replace the test points with targets when one does (CP5, CP6).

## 5. The center is derived, not fitted (GEN.1903, 2026-11-28)

The center 0.70 of the `icy-intact` row was a fit to the 17 Kuiper belt objects of one system, which the rule of NO FIXED CONTENT does not allow in a generator. It is now the rock share of what the star's disk freezes (`small_body_composition.intact_rock_center`, from `disk_condensation.rock_share_of_rock_and_water`): the rock and the refractory carbon grains over those and the water ice, at the star's own carbon and oxygen (`bulk_draw.ice_forming_ratios`, as an icy planet takes them). For the Sun's ratios it is 0.659. It does not depend on the distance: below the water line the other ices (ammonia, carbon dioxide, methane, and the rest) freeze out of the same gas and leave the ratio of rock to water as it is, and a body that keeps only water ice (the other volatile ices are the exosphere's business, GEN.455) holds that ratio. What moves it is the star: more oxygen per atom of rock-forming metal gives more water and a lower rock fraction (1.5 times the Sun's gives 0.37), more carbon takes oxygen into the carbon oxides and raises it, and a star with too little oxygen freezes no water and holds the center at the upper limit 0.95. The width 0.08 and the limits 0.45 and 0.95 stay the repository's (CP5); the stripped row stays CP6 (the stripped row is derived too, section 6).

The three test points, with the Sun's carbon and oxygen (the drawers took no star before, so `draw_icy_body` now requires the carbon and oxygen ratios and has no default; the captured and binary moons of `moon_composition` pass their star's):

| Test point | Published | Simulated (before) | Simulated (after) |
|---|---|---|---|
| dwarf-planet mean | 0.78, standard error 0.045 | 0.790 | 0.767 (z -0.3) |
| dwarf-planet spread | 0.12, standard error 0.035 | 0.109 | 0.126 (z 0.2) |
| covered Kuiper belt objects within 2 sigma | 14 of 17 (0.82) | 0.880 | 0.885 (z 0.8) |

None was tuned to: the derived center lands inside the published scatter, and the draw's generator epoch is a new one (captured moons and binary partners draw a different rock fraction).

## 6. The stripped row is derived too (GEN.1905, 2026-11-28)

The `icy-stripped` row had a center of 0.88 (N(0.88, 0.05) on [0.75, 0.98]), set where the two densest dwarf planets of one system sit. It is now the intact body after a head-on impact that takes its outer ice (`small_body_composition.stripped_rock_fraction`). The law is `mantle_stripping`'s: the energy ratio `x = Q_R / Q*_RD` of an impactor ([R2867: Eq. 2 and 4], gravity regime) leaves `1 - x / 2` of the mass of target and impactor, the ice (the outer layer, where the shock is weaker at depth) going first; with both of one composition the rock fraction is `rock / (1 - x / 2)`, at most 0.98. The law is scale-free in gravity (the energy ratio goes as the target's radius squared in both parts), so it needs the mixture's density only. The impactor is drawn as a radius ratio from a collisional cascade's size spectrum (`STRIP_SIZE_SLOPE` 2.5, CP7) among the sizes whose impact reaches `STRIP_X_MIN` 0.2 (CP10, the edge between the rows: a tenth of the mass gone), at a speed that is the escape speed at infinity and the escape speed at contact in quadrature (`STRIP_SPEED_OVER_ESCAPE` 1, CP8, a self-stirred disk's Safronov number). One random number draws the radius ratio by the inverse transform.

What it gives, with the Sun's carbon and oxygen: the stripped bodies have a median rock fraction of 0.79 (mean 0.79, spread 0.10, 0.51 to 0.98), not 0.88; reaching 0.88 takes `x` near 0.5, an impact of a Haumea class, which a cascade's spectrum makes rare. The dwarf planet (both rows at a half) then has a mean of 0.725 (published 0.78 with a standard error of 0.045: z -1.2) and a spread of 0.110 (published 0.12, standard error 0.035: z -0.3). They are test points of one system, reported and not tuned to. Over the knobs: slopes 2 to 3 move the stripped mean by 0.01, speeds of 0.5 to 1 escape speeds at infinity by 0.03, and `STRIP_X_MIN` 0.1 against 0.2 by 0.04.

What stays open: the weight of the two rows (CP6, a half) is no derivation, since it asks how many dwarf planets met a stripping impact and that needs the disk's collision rate (impactor numbers, the time in the disk) with the share of impacts within 30 degrees of head-on (`mantle_stripping.strip_probability`, a quarter). It is the one Solar System knob left in the icy-body rock fraction. The stripped rows only reach the binary partners of dwarf planets and, through `draw_icy_body`, nothing else.
