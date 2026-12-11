**Headline:** The cold part of every belt now starts with 0.22 of the disk's solids where it started with 0.48, because the two rates that set the share are compared in the same unit of time and the drift speed no longer counts a 2 twice.

### Fixed
- **The planetesimal share compared a rate per orbit with a rate per radian** (GEN.1983, bug). `belt_origin.planetesimal_share` is the share of the solids past the snow line that grew into planetesimals before the pebbles drifted in: `zeta / (zeta + f Z)` with `zeta` 0.01 of the pebble mass an orbit and the drift time `1 / (f Z Omega)`. The conversion per unit of time is `zeta Omega / (2 pi)` (an orbit is `2 pi / Omega`), the drift is `f Z Omega`, so the share is `zeta / (zeta + 2 pi f Z)`. For a solar disk the code gave 0.476, the law gives 0.126 with the old `f` of 1.1.
- **The drift factor counted a 2 twice** (row BG19). The drift-limited Stokes number is `0.55 Z (v_K / c_s)^2 / slope = 0.55 Z / (2 eta)` with `eta = (c_s / v_K)^2 slope / 2`; the drift speed `2 St eta v_K` is then `0.55 Z v_K` and the time `1 / (0.55 Z Omega)`. The registry row read the Stokes number as `0.55 Z / eta` and so gave `f = 1.1`. `PEBBLE_DRIFT_FACTOR` is 0.55 (range 0.3 to 1.1) and the share of a solar disk is 0.224.
- The solids past the snow line of every belt (`belt_origin._trace` through `planetesimal_share`) are 2.1 times fewer than before (0.224 against 0.476). The census of the review read 184 belts, 122 wholly past the snow line and 62 across it, none wholly inside; belts wholly inside keep all their solids.
- **The debris-disk cut was retuned with it** (row DU1). Every belt is 2.1 times lighter, so the one flux cut of 1.9e-7 held 0, 1, 1 and 0 of 100 A1V, F5V, G2V and K3V stars (seeds 1000 to 1099) where it held 13, 28, 17 and 7. `debris_dust.DETECTABLE_DUST_FLUX` is 9.2e-8; the same 400 stars give A 12, F 24, G 18 and K 9 percent, F, G and K inside the surveys' bands (19 to 29, 10 to 19, 9 to 17) and A under its 20 to 33 as before (GEN.1895). The cut is a dial on the mass of the generator's outer disks, so it moves with them; GEN.1985 plans to retune it again when the cascade ratio gets the star's mass.
- The pin of `test_topup_budget` on the mass a stored system gives back (a giant that ejected 3.5 Earth masses of disk) is 3.1: the colder solids are fewer.
- Rows BG17 and BG19 of `docs/design/research/stand-in-values.md` and `gap-filling-plan.md`, and section 3.2 of `docs/design/systems/belt-origins.md`, say the same.

Reuse: `planetesimal_share` and its callers (`_trace`, `planetesimals_earth`) are unchanged; the 2 pi is `math.tau`; no new constant or stand-in, rows BG17 and BG19 are changed in place.

generation-affects: fill
generation-output: changed
