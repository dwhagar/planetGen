**Headline:** The light gases of an air are lost from the air that stands after the freeze-out, not from the air as it was before the ices left it.

### Fixed
- **A cold body's frozen gas still slowed and carried its hydrogen** (GEN.1933, bug). The escape filter (`mixture_escape`) worked on the mixture drawn before the heavy gases of a cold body had frozen out, so carbon monoxide that is ice on the ground still counted in the column that carries hydrogen up, and a hydrogen loss from the air that really stands was compared to a pressure it never had. `surface_air.evaluate` now freezes the gases out (`_stand`: `freeze_out`, then the ocean's dissolving), works the loss on the air that stands (`mixture_escape.standing_kept`, through the same `kept_in_column`; a gas in contact with a reservoir such as the water over an ocean or a surface ice is resupplied and keeps all), takes it out of the column and freezes the rest out again, up to `ESCAPE_FREEZE_PASSES` (3, a numerical limit: the second pass moves what leaves by a part in a thousand on the air it was measured on). The loss is worked from the fresh moles of each step, so it is never taken twice. It compares at the pressure the air settled at, as before.
- A gas the escape table does not know (S2 and other sulfur gases) counts as kept in the standing air's total, as it did before.
- Earth analog (paired, 400 trials, 21 trials change class on top of GEN.1954): G to O 4, O to G 7, G to R 2, F to M 1, G to W 1, M to P 1, G to F 1, L to G 1, O to F 1, W to E 1, F to A 1. Of the Earth water trials Class M gains 3 with GEN.1933 and GEN.1939 together.
- Seeded keys of `test_surface_air` that this changes are re-picked with the cause in the comments: the three no-steady-state keys 22, 58 and 126 settle now, and key 468 settles in 14 steps; a scan of keys 0 to 499 gives 18, 238 and 364 and key 126.

Reuse: `kept_in_column` (the filter's own column work), `freeze_out` and `_dissolve` (the existing freeze and the ocean's share), `surface_pressure.pressure_pa`.

generation-affects: fill
generation-output: changed
