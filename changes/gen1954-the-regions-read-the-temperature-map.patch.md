**Headline:** The seven regions of a world now hold the temperatures of its temperature map, as they were meant to since the map was built.

### Fixed
- **The test that lets the regions read the temperature map was the wrong way round** (GEN.1954, bug). The mean and the day and night swing of each of the seven bands are to be read off the temperature of every place of the world (GEN.1265), so the regions agree with the Temperature score, wherever the map and the bands agree on whether the star stands still in the sky. `regional_temperature.compute` dropped the map where the two agree and read it where they disagree (`!=` for `==`). Every ordinary body stored the analytic law's bands, and the map was read only in the guard's own case, where it gives the numbers of latitude bands to the rings of a locked world or the reverse.
- The test is turned round. The bands' hours, longest day and night and state words stay their own; only the mean and the swing come from the map.
- Earth analog (paired, 400 trials on the Train 74 baseline): Class M 30 to 34 of the sampled trials (G to O 5, G to M 4, no other class moves), and Earth's own water 49 to 61 of 140 in Class M; the medians (297 K, 77 kPa; Earth water 284.4 K, 92.5 kPa) do not move.

generation-affects: fill
generation-output: changed
