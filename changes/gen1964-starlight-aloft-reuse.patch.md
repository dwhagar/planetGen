**Headline:** A ground planet's thick air takes its starlight aloft with the last answer reused between near-identical airs, so a 1,076 bar carbon dioxide seed draws in 14m 14s, not 87m 31s.

### Changed
- `starlight_aloft.Reuse` (one for each air solve of a body with ground) hands back the last deposit when every gas is within 0.1 percent of it and the temperature within 0.5 K (stand-ins SA5). A giant asks every time, as before. Seeds 50045, 50025 and 50117 of the mini census (the three slow ones) now draw in 14m 14s, 5m 46s and 7m 0s (87m 31s, 41m 17s, 29m 32s before); with the bit-identical far-wing speedup alone seed 50045 took 26m 0s. The solver visits airs 6 to 77 percent apart, so about half the asks still compute: looser limits (3 percent, 3 K) saved little more (12m 35s).
- Output moves by at most 0.002 K on the bodies of those three seeds, no class changes: new epoch and paired census (cloud, not run).
