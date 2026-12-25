**Headline:** A `planetgen sector` run with a huge `--num-sectors` shows its estimate at once, worked out from a sample, instead of running out of memory before it.

### Fixed
- GEN.2064: `planetgen sector --num-sectors N` handed its estimate one copy of its arguments for every sector, so a huge N ran out of memory before the estimate was shown: with 3 GB to work in, `--num-sectors 100000000 --estimate-only` ended in MemoryError after half a minute, and 1,000,000,000 at once, before the estimate could say the run would not fit on the disk. A run of more than 20,000 sectors is now estimated from 200 of them and scaled up, as a galaxy run of that size is; its sectors are alike, so the figures are the same, and the estimate says it was worked out from 200 sampled sectors. A run of up to 20,000 sectors is estimated as before.

generation-affects: none
generation-output: unchanged
