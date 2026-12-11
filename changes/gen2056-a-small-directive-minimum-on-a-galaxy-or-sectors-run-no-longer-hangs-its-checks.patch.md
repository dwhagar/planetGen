**Headline:** A galaxy or sectors run with a small directive minimum, such as at least 5 systems, starts instead of hanging in its own checks.

### Fixed
- GEN.2056: Before it draws anything, a run judges whether each `--directive` minimum can be met, and a galaxy or sectors run is judged at the densest sector the model has, about 1,000 systems. There the chance of a small minimum (under about 70: `systems>=5`, `habitable>=2`, `type:G>=3`) was summed from a first term too small for the computer's numbers, which is zero, and the sum never ended: `planetgen galaxy` and `planetgen sectors` with such a minimum kept a processor busy for ever and wrote nothing, and so did the check step of a sectors job given an Override minimum on the Generate page. The chance is now 1 for those minimums and 0 for those far over the densest sector, given at once; a minimum near the mean is worked out as before.
- A huge habitable minimum on the command line (the Generate page takes at most 1,000) took one step and one stored number for each world asked for: `habitable>=100000000` held the checks for minutes and gigabytes. A minimum that no number of systems within reach could hold is now refused at once.
- GEN.2059: A `--directive type:>=N` with nothing after the colon was taken (as text, the empty name is found in "OBAFGKM"), though no star counts under it: the run passed its checks and drew the sector 200 times before keeping it with the minimum unmet. It is refused as an unknown star type is ("star type must be one of O, B, A, F, G, K, M, wd, bh, ns").

generation-affects: none
generation-output: unchanged
