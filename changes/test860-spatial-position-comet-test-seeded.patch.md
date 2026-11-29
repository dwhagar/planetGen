**Headline:** The placement tests of a system's bodies draw fixed seeds, and the comet test makes comets certain, so none of them can fail by the draw (TEST.860).

### Fixed
- `test_spatial_position.py` searched up to 200 unseeded random systems for one that fits each test (a planet, a moon, two stars, a comet) and failed with "no system matching" when the draw ran dry; the comet test did on Train 65. The helper now tries the same 200 fixed seeds on every run.
- The comet test sets `COMETS` on the system, because a star holds comets only where its outer disk scattered them and the first seeds hold none; the check on the comet's place is unchanged.

generation-affects: none
generation-output: unchanged
