**Headline:** The test helper that saves a wide binary with a moon asks for the moons and no longer rebuilds the whole system up to 60 times until chance gives one.

### Changed
- TEST.897, tests only. `_save_wide_binary_with_moons` (33 calls in 10 test files) now sets `SystemConfig.MOONS = True` (`Planet.add_moons` then builds moons for every planet that has room), so a build has a moon nearly always: six builds took 1, 2, 2, 1, 2 and 2 tries. It stays unseeded, so the tests still see varied systems, and the loop and every check stay for a build whose planets had no room.

generation-output: unchanged
generation-affects: none
