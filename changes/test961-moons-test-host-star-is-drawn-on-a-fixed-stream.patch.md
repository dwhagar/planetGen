**Headline:** A test of the giant's moons no longer fails about one run in twelve: its host star is now drawn on a fixed stream.

### Fixed
- TEST.961 (bug): `tests/test_moons.py` built its module-wide G2V host star unseeded, and the disk chance of the 100 Earth mass giant at three times the outer edge of the habitable zone, which `test_a_giant_left_to_chance_has_moons_as_often_as_its_disk_allows` asserts to lie between 0.1 and 0.9, falls outside it for about 8 percent of such stars (12 of 150 stars on the Train 74 head, 14 of 150 on another branch), so the test failed about 1 run in 12. The star is now drawn on the fixed stream `test-moons-host-star` (disk chance 0.256); the assertion and the giant are unchanged. Test-only.

generation-affects: none
generation-output: unchanged
