**Headline:** The ring tests and the debris-disk tests read each seeded system from a shared builder, so a system two tests both need is built once for the run (tests only).

### Changed
- TEST.913. `test_planet_rings.py` and `test_moon_and_rogue_rings.py` each built the same seeded systems (seeds 0 up, planets and `MAX_PLANETS` on, no companion) in several tests, about 45 s each: they now read them from `tests/ring_systems.py`, which builds a system once per seed (the first 64 seeds are kept for the run) and builds a new one where a test changes it (`fresh=True`, the test that clears a ring). Run together on main the two files take 2,978 s for 24 tests (49 m 38 s), where the moon test alone took 2,776 s.
- TEST.912. `test_gen_debris_disk.py` built seeds 1 to 30 of the default config in one test and seeds 1 to 60 of it in another, so 30 of its builds were repeats: `_systems` now keeps what it builds by (overrides, seed) for the run. Both tests only read a system. Nothing is made smaller: the same seeds are built and every assertion stays.
- No generator code changed.

generation-output: unchanged
generation-affects: none
