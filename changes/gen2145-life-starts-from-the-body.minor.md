**Headline:** Life on a young system's planet starts waiting when the planet is whole, not at a flat 0.1 Gyr from the star's birth.

### Changed
- `life_timeline.schedule` and `raised_waits` take the start of the wait for the first step (GEN.2145, age fix E): `life_timeline.start_gyr(formation_delay_yr)` is the settling time of 0.1 Gyr counted from when the body is whole (`star_age.formation_delay_yr`), and `generation/life.py` passes it. A planet of a star under about 100 Myr gets every milestone later by its formation delay (tens of Myr); an old system's schedule moves by under 1 percent. Output-moving: a paired census and an epoch (cloud). The finer start from the air history (when the magma ocean ends and the first ocean stands) is the next slice of GEN.2145.
