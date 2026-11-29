**Headline:** A galaxy's seeded shape draw no longer makes a thin disk taller than the limit a typed shape is refused at.

### Fixed
- **GEN.1902: the seeded shape draw respects `DERIVED_LIMITS`.** With a mass or size pinned, the flatness was drawn without regard to the length, so 10 of 2,500 seeds (0.4 percent) made a thin disk scale height of 1,160 to 1,816 pc, past the 1,155 pc ceiling `plan_shape` refuses for the same numbers typed. The flatness is now redrawn from the same stream until the height is inside the limits (a seed whose first draw is fine keeps it); a window in the far tail is filled from the same lognormal by its inverse, not by clamping the number. The all-Auto window also holds the ceiling. `test_family_plausibility.py` gains the thin disk height row, with zero seeds over the ceiling.

generation-affects: plan
generation-output: changed
