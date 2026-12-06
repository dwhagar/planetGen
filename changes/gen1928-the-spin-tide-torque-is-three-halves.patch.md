**Headline:** Tides slow a spin and move a moon at the right rate: the torque is 3/2 of the tide constant, where it was 3.

### Fixed
- **The torque of a tide on a spin was twice what its source and the code's own Q give** (GEN.1928, bug). `spin_torques.GRAVITATIONAL_TORQUE_FACTOR` is 3/2 ([R2606: Eq. 1], read; registry row TQ1, which GEN.957 left open at "1.5 or 3" when it wired the rheology). The torque of a lagged bulge is `(3/2) K k2/Q` for the Q that `tidal_rheology` returns, the same Q the eccentricity tide's 21/2 and the circularization's 2/21 use. With 3, every despinning, lock time and moon migration ran twice as fast as the eccentricity tide of the same body, and the heat a moon's tide makes in its planet (`interior_heat._moons_w`, `tide_sources`) was twice too large. The thermal tide of the air carries the same factor, so its balance with the gravity tide (the asynchronous spins) does not move.
- The Earth and Moon check runs on the product's own default: 2.0 ms a century of day lengthening and 3.7 cm a year of lunar recession at a `k2/Q` of 0.3/12 (measured 2.0 to 2.3 and 3.8), with 3 TW lost to the tide. The test used to hand in 1.5 itself, so nothing saw the 3.
- A moon's fall to its planet takes twice as long at the same tide: the stiff-history planet of `test_stiff_moon_planet.py` (a moon of 5e23 kg born at 3.8 radii) fell in 1.425 Gyr with the factor at 3 and falls in 2.847 Gyr with it at 3/2, a ratio of 1.997, as the inverse of the torque gives. The test's bound is now the old time scaled by 3 over the factor (10 percent as before), with that cause named in it.
- `icy_tide.ENERGY_RATIO` keeps its 9/7 (an ice shell's `k2/Q` does not move); its text and registry row IC5 no longer derive it from the old 3.

generation-affects: fill
generation-output: changed
