**Headline:** A moon the settle pass has dropped for leaving its planet's stable range, or for being too big for its planet, no longer comes back when the history of its moons ends in the fallback.

### Fixed
- GEN.2035: `moon_history.apply` has two ends. The integrator's end runs `_settle`, which holds each moon to the rules a generated lunar system keeps (innermost orbit, clearance, the Domingos stable range for the moon's own eccentricity, the size its planet can hold). The fallback, taken when no integrator finishes, put every born moon back at its birth orbit with none of them: a moon `planets.drop_unstable_moons` had taken out (an eccentricity of 0.9 from a pump on a planet of 0.8, where the stable range is 0 km; or a moon too large for a planet made smaller) was back at the next `refinish_rocky`, and `validation.check_lunar_system` refused it ("outside Eximaprous III's stable range for moons (5378-0 km)"). The fallback now runs the same `_settle` over the moons it keeps. Red on main since release 8.0.5060: `tests/test_moon_stable_range_after_pumps.py` and `tests/test_dropped_moon_stays_dropped.py` (two tests), all three pass.

generation-affects: fill
