**Headline:** The light a body gets over an orbit stage is now a series with durations, not one swing number.

### Added
- **A light series library (GEN.2172).** `physics/light_series.py`: the total flux from any number of stars over a Kepler orbit or a companion's orbit, with its minimum, mean and maximum, each star's share, the fraction of time over and under named thresholds, the closed-form flux of a pass, and a moon's shadow record behind its planet (the share by season, the longest dark span, the eclipse-season share, reusing `daylight`). A lone star gives today's value and a companion at 50 AU reproduces `insolation.companion_swing`. Pure, no stored value changes; GEN.2174 (climate and life by stage) and GEN.2176 (the stored shadow curve) read it.
