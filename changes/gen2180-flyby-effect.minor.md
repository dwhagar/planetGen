**Headline:** One encounter of a cluster star's stream can now be applied to a planet: ejected, escalated, kicked or left alone, by the same law the cluster unbinding already uses.

### Added
- `physics/flyby_effect.py` (GEN.2180, cluster item K4, pure part): the unbinding radius is the cross section of `cluster_unbinding`, so the stream inside it reproduces the survival law (a test holds it piece by piece of a history); a kick of `sqrt 2 - 1` times the circular speed at that radius falling as one over the impact parameter changes a distant planet's axis and eccentricity from a seeded orbital phase and direction; a perturber through the planetary system is escalated to the patch integration (GEN.2181). Nothing reads it yet; the update stage that writes the events is the rest of GEN.2180.

### Fixed
- `cluster_encounters.rate_per_myr` turned a speed in km/s into parsecs a Myr with the inverse factor (0.9778 where it is 1.0227), so a stream drawn under it was 4.4 percent short of the rate `cluster_unbinding` gives. Nothing stored read it yet.
