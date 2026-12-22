**Headline:** A pure library now holds the restricted three-body problem: the Jacobi constant, the zero-velocity curve and the L1 gate.

### Added
- **A restricted three-body library (GEN.2137).** `physics/restricted_three_body.py`: the five Lagrange points (held to `static/systemgravity.js`'s convention), the effective potential and Jacobi constant, the forbidden region and its zero-velocity curve by ray walk, the L1 gate (`C < C_L1`, open when a thrown planet can cross to the other star's space) and the rotating-frame transform and its inverse. Pure, no stored value changes; the pair-frame diagram scene (GEN.2165) and the forecast overlay (GEN.2166) read it.
