**Headline:** A wide pair's orbit can be carried forward from where it is, with the first time its pericentre falls low enough to unseat a planet.

### Added
- `physics/wide_node_drift.py` (GEN.2170, pure part): the angular-momentum random walk of `wide_node_history`, on a grid counted from the pair's birth with each step drawn from `(seed, node, step)` alone, so a span read in pieces gives exactly what the same span read whole gives. Reports the end state, the smallest pericentre and when, and the first time it fell under a limit. Nothing reads it yet; the orbit job and the close-approach path of GEN.2169 are the rest of GEN.2170.
