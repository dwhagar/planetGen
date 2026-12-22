**Headline:** A cluster member can be moved in its cluster's own potential, and let go when the galaxy's tide takes it.

### Added
- `physics/cluster_orbits.py` (GEN.2179, cluster item K3, pure part): the Plummer potential of the cluster at its age (`cluster_state.cluster_at`), a kick-drift-kick leapfrog that holds a member's energy and angular momentum in a fixed potential, the Jacobi radius from the galactocentric rate, and `advance_member`, which stops a member at the age it passes that radius or the cluster dissolves. Nothing reads it yet; the update stage that moves stored positions is the rest of GEN.2179 and locks output.
