**Headline:** A hydrogen air can lose its hydrogen: the diffusion limit is worked against the rest of the air, not against the mean of the whole air.

### Fixed
- **The diffusion limit of a light gas used the mean mass of the whole air** (GEN.1961, bug). `thermosphere.diffusion_limited_flux` is the most of a species lighter than the air that the air can carry up, `b f g (m - m_species) / (k T)` [R2050]. It took `m` as the mean mass of the whole air, hydrogen included, so for a hydrogen air the mean is the hydrogen's own mass, nothing is lighter than it, and the limit was infinite: such an air could never lose a molecule. A trace of hydrogen in nitrogen had a limit under what the heavier gas gives for the same reason. The limit now takes the mean mass of the OTHER gases, which is what the species diffuses through (Blanc's law already took those). A species with no rest of the air, or not lighter than it, has no limit.
- Earth analog (paired, 400 trials): no trial changes class from this item alone; it acts together with GEN.1933 and GEN.1939 below.

Reuse: `thermosphere.mean_mass_kg` for the rest of the air, the binary diffusion parameter of the same function.

generation-affects: fill
generation-output: changed
