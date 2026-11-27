**Headline:** The density terms now apply the superbubbles' factor to the young stars at one call site per form, for a shape that carries a bubble handle; no stored galaxy carries one yet, so nothing generated changes.

### Added

- GEN.393: `galaxy/density_modulation.py` multiplies the young population by the bubbles' factor in `population_densities` and `population_densities_array`, and adds the young stars' change to `relative_density` and `total_density_array`, so the populations still sum to the total; a shape with no handle, or a point no bubble reaches, reads exactly as before (a golden test). The cloud field's gas reads the bubble-free density, so the factor never feeds back into where the bubbles are. `galaxy.density.bubble_free` is the one place the handle is stripped. The handle stays unattached in stored galaxies until the sector fill follows the bubbles (GEN.395). The census of the law is in `docs/design/galaxy/superbubble-density.md` section 8.

generation-output: unchanged
