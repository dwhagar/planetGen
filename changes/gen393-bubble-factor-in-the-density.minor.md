**Headline:** The density terms now apply the superbubbles' factor to the young stars at one call site per form, for a shape that carries a bubble handle; no stored galaxy carries one yet, so nothing generated changes.

### Added

- GEN.393: `galaxy/density_modulation.py` multiplies the young population by the bubbles' factor in `population_densities` and `population_densities_array`, and adds the young stars' change to `relative_density` and `total_density_array`, so the populations still sum to the total; a shape with no handle, or a point no bubble reaches, reads exactly as before (a golden test). The cloud field's gas reads the bubble-free density, so the factor never feeds back into where the bubbles are. `galaxy.density.bubble_free` is the one place the handle is stripped. The handle stays unattached in stored galaxies until the sector fill follows the bubbles (GEN.395). The census of the law is in `docs/design/galaxy/superbubble-density.md` section 8.
- GEN.393: the shell thickness is 0.3 of the bubble's radius (`SUPERBUBBLE_SHELL_THICKNESS`, row SB3 of GEN.725, tier T6, tweak L2: Boss chose it on 2026-11-29 after the derived 0.06 raised the disk's young stars to 1.45 of their count with 40 percent on a shell). With 0.3 the shell makes 1.17 times the young stars, the disk's young stars are 0.99 of their bubble-free count and 23 to 24 percent sit on a shell, inside [R4347]'s 14 to 30 percent; the census script is `reports/gen393/census393.py`.

generation-output: unchanged
