**Headline:** The remnant of a collision that makes an asteroid field now holds the ice the field left, so the ice of the field, the remnant and the debris adds up to the ice of the pair.

### Fixed
- **The remnant kept the pair's mass-weighted ice although the field had taken the ice shell first** (GEN.2010, bug, latent). `field_composition.collision_field` gave the largest remnant the plain mass-weighted `ice_fraction` of the two parents, and the field took the outermost pieces, the ice first. Two Earth-mass rogues with 5 percent ice shells left a field with the ice and a remnant with the pair's mean share on top of it, 114 to 132 percent of the pair's ice. With 30 percent shells the sum fell the other way, to 49 to 59 percent.
- The remnant's ice share is now the ice of the pair that the field did not take, over the mass the field did not take (`_bound_ice_fraction`), the same share for the remnant and for the bound debris round it. The ice of the field, the remnant and the debris adds up to the ice of the pair at every speed and shell. A collision with no field gives what it gave (the pair's mass-weighted share).
- Nothing reads `outcome.remnant` today (`generation/collision_field.py` reads the field, its layers and `largest_fraction`), so no stored value changes.

Reuse: `layer_masses`, `field_layers` and `Parent` are used as they were; the new helper is the only addition.

generation-affects: none
