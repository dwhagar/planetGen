**Headline:** A belt's dry bodies now carry the refractory inclusions of the zone they formed in, from a sourced law that depends on distance and on where the giants opened their gaps, and K and L are the labels of that share.

### Changed
- **The zone's inclusion share sets every dry body's inclusions** (GEN.1992 slice b, registry DO13 and DO14). `dry_oxidation.belt_dry` takes the orbits of the system's gap-opening giants (`cai_zone.giants_of`: planets of 30 Earth masses and over, at the distance they formed) and mixes the star's inclusions into the belt's dry rock at the share `cai_zone.share` gives for its distance (`refractory_inclusions.with_share`). A belt inside a giant's gap carries almost none, one in a giant's pressure maximum carries about 3 percent, and one in a system with no giant carries the gapless profile (7 percent at 1.5 AU of the Sun's disk, falling to under 0.01 percent past 5 AU).
- **K and L are labels, not draws** (`cai_zone.label`). The undifferentiated dry bodies of a belt are E (reduced), else S under 0.32 percent of inclusions, K from it and L from 1.7 percent. The fixed 0.10 and 0.05 of the dry split of TK6 are retired (`taxon_kernel.DRY_SPLIT` is gone; `taxon_kernel.kernel` takes the belt's `dry_taxon`), and so is DO10's enrichment stand-in (`REFRACTORY_ENRICHMENT`): the enrichments of the CO and CV chondrites are now a check (`refractory_inclusions.enrichment`, 1.13 and 1.35 at 0.8 and 2.2 percent of inclusions).
- The belt's makeup keeps `cai_giants_au`, `cai_share` and `dry_taxon`, so its members, page and captures read the same material. Trojan regions read the law at their host giant; a companion-lit belt at the distance of its lit ring.
- Not in this change: the belt page and the document (slice c), the ice kept at formation (GEN.1995) and the carbon retention of dry zones (GEN.1993).
- No stored column is added; no migration.
generation-affects: fill
generation-output: changed
