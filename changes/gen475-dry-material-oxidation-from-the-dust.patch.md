**Headline:** A belt's dry bodies are now ordinary or enstatite by the dust they condensed in, not by a fixed split.

### Changed
- **Whether a belt's undifferentiated dry bodies are the ordinary taxon S or the reduced enstatite taxon E is now an output** (`dry_oxidation`, GEN.475 slice 1 and the TK6 part of GEN.473). Each belt draws the enrichment of the dust it formed in (log-uniform 560 to 2000 times solar; the one unsourced number, registry DO2), the law of Ebel and Grossman ([R5386]) gives the olivine's fayalite (0.019, 0.088 and 0.164 at 100, 500 and 1000), the star's own iron and sulfur give the metal by mass balance (`bulk_draw.dry_partition`, reused), and the nearest chondrite group of the map (`meteorite_groups`, reused) names it. A belt whose group is an enstatite one gives its undifferentiated dry share (the S column of `DRY_SPLIT`) to taxon E; a star with C/O of 0.8 or more makes carbide rock and a reduced belt. About 2.4 percent of the dry belts of a Sun-like star are reduced; before, none were.
- A drawn belt keeps `dust_enrichment`, `dry_fayalite_mol_percent`, `dry_group` and `dry_reduced` in its makeup detail. The belt's members, captured bodies and the belt page still read the ordinary column of the kernel until a belt records its enrichment (the next slice).
- Registry: DO1 to DO3 added (section 6.342), TK6 says the S share is now the belt's own; the citations [R5386] (Ebel and Grossman 2000) and [R5387] (Fedkin and Grossman 2013).

generation-affects: fill
generation-output: changed
