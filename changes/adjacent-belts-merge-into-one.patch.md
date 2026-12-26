**Headline:** Belts that share a border, or that no planet's orbit separates, are now one belt.

### Changed
- **Adjacent asteroid belts merge into one belt** (GEN.2196, Boss, 12-22). The unfinished tail of the planet chain and the outer disk past it met at the growth limit and were two belts with no planet between them. A snow-line bump or a rubble belt that overlapped or lay beside another stretch was a third. `belt_origin` now joins every run of stretches that no planet's orbit separates before it traces them: the mass is the sum of the parts (an overlap counted once), the giants' clearing and an instability are worked out over the whole stretch, the cause is the outer disk if one part is that and otherwise the heaviest part, the others are the belt's other causes, its sentence says what it took in, and it is drawn at the distance with half of its solids inside it, so its size law and makeup are those of where its solids are. The ten planets a belt promotes from its members stay per belt, so a system whose tail had round members now promotes fewer. The spacing step that kept the tail and the disk a fixed distance apart is removed.

generation-output: changed
generation-affects: fill

**Generation affects:**
- fill: a system whose planets end in a rocky planet has one outer belt where it had a tail and an outer disk; a few have one belt where a snow-line bump or rubble belt stood beside another.
