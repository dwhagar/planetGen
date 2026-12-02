**Headline:** Each ring is drawn from its own body's stream, so a change to one ring no longer moves the rings of the other bodies or any draw made after the ring pass.

### Fixed
- GEN.1965 (bug): `rings.apply` drew the comet passages, the feeder moons, the ring's ice share and edges and the resonance ring of a dwarf planet from the unit's stream, one body after the other, so a change to one ring (one more fallen moon, a different comet count) moved the draws of every ring after it and of everything the system drew after the ring pass (found in the physics review's GEN.1943 census). The draws of a body's ring now come from `draw.body_stream_of("rings", body, slot)`, the stream keyed to the body's birth numbers (GEN.1547), with the slot telling a moon from a planet. A ring's values depend on that body alone. Tests: `tests/test_planet_rings.py` (changing one ring leaves the other ring and the next draw of the stream unchanged; the same ring under another unit stream; the dwarf-planet test now varies the body, because a body no longer varies with the seed).

generation-affects: fill
generation-output: changed
