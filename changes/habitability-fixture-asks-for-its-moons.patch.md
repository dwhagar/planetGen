**Headline:** The habitability browser test's seeded system now asks for its moons, so the lists test no longer depends on how many moons a seed happens to draw.

### Fixed
- TEST.923: the habitability browser fixture drew one moon from its seed (65) after Train 73, so the moons case of `test_the_lists_draw_each_bodys_stored_rating_as_the_symbol_of_its_tier` (which needs more than three rated moons) failed on main. The fixture's habitable system is now generated with `MOONS = True` (every planet asks for moons) and the fixture itself checks that it holds more than three rated planets and more than three rated moons, with a message that says to raise what it asks for instead of hunting for another seed. The test's check is unchanged. Test files only; nothing generated or stored changes.

generation-affects: none
