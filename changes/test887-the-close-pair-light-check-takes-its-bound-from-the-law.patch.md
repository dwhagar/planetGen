**Headline:** The check of a close pair's light takes its bound from the eclipse law, and no longer fails on `main`.

### Fixed
- TEST.887: `tests/test_circumbinary_light.py` asked every planet of the first close pair its seeds give to keep more than 0.99 of its light. That was the number of the pair the seeds once gave. The pair they give now (two red dwarfs 8.5 radii apart, with planets tilted 5 to 6 degrees to the pair's plane) leaves two of its planets 0.976 and 0.977, which is what the law gives them, so the test failed on `main` and the product was not at fault. The bound is now the law's. Seen from the pair's own plane, two equal stars a distance `s` apart lose `8 R / (3 pi^2 s)` of their light at any distance of the planet (the overlap of two equal disks along a central track is `16 R^3 / 3`); `eclipses.pair_light_lost` is held to that for three separations. Every planet of the pair keeps between 1 less its pair's edge-on loss and 1, exactly what its own tilt gives, and no less than a planet tilted less. One check passes only by refusing: a factor under the edge-on share, and a factor of all the light, are not lawful.

generation-affects: none
generation-output: unchanged
