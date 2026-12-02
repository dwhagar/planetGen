**Headline:** A galaxy with a great many superbubbles builds its enclosed-mass table in a tenth of the time (615 s down to 46 s for one hostile galaxy of 113,773 bubbles), with the same table to the last bit.

### Fixed
- TEST.892, second part. After the first fix (PR 7671) a profile of `test_galaxy_runs_clean_with_hostile_numbers` still put one table build at 615 s: the hostile galaxy holds 113,773 to 130,829 superbubbles in the table's box, and `BubbleField._multiply_in` read the distance of each of its 640,000 points to each bubble (7e10 pairs). A slice of 50 million bubble-and-point pairs or more (`TREE_MIN_WORK`, measured: the plain loop costs about 25 ns a pair) now finds each bubble's points with a KD-tree (`_multiply_in_tree`, the way `sector.py` already reads its neighbours) and reads the depth and the factor of those points by the same expressions, in the same order of bubbles, so the factor is bit for bit what the loop leaves. The tree's ball is the bubble's reach widened by a millionth of a millionth (`TREE_MARGIN`), and the exact test `depth < reach` decides, so a point is never kept or dropped by the ball.
- The default galaxy's table (443 bubbles) is the same to the last bit as before (equality checked on the whole table: 5.8 s with the loop, 4.3 s with the tree), and `test_superbubble_screen_exact.py` compares the two paths over 20,000 points among the bubbles of a galaxy.

generation-output: unchanged
generation-affects: none
