**Headline:** Map browser tests: the star picks stay clear of the mini map and the sector shot is taken with its focus ring already drawn

### Changed

- TEST.927: three tests of `tests/test_web_browser_fixture_maps.py` were red on main and on Train 71's main alike (not Train 72: the fixture's systems are hand-made and never drawn by the generator). Two of them, the life filter test and the green and yellow world test, clicked the fixture star Fixture Rest, which since MAP.75 slice 2 (PR 7567) stands under the mini map's square in the map's bottom right corner; that square takes a click for a recenter and goes no further, so the click never reached the star. `_screen_of_pickable` flies the map half way to the point until it stands clear of the square, as a reader would pan, and both tests use it. The third, the sector page's "no key leaves the sector" test, compared a shot taken before the canvas was focused with one taken after, and focusing the canvas draws its focus ring, whose rounded corners put 14 faint pixels on the picture (measured: two shots 2 s apart are identical, the shots before and after `focus()` differ by exactly those 14, and the three keys change nothing). The test now focuses the canvas first and keeps the exact compare. The fourth red of the first run, the names test, passes alone: its 120 s wait timed out on a loaded box.

generation-output: unchanged
