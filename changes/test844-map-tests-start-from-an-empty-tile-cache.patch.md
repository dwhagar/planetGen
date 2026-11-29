**Headline:** Map browser tests: each test starts from an empty tile cache, so the file passes in order

### Changed

- TEST.844 (with MAP.436): in `tests/test_web_browser_fixture_maps.py` four Galaxy Map tests failed only in a full in-order run, because every test of the run served the same fixture tile stamp and read the tiles an earlier test had left in the shared cache (the real site's stamp is derived from the database contents, so it cannot hit this stale read). `routed()` in `tests/map_site_support.py` now empties each site's cached tile files before a test and keeps each stamp. The tests this exposed now wait on the event they need and not on a clock: the sector page's first picture is taken once two in a row match, the nebula group tooltip is awaited by its text, the two node-store revisit tests wait until the first visit has finished loading (no level bar up and no node request for a second, because the store trims its oldest nodes once it is over its size while a visit is still loading) and until its nodes are stored, and the "no bar" test waits for the revisit's nodes to be drawn, a nebula's name is clicked where its label holds still, the black hole dots are awaited until drawn equals held, and the resize test waits for the map's height as well as its width.

generation-output: unchanged
