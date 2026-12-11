**Headline:** The checks of a giant's hot cloud decks build the giants they need, and no longer fail on `main`.

### Fixed
- TEST.886: three tests of `tests/test_hot_cloud_deck.py` read the giants of seeds 111 and 127. Those seeds no longer draw a giant, so `test_a_giant_of_a_star_stores_its_decks_and_nothing_else_does` failed on `main` at "assert giants" and the two tests that take the first giant of the same seeds stood on the same ground; the product was not at fault. The bodies are now built for the case (TEST.714: no seed is pinned): a giant of 318 and one of 95 Earth masses and two rocky planets, each round a G2V star, generated whole. A giant is in 5 of 120 default systems, so a search of seeds would build about 25 systems to find one; the file now runs in 9 seconds.

generation-affects: none
generation-output: unchanged
