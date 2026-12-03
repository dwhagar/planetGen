**Headline:** The history of an air is solved in full at up to six steps, not twelve, and generation takes about half the time.

### Changed

- PERF.301: `air_history.MAX_ANCHORS` goes from 12 to 6. The air's history (GEN.1921) read twelve full air solves for every body with a living or steam past; on 90 bodies of seeds 0 to 3 generation takes 204 s where twelve took 395 s, 87 of 90 bodies keep every stored number and 3 move by under 0.05 K. Four anchors moved one body to another steady state, so six is the limit kept.

generation-affects: fill
