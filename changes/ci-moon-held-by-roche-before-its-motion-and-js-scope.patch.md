**Headline:** A moon born in a body whose motion is not made yet no longer stops the system, and the map card's fit no longer needs a selector the unit tests cannot read.

### Fixed
- **A system could fail to build with "the body has no position and velocity yet".** A moon that debris or a giant impact leaves inside its own Roche limit is moved out to the orbit it can hold; a moon born in a body built without its motion yet has no position to move, so `move_orbit` now sets its distance, period and Hill sphere and leaves the position to `finish_motion`. `test_body_positions` was red on this.
- **The JS unit tests of the map card failed on `:scope`** (my map card fit, PR 7906): the card now finds the map's window among the column's children.
- **`test_references_crawl` lists the new `inspirations` kind.**

**Generation affects:**
- nothing that was not already a crash (a system that built before builds the same).
