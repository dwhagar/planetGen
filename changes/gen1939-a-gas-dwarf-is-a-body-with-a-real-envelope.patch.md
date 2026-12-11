**Headline:** A rocky world with a hydrogen-rich air is named by its ground and its temperature, not made a "Gas dwarf" by its air's hydrogen share alone.

### Fixed
- **The terrestrial rows were sorted by a hydrogen share of 30 percent** (GEN.1939, Boss 12-02: "Name them by their ground"). Class T (Gas dwarf) took any terrestrial-kind body with 30 percent hydrogen in its air under 10 Earth masses, a thin cold wisp of hydrogen included, and every other terrestrial row asked for under 30 percent hydrogen to keep out of it. The T row of `planet_classes.json` and the `share_h2` limits of the terrestrial rows (N, W, Q and the fit rows of `planet_class_fit.json`) are gone. A gas dwarf is a body with a real envelope: the giant row. A terrestrial body with a wisp of hydrogen is a frozen, hot or ordinary world by its ground and temperature. Registry row CL1 is retired; `envelope_share.py` and the class design pages say so.
- Earth analog (paired, 400 trials): one trial changes class from this item alone (N to A).

generation-affects: fill
generation-output: changed
