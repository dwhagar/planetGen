**Headline:** A command that follows a run now waits out a stopped Redis instead of ending with a connection error.

### Fixed
- `units.follow_stage` (the loop every generation command follows its stages with) reads Redis at each look. When Redis was stopped or loading it raised the connection error and the command died, though the engine and the run went on. It now waits as the engine does (`waitfor.retrying`, 1 s doubling to 1 min, a line at each doubling and one when Redis is back) and goes on. The engine soak (OPS.444) found it.
