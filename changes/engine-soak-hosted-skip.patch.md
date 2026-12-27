**Headline:** The engine's two long kill tests stay off the hosted PR check, as the other long generation tests do.

### Changed
- `test_engine_kill_sectors.py` and `test_engine_kill_backfill.py` (each draws a galaxy three times with units killed, 25 minutes or more) ran past the 1,500 s limit on the hosted machines and crashed their workers, which also took the control database of a neighbouring test with them. They are listed in `scripts/data/hosted_skip.txt`; they still run in the full suite and on the lane machines.
