**Headline:** The full CI suite allows a hosted machine three times the time a lane machine gets.

### Changed
- **`ci.yml`** runs each shard's files with 4500 s a test and 16200 s a file (1500 and 5400 before), through the new `--test-limit` of `scripts/train_gate.py run` (default still 1500). The tests are unchanged and none is skipped; the limits only allow for the slower machine.

**Generation affects:**
- nothing (test tooling only).
