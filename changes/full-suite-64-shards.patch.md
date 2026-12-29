**Headline:** The full CI suite runs on 64 shards so each fits GitHub's job cap.

### Changed
- **`ci.yml`** splits the full suite over 64 machines instead of 32. With the 3x hosted limits, 18 of 32 shards hit the 5h 45m job cap in the 12-28 run and lost their unfinished files; each shard now holds half the files. The tests and limits are unchanged.

**Generation affects:**
- nothing (test tooling only).
