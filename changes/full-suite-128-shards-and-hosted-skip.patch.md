**Headline:** The full CI suite runs on 128 shards and leaves out the 19 files that still time out on a hosted machine.

### Changed
- **`ci.yml`** splits the full suite over 128 machines (12 of 64 still hit the 5h 45m job cap in run 52736265007) and leaves out the files of the new `scripts/data/hosted_full_skip.txt`: 19 files that still timed out at 4500 s a test on a hosted machine. They are listed in shard 1's summary and run on the cloud box (`scripts/chunked_test.py`) and the lane machines. No limit is raised and no test is changed.

**Generation affects:**
- nothing (test tooling only).
