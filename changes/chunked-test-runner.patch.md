**Headline:** A chunked test runner that a restart of the cloud box does not undo.

### Changed
- **`scripts/chunked_test.py`** runs the suite in chunks (each area of `scripts/test.py`, then the browser tests), each as `scripts/test.py ... --resume --slot N` on a Redis slot of its own, and keeps a line for each chunk that finished. The same command after a restart skips the finished chunks and resumes the one in flight, so a restart costs only the tests that were in flight. `scripts/test.py` takes the failure log's path from `PLANETGEN_TEST_FAILURES_FILE` when it is set, so chunks side by side do not share one.

**Generation affects:**
- nothing (test tooling only).
