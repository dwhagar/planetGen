**Headline:** The full CI run builds the shared test galaxy in a step of its own and keeps it between runs.

### Fixed
- **Twenty or so test files, and the browser accessibility job, were red because the test galaxy takes longer to build than the 900 s a test is held to.** The build was killed with its dump unsaved, so each file after it waited an hour or built it again. The browser and full-suite jobs now build it once in a step with its own limit (the tests keep their 900 s), restore and save it with the cache, and the files load the dump.

**Generation affects:**
- nothing (CI workflow only).
