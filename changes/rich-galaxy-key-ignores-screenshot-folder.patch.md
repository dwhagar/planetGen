**Headline:** The browser job now loads the shared test galaxy instead of rebuilding it for 17 minutes and being killed.

### Fixed
- **browser-a11y (full run 12-24) restored the shared test galaxy and still did not find it**: the job sets `PLANETGEN_A11Y_SCREENSHOTS`, the one that builds it does not, and the dump's key counted that variable as a generator setting. A variable that only says where screenshots go is now left out of the key, like the other machine variables.

**Generation affects:**
- nothing (test support only).
