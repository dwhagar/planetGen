**Headline:** The nightly CI run waits behind a full run in progress instead of cancelling it.

### Fixed
- **The nightly run cancelled a full suite 4 hours in (12-24)**: both are in one concurrency group and every newer run cancelled the older. A manual run still cancels an older one; the nightly run now queues behind it.

**Generation affects:**
- nothing (CI workflow only).
