**Headline:** The Queue page's Workers active tile counts the site's running light jobs as well as the ledger's, and says "unknown" when a count cannot be read instead of showing 0 workers.

### Fixed
- OPS.306: the tile counted only the ledger's running jobs, so a light job a supervisor had started was not a worker on the page, and a count that failed to read showed as "0 workers", as if the queue were idle. It now adds the running light jobs, and a count that cannot be read comes back as null from the work API and shows "unknown" on the page.

generation-output: unchanged
