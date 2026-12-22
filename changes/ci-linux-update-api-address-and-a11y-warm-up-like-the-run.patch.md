**Headline:** The linux-update job names the API address the update now asks for, and the browser job warms its galaxy the way it runs.

### Fixed
- **linux-update stopped at stage 2 ("no API address is configured").** The update asks one address whether the site answers (OPS.86, no loopback default); the job sets `PLANETGEN_API_BASE_URL` to `http://127.0.0.1/api`, which the sudo steps keep by name. Nothing serves it there, so the probe warns and the update goes on, as the script says it will.
- **The browser job's first test still ran 1020 s after a warm-up that took 77 s.** The warm-up now runs the same four files with the same settings, narrowed to that first page, so what differs between the two runs shows in its log.

**Generation affects:**
- nothing (CI workflow only).
