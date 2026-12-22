**Headline:** The browser accessibility job gives the shared test galaxy three hours to build.

### Fixed
- **browser-a11y built its shared galaxy for 77 minutes, hit the 4,500 s limit and left no dump**, so every test after it waited on a dead lock or failed (5 failed, 644 errors). The build step now has 10,800 s and the job its 345-minute cap, so the dump is saved and the later steps load it.

**Generation affects:**
- nothing (CI workflow only).
