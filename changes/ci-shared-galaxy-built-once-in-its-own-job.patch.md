**Headline:** The shared test galaxy is built once, in a job of its own, and the 32 shards and the browser job load it.

### Fixed
- **Each of the 32 full-suite shards spent 78 minutes building the shared galaxy, was killed at its 4,500 s limit, and then timed out every file that needed it** (run 51471078723, 12-23: `test_fingerprint`, `test_deferred_sectors`, `test_nebula_field_table`, `test_generation_mix`, `test_web_browser_crumbs`, `test_redraw_rates`, `test_cellkey_motion`, `test_web_system_nav_row` and more). A new `rich-galaxy` job builds it once (up to 18,000 s) and saves it in the cache under a key of the source; `full-suite` and `browser-a11y` need it and load the dump, so their own warm-up steps are gone.

**Generation affects:**
- nothing (CI workflow only).
