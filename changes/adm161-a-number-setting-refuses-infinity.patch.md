**Headline:** A number setting refuses infinity, which could stop the site from starting or from reading its galaxy.

### Fixed
- ADM.161 (bug): the settings model left Pydantic's `allow_inf_nan` on, so eleven number options (among them `mysql.statement_timeout_seconds`, `cache.max_mb`, `page_cache.max_mb` and `queue.wait_minutes`) took infinity, typed as "inf" or "1e999" on the settings page, given to `planetgen config set`, sent to the settings API, set in an environment variable or edited in by hand; their lower bounds only stopped NaN. The save then wrote `Infinity` into config.json, and no reader takes it for "no limit": the page cache raised an error when the web app started, so no page loaded after the restart (the settings page included), the read-only database connection's statement limit turned every galaxy read into an error page, and the tile cache, the share-card cache and the automatic warm-up raised the same error. Every number option now refuses infinity and NaN with "Input should be a finite number" and nothing is written; a config.json that already holds one names each such option when the site starts and in `planetgen config check`. New tests in `tests/test_settings.py` and `tests/test_settings_writer.py`.

generation-affects: none
generation-output: unchanged
