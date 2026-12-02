**Headline:** The Owner-settings page test reads the open window the way the page now says it, as the clock reads it.

### Fixed
- TEST.883: `test_the_page_form_types_the_password_and_opens_the_owner_settings` looked for "open for 10 minutes", but the page says "open for 10m" since it prints durations through `format_duration_seconds` (the clock reading of UX.319), so the test failed on `main`. The page was right; the test now builds the expected text from `format_duration_seconds` and the window's own constant (`adminAuth.RECENT_PASSWORD_MINUTES`), so a change of either follows.

generation-affects: none
generation-output: unchanged
