**Headline:** The limit slider tests read the floor default the page really has and the time in the units the page says it in.

### Fixed
- **`test_web_browser_limit_sliders` had a stale default and a stale word.** The galaxy-wide luminosity floor is 18000 (`tuning.BRIGHT_STAR_MIN_LUMINOSITY_SOL`), so the core follows it at 19800, not 9900, and a core floor of 12000 is under it and warned of; and the full cell cost reads "2h 46m 40s", the form Boss asked for, not "hours". No product change.

**Generation affects:**
- nothing (a test only).
