**Headline:** The accessibility test names the widest elements when a page is too wide but nothing visible sticks out.

### Changed
- **`test_web_a11y._overflow` returned an empty list for `/admin/stats` on a phone (scrollWidth 405 > 390).** When no unclipped element reaches past the screen, the message now lists the five elements reaching furthest right with their position and overflow, so the cause can be read from the log. No check is loosened.

**Generation affects:**
- nothing (test only).
