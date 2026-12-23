**Headline:** The accessibility test's overflow message now looks inside the page's components for what is too wide.

### Changed
- **The overflow message for `/admin/stats` on a phone listed only elements inside the page's scrolling tables** (all clipped, so not the cause of scrollWidth 405 > 390). When nothing unclipped sticks out, it now walks the components' shadow roots too, skips what a scrolling or hidden parent clips, and names the five elements reaching furthest right. No check is loosened.

**Generation affects:**
- nothing (test only).
