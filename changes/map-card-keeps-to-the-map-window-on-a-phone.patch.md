**Headline:** On a narrow map the selection card keeps to the map's window, not to the whole column that holds the mini map strip below it.

### Fixed
- **The card stood partly outside the map on a phone (MAP.347, MAP.358).** `.starmap-info` sizes and anchors itself by percentages of `.galaxy-map-main`, which on a narrow map also holds the mini map strip below the window (MAP.75), so at 390 px a region card ended 188 px below the window and an expanded long card was taller than the window (`test_web_browser_map_card`, 2 of 13 red). `static/mappick.js` sets `--info-below` (what the column holds under the window) and the card's `max-height` and bottom offsets in `style.css` take it off.

**Generation affects:**
- nothing (page layout only).
