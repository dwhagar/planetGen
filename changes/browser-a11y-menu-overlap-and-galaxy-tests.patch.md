**Headline:** The system page's Diagram/3D switch no longer ends up under the header's Menu, and the map and nebula browser tests match what the galaxy now does.

### Changed
- **`systemview3d.js`**: the 3D system view fills the window with the Diagram/3D switch row as part of its block (`watchWindowFit` `block`, as TEST.634 did for other maps), so the page rests with the switch below the held header. At 390 and 600 px the page used to scroll the switch under the header's Menu, which the layout test reported as an overlap.
- **`test_web_browser_maps.py`**: the whole-galaxy tests open with `whole=1` (a galaxy with charted sectors opens flown in, MAP.189); the nebula page test gives the never-placed answer itself (the test galaxy's nebula is now placed); Back from the 81-block is checked as one step out.

**Generation affects:**
- nothing (page script and tests only).
