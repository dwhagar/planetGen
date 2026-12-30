**Headline:** Class O has its marker colour and its place in the galaxy map's class letters.

### Fixed
- **`systemmap.py`** gives Class O (the molten world, GEN.2287) a marker colour of its own, and **`galaxymarkers.js`** lists O and R among the class letters the map draws, as `tuning.PLANET_CLASSES` does. The class census script's test expects the new `normal` sample (5,000 systems) in its list.

**Generation affects:**
- nothing (map and test only).
