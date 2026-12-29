**Headline:** The tidal spiral-in of close planets as a pure module: the star's tide moves a planet in or out, and the planet ends kept, stripping, disrupted or engulfed (nothing wired).

### Added
- **`physics/planet_spiral_in.py`** (GEN.2215): the constant-Q tide on the star, `da/dt` with the star's spin (a planet outside corotation moves out, at corotation none), stepped with a small share of the orbit so the fast last part of the fall is followed, the closed form of a slow-spinning star as its check, and the fate at an orbit (engulfed at the star's radius, disrupted inside the fluid Roche limit, stripping once the gas fills the lobe, kept). Stand-ins TSI1 and TSI2 (registry section 6.357). Nothing reads the module yet.

**Generation affects:**
- nothing (a module and its tests; nothing wired).
