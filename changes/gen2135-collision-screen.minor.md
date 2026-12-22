**Headline:** The generator can now tell which bodies can reach which, how often and when, in one pure library.

### Added
- **The collision and crossing screen (GEN.2135).** `physics/collision_screen.py`: the orbit-crossing test by periapsis and apoapsis with the Hill extents, the close-approach classes by Hill and Roche units, intrinsic and gravity-focused cross-sections and the rate they give, the flyby cross-section fit for clusters scaled to field speeds, the hard or soft binary test, the cross-system node screen with a predictability horizon, and the field star-star collision rate. No draw, no stored value; the impactor choice (GEN.2151) and the orbital update (GEN.2160) read it. Reuses `closest_approach.sweep`.
