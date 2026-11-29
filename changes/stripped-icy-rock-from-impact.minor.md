**Headline:** A dwarf planet's partner that lost its ice to a collision now loses it by the physics of the impact, not to a number set by two Solar System bodies.

### Changed
- **The stripped icy body's rock fraction is derived from an impact (GEN.1905).** The `icy-stripped` row had a center of 0.88, set where the two densest dwarf planets of one system sit. It is now the intact body after a head-on impact that takes its outer ice: the law of `mantle_stripping` [R2867: Eq. 2] gives the energy ratio of an impactor drawn from a collisional cascade's size spectrum, at the speed of a disk that stirs itself (the escape speed at infinity and at contact in quadrature), the remnant keeps `1 - x / 2` of the mass with the ice leaving first, and the rock fraction is the intact one over that, at most 0.98. The knobs are new stand-ins (CP7 to CP10); the weight of the two rows (CP6, a half) stays, and is the one Solar System knob left in the icy-body rock fraction. Physics gives a stripped body a median rock fraction of 0.79, not 0.88 (0.88 asks for a Haumea-class impact), so a dwarf planet's rock fraction has a mean of 0.725 against the measured 0.78 and a spread of 0.110 against 0.12: test points of one system, reported and not tuned to.

generation-output: changed
generation-affects: fill
