**Headline:** Roche-lobe overflow as a pure module: gas that reaches a body's lobe goes to the star, whether or not the star could capture the body (nothing wired).

### Added
- **`physics/roche_overflow.py`** (GEN.2214): the Eggleton lobe of a body about its star (reusing `roche`), the mass rate above and under the lobe (a power of the excess radius above, the scale-height tail under, continuous at the lobe), and `strip`, which follows the gas through the time at a separation with the radius from the caller's structure law and ends in a bare core, a body that never reached the lobe, or a disrupted body whose core fills the lobe. Stand-ins ROV1 and ROV2 (registry section 6.356). Nothing reads the module yet.

**Generation affects:**
- nothing (a module and its tests; nothing wired).
