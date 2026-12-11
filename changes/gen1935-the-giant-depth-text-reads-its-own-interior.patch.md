**Headline:** A gas giant's page states the depth of its liquid metal from the planet's own interior, and an ice giant's page no longer states one.

### Fixed
- **The depth sentences of a giant used a law that does not hold at that depth** (GEN.1935, bug). `Planet.gas_giant_depth` gave the depth of the 1 Mbar level by the isothermal law `H ln(P_t / P)` beside a temperature from the dry adiabat, for every giant: about 300 km down for a planet of 318 Earth masses whose stored interior turns its hydrogen metallic 12,000 km down (0.17 of its radius), and a level of liquid metal for ice giants, whose envelope ends on the mantle long before that pressure. The level is now read from the body's stored interior (`giant_interior.interior_of`: the bottom of the molecular layer where a metallic fluid lies under it, at the body's drawn pressure), a giant with no such layer has no sentence, and the pressure at the center is the interior's own (13,900 GPa for that planet, where the polytrope with no core gave 3,650). A giant that stores no interior keeps the closed forms, with the depth now on the same adiabat as the temperature: `z = (H / k) ((P_t / P)^k - 1)`.
- The text is built when a page is read, from stored values, so no stored number moves.

generation-affects: none
