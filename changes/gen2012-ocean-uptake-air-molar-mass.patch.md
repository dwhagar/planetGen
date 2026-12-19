**Headline:** An ocean takes its share of a dissolved gas (nitrogen, sulfur dioxide, hydrogen sulfide) by the air's mean molar mass, not the gas's own, so the nitrogen of a carbon dioxide air and the sulfur of a hydrogen air are no longer taken at the wrong rate.

### Fixed
- **The ocean's uptake used the gas's own molar mass (GEN.2012).** A gas of partial pressure `p` is `p / (g M)` moles per square metre with `M` the mean molar mass of the air (the whole column weighs `P / g`), whatever the gas weighs; `mixture_sinks.remaining_fraction` took the gas's own, so a carbon dioxide air (M 44) over an ocean lost 1.6 times too little of its nitrogen and a hydrogen air far too much sulfur dioxide. It takes the air's mean molar mass now (`air_molar_mass`, a required argument), which `surface_air._dissolve` reads from the moles left at each step. An Earth ocean over Earth's air is unchanged to 4 percent (28 against 29 g/mol).

**Generation affects:**
- the nitrogen and sulfur an ocean holds in a carbon dioxide, hydrogen or other non-Earth air; the pressure and the pinned seeded cases of `tests/test_surface_air.py` may move (rescanned with the Train 76 refit).
