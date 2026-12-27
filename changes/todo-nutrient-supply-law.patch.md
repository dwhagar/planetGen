**Headline:** The phosphorus supply law is built as pure functions (`physics/nutrient_supply.py`, not wired yet): rock P from uplift, stream power capacity, apatite kinetics and the runoff cap, to the oxygen that buried phosphorus supports.

### Changed

- `physics/nutrient_supply.py` with 18 registered stand-ins (PSP1 to PSP18, plan section 6.352) and `test_nutrient_supply.py`. Two stand-ins are Earth-anchored and say so (PSP10, PSP16); the apatite rate prefactor PSP3 is NOT READ (Hao et al. print relative rates only).
- Wiring register rows naming GEN.2131 as the reader (the life energy build).
