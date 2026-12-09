**Headline:** The Trojan zone, the mass-radius selection and the late accretion read the one Earth mass of the constants module, not their own rounded copies.

### Fixed
- GEN.2021 (bug): `physics/trojan_bodies.py` (`EARTH_MASS_G = 5.972e27`), `physics/mass_radius_sample.py` (`M_EARTH_G = 5.972e27`) and `generation/late_accretion.py` (`EARTH_KG = 5.9722e24`) each held an Earth mass rounded to four or five digits, 28 and 5 parts in a million off `constants.EARTH_MASS_TO_KG`. All three now take `constants.EARTH_MASS_TO_KG` through the unit registry (Earth masses to grams), so the generator has one Earth mass (`late_accretion` takes the registry's Earth-mass-to-kilogram converters, a belt's primordial mass and a planet's mass moving by 5 parts in a million). A trojan zone's solids (`zone_solids_earth`) come out 28 parts in a million smaller and the density of a mass-radius draw 28 parts in a million larger.

generation-affects: fill
generation-output: changed
