**Headline:** The Trojan zone and the mass-radius selection read the one Earth mass of the constants module, not their own rounded copies.

### Fixed
- GEN.2021 (bug): `physics/trojan_bodies.py` (`EARTH_MASS_G = 5.972e27`) and `physics/mass_radius_sample.py` (`M_EARTH_G = 5.972e27`) each held an Earth mass rounded to four digits, 28 parts in a million below `constants.EARTH_MASS_TO_KG`. Both now take `constants.EARTH_MASS_TO_KG` through the unit registry (Earth masses to grams), so the generator has one Earth mass. A trojan zone's solids (`zone_solids_earth`) come out 28 parts in a million smaller and the density of a mass-radius draw 28 parts in a million larger.

generation-affects: fill
generation-output: changed
