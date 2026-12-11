**Headline:** A star or body with no age is refused instead of being given 4.5 billion years.

### Fixed

- GEN.1956: thirteen places in the physics (`isotope_record`, `giant_draw`, `ground_albedo`, `interior_heat` (four), `surface_composition`, `ore_deposits`, `mixture_subject`, `surface_air` (two)) silently used 4.5 Gyr when a star had no age. A new helper, `planetgen/physics/star_age.py`, raises `ValueError` naming the caller instead, and `surface_air.Setting.age_gy` is a required field. A body with no star carries its own age on its host, as the giant heat already does. The 4.5 Gyr reference stays only where it is a cooling-law scale (`rogue_surface`) and for interstellar comets and asteroid fields on the object sheet, which have no star.

generation-affects: none
generation-output: unchanged
