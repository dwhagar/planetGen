**Headline:** The collisional cascade of a debris belt now follows the ratio of its largest body's strength to the star's pull and the belt's stirring, so a heavier star has a belt that grinds down faster and holds less dust-making mass at a given age, as the source has it.

### Fixed
- GEN.1985: `belt_mass.collisional_constant` and `debris_dust.fractional_luminosity` took the cascade's size ratio `Xc` from a form that did not scale with the star's mass or the belt's eccentricity as the source does ([R4785], Eqs. 10 and 11). `belt_mass.cascade_ratio(r_au, strength_j_per_kg, eccentricity, star_mass_solar)` is now the one function: `Xc = 1e-3 (r Q / (M* e^2))^(1/3)`, so the most massive belt a star can hold goes as `M*^(-4/3)`. Both callers use it. The heavier-star test now expects the scaling of the source, and two new tests hold the ratio and the `M*^(-4/3)` law. The detectable-dust dial (DU1) is to be re-tuned in a later change against 100 stars each of types A1V, F5V, G2V and K3V; this one moves it by the cascade only.

generation-affects: fill
