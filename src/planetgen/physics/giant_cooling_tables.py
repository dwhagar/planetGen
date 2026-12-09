# planetgen/physics/giant_cooling_tables.py

"""
The intrinsic luminosity of a giant planet from the evolution models of [R0252] (Baraffe, Chabrier and Barman 2008, A&A 482:315),
the non-irradiated grid `PLANET08_iso.noirrad` of the authors' page (https://perso.ens-lyon.fr/isabelle.baraffe/PLANET08/), in
log10 of the luminosity in solar luminosities (GEN.1982). Read from the file as published; the code that interpolates it is
`giant_cooling`.

`LOG_L[z][age]` is a tuple of the value at each of `MASSES_EARTH[z]`: four heavy-element mass fractions `Z` (0.02, 0.10, 0.50 and 0.90
of the whole planet), eight ages, and masses from 10 Earth masses to 10 Jupiter masses (3,180 Earth masses) for the two lighter
compositions and from 10 to 318 Earth masses for the two heavier (the models stop where a planet that rich in heavy elements is not
found). The file also holds the radius in Jupiter radii, which `giant_radius` takes from [R1429] instead.
"""

Z_GRID = (0.02, 0.1, 0.5, 0.9)
"""tuple: The heavy-element mass fractions of the four tables (of the whole planet), as published in [R0252]."""

AGES_GY = (0.01, 0.05, 0.1, 0.5, 1.0, 3.0, 5.0, 7.0)
"""tuple: The ages of the isochrones, in Gy, as published in [R0252]."""

MASSES_EARTH = {
    0.02: (10.0, 20.0, 50.0, 100.0, 159.0, 318.0, 636.0, 1590.0, 3180.0),
    0.1: (10.0, 20.0, 50.0, 100.0, 159.0, 318.0, 636.0, 1590.0, 3180.0),
    0.5: (10.0, 20.0, 50.0, 100.0, 159.0, 318.0),
    0.9: (10.0, 20.0, 50.0, 100.0, 159.0, 318.0),
}
"""dict: For each `Z`, the planet masses of the columns, in Earth masses (the file rounds 1 Jupiter mass to 318)."""

LOG_L = {
    0.02: (
        (-9.32, -8.25, -7.28, -6.71, -6.47, -5.91, -5.29, -4.42, -3.7),  # 0.01 Gy
        (-9.73, -8.91, -8.06, -7.45, -7.11, -6.62, -6.11, -5.37, -4.58),  # 0.05 Gy
        (-9.99, -9.27, -8.42, -7.85, -7.45, -6.97, -6.39, -5.68, -5.01),  # 0.1 Gy
        (-10.77, -10.14, -9.4, -8.87, -8.44, -7.78, -7.2, -6.5, -5.86),  # 0.5 Gy
        (-11.13, -10.55, -9.82, -9.28, -8.89, -8.22, -7.55, -6.81, -6.22),  # 1.0 Gy
        (-11.33, -10.91, -10.4, -9.99, -9.6, -8.95, -8.22, -7.36, -6.75),  # 3.0 Gy
        (-11.47, -11.03, -10.53, -10.17, -9.92, -9.28, -8.57, -7.64, -7.01),  # 5.0 Gy
        (-11.57, -11.14, -10.62, -10.26, -10.04, -9.5, -8.8, -7.85, -7.19),  # 7.0 Gy
    ),
    0.1: (
        (-9.14, -8.08, -7.28, -6.69, -6.47, -5.92, -5.29, -4.44, -3.67),  # 0.01 Gy
        (-9.61, -8.86, -8.03, -7.46, -7.12, -6.65, -6.11, -5.36, -4.56),  # 0.05 Gy
        (-9.89, -9.21, -8.41, -7.83, -7.48, -7.02, -6.4, -5.68, -4.99),  # 0.1 Gy
        (-10.71, -10.12, -9.41, -8.87, -8.43, -7.8, -7.21, -6.47, -5.86),  # 0.5 Gy
        (-11.1, -10.53, -9.82, -9.29, -8.88, -8.21, -7.56, -6.81, -6.23),  # 1.0 Gy
        (-11.31, -10.9, -10.41, -10.0, -9.6, -8.95, -8.23, -7.36, -6.76),  # 3.0 Gy
        (-11.44, -11.02, -10.54, -10.18, -9.92, -9.29, -8.57, -7.64, -7.01),  # 5.0 Gy
        (-11.55, -11.13, -10.64, -10.27, -10.07, -9.5, -8.8, -7.85, -7.19),  # 7.0 Gy
    ),
    0.5: (
        (-8.73, -8.03, -7.17, -6.64, -6.31, -5.75),  # 0.01 Gy
        (-9.44, -8.86, -7.84, -7.3, -6.98, -6.47),  # 0.05 Gy
        (-9.78, -9.25, -8.21, -7.62, -7.32, -6.78),  # 0.1 Gy
        (-10.56, -10.11, -9.19, -8.53, -8.13, -7.56),  # 0.5 Gy
        (-10.95, -10.47, -9.6, -9.0, -8.6, -7.93),  # 1.0 Gy
        (-11.24, -10.88, -10.16, -9.64, -9.24, -8.64),  # 3.0 Gy
        (-11.38, -11.01, -10.32, -9.95, -9.55, -8.94),  # 5.0 Gy
        (-11.49, -11.11, -10.45, -10.08, -9.8, -9.17),  # 7.0 Gy
    ),
    0.9: (
        (-8.71, -8.08, -7.26, -6.76, -6.34, -5.62),  # 0.01 Gy
        (-9.3, -8.88, -7.7, -7.25, -6.94, -6.26),  # 0.05 Gy
        (-9.6, -9.29, -7.98, -7.5, -7.2, -6.71),  # 0.1 Gy
        (-10.45, -10.05, -8.72, -8.13, -7.83, -7.37),  # 0.5 Gy
        (-10.85, -10.43, -9.15, -8.47, -8.13, -7.65),  # 1.0 Gy
        (-11.28, -10.91, -9.79, -9.23, -8.79, -8.2),  # 3.0 Gy
        (-11.5, -11.06, -10.01, -9.57, -9.11, -8.53),  # 5.0 Gy
        (-11.68, -11.19, -10.11, -9.74, -9.36, -8.75),  # 7.0 Gy
    ),
}
"""dict: `LOG_L[z][age_index][mass_index]`, log10 of the intrinsic luminosity in solar luminosities."""
