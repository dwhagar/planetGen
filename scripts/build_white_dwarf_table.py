#!/usr/bin/env python3
# scripts/build_white_dwarf_table.py

"""
Builds `src/planetgen/physics/data/white_dwarf_mass_radius.json` (GEN.439): the zero-temperature white dwarf mass-radius
relation, integrated from the Chandrasekhar equation of state of a relativistic degenerate electron gas.

The gas is cold, fully ionized and has two nucleons per electron (mu_e = 2: a carbon-oxygen or oxygen-neon core). With x the
electron Fermi momentum over m_e c the pressure is P = A f(x) and the density rho = B x^3, with
A = pi m_e^4 c^5 / (3 h^3), B = 8 pi m_u mu_e (m_e c)^3 / (3 h^3) and
f(x) = x (2x^2 - 3) sqrt(1 + x^2) + 3 asinh(x). Hydrostatic equilibrium dP/dr = -G m rho / r^2 and dm/dr = 4 pi r^2 rho are
integrated outward from the center (central x_c) to the radius where x falls to 1e-4. There is no Coulomb correction, no
temperature and no hydrogen or helium layer, so a real white dwarf is a few percent larger; Sirius B (1.018 solar masses,
0.00803 +- 0.00011 solar radii, [R2208]) comes out within 0.1 percent, and the honest test limit is 5 percent.

Run it from the repository root with scipy installed: `python scripts/build_white_dwarf_table.py`. The constants are
[R4361]; the solar radius is that of `physics/constants.py`, and the solar mass is its `SOLAR_MASS_TO_KG` to six figures.
"""

import json
import math
import os

from scipy.integrate import solve_ivp

G = 6.6743e-11
"""float: The gravitational constant, m^3 kg^-1 s^-2."""
C = 299792458.0
"""float: The speed of light, m/s."""
H = 6.62607015e-34
"""float: The Planck constant, J s."""
M_E = 9.1093837015e-31
"""float: The mass of the electron, kg."""
M_U = 1.66053906660e-27
"""float: The atomic mass unit, kg."""
MU_E = 2.0
"""float: The nucleons per electron of the gas: 2, a carbon-oxygen or oxygen-neon core."""
SOLAR_MASS_KG = 1.98841e30
"""float: The mass of the Sun, kg."""
SOLAR_RADIUS_M = 695.7e6
"""float: The radius of the Sun, m."""
CENTRAL_X = (0.3, 12.0)
"""tuple: The lowest and highest central Fermi momentum of the table, in m_e c; the stars between are spaced
evenly in its logarithm."""
POINTS = 80
"""int: The stars of the table."""
OUTER_X = 1e-4
"""float: The Fermi momentum, in m_e c, at which the integration stops: the surface of the star."""

A = math.pi * M_E ** 4 * C ** 5 / (3.0 * H ** 3)
"""float: The pressure scale of the gas, Pa: P = A f(x)."""
B = 8.0 * math.pi * M_U * MU_E * (M_E * C) ** 3 / (3.0 * H ** 3)
"""float: The density scale of the gas, kg/m^3: rho = B x^3."""


def star(central_x):
    """`(mass_kg, radius_m)` of the star whose center has the Fermi momentum `central_x` (in m_e c)."""
    def rhs(r, y):
        """`[dx/dr, dm/dr]` at the radius `r` for `y = (x, m)`: hydrostatic equilibrium taken through dP/dx, and the mass
        of the shell."""
        x, m = y
        dp_dx = 8.0 * A * x ** 4 / math.sqrt(1.0 + x * x)
        return [-G * m * B * x ** 3 / (r * r) / dp_dx, 4.0 * math.pi * r * r * B * x ** 3]

    def edge(_r, y):
        """Zero where x falls to `OUTER_X`: the event that ends the integration at the surface."""
        return y[0] - OUTER_X
    edge.terminal = True
    solved = solve_ivp(rhs, [1.0, 5e7], [central_x, 4.0 / 3.0 * math.pi * B * central_x ** 3], events=edge, rtol=1e-10,
                       atol=[1e-12, 1e10], method="LSODA")
    return solved.y[1][-1], solved.t[-1]


def build():
    """The rows `[central_x, mass_solar, radius_solar]` of the `POINTS` stars, their central Fermi momenta spaced evenly in
    logarithm across `CENTRAL_X`."""
    rows = []
    for index in range(POINTS):
        central = CENTRAL_X[0] * (CENTRAL_X[1] / CENTRAL_X[0]) ** (index / (POINTS - 1))
        mass, radius = star(central)
        rows.append([round(central, 6), round(mass / SOLAR_MASS_KG, 6), round(radius / SOLAR_RADIUS_M, 8)])
    return rows


def main():
    """Writes the table, its rows in order of rising mass, with the limiting mass 5.83 / mu_e^2 solar masses."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "planetgen", "physics", "data",
                        "white_dwarf_mass_radius.json")
    document = {
        "retrieved": "2026-10-17",
        "title": "The zero-temperature white dwarf mass-radius relation (GEN.439)",
        "sources": [
            "Chandrasekhar's equation of state of a cold relativistic degenerate electron gas with mu_e = 2, integrated by "
            "scripts/build_white_dwarf_table.py ([R4361] constants; scipy LSODA); Sirius B [R2208] is "
            "reproduced to 0.1 percent",
            "no Coulomb or temperature correction and no surface layer, so a real star is a few percent larger"],
        "columns": ["central_x", "mass_solar", "radius_solar"],
        "limiting_mass_solar": round(5.83 / MU_E ** 2, 4),
        "rows": rows_sorted(build())}
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(document, handle, indent=1)
        handle.write("\n")


def rows_sorted(rows):
    """`rows` in order of rising mass."""
    return sorted(rows, key=lambda row: row[1])


if __name__ == "__main__":
    main()
