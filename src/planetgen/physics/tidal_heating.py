# planetgen/physics/tidal_heating.py

"""
Tidal heating from the orbit's real eccentricity (GEN.737)
==========================================================

A body on an eccentric orbit is flexed as its distance from what it goes round changes, and the flexing is dissipated as heat. For a
body that keeps one face to its host (a moon, or a close planet) [R3464] give the power as

    E = (21/2) (k2/Q) G Mh^2 n R^5 e^2 / a^6

with `Mh` the host's mass, `n` the mean motion, `R` the body's radius, `a` the semi-major axis and `e` the eccentricity stored with the
body (GEN.727); `k2/Q` is its Love number over its tidal quality factor, the rheology. The eccentricity is the orbit's own, so the
heating follows the orbit: a moon with a forced eccentricity (the Laplace resonance of Io, Europa and Ganymede) keeps it, a planet that
has been circularised (`orbit_elements.circularised`) has little left. The power is taken as constant over the body's age (a stand-in:
the eccentricity was larger for a planet that has since circularised, so its past heating was more).

Rheology of an icy body (a water mass fraction of `hydrosphere.ICY_MIN_WATER_FRACTION` or more): the ice shell's own (`icy_tide`, GEN.960), in equilibrium with the shell
it makes; the heat goes into the shell (`hydrosphere`), over its surface.

Rheology of a rocky body (GEN.955): its Love number and quality factor are `tidal_rheology.rock_response` of its own mass and radius, the
tide's frequency, its mantle's temperature and the viscosity it drew (`interior_heat.Interior`), so a cold mantle is stiff and barely
dissipates (Q up to `tidal_rheology.COLD_Q_CEILING`), a warm one near the solidus is flexed close to its relaxation time and dissipates
most, and a partly molten one is weak (`k2` rises toward the fluid 3/2). The Moon comes out at the lunar laser ranging's Q of 38 to 60 and the
solid Earth's tide at a few hundred, with no number fitted to either. The heat of the tide is the Peale formula with that `k2/Q` at the
mantle's temperature, so it is a function of the temperature and the box (`interior_heat.heat`) integrates it with the cooling: heat and
temperature feed back, and the box is bistable (a warmer mantle is tidally weaker once its melt passes the peak).

The **heat pipe**. A mantle whose melt reaches `tidal_rheology.CRITICAL_MELT_FRACTION` (the crystals no longer touch: the mush is a
suspension and the melt segregates) erupts: the melt carries the heat out at the surface as fast as the interior makes it (the heat pipe of
Io, [R3373], about 2 W/m2 for centimetres a year of resurfacing; [R3139]). The mantle then stays at
`heat_pipe_temperature_k`, the temperature of that melt fraction, and the heat it radiates is the radiogenic heat plus the tide it is flexed with
there. The pipe takes over where the radiogenic heat plus the tide at that temperature is more than the mantle's conduction can carry away
(the box would otherwise pass it), so no tidal power is chosen: the melt state and the fitted `k2/Q` of Io are no longer numbers of ours.
"""

import math
from dataclasses import dataclass

from planetgen import tuning
from planetgen.physics import constants, hydrosphere, tidal_rheology, tide_sources

ROCK_RIGIDITY_PA = 7.0e10
"""float: The shear modulus of the solid mantle, Pa (PREM mantle average: 65 to 80 GPa). Source tier T2."""
GIANT_TIDAL_Q = 1.0e5
"""float: A gas giant's tidal quality factor (Jupiter's 3e4 to 1e6, Saturn's 1.8e4 from the motions of their moons). Source tier T3, tweak L0."""
GIANT_K2 = 0.3
"""float: And its Love number (Jupiter 0.49, Saturn 0.39, Neptune 0.13, Uranus 0.1). Source tier T3, tweak level L0."""
MELT_RANGE_K = 450.0
"""float: How far a mantle's solidus lies under its liquidus, K (a peridotite liquidus 400 to 500 K over its solidus, [R1952], recalled).
Source tier T2, tweak level L0. Real peridotite melts over a narrower range between 3 and 25 GPa (registry TH13 says where this shows)."""


def liquidus_k(pressure_gpa):
    """
    The mantle's liquidus at `pressure_gpa`, K: `a_l (p + p_l)^c_l` ([R2857: Table 1], Eq. 7, chondritic material; `tuning.INTERIOR_LIQUIDUS_*`). 1,875 K at the surface,
    3,200 K at 50 GPa, 4,720 K at 135 GPa. The one melting curve of the rock (GEN.1937): the heat model's ceiling (`interior_heat.mantle_ceiling_k`), the ceiling of a body's
    shape (`shape_temperature.ceiling_k`) and the tide's melt all read it.
    """
    return tuning.INTERIOR_LIQUIDUS_COEFFICIENT_K_GPA * (pressure_gpa + tuning.INTERIOR_LIQUIDUS_OFFSET_GPA) ** tuning.INTERIOR_LIQUIDUS_EXPONENT


def solidus_k(pressure_gpa):
    """
    The mantle's solidus there, K: `MELT_RANGE_K` under the liquidus (GEN.1937). 1,425 K at the surface, 1,746 K at 10 GPa, 4,271 K at 135 GPa.

    Before GEN.1937 the tide read a curve of its own, a Simon-Glatzel fit through recalled points (1,393 K at the surface, 2,200 K at 10 GPa, 4,180 K at 135 GPa), which crossed
    the sourced liquidus the heat model holds the mantle under: between 10 and 60 GPa a mantle the heat model called fully molten was fully solid to the tide (the middle of an
    Earth's mantle, 47 GPa: solidus 3,195 K, ceiling 3,134 K). One curve cannot cross itself.
    """
    return liquidus_k(pressure_gpa) - MELT_RANGE_K


def solidus_pressure_gpa(temperature_k):
    """The pressure at which the solidus has risen to `temperature_k`, GPa: `solidus_k` inverted, `((T + MELT_RANGE_K) / a_l)^(1 / c_l) - p_l`; 0 at or under the surface solidus.
    The base of the molten layer of a body whose surface is at `temperature_k` (`melt_sulfur.melt_base_gpa`)."""
    if temperature_k <= solidus_k(0.0):
        return 0.0
    return (((temperature_k + MELT_RANGE_K) / tuning.INTERIOR_LIQUIDUS_COEFFICIENT_K_GPA) ** (1.0 / tuning.INTERIOR_LIQUIDUS_EXPONENT)
            - tuning.INTERIOR_LIQUIDUS_OFFSET_GPA)


def heat_pipe_temperature_k(pressure_gpa):
    """The mantle temperature a melt-limited body holds, K: that of the melt fraction `tidal_rheology.CRITICAL_MELT_FRACTION` at which the crystals stop
    touching and the melt segregates and erupts (the heat pipe of [R3139]). Derived from TR2, which replaces the chosen melt share of
    0.3 (TH7)."""
    return solidus_k(pressure_gpa) + tidal_rheology.CRITICAL_MELT_FRACTION * MELT_RANGE_K


@dataclass(frozen=True)
class Forcing:
    """
    What flexes a body, the tide-raising side of `E`.

    Attributes:
        host_mass_kg (float): The mass of what it orbits (its star for a planet, its planet for a moon).
        semi_major_axis_m (float): Its semi-major axis.
        eccentricity (float): Its eccentricity.
        moons (tuple): A planet's moons, `(mass_kg, distance_m, retrograde, orbital_rate_rad_s)` each (the rate signed in the frame of the spin's sign: negative for a moon that goes round against the way the planet goes round its star, from the planet's whole mass; GEN.1999):
            their tides, at the planet's spin, flex it too (GEN.959). Empty for a moon.
        spin_rate_rad_s (float): The planet's spin, rad/s, negative for a retrograde one (what the moons' tides are raised against).
    """

    host_mass_kg: float
    semi_major_axis_m: float
    eccentricity: float
    moons: tuple = ()
    spin_rate_rad_s: float = 0.0


def moon_tides_of(body):
    """The `(mass_kg, distance_m, retrograde, orbital_rate_rad_s)` of each body whose tide flexes `body` against its spin, and the spin rate (rad/s, negative when retrograde), from the stored
    fields: a planet's moons and, for any planet or moon, every other body of the system that pulls on it (`tide_sources.spin_raisers`, GEN.1503; the rate is the one the line to it turns at).
    `((), 0.0)` for a body whose day is not stored or that has nothing to flex it."""
    spin = tide_sources.spin_rate_rad_s(body)
    if spin is None:
        return (), 0.0
    tides = []
    if not getattr(body, "is_moon", False):
        for moon in getattr(body, "moons", None) or ():
            distance_m = moon.distance * constants.AU_TO_M
            retrograde = (getattr(moon, "orbital_inclination_deg", 0.0) or 0.0) > 90.0
            # GEN.1999: a moon's orbit is laid against its planet's spin (`retrograde` is "the other way from the spin"), while the spin is signed against the planet's orbit round its star (negative for a tilt
            # over 90 degrees): the rate is the moon's in the frame of the spin's sign, so a moon at corotation turns at the spin's rate, not at its opposite
            rate = tide_sources.orbital_rate_rad_s(body.mass, moon.mass, distance_m) * (-1.0 if retrograde else 1.0) * (-1.0 if spin < 0.0 else 1.0)
            tides.append((moon.mass, distance_m, retrograde, rate))
    tides.extend((raiser.mass_kg, raiser.distance_m, False, raiser.orbital_rate) for raiser in tide_sources.spin_raisers(body))
    if not tides:
        return (), 0.0
    return tuple(tides), spin


def forcing_of(body):
    """The `Forcing` of a planet or moon from its stored orbit and moons, or `None` for a circle with no moon tide, a body with no host or no orbit."""
    host_mass = getattr(body, "primary_mass_kg", None)
    eccentricity = getattr(body, "eccentricity", None)
    distance_au = getattr(body, "distance", None)
    if not host_mass or not distance_au:
        return None
    moons, spin = moon_tides_of(body)
    if not moons and (not eccentricity or eccentricity <= 0.0):
        return None
    return Forcing(host_mass, distance_au * constants.AU_TO_M, eccentricity if eccentricity and eccentricity > 0.0 else 0.0, moons, spin)


def is_icy(body):
    """Whether `body` is an icy one (a water mass fraction of `hydrosphere.ICY_MIN_WATER_FRACTION` or more)."""
    return (getattr(body, "water_mass_fraction", None) or 0.0) >= hydrosphere.ICY_MIN_WATER_FRACTION


def mean_motion_rad_s(forcing):
    """The orbital rate of a body on `forcing`'s orbit, rad/s: the frequency of its eccentricity tide."""
    return math.sqrt(constants.G * forcing.host_mass_kg / forcing.semi_major_axis_m ** 3)


def peale_power_w(k2_over_q, forcing, radius_m):
    """The eccentricity tide's power, W, in a body of radius `radius_m` with the given `k2/Q` (the formula in the module's docstring)."""
    n = mean_motion_rad_s(forcing)
    return (10.5 * k2_over_q * constants.G * forcing.host_mass_kg ** 2 * n * radius_m ** 5
            * forcing.eccentricity ** 2 / forcing.semi_major_axis_m ** 6)


def rigid_k2(mass_kg, radius_m):
    """`k2` of a homogeneous, incompressible sphere of rock with rigidity `ROCK_RIGIDITY_PA`: `(3/2) / (1 + 19 mu / (2 rho g R))`, `rho g R`
    being `3 G M^2 / (4 pi R^4)`."""
    pressure = tidal_rheology.self_gravity_pressure_pa(mass_kg, radius_m)
    return 1.5 / (1.0 + 9.5 * ROCK_RIGIDITY_PA / pressure)
