# planetgen/physics/crater_history.py

"""
The craters a solid body wears (display; design: docs/design/interface/body-rendering.md section 4.2)
=====================================================================================================

A picture of a rocky or icy world shows the scars of its impact history. The history is the one every world has: the leftover bodies of the disk fall on it at the rate the Earth's record gives
(`air_events.impact_rate_per_gyr`: the power law in the impactor's diameter, scaled by the body's cross section) and with the flux over the body's age that the lunar cratering chronology gives
(`air_events.impact_flux_ratio` is its derivative; `integrated_flux_ratio` here is its integral). Three things turn that into what is left to see:

* *The air thins the impactors.* A stony body under a hundred metres or so breaks up and slows in the Earth's air, and more in a thicker one (Venus's surface has few craters under 30 km). The share of impactors of diameter `d` that reach the ground is `1 - exp(-(d / d_s)^2)` where `d_s` goes as the square root of the surface pressure (`air_cut_diameter_m`).
* *The size of the scar.* The crater of an impactor comes from the pi-group scaling of [R5426: Eq. 21] for the transient crater (the impactor's density over the
  ground's, its diameter, its speed, the surface gravity, a 45 degree angle) and Eq. 27 and 28 for the final one: simple (1.25 times the transient) under the transition diameter, complex above it
  (the transition falls as 1 over the gravity). The speed is `impact_history.impact_speed_ms`.
* *What the surface keeps.* A crater is kept until the surface is made new: a plate tectonic world (a mobile lid) renews its crust every few hundred million years (the Earth's craters are younger
  than 0.3 Gyr or so on the average; Venus's, about 0.5), an ice-sealed ocean world resurfaces its shell in tens of millions (Europa, 40 to 90 Myr), and a world hot enough to be molten keeps none. Every
  other body keeps its craters from its birth. The draw of what falls and where is the painter's, from the body's seed, so the same body has the same scars on every machine.

The record this module makes is a short list of `[diameter_km, count]`: the craters of that final diameter over the whole body (the count of the whole sphere, which the painter thins to the
resolution it draws at). Nothing is stored; nothing here is read by the generator.

Every number that is not read from a source is a display stand-in (tier T7, tweak level L3) named in its docstring.
"""

import math

from planetgen import tuning
from planetgen.physics import air_events, constants, impact_history

IMPACTOR_GRID_RATIO = 1.5
"""float: The ratio of one impactor-size bin to the next (a display grid). Display stand-in, tier T7, L3."""
IMPACTOR_SMALLEST_M = 1.0
"""float: The smallest impactor the grid starts at, m; under this, no crater the picture can show. Display stand-in, tier T7, L3."""
IMPACT_ANGLE_FACTOR = math.sin(math.radians(45.0)) ** (1.0 / 3.0)
"""float: The most likely impact angle, 45 degrees, in the impact effects scaling's `sin(theta)^(1/3)` [R5426]."""
FALLBACK_SPEED_MS = 20_000.0
"""float: The impact speed of a body whose orbital speed is not known, m/s: the Earth's, about 21 km/s [R0518: Table 1]. Display stand-in, T7, L3."""
EARTH_AIR_CUT_M = 150.0
"""float: The impactor diameter under which the Earth's air stops most stony bodies, m (Tunguska's 50 m stone and Chelyabinsk's 20 m one burst in the air; the smallest stony impacts that dig a crater are about 150 m). Display stand-in, T7, L3."""
AIR_CUT_PRESSURE_EXPONENT = 0.5
"""float: How the cut grows with the surface pressure: `P^0.5`, so that Venus's air (92 bar) stops what is under about 1.4 km, which digs a crater of about 20 km: the radar shows Venus short of craters under about 30 km. Display stand-in, T7, L3."""
EARTH_PRESSURE_PA = 101_325.0
"""float: The Earth's surface pressure, Pa, the reference of the cut (the standard atmosphere, measured)."""
SIMPLE_COMPLEX_KM_EARTH = 3.2
"""float: The simple-to-complex transition of the final crater on the Earth, km [R5426]: Eq. 27, going as 1 over the gravity (19 km on the Moon, as observed)."""
SIMPLE_FACTOR = 1.25
"""float: Final over transient diameter of a simple crater [R5426]: Eq. 27."""
COMPLEX_FACTOR = 1.17
"""float: The coefficient of the final diameter of a complex crater, `1.17 D_tc^1.13 / D_c^0.13` [R5426]: Eq. 28."""
RETENTION_GYR = {"mobile": 0.3, "ice-sealed": 0.06}
"""dict: How long a surface keeps its craters, Gyr, by what renews it: a mobile lid 0.3 (the Earth's craters, Venus's 0.5 for a stagnant lid that is renewed in a few events), a sealed ice shell 0.06 (Europa's 40 to 90 Myr). Display stand-ins, T6, L3."""
MOLTEN_K = 1200.0
"""float: A body whose mean surface is hotter than this is molten and keeps no crater, K (about the solidus of silicate rock). Display stand-in, T6, L3."""
VISIBLE_PIXELS = 1.5
"""float: The smallest crater listed is this many pixels across on the largest texture (256 rows), so a smaller one is never drawn. Display stand-in, tier T7, L3."""
TEXTURE_ROWS = 256
"""int: The rows of the largest texture the painter makes (`TEXTURE` of bodyview.js; derived from it)."""
MAX_COUNT = 4000
"""int: The most craters a bin lists (the painter thins them further): a bound on the record's length. Display stand-in, tier T7. Display stand-in, T7, L3. The standard atmosphere, measured. Display stand-in, T7, L3. Derived from `TEXTURE` of bodyview.js. Display stand-in, T7, L3."""


def retention_gyr(age_gyr, lid_regime, hydrosphere, temperature_k):
    """How long, Gyr, the surface keeps a crater: the body's age (all of them) for a stagnant lid, `RETENTION_GYR` for a mobile lid or a sealed ice shell, 0 for a molten body."""
    if temperature_k is not None and temperature_k > MOLTEN_K:
        return 0.0
    if hydrosphere == "ice-covered ocean":
        return min(age_gyr, RETENTION_GYR["ice-sealed"])
    if lid_regime == "mobile":
        return min(age_gyr, RETENTION_GYR["mobile"])
    return age_gyr


def _neukum(before_now_gyr):
    """The lunar cratering chronology's cumulative count over 1 km (per km2) at `before_now_gyr` Ga before now."""
    return air_events.NEUKUM_A * math.expm1(air_events.NEUKUM_LAMBDA_PER_GYR * before_now_gyr) + air_events.NEUKUM_B_PER_GYR * before_now_gyr


def integrated_flux_ratio(from_age_gyr, to_age_gyr):
    """The impacts between the ages `from_age_gyr` and `to_age_gyr` of a body (Gyr after it formed) over the Earth's present rate a gigayear: the integral of `air_events.impact_flux_ratio`, in Gyr, so that
    a window as long as `d` Gyr at the present flux gives `d`. Up to the Earth's age the lunar chronology gives it; after that the flux is the present one."""
    earth_age = tuning.STELLAR_SOLAR_SYSTEM_AGE_GY
    now = air_events.NEUKUM_A * air_events.NEUKUM_LAMBDA_PER_GYR + air_events.NEUKUM_B_PER_GYR
    low, high = min(from_age_gyr, to_age_gyr), max(from_age_gyr, to_age_gyr)
    total = 0.0
    chronology_high = min(high, earth_age)
    if chronology_high > low:
        total += (_neukum(earth_age - low) - _neukum(earth_age - chronology_high)) / now
    if high > max(low, earth_age):
        total += high - max(low, earth_age)
    return total


def air_cut_diameter_m(pressure_pa):
    """The impactor diameter, m, under which the air stops most bodies: `EARTH_AIR_CUT_M` times `(P / P_earth)^0.5`; 0 for no air."""
    if not pressure_pa or pressure_pa <= 0.0:
        return 0.0
    return EARTH_AIR_CUT_M * (pressure_pa / EARTH_PRESSURE_PA) ** AIR_CUT_PRESSURE_EXPONENT


def reaching_share(diameter_m, pressure_pa):
    """The share of impactors of `diameter_m` that reach the ground: `1 - exp(-(d / d_s)^2)` for the cut `d_s` of `air_cut_diameter_m`, 1 for no air."""
    cut = air_cut_diameter_m(pressure_pa)
    if cut <= 0.0:
        return 1.0
    return -math.expm1(-((diameter_m / cut) ** 2))


def final_crater_km(impactor_m, speed_ms, gravity_ms2, impactor_density, target_density):
    """The final crater, km, of an impactor of `impactor_m` metres at `speed_ms` ([R5426]: Eq. 21, 27 and 28, at 45 degrees)."""
    transient_m = (1.161 * (impactor_density / target_density) ** (1.0 / 3.0) * impactor_m ** 0.78 * speed_ms ** 0.44 * gravity_ms2 ** -0.22 * IMPACT_ANGLE_FACTOR)
    transient_km = transient_m / 1000.0
    transition_km = SIMPLE_COMPLEX_KM_EARTH * constants.EARTH_GRAVITY / gravity_ms2
    simple_km = SIMPLE_FACTOR * transient_km
    if simple_km < transition_km:
        return simple_km
    return COMPLEX_FACTOR * transient_km ** 1.13 / transition_km ** 0.13


def crater_record(radius_km, mass_kg, density_g_cm3, age_gyr, pressure_pa=None, orbital_speed_ms=None, lid_regime=None, hydrosphere=None, temperature_k=None, flux_scale=1.0):
    """
    The craters of a solid body as `[[diameter_km, count], ...]`, smallest first: the craters of that final diameter over the whole body that its history made and its surface kept.

    Args:
        radius_km (float): The body's radius.
        mass_kg (float): Its mass (the escape speed in the impact speed).
        density_g_cm3 (float): Its bulk density, taken for the ground's.
        age_gyr (float): Its age, Gyr (its star's).
        pressure_pa (float, optional): The surface pressure; none is no air.
        orbital_speed_ms (float, optional): The speed of the body round its star, m/s; `FALLBACK_SPEED_MS` when not given.
        lid_regime (str, optional): `mobile` or `stagnant`.
        hydrosphere (str, optional): The stored hydrosphere.
        temperature_k (float, optional): The mean surface temperature.
        flux_scale (float, optional): The flux of impactors on the body over the generic law's, from the sources of its own system (`system_impacts.flux_scale`); 1 when the system is not known.

    Returns:
        list: Pairs `[diameter_km, count]`, counts rounded to whole craters (at least 1), the diameters to 3 significant digits; an empty list when the body keeps none the picture can show.
    """
    radius_m = radius_km * 1000.0
    gravity = constants.G * mass_kg / radius_m ** 2
    keep = retention_gyr(age_gyr, lid_regime, hydrosphere, temperature_k)
    if keep <= 0.0 or gravity <= 0.0 or density_g_cm3 is None or density_g_cm3 <= 0.0:
        return []
    window = integrated_flux_ratio(max(age_gyr - keep, 0.0), age_gyr) * flux_scale
    speed = impact_history.impact_speed_ms(mass_kg, radius_m, orbital_speed_ms) if orbital_speed_ms else max(FALLBACK_SPEED_MS, 1.5 * math.sqrt(2.0 * gravity * radius_m))
    smallest_km = math.pi * radius_km * VISIBLE_PIXELS / TEXTURE_ROWS
    largest_m = air_events.IMPACT_LARGEST_KM * 1000.0
    merged = {}
    low = IMPACTOR_SMALLEST_M
    while low < largest_m:
        high = low * IMPACTOR_GRID_RATIO
        # The cumulative law `N(>d)` of the Earth's record, scaled by the body's cross section and the window's flux (the Earth's present rate a gigayear is `rate_per_gyr`).
        count = window * (air_events.impact_rate_per_gyr(low / 1000.0, radius_m) - air_events.impact_rate_per_gyr(high / 1000.0, radius_m))
        middle = math.sqrt(low * high)
        count *= reaching_share(middle, pressure_pa)
        diameter = final_crater_km(middle, speed, gravity, impact_history.IMPACTOR_DENSITY, density_g_cm3 * 1000.0)
        low = high
        if diameter < smallest_km or count <= 0.0:
            continue
        key = float(f"{diameter:.3g}")
        merged[key] = merged.get(key, 0.0) + count
    record = []
    for diameter in sorted(merged):
        number = int(round(merged[diameter]))
        if number >= 1:
            record.append([diameter, min(number, MAX_COUNT)])
    return record
