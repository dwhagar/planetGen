# planetgen/physics/regional_temperature.py

"""
Regional temperatures and the day and night swing (GEN.656, GEN.1108; docs/design/habitability/survival-equipment-fields.md,
section 5.5, Boss's decision C of 2026-10-23).

The PHI-6 score and the required survival gear read one average surface temperature. This module spreads that mean
over the world so the detail text can say where it is colder or hotter than the mean, and by how much the day and the
night differ. Everything is a pure function of stored columns (no draws, no epoch). Since GEN.1108 the places are the seven
bands of `physics/latitude_bands.py` (the equator band, three on each side of it, the poles inside the outermost): for each
`band1` (north pole) to `band7` (south pole) the stored columns are `bandN_mean_k`, `bandN_swing_k`, `bandN_day_hours`,
`bandN_night_hours`, `bandN_longest_day_days`, `bandN_longest_night_days` and `bandN_state` (`column`), and the world's mean
swing is `temp_mean_swing_k`. A tidally locked world has no latitude day: its seven bands are the rings from the point under
its star to the point away from it (`band1` the day center, `band7` the night center), with no hours.

* **Temperatures**: each band takes the annual-mean insolation of its band on a circular orbit for the stored axial tilt
  (`band_insolation`), turned into a temperature by the fourth-root law, so that the bands together radiate what the body does at
  its stored temperature (GEN.1931: the stored temperature is the one the body radiates at, and the plain mean of the bands lies a
  little under it). The air then carries heat poleward (`transport_share`): the share `x / (x + TRANSPORT_X0)` of the contrast
  is removed, `x` being the air column (pressure over gravity) in Earth's; on a world that turns once an orbit the share of the day to night contrast is the heat redistribution
  scaling of [R2434] with the sea's transport of [R5406] added (`locked_transport_share`, GEN.2038).
* **The swing**: a damped-oscillator estimate. Without damping the equatorial noon is `sqrt(2)` times the mean and
  the night is cold; the heat capacity of the air column (`c_p P / g`) plus the skin of the ground
  (`I sqrt(period / pi)`) against the radiative loss `4 sigma T^3` gives a time constant `tau`, and the swing is cut
  by `sqrt(1 + (omega tau)^2)` and by the share of the contrast the air carries away; a band's is the equator's times the
  cosine of its latitude.
* **The body's own heat** (GEN.1969): the stored temperature is made of the starlight the body absorbs and of its own heat
  (GEN.1932), and only the starlight has a pattern. The heat's share of the balance, `f` (`own_heat_share`), warms every band
  and every hour alike, and it is added as heat: a band that radiates `p` of the mean balance with no such heat (what the light
  and the air's carrying of it give that band; `I / <I>` with no air) radiates `f + (1 - f) p` of it. The swing is the
  starlight's alone (`swing_k`: `1 - f` of it under a strong damping, and with none the undamped noon is `(4 - 3 f)^(1/4)` times
  the mean and the undamped night `f^(1/4)` times it). A body with no such heat (`f = 0`) keeps the numbers above to the last
  bit; one that is all its own heat has one temperature everywhere, at every hour.

The orbits here are circular, so a north band and its south twin are equal; the columns stay separate for the eccentric orbit
the model will gain.
"""

import math

import numpy as np

from planetgen.physics import constants, sky_suns
from planetgen.physics import unit_registry as units

_yr_to_s = units.converter("yr", "s")
_s_to_h = units.converter("s", "h")

BAND_COUNT = constants.BAND_COUNT
"""int: How many bands a body's climate is stored in (`latitude_bands`)."""

BAND_FIELDS = ("mean_k", "swing_k", "day_hours", "night_hours", "longest_day_days", "longest_night_days", "state")
"""tuple: What is stored for each band: the mean temperature (K), the day and night swing, peak to peak (K), the hours of day and of night in a solar day, the longest
unbroken day and night of the year (days, GEN.1260) at the poleward edge, and the state word."""


def column(number, field):
    """The stored column of band `number` (1, the north pole, to 7, the south pole; for a locked world 1 the day center to 7 the night center) and `field` of `BAND_FIELDS`."""
    return f"band{number}_{field}"


BAND_COLUMNS = tuple(column(number, field) for number in range(1, BAND_COUNT + 1) for field in BAND_FIELDS)
"""tuple: Every band column, band by band."""

FIELDS = (*BAND_COLUMNS, "temp_mean_swing_k")
"""tuple: The stored columns on `planets` and `moons` (kelvin, hours, days and a state word): the seven bands, and the mean swing of the world (the area-weighted mean of
the bands'). All `None` for a body with no temperature or rotation period."""

TRANSPORT_X0 = 20.0
"""float: The air column, in Earth's, at which the air removes half of the pole to equator contrast (DESIGN). Fitted
so that Earth's polar band sits about 35 K under its mean (the observed annual polar mean is 35 to 40 K under), which
makes the share 0.05 for Earth, 0.3 for Titan and 0.8 for Venus."""

LOCKED_PRESSURE_EXPONENT = 2.0 / 3.0
"""float: The power of the surface pressure in the locked world's heat redistribution, [R2434] equation 10 (`X = tau_LW (p_s / 1 bar)^(2/3) (T_eq / 600 K)^(-4/3)`)."""

LOCKED_TEMPERATURE_EXPONENT = -4.0 / 3.0
"""float: The power of the equilibrium temperature over 600 K in the same law, [R2434] equation 10."""

LOCKED_REFERENCE_TEMPERATURE_K = 600.0
"""float: The temperature the paper's law is written over, K, [R2434] equation 10."""

LOCKED_HEAT_ENGINE_EFFICIENCY = 0.2
"""float: `chi`, the factor that holds the heat engine's efficiency and the circulation's geometry, set by the paper against its general circulation models ([R2434] section
3.2; uncertain by a factor of two)."""

LOCKED_DRAG_COEFFICIENT = 1.9e-3
"""float: `C_d`, the surface drag coefficient the paper uses ([R2434] section 3.2)."""

LOCKED_OPACITY_BROADENING = 2
"""int: `n_LW`, 2 for opacity set by pressure broadening ([R2434] equation 2); the paper's own values of `k` (1.2, 1.9, 2.3 for TRAPPIST-1b, GJ 1132b and LHS 3844b) are the ones
this gives."""

LOCKED_TAU_EARTH = 2.29
"""float: Earth's grey longwave optical thickness in [R2434]'s sense (`-ln` of the share of the surface's emission that gets through the air): the air's window passes about 40 of
the surface's 396 W/m2 [R5420], `ln(396 / 40)`. The anchor of `locked_tau_lw` (registry row SS7: DESIGN, T7, L3)."""

LOCKED_GREENHOUSE_EARTH = (288.15 / 254.6) ** 4 - 1.0
"""float: Earth's greenhouse quantity `G` (`sigma T_s^4 = absorbed (1 + G)`) at 288.15 K and an effective temperature of 254.6 K, 0.64: the other half of the anchor."""

OCEAN_TRANSPORT_SHARE = 0.37
"""float: The ocean's share of the day to night heat transport of a locked world that is all sea (registry row SS7: DESIGN, T7, L1). [R5406] (a locked
super-Earth of an M dwarf with a dynamic ocean) has the ocean carrying 0.7 PW and the air 1.2 PW at 355 ppmv of carbon dioxide (0.37 of the 1.9), 2.0 and 0.9 PW at 200,000 ppmv
(0.69). The smaller end is taken, where the open water is narrowest."""

LOCKED_DEFAULT_RADIUS_M = constants.EARTH_RADIUS_M
"""float: The radius used for a body that stores none (`locked_transport_share`)."""

LOCKED_DEFAULT_GAS_CONSTANT_J_KG_K = 287.0
"""float: The air's specific gas constant used for a body that stores no scale height: dry air's own, J/(kg K) (derived: the gas constant 8.314 J/(mol K) over dry air's molar mass 0.02897 kg/mol)."""

EARTH_COLUMN_PA_PER_MS2 = constants.STANDARD_ATMOSPHERE_PA / constants.EARTH_GRAVITY
"""float: Earth's air column, pressure over gravity, Pa s2/m: the unit of `x`."""

AIR_CP_J_KG_K = 1000.0
"""float: The heat capacity of air at constant pressure, J/(kg K) (about 1004 for Earth's, 850 for carbon dioxide,
14 000 for hydrogen; one value for all, a DESIGN stand-in until the mixture's own is wired)."""

GROUND_INERTIA = 300.0
"""float: The thermal inertia of the ground, J/(m2 K s^0.5) (DESIGN: lunar regolith 55, Mars about 300, bare rock
2000 to 2500; a stand-in until the surface composition sets it)."""

LOCK_TOLERANCE = 1e-3
"""float: How close the rotation period is to the orbital period to count as locked (the generator sets them equal)."""

TERMINATOR_RADIATIVE = 0.5
"""float: The terminator ring, as a fraction of the mean, for a locked world without air (DESIGN)."""

DAY_SIDE_RADIATIVE = 1.131
"""float: The day side, as a multiple of the mean, for a locked world without air: the hemisphere average of the
fourth root of the cosine of the angle from the sub-stellar point is 4/5, times the sub-stellar `4^(1/4)`."""

SUBSTELLAR_RATIO = math.sqrt(2.0)
"""float: The noon equator over the mean for a world that cools completely at night (`4^(1/4)`)."""

_SEASON_STEPS = 72


def _daily_insolation(latitude, declination):
    """The day's mean insolation at `latitude` (array, radians) for the Sun at `declination` (array), in units of the
    solar constant: 0 in the polar night, the whole day's arc in the polar day."""
    x = -np.tan(latitude) * np.tan(declination)
    hour = np.arccos(np.clip(x, -1.0, 1.0))                  # pi for x <= -1 (the sun never sets), 0 for x >= 1
    return (hour * np.sin(latitude) * np.sin(declination)
            + np.cos(latitude) * np.cos(declination) * np.sin(hour)) / math.pi


def _annual_insolation(latitude, tilt, suns=()):
    """The year's mean at `latitude` (array, radians) on a circular orbit with axial tilt `tilt` (radians), units of the
    solar constant: the mean of the day's over `_SEASON_STEPS` points of the year. `suns` are the other suns in the sky (`sky_suns.Sun`, GEN.1458): each stands at the
    declination of its own direction all year and takes its share of the light, the host the rest."""
    longitude = (np.arange(_SEASON_STEPS) + 0.5) / _SEASON_STEPS * 2.0 * math.pi
    declination = np.arcsin(math.sin(tilt) * np.sin(longitude))
    host = _daily_insolation(np.asarray(latitude)[:, None], declination[None, :]).mean(axis=1)
    if not suns:
        return host
    folded = min(tilt, math.pi - tilt)
    total = (1.0 - sum(sun.share for sun in suns)) * host
    for share, sin_declination, _ in sky_suns.terms(folded, suns):
        total = total + share * _daily_insolation(np.asarray(latitude), np.full(np.shape(latitude), math.asin(max(-1.0, min(1.0, sin_declination)))))
    return total


def column_in_earths(pressure_pa, gravity_ms2):
    """The air column (pressure over gravity) in Earth's; 0 for no air."""
    if not pressure_pa or not gravity_ms2 or pressure_pa <= 0.0 or gravity_ms2 <= 0.0:
        return 0.0
    return pressure_pa / gravity_ms2 / EARTH_COLUMN_PA_PER_MS2


def transport_share(column):
    """The share of the pole to equator contrast the air removes, 0 (no air) toward 1 (a deep atmosphere), from the column in Earth's. A world that turns once an orbit has its own
    law, `locked_transport_share`."""
    return column / (column + TRANSPORT_X0) if column > 0.0 else 0.0


def locked_tau_lw(greenhouse):
    """The grey longwave optical thickness of an air in [R2434]'s sense, from the body's greenhouse quantity `G` (`sigma T_s^4 = absorbed (1 + G)`): Earth's, `LOCKED_TAU_EARTH`, in
    proportion to `G` over Earth's (a stand-in, registry row SS7: the paper gives the thickness of four pure gases and no way from a body's stored quantities). 0 for no greenhouse."""
    return LOCKED_TAU_EARTH * max(greenhouse, 0.0) / LOCKED_GREENHOUSE_EARTH


def locked_k(gravity_ms2, radius_m, gas_constant):
    """
    `k` of [R2434] equation 9, the part of the heat redistribution that is the planet's and not its air's opacity, pressure and temperature:
    `n L g / (chi R) (C_d sigma^2 / R)^(1/3) (1 bar)^(-2/3) (600 K)^(4/3)` with `L` the planet's radius, `g` its gravity, `R` the air's specific gas constant. The paper gets 1.2, 1.9
    and 2.3 for TRAPPIST-1b, GJ 1132b and LHS 3844b with an N2 air; this gives the same.
    """
    sigma = constants.STEFAN_BOLTZMANN_CONSTANT
    return (LOCKED_OPACITY_BROADENING * radius_m * gravity_ms2 / (LOCKED_HEAT_ENGINE_EFFICIENCY * gas_constant)
            * (LOCKED_DRAG_COEFFICIENT * sigma ** 2 / gas_constant) ** (1.0 / 3.0)
            * (constants.BAR_PA) ** (-LOCKED_PRESSURE_EXPONENT) * LOCKED_REFERENCE_TEMPERATURE_K ** (-LOCKED_TEMPERATURE_EXPONENT))


def locked_transport_share(pressure_pa, gravity_ms2, equilibrium_k, greenhouse, ocean_fraction=0.0, radius_m=None, gas_constant=None):
    """
    The share of the day to night contrast the air and the sea remove on a world that turns once an orbit, 0 (no air) toward 1.

    The air's share is [R2434]'s: the dayside's heat redistribution factor runs from 2/3 (a bare rock) to 1/4 (uniform), `f = 2/3 - 5/12 X / (k + X)`, so the share of the contrast
    removed is `X / (k + X)`, with `X = tau_LW (p_s / 1 bar)^(2/3) (T_eq / 600 K)^(-4/3)` (`locked_tau_lw`, `locked_k`). `equilibrium_k` is the equilibrium temperature for uniform
    redistribution at the body's albedo; `radius_m` and `gas_constant` (J/(kg K)) are the body's own where it stores them, else Earth's.

    The sea carries heat as well [R5406]: the transport is a conductance toward the world's mean, so the transports add as conductances. The ocean's share of the whole is
    `w = OCEAN_TRANSPORT_SHARE * ocean_fraction`, the conductance the air gave (`s / (1 - s)`) becomes `s / (1 - s) / (1 - w)` and the share follows. A dry world is the air's alone.
    """
    if not pressure_pa or pressure_pa <= 0.0 or not gravity_ms2 or gravity_ms2 <= 0.0 or not equilibrium_k or equilibrium_k <= 0.0 or not greenhouse or greenhouse <= 0.0:
        return 0.0
    k = locked_k(gravity_ms2, radius_m or LOCKED_DEFAULT_RADIUS_M, gas_constant or LOCKED_DEFAULT_GAS_CONSTANT_J_KG_K)
    x = (locked_tau_lw(greenhouse) * (pressure_pa / constants.BAR_PA) ** LOCKED_PRESSURE_EXPONENT
         * (equilibrium_k / LOCKED_REFERENCE_TEMPERATURE_K) ** LOCKED_TEMPERATURE_EXPONENT)
    air = x / (k + x)
    sea = OCEAN_TRANSPORT_SHARE * min(max(ocean_fraction or 0.0, 0.0), 1.0)
    if sea <= 0.0 or air >= 1.0:
        return air
    conductance = air / (1.0 - air) / (1.0 - sea)
    return conductance / (1.0 + conductance)


def locked_share_of_values(values):
    """`locked_transport_share` of a stored body from its column-named `values` (`atmospheric_pressure_pa`, `gravity_g`, `greenhouse_factor`, the starlight its balance holds for the
    equilibrium temperature, `ground_ocean_fraction`, `radius_km`, `scale_height_km` with the surface temperature for the air's gas constant). A row with no greenhouse quantity takes Earth's."""
    mean = values.get("surface_temperature_k")
    gravity = (values.get("gravity_g") or 0.0) * constants.EARTH_GRAVITY
    taken, own = surface_balance_w_m2(values)
    if taken is None:           # a row with no stored greenhouse quantity: Earth's, and the equilibrium temperature it leaves
        greenhouse = LOCKED_GREENHOUSE_EARTH
        equilibrium = (mean or 0.0) / (1.0 + greenhouse) ** 0.25
    elif taken - own <= 0.0:
        return 0.0
    else:
        greenhouse = values.get("greenhouse_factor")
        equilibrium = ((taken - own) / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25
    radius_km, scale_km = values.get("radius_km"), values.get("scale_height_km")
    gas = scale_km * 1000.0 * gravity / mean if scale_km and gravity and mean else None
    return locked_transport_share(values.get("atmospheric_pressure_pa") or 0.0, gravity, equilibrium, greenhouse, values.get("ground_ocean_fraction") or 0.0,
                                  radius_km * 1000.0 if radius_km else None, gas)


def is_locked(rotation_period_hours, period_years):
    """Whether the body turns once an orbit (the generator's lock): its rotation period is its orbital period."""
    if not rotation_period_hours or not period_years:
        return False
    orbital_hours = _s_to_h(_yr_to_s(period_years))
    return abs(rotation_period_hours - orbital_hours) <= LOCK_TOLERANCE * orbital_hours


def star_year_hours(values):
    """
    The year the body's star is seen through, hours, from its column-named `values`: its solar day times its days in a year where both are stored (`solar_day_hours`,
    `days_per_year`), else its own orbit (`period_years`); `None` with neither. A planet's is its own orbit. A moon's own orbit is of its planet: its star rises and sets
    and makes its seasons by the planet's year, which is what its solar day and its days in a year were counted in (`daylight`).
    """
    solar_day, days = values.get("solar_day_hours"), values.get("days_per_year")
    if solar_day and days:
        return solar_day * days
    period = values.get("period_years")
    return period * constants.HOURS_PER_YEAR if period else None


def star_stands_still(values):
    """
    Whether the body's star stands still in its sky: the body turns once in the year its star is seen through (`star_year_hours`). A planet locked to its star does; a moon
    locked to its planet does not (GEN.1966: the lock was tested against the body's own orbit, which gave such a moon the rings of a permanent day side and night side, though
    its star rises and sets once a month).
    """
    year_hours = star_year_hours(values)
    return is_locked(values.get("rotation_period_hours"), year_hours / constants.HOURS_PER_YEAR if year_hours else None)


def surface_balance_w_m2(values):
    """
    `(taken, own)`, W/m2, of a stored body: what its surface balance holds, `sigma T_s^4 / (1 + G)` (the starlight it absorbs and its own heat together, from
    `sigma T_s^4 = ((1 - A) S / 4 + F)(1 + G)`, `climate_draws.surface_temperature_k`), and the own heat `F` in it (`climate_heat_flux_w_m2`, GEN.1932; 0 where the row has
    none). `(None, None)` for a row without the temperature or the greenhouse quantity `G`.
    """
    greenhouse, mean = values.get("greenhouse_factor"), values.get("surface_temperature_k")
    if greenhouse is None or not mean:
        return None, None
    return constants.STEFAN_BOLTZMANN_CONSTANT * mean ** 4 / (1.0 + greenhouse), values.get("climate_heat_flux_w_m2") or 0.0


def own_heat_share(values):
    """
    The share of a stored body's surface balance that is its own heat, 0 to 1 (`surface_balance_w_m2`: the own heat over what the balance holds). The heat comes up through
    the ground everywhere alike, so only the rest of the balance, the starlight, follows the star across the sky (GEN.1969). 0 for a row with no such heat or with nothing to
    work the balance from: the whole temperature is then read as the star's work, as it was before the heat was stored.
    """
    taken, own = surface_balance_w_m2(values)
    if not taken or taken <= 0.0 or own <= 0.0:
        return 0.0
    return min(own / taken, 1.0)


def _excursion(share):
    """`(1 + 3 x)^(1/4) - (1 - x)^(1/4)` for `x` from 0 to 1: how far apart the fourth roots of a balance stand that is `1 + 3 x` at noon and `1 - x` at night (no digits are
    lost at a small `x`)."""
    return math.expm1(0.25 * math.log1p(3.0 * share)) - (math.expm1(0.25 * math.log1p(-share)) if share < 1.0 else -1.0)


def swing_k(mean_k, pressure_pa, gravity_ms2, rotation_period_hours, own_share=0.0):
    """
    The day and night swing, peak to peak at the equator, kelvin: `sqrt(2) T` cut by the damping of the air column and
    the ground skin (see the module text). A fast turn with a thick air column gives a few kelvin, a slow turn on bare
    ground the full `sqrt(2) T`.

    `own_share` is the share `f` of the body's surface balance that is its own heat (`own_heat_share`, GEN.1969). The heat does not set with the star, so only the starlight's
    part of the balance, `1 - f`, goes up and down. The equator's balance stands between 4 times the mean at noon and nothing at night with no damping, and between
    `1 + 3 D` and `1 - D` of the mean when the damping leaves the share `D` of the swing; with the heat it stands between `1 + 3 D (1 - f)` and `1 - D (1 - f)`. The swing is
    the one of a body with no such heat times the ratio of the two distances between the fourth roots (`_excursion`): `1 - f` of it where the damping is strong (the swing
    follows the light it is driven by), `(4 - 3 f)^(1/4) - f^(1/4)` of the mean where there is none (noon takes 4 times the light and all the heat, the night keeps the
    heat), the number it always was with no heat of its own (to the last bit), and nothing for a body that is all its own heat.
    """
    omega = 2.0 * math.pi / (rotation_period_hours * 3600.0)
    column = (pressure_pa / gravity_ms2) if pressure_pa and gravity_ms2 and pressure_pa > 0.0 else 0.0
    capacity = AIR_CP_J_KG_K * column + GROUND_INERTIA * math.sqrt(1.0 / omega * 2.0)
    time_constant = capacity / (4.0 * constants.STEFAN_BOLTZMANN_CONSTANT * mean_k ** 3)
    swing = SUBSTELLAR_RATIO * mean_k / math.sqrt(1.0 + (omega * time_constant) ** 2)
    if not own_share or not swing:
        return swing
    left = swing / (SUBSTELLAR_RATIO * mean_k)        # the share of the swing the damping leaves, `D`
    return swing * _excursion(left * (1.0 - own_share)) / _excursion(left)


def daily_range(value_k, swing_k):
    """
    `(low, high)` kelvin: the coldest and hottest hour of a place whose stored temperature is `value_k` and whose day and
    night swing, peak to peak, is `swing_k`, the value exactly in the middle (GEN.795, GEN.796). The swing is a
    difference, so half of it is added to and taken from the temperature; it is never converted as a temperature.
    `None` when either is missing or the swing is 0.
    """
    if value_k is None or not swing_k:
        return None
    half = swing_k / 2.0
    return value_k - half, value_k + half


def compute(values):
    """
    The `FIELDS` of a rocky body from its column-named `values` (`habitability_world.values_from_body`, or a row):
    `surface_temperature_k`, `atmospheric_pressure_pa`, `gravity_g`, `rotation_period_hours`, `axial_tilt_deg`, `period_years` and the
    mean share of the time the star is up, `day_share_mean`, from which the angular radius of the star is worked out. Everything is
    `None` for a body without a temperature or a rotation period.
    """
    from planetgen.physics import latitude_bands, temperature_coverage       # here: they read this module's laws
    out = dict.fromkeys(FIELDS)
    bands = latitude_bands.compute(values, latitude_bands.alpha_deg_of(values))
    if not bands:
        return out
    series = temperature_coverage.series_of_values(values)
    if series is not None and math.isfinite(series.solar_days) == (bands[0].state in latitude_bands.RING_STATES):
        # the series and the bands disagree on whether the star stands still in the sky (a body that turns backwards once an orbit: the lock does not read the tilt): the bands keep their own.
        # GEN.1954: the test was the other way round (`!=`), so the series was dropped where the two agree, on every ordinary body, and read only where they disagree
        series = None
    if series is not None:       # GEN.1265: the mean and the swing of a band are read off the temperature of every place, so the bands agree with the Temperature score
        bands = [latitude_bands.with_climate(band, mean, swing) if math.isfinite(mean) else band
                 for band, (mean, swing) in zip(bands, temperature_coverage.band_climate(series))]
    for number, band in enumerate(bands, 1):
        for field in BAND_FIELDS:
            out[column(number, field)] = getattr(band, field)
    out["temp_mean_swing_k"] = sum(band.area_share * (band.swing_k or 0.0) for band in bands) / sum(band.area_share for band in bands)
    return out


def summary(values):
    """
    The regions object the API serves (`None` for a body that has none): `bands`, the seven bands from the north pole to the south pole (the day center to the night center
    for a world that turns once an orbit), each `{"name", "mean_k", "swing_k", "day_hours", "night_hours", "longest_day_days", "longest_night_days", "state"}` with the
    fields the body has, and `mean_swing_k`. Names are `latitude_bands.NAMES`, or `RING_NAMES` for a locked world.
    """
    from planetgen.physics import latitude_bands
    bands = []
    for number in range(1, BAND_COUNT + 1):
        entry = {field: values.get(column(number, field)) for field in BAND_FIELDS}
        if entry["mean_k"] is None:
            return None
        state = entry["state"]
        names = latitude_bands.RING_NAMES if state in latitude_bands.RING_STATES else latitude_bands.NAMES
        bands.append({"name": names[number - 1], **{key: value for key, value in entry.items() if value is not None}})
    return {"bands": bands, "mean_swing_k": values.get("temp_mean_swing_k")}
