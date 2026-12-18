# planetgen/physics/latitude_bands.py

"""
The climate of a body in seven bands (GEN.1108; Boss, 4:52 and 4:53 PM EDT 2026-10-30)
=======================================================================================

Every body says how much day and night it has, and how hot and cold, at various places from the equator. The places are seven bands of latitude of equal width
(`BAND_WIDTH_DEG`, 90 over 3.5): the equator band (12.9 degrees each side of the equator), and three bands on each side of it, the last of them taking its pole. This
module is a pure function of the stored columns (no draws, no epoch); `regional_temperature` stores them (GEN.1108).

For a body that turns on its own, each band holds, from a circular orbit round a star of angular radius `alpha`:

* **The hours of day and night** in a solar day: the share of one turn the upper limb of the star is up at the band's latitudes (`daylight.day_share_at`), averaged over
  the year and over the band's surface, times the solar day. A band inside the polar circle averages the long summer day and the long winter night over the year.
* **The longest unbroken day and the longest unbroken night** of the year, in days, at the band's poleward edge (GEN.1260): the longest stretch the upper limb of the star stays
  above (or below) the horizon without a break, from a search that steps the star through the year and the turns of the planet (`longest_spells`) for every body alike, from its
  own spin, orbit, tilt, star size and solar day. Earth's pole: 184 days of day and 181 of night (refraction would add a few days of day); Nitrikin III turns in 27.9 days round a
  28.5-day orbit, its solar day is 14.1 days, and its equator has a day of about half of that. When the stretch is longer than the solar day the sun does not set or rise through
  it, a polar day or night, and the band is `polar day and night`.
* **The temperature** as `regional_temperature` works it out (the annual-mean insolation of the band, the fourth-root law, the air carrying heat poleward), the **day and the night
  temperature** (the mean plus and minus half the day and night swing, which falls with the cosine of the latitude), and the **state** word: `day and night`, `polar day and
  night` (the band has a day or a night of a day or more at its pole side), `non-rotating` (the solar day is the year).

A world that turns once an orbit has no latitude day: its seven bands are rings round the point under the star, the same width, from the day side to the night side. Their
states are `permanent day side`, `terminator band` (the ring that holds the line between them) and `permanent night side`; the temperatures follow the cosine of the angle
from the substellar point, shared by the air and the sea (`regional_temperature.locked_transport_share`, [R2434] and [R5406], GEN.2038). A ring no light reaches and no air warms is as warm as the body's own heat
keeps it (GEN.1969, GEN.1950: `mean f^(1/4)` with `f` the heat's share of the balance, where a floor of 20 K stood in for that heat before it was stored), and no band is under
the cosmic background.

Limits. The orbit is circular, so a north band and its south twin are equal (the bands stay separate for the eccentric orbit the model will gain). The star is a disk without
refraction. The day and night swing is the damped-oscillator estimate of `regional_temperature` for the equator times the cosine of the band's latitude.
"""

import math
from dataclasses import dataclass, replace

import numpy as np

from planetgen.physics import constants, daylight, regional_temperature as rt, ring_darkening, sky_suns, surface_cycle

BAND_COUNT = constants.BAND_COUNT
BAND_WIDTH_DEG = 90.0 / 3.5
"""float: The width of each band in latitude, degrees: the equator band is this wide centered on the equator and each of the three on a side is this wide. [Stand-in 6.123 LB1, tier T9, tweak L0.]"""

NAMES = ("north_polar", "north_middle", "north_tropic", "equator", "south_tropic", "south_middle", "south_polar")
"""tuple: The bands from the north pole to the south pole."""

RING_NAMES = ("day_center", "day_middle", "day_edge", "terminator", "night_edge", "night_middle", "night_center")
"""tuple: The rings of a world that turns once an orbit, from the point under the star to the point away from it."""

CYCLE = "day and night"
POLAR = "polar day and night"
NON_ROTATING = "non-rotating"
DAY_SIDE, TERMINATOR, NIGHT_SIDE = "permanent day side", "terminator band", "permanent night side"

RING_STATES = (DAY_SIDE, TERMINATOR, NIGHT_SIDE)
"""tuple: The states of a world's rings, which tell a ring from a latitude band."""

_STEPS = 12
"""int: The latitudes sampled across a band."""

_SHADOW_SEASONS = 12
"""int: The points of the year the ring's shadow is averaged over (GEN.1055, R8: the shade is smooth in the season)."""

_SHADOW_LONGITUDES = 24
"""int: The longitudes that sample a turn of the planet for the shade at one latitude and season."""


@dataclass(frozen=True)
class Band:
    """One band: its place (degrees of latitude from the north edge to the south edge, or for a locked world's ring the angle from the point under the star), its share
    of the surface and its climate. A field is `None` where the band has none (a locked world's rings have no hours)."""

    name: str
    from_deg: float
    to_deg: float
    area_share: float
    mean_k: float | None
    day_k: float | None
    night_k: float | None
    swing_k: float | None
    day_hours: float | None
    night_hours: float | None
    longest_day_days: float | None
    longest_night_days: float | None
    state: str | None


def with_climate(band, mean_k, swing_k):
    """`band` with the mean temperature `mean_k` and the day and night swing `swing_k` (kelvin of difference) read off the temperature of every place of the world
    (`temperature_coverage.band_climate`, GEN.1265); the hottest and coldest hour of the band are the mean plus and minus half the swing, as they were."""
    return replace(band, mean_k=mean_k, day_k=mean_k + swing_k / 2.0, night_k=mean_k - swing_k / 2.0, swing_k=swing_k)


def edges():
    """The latitude edges, north to south: `[90, 64.3, 38.6, 12.9, -12.9, -38.6, -64.3, -90]`."""
    half = BAND_WIDTH_DEG / 2.0
    return [90.0, 90.0 - BAND_WIDTH_DEG, 90.0 - 2.0 * BAND_WIDTH_DEG, half, -half, -(half + BAND_WIDTH_DEG), -(half + 2.0 * BAND_WIDTH_DEG), -90.0]


def _bounds():
    e = edges()
    return [(e[i], e[i + 1]) for i in range(BAND_COUNT)]


def _area_share(high, low):
    return (math.sin(math.radians(high)) - math.sin(math.radians(low))) / 2.0


def _latitudes(high, low):
    return low + (np.arange(_STEPS) + 0.5) / _STEPS * (high - low)


def _weights(latitudes):
    return np.cos(np.radians(latitudes))


def _mean_cosine(high, low):
    """The area-weighted mean cosine of the latitude over a band: the day and night swing of a band over the equator band's goes as this (see `regional_temperature`)."""
    weight = _weights(_latitudes(high, low))
    return float(np.sum(weight * weight) / np.sum(weight))


_SAMPLES_PER_DAY = 240
"""int: The time steps of one solar day when the search can afford them, so a day's rise and set are found to 1/240 of a solar day (6 minutes of an Earth day)."""

_MIN_SAMPLES_PER_DAY = 8
"""int: Fewer steps than this to a solar day cannot follow the turn of the planet, and a step then takes the star's average over the whole days it holds (see `longest_spells`)."""

_MAX_STEPS = 20000
"""int: The most time steps the search takes for one latitude, shared by the turn phases (see `_PHASES`), which keeps the search to a few milliseconds."""

_PHASES = 16
"""int: How many starting angles of the planet's turn the search tries when the steps allow it. A body whose year is a few solar days has a turn that slips against the year by a
fraction of a turn each orbit, so the longest stretch it ever shows is the best over the phases of that slip, which sixteen starting angles sample to a sixteenth of a turn."""

_MEAN_SAMPLES_PER_DAY = 24
"""int: The time steps of one solar day in the search for the mean day and night of a band (the longest stretches use `_SAMPLES_PER_DAY`)."""

_MEAN_STEPS = 1200
"""int: The most time steps the search for the mean day and night takes at each of a band's latitudes."""

_MEAN_PHASES = 4
"""int: The starting angles of the turn the search for the mean day and night averages over when the steps allow it."""


@dataclass(frozen=True)
class Spells:
    """What `spells` found at each latitude it was asked about, days: the longest unbroken day and night of the year, and the mean length of a day and of a night (the time the
    star is up, or down, over the number of separate stretches it is). `step` is the time step the search took, days."""

    longest_day: np.ndarray
    longest_night: np.ndarray
    mean_day: np.ndarray
    mean_night: np.ndarray
    step: float


def _runs(flags):
    """For a boolean array, along the last axis: the longest run of `True` (steps), the number of whole runs, and the steps those whole runs hold. A run that touches either end of
    the array is cut by it (the year need not hold a whole number of solar days, so the end is not where the start continues), and counts for the longest run but not for the whole
    runs; when no run is whole (the pole of a slow spinner: half a year up, half down) the cut ones are all there is and count."""
    size = flags.shape[-1]
    index = np.arange(size)
    last_false = np.maximum.accumulate(np.where(flags, -1, index), axis=-1)
    longest = np.where(flags, index - last_false, 0).max(axis=-1)
    lead = np.where(flags[..., 0], np.argmax(~flags, axis=-1), 0)
    trail = np.where(flags[..., -1], np.argmax(~flags[..., ::-1], axis=-1), 0)
    runs = flags[..., 0].astype(int) + (flags[..., 1:] & ~flags[..., :-1]).sum(axis=-1)
    whole = runs - flags[..., 0].astype(int) - flags[..., -1].astype(int)
    steps = flags.sum(axis=-1) - lead - trail
    uncut = whole > 0
    return longest, np.where(uncut, whole, runs), np.where(uncut, steps, flags.sum(axis=-1))


def spells(latitudes_deg, tilt_deg, alpha, orbital_hours, solar_day_hours, samples_per_day=_SAMPLES_PER_DAY, max_steps=_MAX_STEPS, phases=_PHASES):
    """
    The longest unbroken day and night of the year and the mean day and night at each of the latitudes, a `Spells` (GEN.1260).

    One search for every body, from its own year, solar day, tilt and star: the star is stepped through the longer of the year and the solar day (the geometry is
    `surface_cycle.cosine_zenith`, GEN.1262: the declination from the tilt and the point of the year, the hour angle from the solar day), and the runs of steps with the upper limb of the star (`alpha` its angular radius, radians) above the horizon, and
    below it, are read off; the year starts at an equinox, so the longest stretches (centered on a solstice) are not cut by its ends. The step is a `samples_per_day`-th of a solar
    day when that fits in `max_steps` (at most a 360th of the year when the day is the longer), and up to `phases` starting angles of the turn share what is left of the steps: a
    year of a few solar days slips its turn against the year, and the longest stretch the body shows over the years is the best phase, the mean the average of them.
    A year of very many solar days outruns the steps. When the steps are fewer than `_MIN_SAMPLES_PER_DAY` to a solar day the search no longer follows the turn: the declination
    is taken as fixed through a step, and the step is a whole day (the share of a turn the star is up, `day_share_at`, is 1), a whole night (0) or a mixed one that holds
    step / solar day days of `share * solar_day` (and nights of the rest). A star that never crosses the horizon gives the whole span as its one stretch, a lower bound.
    """
    latitude = np.radians(np.atleast_1d(np.asarray(latitudes_deg, dtype=float)))
    orbital_days = orbital_hours / 24.0
    solar_days = (solar_day_hours or orbital_hours) / 24.0
    span = max(orbital_days, solar_days)
    wanted = int(math.ceil(span / min(solar_days / samples_per_day, orbital_days / 360.0)))
    phases = max(1, min(phases, max_steps // max(wanted, 1)))
    count = max(min(wanted, max_steps // phases), 360)
    step = span / count
    time = (np.arange(count) + 0.5) * step
    sine_lat, cosine_lat = np.sin(latitude)[:, None, None], np.cos(latitude)[:, None, None]
    if step * _MIN_SAMPLES_PER_DAY <= solar_days:
        up = surface_cycle.cosine_zenith(latitudes_deg, 360.0 * np.arange(phases) / phases, time, orbital_days, solar_days, tilt_deg) > -math.sin(alpha)
        longest_day, day_runs, day_steps = _runs(up)
        longest_night, night_runs, night_steps = _runs(~up)
        return Spells(longest_day.max(axis=1) * step, longest_night.max(axis=1) * step,
                      day_steps.sum(axis=1) * step / np.maximum(day_runs.sum(axis=1), 1), night_steps.sum(axis=1) * step / np.maximum(night_runs.sum(axis=1), 1), step)
    declination = surface_cycle.declination_rad(time, orbital_days, tilt_deg)
    numerator = -math.sin(alpha) - sine_lat[:, :, 0] * np.sin(declination)[None, :]
    denominator = cosine_lat[:, :, 0] * np.cos(declination)[None, :]
    ratio = np.divide(numerator, denominator, out=np.where(numerator < 0.0, -2.0, 2.0), where=denominator > 1.0e-12)
    share = np.arccos(np.clip(ratio, -1.0, 1.0)) / math.pi
    whole_day, whole_night = share >= 1.0 - 1.0e-9, share <= 1.0e-9
    mixed = ~(whole_day | whole_night)
    long_day, day_runs, _ = _runs(whole_day)
    long_night, night_runs, _ = _runs(whole_night)
    days = day_runs + (mixed.sum(axis=1) * step / solar_days)
    nights = night_runs + (mixed.sum(axis=1) * step / solar_days)
    return Spells(np.maximum(long_day * step, np.where(mixed, share, 0.0).max(axis=1) * solar_days),
                  np.maximum(long_night * step, np.where(mixed, 1.0 - share, 0.0).max(axis=1) * solar_days),
                  share.sum(axis=1) * step / np.maximum(days, 1.0e-9) * (days > 0), (1.0 - share).sum(axis=1) * step / np.maximum(nights, 1.0e-9) * (nights > 0), step)


def _band_insolation(tilt_deg, suns=()):
    """Each band's annual-mean insolation over the planet's mean, area-weighted over its latitudes (a sphere averages 1)."""
    tilt = math.radians(min(max(tilt_deg or 0.0, 0.0), 180.0))
    out = []
    for high, low in _bounds():
        latitudes = np.radians(_latitudes(high, low))
        weight = np.cos(latitudes)
        out.append(float(4.0 * np.sum(weight * rt._annual_insolation(np.abs(latitudes), tilt, suns)) / np.sum(weight)))
    return out


def ring_shade(values, tilt_deg):
    """
    The share of the sunlight a ringed planet's seven bands keep, as a list from the north band to the south band, or `None` for a body with no ring that shades (GEN.1055, R8).

    The ring lies in the equatorial plane from `ring_inner_km` to `ring_outer_km` with the mean optical depth `ring_optical_depth`, and the planet's `radius_km` turns the edges
    into radii. In each season, the Sun stands at declination `d` with `sin d = sin(tilt) sin(year angle)`; `ring_darkening.shadow_transmission` gives the daily light left at a
    latitude. A band keeps the sum, over its latitudes (by area) and over the year, of the day's insolation times the light left, over the sum of the insolation: the shade
    weighs most where and when the Sun gives most. A world with no tilt sees the ring edge on all year and keeps everything. A world that turns once an orbit has no latitude day,
    and its ring lies along the line to the star, so it is left out (`compute` does not ask).
    """
    inner_km, outer_km = values.get("ring_inner_km"), values.get("ring_outer_km")
    depth, radius_km = values.get("ring_optical_depth"), values.get("radius_km")
    if not (inner_km and outer_km and depth and radius_km) or depth <= 0.0 or radius_km <= 0.0 or outer_km < inner_km:
        return None
    sin_tilt = math.sin(math.radians(daylight.folded_tilt_deg(tilt_deg or 0.0)))
    if sin_tilt < 1.0e-9:
        return None
    inner, outer = inner_km / radius_km, outer_km / radius_km
    declinations = [math.degrees(math.asin(sin_tilt * math.sin(2.0 * math.pi * (k + 0.5) / _SHADOW_SEASONS))) for k in range(_SHADOW_SEASONS)]
    kept = []
    for high, low in _bounds():
        latitudes = _latitudes(high, low)
        weights = _weights(latitudes)
        total = through = 0.0
        for latitude, weight in zip(latitudes, weights):
            for declination in declinations:
                insolation = weight * float(rt._daily_insolation(math.radians(latitude), math.radians(declination)))
                if insolation <= 0.0:
                    continue
                total += insolation
                through += insolation * ring_darkening.shadow_transmission(latitude, declination, inner, outer, depth, _SHADOW_LONGITUDES)
        kept.append(float(through / total) if total > 0.0 else 1.0)
    return kept


def _ring_insolation():
    """Each ring's mean insolation over the planet's mean for a world locked to its star: a ring `i` of the angle `theta` from the point under the star gets `max(cos theta, 0)`."""
    out = []
    for i in range(BAND_COUNT):
        low, high = i * BAND_WIDTH_DEG, (i + 1) * BAND_WIDTH_DEG
        theta = np.radians(low + (np.arange(_STEPS) + 0.5) / _STEPS * (high - low))
        weight = np.sin(theta)
        out.append(float(4.0 * np.sum(weight * np.maximum(np.cos(theta), 0.0)) / np.sum(weight)))
    return out


def _ring_state(i):
    center = (i + 0.5) * BAND_WIDTH_DEG
    if center < 90.0 - BAND_WIDTH_DEG / 2.0:
        return DAY_SIDE
    if center > 90.0 + BAND_WIDTH_DEG / 2.0:
        return NIGHT_SIDE
    return TERMINATOR


def _temperatures(insolation, areas, mean, share, own=0.0):
    """
    The bands' `insolation` (any one unit, by `areas`) turned into band temperatures. Each band radiates what it takes in, `mean (I / <I>)^(1/4)` with `<I>` the area mean of the
    insolation; each is then pulled toward the stored temperature `mean` by the air's `share`, and the whole is scaled so the bands together still radiate what the body does at
    its stored temperature: the area mean of their fourth powers is `mean^4` (GEN.1931). The stored temperature is the one the body radiates at, so the plain mean of the bands lies
    under it by what the hot and cold bands cost. (The bands were scaled until their plain mean was the stored temperature before, which put the day center of an airless world
    that keeps one face to its star at 2.2 times its stored temperature, where its star can make it 1.4 times.)

    `own` is the share of the body's surface balance that is its own heat (`regional_temperature.own_heat_share`, GEN.1969). The heat comes up everywhere alike, and only the
    rest of the balance is spread by the light and carried by the air. So the heat is added as heat: a band that would radiate `p` of the mean balance with no such heat
    (`p = I / <I>` on a world with no air) radiates `own + (1 - own) p` of it, and the bands together radiate what they did. (The whole temperature was spread by the light
    before: once GEN.1932 had put the heat in the temperature, a body 222 au from a white dwarf that its own heat keeps at 20.9 K was stored with poles at 19.1 K and an
    equator at 21.8 K, where its star, 27 millionths of its balance, can move no place by a thousandth of a kelvin.) With `own` 0 the bands are the ones they always were,
    to the last bit. The heat is added after the air's share, not before it: the pull toward the mean works on temperatures, and a fourth root taken first would turn a
    heat of two parts in ten thousand of the balance into three kelvin on a night side the air already keeps at 250 K, where that heat can warm it by a hundredth.

    No band is colder than the cosmic background (GEN.1950). A band no light reaches and no air warms (the night rings of an airless world that keeps one face to its star)
    radiates the body's own heat alone, `mean own^(1/4)`: the 20 K that held such a ring before stood in for that heat.
    """
    total = sum(areas)
    light = sum(area * max(value, 0.0) for area, value in zip(areas, insolation)) / total
    pulled = [mean + (mean * (max(value, 0.0) / light) ** 0.25 - mean) * (1.0 - share) for value in insolation]
    together = (sum(area * temperature ** 4 for area, temperature in zip(areas, pulled)) / total) ** 0.25
    out = [temperature * mean / together for temperature in pulled]
    if own:
        out = [mean * (own + (1.0 - own) * (temperature / mean) ** 4) ** 0.25 for temperature in out]
    return [max(temperature, constants.COSMIC_BACKGROUND_TEMPERATURE_K) for temperature in out]


def alpha_deg_of(values):
    """The angular radius of the star as the body sees it, degrees, from the stored mean share of the time the star is up (`daylight.mean_day_share`: `(1 + sin alpha) / 2`); 0 for none."""
    share = values.get("day_share_mean")
    if share is None:
        return 0.0
    return math.degrees(math.asin(min(max(2.0 * share - 1.0, 0.0), 1.0)))


def compute(values, alpha_deg=0.0):
    """
    The seven `Band`s from north to south (rings from the day side to the night side for a world that turns once an orbit) for a rocky body from its column-named `values`:
    `surface_temperature_k`, `atmospheric_pressure_pa`, `gravity_g`, `rotation_period_hours`, `axial_tilt_deg` and the year of its star (`regional_temperature.star_year_hours`:
    `period_years`, or for a moon its planet's year from `solar_day_hours` and `days_per_year`), and the angular radius of the star as it sees it, `alpha_deg` (0 for a point
    star); `greenhouse_factor` and `climate_heat_flux_w_m2` give the share of its temperature that is its own heat's work, which no band or hour takes more of than another
    (GEN.1969). `[]` for a body without a temperature or a rotation period.
    """
    mean = values.get("surface_temperature_k")
    rotation = values.get("rotation_period_hours")
    if not mean or mean <= 0.0 or not rotation or rotation <= 0.0:
        return []
    if values.get("starless") or values.get("day_share_mean") == 0.0:
        return []           # GEN.1496: no star is ever up (a rogue planet, or the moon of one), so there is no sun for a band to follow
    pressure = values.get("atmospheric_pressure_pa") or 0.0
    gravity = (values.get("gravity_g") or 0.0) * constants.EARTH_GRAVITY
    orbital_hours = rt.star_year_hours(values)             # GEN.1966: the year of the star, which for a moon is its planet's and not its own orbit of the planet
    tilt = values.get("axial_tilt_deg") or 0.0
    alpha = math.radians(alpha_deg or 0.0)
    column = rt.column_in_earths(pressure, gravity)
    locked = rt.star_stands_still(values)
    share = rt.locked_share_of_values(values) if locked else rt.transport_share(column)       # GEN.2038: a locked world's share is [R2434]'s, with the sea's [R5406]
    own = rt.own_heat_share(values)             # GEN.1969: the body's own heat is in its stored temperature (GEN.1932) and has no pattern; only the rest follows the star
    areas = [_area_share(high, low) for high, low in _bounds()]
    bands = []
    if locked:
        areas = [(math.cos(math.radians(i * BAND_WIDTH_DEG)) - math.cos(math.radians((i + 1) * BAND_WIDTH_DEG))) / 2.0 for i in range(BAND_COUNT)]
        insolation = _ring_insolation()
        temperatures = _temperatures(insolation, areas, mean, share, own=own)
        for i, (high, low) in enumerate(_bounds()):
            bands.append(Band(RING_NAMES[i], i * BAND_WIDTH_DEG, (i + 1) * BAND_WIDTH_DEG, areas[i], temperatures[i], None, None, 0.0, None, None, None, None, _ring_state(i)))
        return bands
    solar_day = daylight.solar_day_hours(rotation, orbital_hours, tilt <= 90.0) if orbital_hours else None
    insolation = _band_insolation(tilt, sky_suns.decode(values.get("sky_suns")))
    shade = ring_shade(values, tilt)
    if shade:
        insolation = [i * k for i, k in zip(insolation, shade)]       # GEN.1055 R8: the ring takes sunlight off the bands behind it; the world's mean stays what it was solved to be
    temperatures = _temperatures(insolation, areas, mean, share, own=own)
    equator_swing = rt.swing_k(mean, pressure, gravity, rotation, own) * (1.0 - share)
    cosines = [_mean_cosine(high, low) for high, low in _bounds()]
    equator_cosine = cosines[BAND_COUNT // 2]
    longest = means = None
    if orbital_hours:
        longest = spells([max(abs(high), abs(low)) for high, low in _bounds()], tilt, alpha, orbital_hours, solar_day)
        if solar_day:
            grid = [_latitudes(high, low) for high, low in _bounds()]
            means = spells(np.concatenate(grid), tilt, alpha, orbital_hours, solar_day, _MEAN_SAMPLES_PER_DAY, _MEAN_STEPS, _MEAN_PHASES)
    for i, (high, low) in enumerate(_bounds()):
        swing = equator_swing * cosines[i] / equator_cosine
        day_days, night_days, resolution = (float(longest.longest_day[i]), float(longest.longest_night[i]), longest.step) if orbital_hours else (0.0, 0.0, 0.0)
        day_hours = night_hours = None
        if means is not None:
            weights = _weights(_latitudes(high, low))
            window = slice(i * _STEPS, (i + 1) * _STEPS)
            day_hours = float(np.sum(weights * means.mean_day[window]) / np.sum(weights)) * 24.0       # the mean length of a day and of a night, GEN.1260
            night_hours = float(np.sum(weights * means.mean_night[window]) / np.sum(weights)) * 24.0
        state = NON_ROTATING if solar_day and orbital_hours and abs(solar_day - orbital_hours) <= 0.01 * orbital_hours else (
            POLAR if max(day_days, night_days) > (solar_day or orbital_hours or 0.0) / 24.0 + 2.0 * resolution else CYCLE)
        bands.append(Band(NAMES[i], high, low, areas[i], temperatures[i], temperatures[i] + swing / 2.0, temperatures[i] - swing / 2.0, swing,
                          day_hours, night_hours, day_days if orbital_hours else None, night_days if orbital_hours else None, state))
    return bands
