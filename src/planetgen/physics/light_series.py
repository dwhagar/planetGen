# planetgen/physics/light_series.py

"""
The light series library (GEN.2172; orbit item L1 of the multi-star plan)
========================================================================

The available light of a body over a stage of its orbit or a sampled path, as a series with durations, in one pure module. Today the
swing of the light is one number (`insolation.flux_variation`, peak to peak over the mean) and carries no duration: a swing of a week
and of a thousand years score the same. This module returns what the climate and the life clock need to tell them apart.

- `kepler_distances(a_au, e, samples)` gives a body's distance from its star at `samples` equal steps of time over one period (equal
  steps of mean anomaly, through `kepler.true_anomaly_and_distance_elliptical`), the sampled path of one star.
- `flux_series(luminosities_w, distance_series_au)` is the total flux in W/m^2 at each sample from every source: `sum(L_i / (4 pi d_i^2))`.
- `Series` holds the samples and `statistics(series, thresholds)` returns the minimum, the time-mean and the maximum of the total, the
  share of the mean each source supplies, and for each named threshold the fraction of time above it and below it. `flux_variation` is
  derived from the series (peak to peak over the mean, capped at 1 like `insolation`).
- `orbit_statistics(luminosity_w, a_au, e, thresholds)` is the same for one star and one Kepler orbit: a lone star gives the mean
  `L / (4 pi a^2 sqrt(1 - e^2))`, the maximum `L / (4 pi (a (1 - e))^2)` and the minimum at apoapsis, the values `orbit_elements`
  holds.
- `companion_orbit_series(host_luminosity_w, planet_a_au, planet_e, companion_luminosity_w, companion_a_au, companion_e, samples)` is the
  light of a planet of one star of a wide pair over the companion's orbit: the host's term steady (and swinging with the planet's own
  orbit), the companion's from its separation, which is the planet-companion distance to the order of the planet's axis over the
  separation (the planet's offset is not carried); it reproduces `insolation.companion_swing`.
- `pass_flux_w_m2(luminosity_w, closest_au)` is the closed-form flux at the closest point of a pass.
- `shadow_record(orbit_radius_km, parent_radius_km, inclination_deg, orbit_period_hours, samples)` is the moon's record behind its
  planet by geometry (`daylight.shadow_share_at`): the shadow share through the year, its mean (the same as `daylight.parent_shadow_share`),
  the longest single dark span in hours (`daylight.longest_eclipse_hours`) and the share of the year with eclipse seasons.

Lengths are AU unless a name says km; luminosities are watts. A non-positive luminosity, distance or sample count raises `LightSeriesError`.
"""

import dataclasses
import math

from planetgen.physics import constants
from planetgen.physics import daylight
from planetgen.physics import kepler

SOLAR_CONSTANT_W_M2 = constants.SOLAR_LUMINOSITY / (4.0 * math.pi * constants.AU_M ** 2)
"""float: The flux of the Sun at 1 AU, W/m^2 (derived: the solar luminosity over the sphere of 1 AU)."""


class LightSeriesError(ValueError):
    """An input the series cannot take."""


@dataclasses.dataclass(frozen=True)
class Series:
    """`fluxes` the total at each sample, `shares` the per-source fluxes by sample (each a tuple of the same length as `fluxes`); the samples are equally spaced in time over one cycle."""

    fluxes: tuple
    shares: tuple


@dataclasses.dataclass(frozen=True)
class Statistics:
    """The minimum, mean and maximum total flux (W/m^2), each source's share of the mean, and `time_above[name]`, `time_below[name]` the fractions of the cycle over and under each named threshold."""

    minimum: float
    mean: float
    maximum: float
    source_shares: tuple
    time_above: dict
    time_below: dict

    @property
    def flux_variation(self):
        """The peak-to-peak swing over the mean, capped at 1 (the largest swing `insolation.flux_variation` holds)."""
        if self.mean <= 0.0:
            return 0.0
        return min((self.maximum - self.minimum) / self.mean, 1.0)


def _positive(**values):
    for name, value in values.items():
        if not math.isfinite(value) or not value > 0.0:
            raise LightSeriesError(f"{name} must be a positive finite number, got {value!r}")


def kepler_distances(a_au, e, samples):
    """A body's distance from its star, AU, at `samples` equal steps of time over one period."""
    _positive(a_au=a_au)
    if not math.isfinite(e) or not 0.0 <= e < 1.0 or int(samples) < 2:
        raise LightSeriesError("e must lie in [0, 1) and samples must be at least 2")
    out = []
    for k in range(int(samples)):
        _, distance = kepler.true_anomaly_and_distance_elliptical(2.0 * math.pi * (k + 0.5) / samples, e, a_au)
        out.append(distance)
    return tuple(out)


def flux_series(luminosities_w, distance_series_au):
    """The `Series` of sources of `luminosities_w`, each with its samples of distance in AU (all the same length)."""
    if len(luminosities_w) != len(distance_series_au) or not luminosities_w:
        raise LightSeriesError("one distance series per source")
    length = len(distance_series_au[0])
    if any(len(s) != length for s in distance_series_au) or length < 2:
        raise LightSeriesError("every source needs the same number of samples, at least 2")
    shares = []
    for luminosity, distances in zip(luminosities_w, distance_series_au):
        _positive(luminosity=luminosity)
        shares.append(tuple(luminosity / (4.0 * math.pi * (d * constants.AU_M) ** 2) for d in (_checked(d) for d in distances)))
    totals = tuple(sum(column) for column in zip(*shares))
    return Series(totals, tuple(shares))


def _checked(distance):
    _positive(distance_au=distance)
    return distance


def statistics(series, thresholds=None):
    """The `Statistics` of a series. `thresholds` is a dict of name to W/m^2; each gets the fractions of time above and below."""
    n = len(series.fluxes)
    mean = sum(series.fluxes) / n
    thresholds = thresholds or {}
    above = {name: sum(1 for f in series.fluxes if f > value) / n for name, value in thresholds.items()}
    below = {name: sum(1 for f in series.fluxes if f < value) / n for name, value in thresholds.items()}
    source_shares = tuple((sum(s) / n) / mean if mean > 0.0 else 0.0 for s in series.shares)
    return Statistics(min(series.fluxes), mean, max(series.fluxes), source_shares, above, below)


def orbit_statistics(luminosity_w, a_au, e, thresholds=None, samples=720):
    """The statistics of one star and one Kepler orbit."""
    _positive(luminosity_w=luminosity_w)
    return statistics(flux_series((luminosity_w,), (kepler_distances(a_au, e, samples),)), thresholds)


def companion_orbit_series(host_luminosity_w, planet_a_au, planet_e, companion_luminosity_w, companion_a_au, companion_e, samples=720):
    """
    The `Series` of a planet's light over the companion's orbit: the host's term at the planet's own distance (steady over the companion's
    cycle, its mean over the planet's orbit) and the companion's at its separation from the host. The planet's offset from the host is not
    carried (it is small beside the separation of a wide pair); the host's swing is the mean, so this series holds the companion's swing.
    """
    _positive(host_luminosity_w=host_luminosity_w, companion_luminosity_w=companion_luminosity_w)
    host = tuple(planet_a_au * (1.0 - planet_e ** 2) ** 0.25 for _ in range(int(samples)))
    return flux_series((host_luminosity_w, companion_luminosity_w), (host, kepler_distances(companion_a_au, companion_e, samples)))


def pass_flux_w_m2(luminosity_w, closest_au):
    """The flux at the closest point of a pass, `L / (4 pi d^2)`, W/m^2."""
    _positive(luminosity_w=luminosity_w, closest_au=closest_au)
    return luminosity_w / (4.0 * math.pi * (closest_au * constants.AU_M) ** 2)


def shadow_record(orbit_radius_km, parent_radius_km, inclination_deg, orbit_period_hours, samples=360):
    """
    A moon's shadow behind its planet through a circular year: `{"share_by_season": tuple, "mean_share": float, "longest_dark_hours":
    float, "eclipse_season_share": float}`. The star stands `asin(sin(i) |sin(lambda)|)` from the moon's orbit plane at year longitude
    `lambda`; `daylight.shadow_share_at` gives the share of one orbit hidden then.
    """
    _positive(orbit_radius_km=orbit_radius_km, parent_radius_km=parent_radius_km, orbit_period_hours=orbit_period_hours)
    if int(samples) < 2:
        raise LightSeriesError("samples must be at least 2")
    sin_incl = math.sin(math.radians(inclination_deg))
    shares = []
    for k in range(int(samples)):
        longitude = 2.0 * math.pi * (k + 0.5) / samples
        beta = math.degrees(math.asin(abs(sin_incl * math.sin(longitude))))
        shares.append(daylight.shadow_share_at(orbit_radius_km, parent_radius_km, beta))
    return {"share_by_season": tuple(shares), "mean_share": sum(shares) / len(shares),
            "longest_dark_hours": daylight.longest_eclipse_hours(orbit_radius_km, parent_radius_km, orbit_period_hours),
            "eclipse_season_share": sum(1 for s in shares if s > 0.0) / len(shares)}
