# planetgen/physics/cluster_encounters.py

"""
A deterministic encounter stream for a cluster star (GEN.2178; cluster item K2 of the multi-star plan, section 13)
===============================================================================================================

Encounters of a star in a cluster are drawn, not integrated: a Poisson process of rate `Gamma = n pi b_max^2 V` (the number density of
stars `n`, the largest impact parameter counted `b_max`, the rms relative speed `V` of the cluster then), each draw giving a perturber mass,
an impact parameter and a speed. The rate is the law `cluster_unbinding` already uses (`n sigma V` with the cross-section `sigma`
and the same `(duration, density, speed)` pieces of `history_of`), so generation and the update cannot disagree: `survival_fraction`
here is `cluster_unbinding.survival_fraction`, and the mean number of encounters the stream gives over a span is `expected_encounters`,
the integral of `Gamma` over the history.

**The stream is deterministic and order free.** Time is cut into epochs of `EPOCH_MYR` and an epoch's draws come from a stream seeded by
`(cluster id, star id, epoch index)` alone, so a span read in pieces, or in another order, or with other stars probed first, gives the same encounters.
Inside an epoch the unit-rate exponential gaps are mapped to times through the history's piecewise rate (the integrated hazard).

- `encounters(cluster_id, star_id, history, start_myr, end_myr, b_max_au)` returns the `Encounter`s in `[start, end)` in time order.
- `expected_encounters(history, b_max_au, from_myr=0.0)` is the mean count over the history.
- `perturber_mass_sol(u)` is the inverse transform of a mass function `m^-2.3` between `PERTURBER_MASS_RANGE_SOL`.

Lengths are AU (impact parameter) and pc (density in solar masses per cubic parsec), speeds km/s, times Myr.
"""

import dataclasses
import math

from planetgen.physics import cluster_unbinding
from planetgen.physics import constants
from planetgen.util import draw

EPOCH_MYR = 10.0
"""float: The length of one epoch of the stream. (stand-in, tier T6, tweak L0: long enough for many encounters, short enough that a call reads few epochs.)"""
PERTURBER_MASS_RANGE_SOL = (0.1, 8.0)
"""tuple: The perturber masses drawn, solar masses. (stand-in, tier T6, tweak L0: the hydrogen-burning limit to a massive star, a Salpeter-slope field.)"""
PERTURBER_MASS_SLOPE = 2.35
"""float: The slope of the perturber mass function `dN/dm ~ m^-slope`. (stand-in, tier T2, tweak L0: the Salpeter slope.)"""
MEAN_STAR_MASS_SOL = 0.4
"""float: The mean stellar mass of a cluster, the number density's divisor. (stand-in, tier T6, tweak L0: shared with `cluster_state.MEAN_STAR_MASS_SOL`.)"""

_PC_PER_AU = constants.AU_M / constants.PARSEC_M
_PC_PER_KMS_MYR = 1.0e3 * constants.SECONDS_PER_MYR / constants.PARSEC_M      # parsecs a Myr in one km/s, 1.0227


class ClusterEncounterError(ValueError):
    """An input the stream cannot use."""


@dataclasses.dataclass(frozen=True)
class Encounter:
    """One encounter: `time_myr` since the cluster formed, the perturber's `mass_sol`, the `b_au` impact parameter and `speed_kms` the relative speed at infinity."""

    time_myr: float
    mass_sol: float
    b_au: float
    speed_kms: float


survival_fraction = cluster_unbinding.survival_fraction
"""function: The share of planets of an orbit still bound after a history: the one law `cluster_unbinding` holds, not a copy."""


def rate_per_myr(density_msun_pc3, speed_kms, b_max_au):
    """`Gamma = n pi b_max^2 V` in encounters per Myr, `n` the stellar number density (density over `MEAN_STAR_MASS_SOL`)."""
    if density_msun_pc3 < 0.0 or speed_kms < 0.0 or not b_max_au > 0.0:
        raise ClusterEncounterError("the density and speed must not be negative and b_max must be positive")
    n = density_msun_pc3 / MEAN_STAR_MASS_SOL
    return n * math.pi * (b_max_au * _PC_PER_AU) ** 2 * speed_kms * _PC_PER_KMS_MYR


def expected_encounters(history, b_max_au, from_myr=0.0):
    """The mean number of encounters inside `b_max_au` over a history (pieces `(duration_myr, density, speed)`), counting only the part after `from_myr`."""
    now, total = 0.0, 0.0
    for duration, density, speed in history:
        start = max(now, from_myr)
        span = now + duration - start
        if span > 0.0 and density > 0.0:
            total += rate_per_myr(density, speed, b_max_au) * span
        now += duration
    return total


def perturber_mass_sol(u):
    """The perturber mass for a uniform `u` in [0, 1): the inverse transform of `m^-PERTURBER_MASS_SLOPE` over `PERTURBER_MASS_RANGE_SOL`."""
    if not 0.0 <= u < 1.0:
        raise ClusterEncounterError("u must lie in [0, 1)")
    low, high = PERTURBER_MASS_RANGE_SOL
    one = 1.0 - PERTURBER_MASS_SLOPE
    return (low ** one + u * (high ** one - low ** one)) ** (1.0 / one)


def _rate_at(history, time_myr):
    now = 0.0
    for duration, density, speed in history:
        if time_myr < now + duration:
            return density, speed
        now += duration
    return 0.0, 0.0


def _boundaries(history, start, end):
    edges, now = [start], 0.0
    for duration, _, _ in history:
        now += duration
        if start < now < end:
            edges.append(now)
    edges.append(end)
    return edges


def _epoch_encounters(cluster_id, star_id, epoch, history, b_max_au, start, end):
    stream = draw.Stream(f"{cluster_id}:{star_id}:encounters:{epoch}")
    pieces = []
    edges = _boundaries(history, start, end)
    for left, right in zip(edges, edges[1:]):
        density, speed = _rate_at(history, 0.5 * (left + right))
        pieces.append((left, right, rate_per_myr(density, speed, b_max_au) if density > 0.0 else 0.0, density, speed))
    out = []
    hazard_left = -math.log(1.0 - stream.random())
    for left, right, rate, density, speed in pieces:
        t = left
        if rate <= 0.0:
            continue
        while True:
            wait = hazard_left / rate
            if t + wait >= right:
                hazard_left -= rate * (right - t)
                break
            t += wait
            sigma = speed / math.sqrt(3.0)
            rel = math.sqrt(sum(stream.gauss(0.0, sigma) ** 2 for _ in range(3)))
            out.append(Encounter(t, perturber_mass_sol(stream.random()), b_max_au * math.sqrt(stream.random()), rel))
            hazard_left = -math.log(1.0 - stream.random())
    return out


def encounters(cluster_id, star_id, history, start_myr, end_myr, b_max_au):
    """The `Encounter`s a star meets in `[start_myr, end_myr)`, in time order; the same for any way the span is read."""
    if not b_max_au > 0.0 or end_myr < start_myr or start_myr < 0.0:
        raise ClusterEncounterError("b_max must be positive and the span ordered and not negative")
    out = []
    first, last = int(start_myr // EPOCH_MYR), int(math.ceil(end_myr / EPOCH_MYR))
    for epoch in range(first, last):
        low, high = epoch * EPOCH_MYR, (epoch + 1) * EPOCH_MYR
        for e in _epoch_encounters(cluster_id, star_id, epoch, history, b_max_au, low, high):
            if start_myr <= e.time_myr < end_myr:
                out.append(e)
    return out
