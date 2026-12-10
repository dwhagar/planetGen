# planetgen/physics/large_tno_moons.py

"""
The mass of the moons of the large trans-Neptunian bodies (GEN.2050)
=============================================================================================================================================================================

The six trans-Neptunian objects over about 1,000 km across that have moons have them at these mass ratios to the host: Pluto 0.12, Eris 0.005 (ALMA; 0.03 at equal densities), Haumea 4.5e-3, Gonggong 1e-2, Makemake 2e-3, Quaoar
4e-4 [R5416, R5417]: a median of 5e-3 and a spread of 0.8 dex, all but Charon under 1e-2. Before GEN.2050 the generator drew them from the terrestrial law instead (a power law from 1e20 kg up to a tenth of the host: 6e-3 to 1e-1, median
4e-2), on orbits of hundreds of host radii (the measured ones are 16 to 61).

* `mass_ratio(draw)`: the moon's mass over the host's, log-normal with `tuning.LARGE_TNO_MOON_RATIO_MEDIAN` and `LARGE_TNO_MOON_RATIO_SIGMA_DEX`, cut at `tuning.LARGE_TNO_MOON_MIN_MASS_RATIO` and at a tenth (the most a host can hold,
  `tuning.MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO`) by inverting the normal distribution between the two cuts, so one uniform draw gives it. Charon's 0.12 is the one measured value over the cap and stays out.
* The moon is born at `tuning.LARGE_TNO_MOON_BIRTH_RADII_RANGE` (3 to 4) host radii, which is where a giant impact leaves it [R5416], never inside the Roche limit of its debris; the tide the generator already runs
  (`moon_history`) then carries it out, and the census checks that the orbits it ends on are the measured 16 to 61 radii.

The ratio law is fitted to six measured bodies (four of the ratios assume equal densities), tier T3, tweak level L1: rows LT4 to LT6 of `docs/design/research/gap-filling-plan.md` section 6.346.
"""

import math
from statistics import NormalDist

from planetgen import tuning
from planetgen.util.checks import finite_domain


class LargeTnoMoonError(ValueError):
    """An input the law cannot use."""


def _cuts():
    median, sigma = tuning.LARGE_TNO_MOON_RATIO_MEDIAN, tuning.LARGE_TNO_MOON_RATIO_SIGMA_DEX
    normal = NormalDist()
    low = normal.cdf((math.log10(tuning.LARGE_TNO_MOON_MIN_MASS_RATIO) - math.log10(median)) / sigma)
    high = normal.cdf((math.log10(tuning.MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO) - math.log10(median)) / sigma)
    return normal, low, high


@finite_domain()
def mass_ratio(draw):
    """The moon's mass over its host's at the uniform `draw` in [0, 1): log-normal (median `tuning.LARGE_TNO_MOON_RATIO_MEDIAN`, `LARGE_TNO_MOON_RATIO_SIGMA_DEX` decades wide) between the lightest moon and a tenth of the host."""
    if not 0.0 <= draw < 1.0:
        raise LargeTnoMoonError("the draw must be in [0, 1)")
    normal, low, high = _cuts()
    z = normal.inv_cdf(low + (high - low) * draw)
    return 10.0 ** (math.log10(tuning.LARGE_TNO_MOON_RATIO_MEDIAN) + tuning.LARGE_TNO_MOON_RATIO_SIGMA_DEX * z)
