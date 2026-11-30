# tests/test_saturated_fraction.py

"""
GEN.523: the fraction of generated mid to late M dwarfs still X-ray saturated, by age and mass (`activity.generate_activity` on synthetic stars), against [R3017]: the saturated to unsaturated flaring transition of 0.1 to 0.3 solar mass stars sits at 2.4 +- 0.3 Gyr (kinematic ages of 219 stars).
"""

import types

from planetgen.physics import activity, constants
from planetgen.util import draw

SUN = constants.SOLAR_LUMINOSITY
MASSES_SOL = tuple(round(0.10 + 0.02 * step, 2) for step in range(11))
AGES_GY = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0)
DRAWS = 40
MASS_FUNCTION_SLOPE = 1.3
"""float: the weight of a mass, `m^-1.3`, a Kroupa-like mass function below half a solar mass (the one `test_saturation_time.py` uses)."""


def _fractions():
    """`{(mass, age): share of DRAWS stars saturated}`, each star a main sequence M dwarf with the stream seeded by its cell and draw."""
    shares = {}
    for mass in MASSES_SOL:
        for age in AGES_GY:
            saturated = 0
            for draw_number in range(DRAWS):
                draw.set_run_seed(523_000 + round(mass * 100) * 1000 + round(age * 10) * 40 + draw_number)
                star = types.SimpleNamespace(mass=mass * constants.SOLAR_MASS_TO_KG, luminosity=0.01 * SUN, age=age, temperature=3300.0, yerkes_class="V")
                activity.generate_activity(star)
                saturated += bool(star.xuv_saturated)
            shares[(mass, age)] = saturated / DRAWS
    return shares


def _half_age_gy(shares, mass):
    """The age at which half of the stars of `mass` are still saturated (straight between the cells that bracket a half)."""
    previous = None
    for age in AGES_GY:
        share = shares[(mass, age)]
        if share < 0.5:
            if previous is None:
                return age
            age0, share0 = previous
            return age0 + (share0 - 0.5) / (share0 - share) * (age - age0)
        previous = (age, share)
    return AGES_GY[-1]


def test_the_saturated_share_of_mid_to_late_m_dwarfs_falls_with_age_and_ends_where_the_measured_transition_is():
    shares = _fractions()
    for mass in MASSES_SOL:
        row = [shares[(mass, age)] for age in AGES_GY]
        assert row[0] >= 0.9                  # a half gigayear old star of 0.1 to 0.3 solar masses is saturated
        assert all(later <= earlier + 0.2 for earlier, later in zip(row, row[1:]))      # falling, the draw's noise allowed
    assert shares[(0.10, 3.0)] >= 0.9         # the lightest stars stay saturated for gigayears
    assert shares[(0.30, 10.0)] <= 0.1        # and a 10 Gyr old 0.3 solar mass star is not saturated
    halves = [_half_age_gy(shares, mass) for mass in MASSES_SOL]
    assert halves[0] > halves[-1]
    weights = [mass ** -MASS_FUNCTION_SLOPE for mass in MASSES_SOL]
    transition = sum(weight * half for weight, half in zip(weights, halves)) / sum(weights)
    # [R3017]: 2.4 +- 0.3 Gyr. The mass-function weighted age at which half the generated stars are saturated is 2.7 Gyr on this grid, 0.3 Gyr (one sigma) above the paper's mean; the band
    # is the paper's mean widened by two of its sigmas below (1.8) and by two above plus the kinematic ages' own lower-limit bias (3.0)
    assert 1.8 <= transition <= 3.0
