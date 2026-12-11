# planetgen/generation/phenomena/small_body_age.py

"""
The age of an interstellar comet or an asteroid field (GEN.2046)
================================================================

A body with no star has no star's age to read, and the sheet's isotope lines took 4.5 Gyr for it in silence (GEN.1956: that is one known system's age). A comet that is
interstellar left the disk of a star, and a field is what two colliding rogue planets left, so each is as old as the star it came from: its age is drawn as a rogue's parent
age is (`physics.rogue_age.draw_age`), from the galaxy's age law of the sector's population (`SystemConfig.AGE_LAW`, GEN.546), or the rogues' flat window
(`tuning.ROGUE_PLANET_AGE_RANGE_GY`) where the config carries none, and not younger than the ejection delay.

The draw is made on a stream of the body's own, keyed by what the body already is (as `physics.comet_coma.generate` keys the coma), so no other number of the run moves: the
bodies a seed makes are the same bodies, each with one more stored number.
"""

from planetgen import tuning
from planetgen.galaxy.age_law import AgeLaw
from planetgen.physics import rogue_age
from planetgen.util import draw

_FLAT_LAW = AgeLaw.uniform(tuning.ROGUE_PLANET_AGE_RANGE_GY)
"""AgeLaw: The rogues' flat window, used where the config has no age law of its own (the same law `physics.rogue_topup.DEFAULT_AGE_LAW` is)."""


def draw_age_gy(config, key):
    """
    The age of the material of an interstellar comet or a field, Gy.

    Args:
        config (SystemConfig): The config the body is made under (its `AGE_LAW`, set by a galaxy sector with its population).
        key (str): What makes the body what it is (its numbers drawn before this one), which keys its own stream.

    Returns:
        float: The age, from the age law over its window, not younger than the ejection delay (`rogue_age.EJECTION_TIME_GY`).
    """
    age_law = getattr(config, "AGE_LAW", None) or _FLAT_LAW
    return rogue_age.draw_age(age_law, draw.Stream("small-body-age:" + key).random())
