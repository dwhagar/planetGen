# planetgen/physics/star_age.py

"""
GEN.1956: the age a physical law takes from a body's star, and the refusal when there is none.

Every generated planet, moon and belt carries its star's age, and a body with no star (a rogue planet) carries its own on its host
(`starless_host.StarlessHost`), so a body with no age is a fault upstream to see, not a body to guess at. Before GEN.1944 and this module
thirteen places took the age of one known system (`tuning.ROGUE_EARTH_REFERENCE_AGE_GY`, 4.5 Gyr) in silence; that constant is now the
age scale of the rogue giant's cooling law alone (`rogue_surface`), not an age any body is given.
"""


def of_star(star, needed_by, zero_is_age=False):
    """
    The age of `star`, Gyr.

    Args:
        star (object): The star (or the host of a body with no star) the age is read from; `None` has no age.
        needed_by (str): What asks, for the message.
        zero_is_age (bool): A star of age 0 is a star at its birth, and the law reads it so (the isotope record's birth gas); by default a zero age is no age, as GEN.1944 took it.

    Raises:
        ValueError: The star is `None` or has no age (a zero age is none unless `zero_is_age`).
    """
    age = getattr(star, "age", None)
    if age is None or (not age and not zero_is_age):
        raise ValueError(f"{needed_by} needs the age of its star (a body with no star carries its own age on its host)")
    return float(age)


ROCKY_ASSEMBLY_YR = 3.0e7
"""float: The time, years, a rocky body takes to finish after its star's disk is gone (GEN.2142): the last giant impacts of the terrestrial planets and the moon-forming one take tens of Myr. (stand-in, tier T4, tweak L1: the middle of the tens of Myr
the N-body assembly of terrestrial planets gives; a moon is taken as old as a rocky planet of its star until its own birth age is stored.)"""

MIN_BODY_AGE_GY = 1.0e-5
"""float: The least age, Gyr, a body is given: a body whose formation delay is longer than its star's age (a planet of a star younger than its disk) is at the start of its clock, 10 kyr. (stand-in, tier T6, tweak L0: the start of the air history's clock.)"""


def formation_delay_yr(body):
    """
    The years between a star's birth and the start of `body`'s own clock (GEN.2142, age fix A): the star's disk time (`disk_truncation.disk_time_yr`: the planets are not whole before the disk is gone) and, for a rocky body or a moon, the `ROCKY_ASSEMBLY_YR` after it. A giant
    is done when its disk is, so its delay is the disk time alone; a body with no star (a rogue planet, whose host carries its own age) has none.
    """
    star = getattr(body, "star", None)
    if star is None or not hasattr(star, "mass"):
        return 0.0
    from planetgen.physics import disk_truncation          # a late import: the disk modules read `star_age` themselves
    delay = disk_truncation.disk_time_yr(star)
    if getattr(body, "is_moon", False) or getattr(body, "body_type", None) != "g":
        delay += ROCKY_ASSEMBLY_YR
    return delay


def of_body(body, needed_by, zero_is_age=False):
    """The age of `body` on its own clock, Gyr: the age of its star (`of_star`; the same refusal for a body with no star at all) less its `formation_delay_yr`, at least `MIN_BODY_AGE_GY`."""
    age = of_star(getattr(body, "star", None), needed_by, zero_is_age)
    return max(age - formation_delay_yr(body) / 1.0e9, min(age, MIN_BODY_AGE_GY))
