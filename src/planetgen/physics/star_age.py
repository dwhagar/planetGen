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


def of_body(body, needed_by):
    """The age of the star of `body`, Gyr (`of_star`); the same refusal for a body with no star at all."""
    return of_star(getattr(body, "star", None), needed_by)
