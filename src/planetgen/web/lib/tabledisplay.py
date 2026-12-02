# planetgen/web/lib/tabledisplay.py

"""
Computes the same "Star Data"/"Planet Data" display strings
`Star`/`Planet`/`PairHost.get_table_properties()` used to bake into
the database's now-removed `table_*`/`binary_table_*` columns (see
`schema.sql`'s "v5" header note) -- but on demand, from the raw numeric
columns (`mass_kg`, `radius_km`, `luminosity_w`, `distance_km`, ...) that
were always stored alongside them and still are. Each formatter hands its
number to the ladder of `planetgen.util.format` for that quantity (mass,
power, distance, period, body radius) and shows a dash for a value that is
no real number (TEST.53); the one figure worked out here is the Earth radii
of `format_body_radius`.

Only the radius formatters still emit HTML: `format_star_radius` and
`format_body_radius` write "coeff × 10<sup>exp</sup>" (through
`format.format_body_radius_km`, which uses `to_scientific_notation`). The
mass, luminosity, distance and period ladders write plain text.

That HTML `<sup>` form is only safe to embed where it's actually parsed as
markup. `planetgen/web/maps/systemmap.py`'s interactive map instead carries these
same formatted strings through `data-*` attributes that `static/systemmap.js`
reads back with `.textContent` (deliberately never `innerHTML`, to keep every
database-derived value safely un-executable) -- `.textContent` shows tags
literally rather than rendering them, so a raw "10<sup>7</sup>" landed on
screen as the literal text "10<sup>7</sup>" instead of a superscript 7. Any
caller feeding one of these formatters' output into a `data-*` attribute
(never a static HTML page fragment) must run it through `to_plain_text`
first.
"""

import re

from planetgen.physics.quantity import Quantity
from planetgen.util.format import (
    format_body_radius_km, format_distance_km, format_mass_kg, format_period_years, format_power_w, to_scientific_notation,
)
from planetgen.web.lib.fmt import dash_unless_finite

_SUP_HTML_RE = re.compile(r'<sup>(-?\d+)</sup>')
"""re.Pattern: The one raw-HTML form the formatters write, an exponent in `<sup>`; group 1 is the exponent with its sign."""

_SUPERSCRIPT_DIGITS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
"""dict: The `str.translate` table from a minus sign and the ten digits to their Unicode superscripts."""


def to_plain_text(formatted):
    """
    Converts one of this module's HTML-formatted strings (their one raw-HTML
    pattern, `<sup>exponent</sup>`, from `to_scientific_notation`) into a
    plain-text equivalent using real Unicode superscript digits -- for a
    caller that will hand the result to something that displays it as text
    rather than parsing it as markup (e.g. a `data-*` attribute read back via
    `.textContent`, see this module's own docstring). A no-op for a string
    that never had a `<sup>` in it.

    Args:
        formatted (str): This module's own formatter output.

    Returns:
        str: The same text with every `<sup>N</sup>` replaced by N's
             Unicode-superscript digits.
    """
    return _SUP_HTML_RE.sub(lambda m: m.group(1).translate(_SUPERSCRIPT_DIGITS), formatted)


def _dash_unless_positive(formatter):
    """`dash_unless_finite(formatter)`, and a dash for a negative value too:
    a negative mass or luminosity is no real value, and a ratio of it
    would be spelled out as a 300-digit number (TEST.53)."""
    guarded = dash_unless_finite(formatter)

    def positive(value, *args, **kwargs):
        return "\u2013" if isinstance(value, (int, float)) and value < 0 else guarded(value, *args, **kwargs)
    positive.__name__ = formatter.__name__
    positive.__doc__ = formatter.__doc__
    return positive


def format_mass(mass_kg):
    """A star's, compact remnant's, planet's or moon's mass on the mass
    ladder (UX.22): kg, lunar, Earth, Jupiter or solar masses, whichever is
    meaningful."""
    return format_mass_kg(mass_kg)


def format_luminosity(luminosity_w):
    """A star's or remnant's luminosity on the power ladder (UX.22): W to EW,
    then solar luminosities."""
    return format_power_w(luminosity_w)


def format_star_radius(radius_km):
    """A planet, moon or star radius: always km in scientific notation
    (Boss, 2026-09-30), unlike every other distance on the site."""
    return format_body_radius_km(radius_km)


def format_period(period_years):
    """An orbital period, in years, on the shared period ladder
    (`planetgen.util.format.format_period_years`, UX.14)."""
    return format_period_years(period_years)


def format_body_distance(distance_km):
    """
    A planet's distance from its star or a moon's from its planet, through
    the distance ladder (`format.format_distance_m`): km under 1 AU, then AU,
    and so on up. Moons and planets follow the same ladder.

    Args:
        distance_km (float): `planets`/`moons`.`distance_km`.

    Returns:
        str: The formatted distance.
    """
    return format_distance_km(distance_km)


def _times_reference(ratio):
    """A body's size or mass as a multiple of Earth's or Jupiter's: plain
    digits from 0.001 to a million, scientific notation outside that."""
    if ratio >= 1e6:
        return to_scientific_notation(ratio, 2)
    if ratio >= 100:
        return f"{ratio:,.0f}"
    if ratio >= 1:
        return f"{ratio:.2f}"
    if ratio >= 0.001:
        return f"{ratio:.3g}"
    return to_scientific_notation(ratio, 2)


def format_body_radius(radius_km):
    """A planet's or moon's radius (MAP.92): km in scientific notation like
    every body radius, then in Earth radii."""
    ratio = Quantity("length", radius_km, "km").Rearth
    return f"{format_body_radius_km(radius_km)} ({_times_reference(ratio)} Earth radii)"


# TEST.53: `None`, NaN, an infinity or a number past float range shows a
# dash, never "nan km" or a traceback.
format_mass = _dash_unless_positive(format_mass)
format_luminosity = _dash_unless_positive(format_luminosity)
format_star_radius = dash_unless_finite(format_star_radius)
format_period = dash_unless_finite(format_period)
format_body_distance = dash_unless_finite(format_body_distance)
format_body_radius = _dash_unless_positive(format_body_radius)
