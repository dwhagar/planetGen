# planetgen/describe/quantity.py

"""
Writes a Document's inline text and quantities as a string (docs/design/architecture/system-description.md,
section 4). A quantity goes through the site's one formatter (`util/format.format_quantity`, so
it reads the same as every page and as `static/unitladder.js`); the page formats differ only in
how a power of ten and emphasis are marked.
"""

import re

from planetgen.describe.model import DISPLAY_UNITS
from planetgen.physics import unit_registry
from planetgen.physics.quantity import Quantity
from planetgen.util import chem, ladders
from planetgen.util.format import format_number, format_quantity, scientific_text

LADDER_BY_KIND = {ladder.quantity: ladder for ladder in ladders.LADDERS}
"""dict: Each ladder family's `kind`, to its ladder."""

_SUPERSCRIPT_TO_DIGIT = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
"""dict: The table (`str.translate`) that turns the Unicode superscript minus and digits into the plain ones."""
_POWER_OF_TEN = re.compile(r"(\d+(?:\.\d+)?) × 10([⁻⁰¹²³⁴-⁹]+)")
"""re.Pattern: A number times a power of ten as the site's formatter writes it ("1.74 × 10⁶"): the number, then the exponent in superscripts."""

FORMATS = ("text", "markdown")
"""tuple: The plain-string formats an inline list is written in."""


def display_value(quantity):
    """A quantity item's number in the unit its kind is written from (`model.DISPLAY_UNITS`); `None` when it has none."""
    value, unit = quantity["value"], quantity["unit"]
    shown = DISPLAY_UNITS[quantity["kind"]]
    if value is None or unit == shown:
        return value
    return unit_registry.convert(value, unit, shown)


def quantity_text(quantity):
    """The plain text of a quantity (`{"kind", "value", "unit", ...}`), with Unicode superscripts for a power of ten."""
    kind, value = quantity["kind"], display_value(quantity)
    if kind in LADDER_BY_KIND:
        return format_quantity(LADDER_BY_KIND[kind], value, companions=quantity.get("companions", True))
    if value is None:
        return "–"
    if kind == "radius":
        return f"{scientific_text(Quantity('length', value, 'm').km)} km"
    if kind == "luminosity":
        return format_quantity(ladders.POWER, value)
    if kind == "count":
        return f"{int(value):,}"
    if kind == "ratio":
        return f"{format_number(value, '.3f')} {quantity['note']}"
    if kind == "angle":
        return f"{format_number(value, '.1f')}°"
    if kind == "density":
        return f"{format_number(value, '.3g')} kg/m³"
    raise ValueError(f"no text for quantity kind {kind!r}")


def _powers(text, fmt):
    """`text` with each power of ten as `fmt` marks it: left in Unicode superscripts for `text`, the exponent in `<sup>` for `markdown` (the HTML renderer asks for that form too)."""
    if fmt == "text":
        return text

    def replace(match):
        """One power of ten with its exponent in plain digits inside `<sup>`."""
        exponent = match.group(2).translate(_SUPERSCRIPT_TO_DIGIT)
        return f"{match.group(1)} × 10<sup>{exponent}</sup>"

    return _POWER_OF_TEN.sub(replace, text)


def inline_text(items, fmt="text"):
    """An inline list as one string in `fmt` (`FORMATS`)."""
    if fmt not in FORMATS:
        raise ValueError(f"unknown format {fmt!r} (expected one of {', '.join(FORMATS)})")
    out = []
    for item in items:
        if isinstance(item, str):
            out.append(item)
        elif "qty" in item:
            out.append(_powers(quantity_text(item["qty"]), fmt))
        elif "strong" in item:
            out.append({"text": "{}", "markdown": "**{}**"}[fmt].format(item["strong"]))
        elif "swatch" in item:
            colour = item["swatch"]
            out.append(f'{colour["word"]} ({colour["hex"]})')
        elif "chem" in item:
            # Markdown takes <sub> and <sup>; a terminal gets Unicode.
            out.append(chem.text(item["chem"]) if fmt == "text" else chem.html(item["chem"]))
        else:
            out.append(item["name"])
    return "".join(out)
