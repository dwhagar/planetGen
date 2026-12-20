# planetgen/util/star_count.py

"""
The stars filter of a search (UX.239): how many stars a system holds, as the search page, the search box and `GET /api/search?stars=` write it.
The web layer reads the database only through the API, so the parser lives here, where both the API (`db.query.search`) and the page can use it.
"""

STAR_COUNT_NAMES = (("single", 1), ("binary", 2), ("trinary", 3), ("quaternary", 4), ("quintenary", 5))
"""tuple: The named star counts of the stars filter (UX.239): `(name, stars)`. `quintenary` and the digits above 5 stand for five or more stars as a
choice, see `STAR_COUNT_CHOICES`."""

STAR_COUNT_CHOICES = (("1", "Single"), ("2", "Binary"), ("3", "Trinary"), ("4", "Quaternary"), ("5+", "Quintenary and beyond"))
"""tuple: The choices the search form offers for the stars filter, `(value, label)`: exactly one to four stars, five or more."""


def parse_star_count(text):
    """
    The stars filter of a search (UX.239) as `(least, most)`, `most` `None` for "or more", or `None` for no filter (an empty `text`). `text` is a count
    (`3`: exactly three stars), a count and a plus (`3+`: three or more), or a name (`single`, `binary`, `trinary`, `quaternary` for exactly that many,
    `quintenary` for five or more, `quintenary+` likewise); the case is not significant.

    Raises:
        ValueError: Text that is none of these, or a count under 1.
    """
    word = (text or "").strip().lower()
    if not word:
        return None
    named = dict(STAR_COUNT_NAMES)
    plus = word.endswith("+")
    base = word[:-1].strip() if plus else word
    if base in named:
        count = named[base]
        return (count, None) if plus or base == "quintenary" else (count, count)
    count = _count(base)
    if count >= 1:
        return (count, None) if plus else (count, count)
    raise ValueError(f"stars must be a count such as 3, 3+ for three or more, or one of {', '.join(name for name, _ in STAR_COUNT_NAMES)}; got {text!r}")


def _count(text):
    """The whole number `text` writes, or 0 for text that writes none (OPS.337). `str.isdecimal` and not `str.isdigit`: `int` reads the decimal digits of any script and refuses the other digits ("²"),
    and it refuses text of over 4,300 digits; both raised its own words in place of the filter's."""
    if not text.isdecimal():
        return 0
    try:
        return int(text)
    except ValueError:
        return 0


def valid_text(text):
    """`text` stripped when it is a stars filter `parse_star_count` reads (a count, a count and a plus, or a name), else empty: a hand-edited URL is ignored, not an error (UX.239)."""
    text = (text or "").strip()
    try:
        parse_star_count(text)
    except ValueError:
        return ""
    return text


def star_count_label(stars):
    """The words for a stars filter `(least, most)`: `Binary`, `Quintenary and beyond`, `7 stars or more`, `6 stars`."""
    if stars is None:
        return ""
    least, most = stars
    names = {count: name.capitalize() for name, count in STAR_COUNT_NAMES}
    if most == least:
        return names[least] if least in names and least < 5 else f"{least} stars"
    if most is None:
        return "Quintenary and beyond" if least == 5 else f"{least} stars or more"
    return f"{least} to {most} stars"
