# planetgen/names/bodies.py

"""
Derived names for the stars, planets and moons inside one star system.

Only the system itself draws a generated name (and only it goes through
`names.uniqueness`'s database-wide collision handling). Everything inside
the system is named from it:

- A single star shares the system's name: `Voranthis`.
- A close pair's two stars are the system name with a letter (GEN.62):
  `Voranthis A`, `Voranthis B`, shown together as `Voranthis A / B`.
- A wide pair's two stars are two words each (GEN.62): the system name's
  first word, then the star's own word: `Voranthis Kelmoor` and
  `Voranthis Pikkita`. The second star's word is drawn from
  `names.COMPANION_STAR_NAMES` (words for small, little, daughter, son and
  child), so it sounds like a diminutive.
- A tree of more stars has path codes and a word for each branch of a wide
  split (GEN.312, `names/tree_names.py`): `Voranthis Kelmoor Aa`,
  `Voranthis Ba`.
- Planets are numbered in orbit order with roman numerals: `Voranthis I`,
  `Voranthis II`. A single star's and a close pair's planets use the
  system name. A wide pair's primary's planets use the shared first word
  (`Voranthis I`) and its secondary's planets use the secondary's own word
  (`Pikkita I`). Asteroid belts take no number here; their display number counts the belts of their star (`belt_number`). Planet names can repeat
  across systems, as town names do (Boss, 2026-10-02).
- Moons add a lowercase letter to their planet's numeral: `Voranthis IIa`,
  `Voranthis IIb`.

Since the system name is unique, every derived name is too, so planets and
moons never need a database-wide uniqueness search. `rename_prefix` keeps
those derived names in step when a system or star is renamed later.
"""

import re

from planetgen.names.wordlists import (COMPANION_STAR_NAMES, COMPANION_STAR_PREFIXES, COMPANION_STAR_SUFFIXES, STAR_NAMES,
                    STAR_PREFIXES, STAR_SUFFIXES)
from planetgen.names.wordsalad import generate_phoneme_salad_name

_ROMAN_PAIRS = (
    (1000, "M"), (900, "CM"), (500, "D"), (400, "CD"), (100, "C"), (90, "XC"),
    (50, "L"), (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I"),
)
"""tuple: `(value, numeral)` from the largest down, the subtractive pairs (900 `CM`, 4 `IV` and the like) in their places, so that
`to_roman` takes each as many times as it still fits."""


def to_roman(number):
    """`number` (a positive int) as a roman numeral, e.g. `4 -> "IV"`."""
    if number < 1:
        raise ValueError(f"roman numerals start at 1, got {number}")
    parts = []
    for value, numeral in _ROMAN_PAIRS:
        count, number = divmod(number, value)
        parts.append(numeral * count)
    return "".join(parts)


def moon_letters(index):
    """A moon's letter(s) from its 0-based orbit index: `0 -> "a"`,
    `25 -> "z"`, `26 -> "aa"`."""
    letters = ""
    index += 1
    while index:
        index, remainder = divmod(index - 1, 26)
        letters = chr(ord("a") + remainder) + letters
    return letters


COMPANION_STAR_WORD_MAX_LENGTH = 10
"""int: The longest a wide pair's second star word may be, in letters."""


def generate_star_word(exclude=(), companion=False):
    """One generated single-word name for a binary's star, distinct from
    every word in `exclude`. `companion=True` draws a wide pair's second
    star's word from the small/little/child word lists (GEN.62).
    `allow_split=False` only stops a long result being split in two; a base
    name that already has a space (STAR_NAMES' "El Nath") can still come
    through, so a draw with any whitespace is rejected too."""
    if companion:
        # Kept short, as a diminutive is.
        lists = (COMPANION_STAR_NAMES, COMPANION_STAR_PREFIXES, COMPANION_STAR_SUFFIXES)
        max_length = COMPANION_STAR_WORD_MAX_LENGTH
    else:
        lists = (STAR_NAMES, STAR_PREFIXES, STAR_SUFFIXES)
        max_length = None
    while True:
        word = generate_phoneme_salad_name(*lists, allow_split=False, max_length=max_length,
                                           syllable_fraction=0.5 if companion else 1.0)
        if word not in exclude and not any(c.isspace() for c in word):
            return word


def wide_pair_first_word(system_name):
    """The word the stars of a wide split share, and the planets of the branch that holds the primary are named for: the system name's first word (GEN.62,
    GEN.312)."""
    return system_name.split()[0]


_CODE = re.compile(r"[A-Z][a-z]?[0-9]*(\.[0-9]+)*")
"""Pattern: A path code of `names.tree_names` as the last word of a star's name: `A`, `B`, `Aa`, `Ba1`, `Aa1.2`. A branch word of more than two letters is not one."""


def close_pair_label(primary_name, secondary_name):
    """
    The two stars of a close pair named together: `Voranthis A / B` for
    `Voranthis A` and `Voranthis B`, `Voranthis Aa / Ab` for the pair a
    deeper tree names `Voranthis Aa` and `Voranthis Ab` (GEN.312), or
    `<primary> & <secondary>` for names that don't share that shape (a pair
    renamed by hand, or stored before GEN.62).
    """
    primary_base, _, primary_code = primary_name.rpartition(" ")
    secondary_base, _, secondary_code = secondary_name.rpartition(" ")
    if (primary_base and primary_base == secondary_base and primary_code != secondary_code
            and _CODE.fullmatch(primary_code) and _CODE.fullmatch(secondary_code)):
        return f"{primary_base} {primary_code} / {secondary_code}"
    return f"{primary_name} & {secondary_name}"


def name_bodies(prefix, bodies):
    """
    Names every planet in `bodies` (one star's orbit-ordered planet/belt
    list) `<prefix> <numeral>`, and each planet's moons
    `<prefix> <numeral><letter>`. Belts are skipped and don't use up a
    number.
    """
    number = 0
    for body in bodies:
        if body.body_type == "a":
            continue
        number += 1
        numeral = to_roman(number)
        body.name = f"{prefix} {numeral}"
        for index, moon in enumerate(body.moons):
            moon.name = f"{prefix} {numeral}{moon_letters(index)}"


def belt_label(number):
    """The name a belt of this number is shown with (GEN.1508: belts have no stored name)."""
    return f"Asteroid belt {number}"


def belt_number(belt, belts):
    """
    The number of `belt` (a row with `id`, `star_id`, `orbital_index`) among `belts` (the rows of its system), counted among the belts of its own star by their place out from the star,
    closest first, from 1 (GEN.1508). Only the belts that exist count, so there are no gaps, and a lone belt is 1. `orbital_index` is the belt's slot among all the star's bodies
    (planets and belts), so it only puts the belts in order and is never the number.
    """
    return 1 + sum(1 for other in belts if other.get("star_id") == belt.get("star_id") and not other.get("lagrange_point")        # a trojan region has a name of its own and takes no number (GEN.1150)
                   and (other["orbital_index"], other["id"]) < (belt["orbital_index"], belt["id"]))


def region_label(host_name, point):
    """The name of a giant's trojan region (GEN.1150): `"<host> L4 trojan region"`; it is worked out from the host's name and never stored."""
    return f"{host_name} {point} trojan region"


def rename_prefix(name, old_prefix, new_prefix):
    """
    `name` with a leading `old_prefix` swapped for `new_prefix`, or `None`
    when `name` doesn't carry it. Matches the whole name or the prefix
    followed by a space, so `Voranthis II` follows a rename of `Voranthis`
    but `Voranthisa` does not. Names someone set by hand usually don't
    start with the old prefix, so they're left alone.
    """
    if name == old_prefix:
        return new_prefix
    if name is not None and name.startswith(old_prefix + " "):
        return new_prefix + name[len(old_prefix):]
    return None
