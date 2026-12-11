# planetgen/generation/condition_request.py

"""
A request for a planet is a list of conditions, never a class letter (GEN.688)
==============================================================================

What a system file's slot, the command line, the admin page and a sample ask of one planet is a list of conditions on the finished body, the same shape the class table
(`planet_class_fit.json`) writes its rows in: `{"quantity": "mass_earth", "min": 1.0}`, with one of `min` (at least), `lt` (below) or `equals`. The body is judged after it is
built (`meets`, on the quantities `class_fit.found_of` reads), so the class letter the body came out with is never an input, and no class is aimed at.

The request only raises the odds (`util.request_odds`, GEN.1130): a planet drawn as it would be without the request stands when it meets the conditions, and otherwise one
time in `tuning.REQUEST_ODDS`, else it is drawn again, up to `tuning.REQUEST_MAX_PLANET_ATTEMPTS` draws for the place (`StarSystem.build_planet`). A system the request did
not reach says so in `StarSystem.unmet_requirements`.

A person who thinks in letters has `conditions_of_class`: the conditions of one row of the class table (its kind and air gate and its `when` list), as the same list, so a
letter is a way to type conditions and never travels in a request. Text is read by `parse`, the one parser the command line and the forms share.
"""

import re

from planetgen import tuning
from planetgen.physics import class_fit, planet_classes

OPERATORS = (("min", ">="), ("lt", "<"), ("equals", "="))
"""tuple: The three tests a condition may make, with the symbol each is typed with."""

_TEXT = re.compile(r"^\s*([a-z][a-z0-9_]*)\s*(>=|<|=)\s*(.+?)\s*$")
"""re.Pattern: One typed condition (`parse`): a quantity name (lowercase letters, digits and underscores, starting with a
letter), then `>=`, `<` or `=`, then the value; spaces around each part are allowed."""


class ConditionError(ValueError):
    """A request for conditions that is refused, in words a person can act on."""


def conditions_of_class(letter, kind=None):
    """
    The conditions of class `letter` as a request: its body kind, its air gate (a terrestrial class holds with an air at or above `class_fit.GATE_PRESSURE_PA` or without one;
    class X holds with or without) and every condition of its row in the class table. A letter with a giant row and a terrestrial one (T) takes the letter's own kind unless `kind` is given.
    """
    letter = str(letter).upper()
    rows = [cls for cls in class_fit.CLASSES if cls.letter == letter]
    if not rows:
        raise ConditionError(f"{letter!r} is not a planet class; the classes are {''.join(class_fit.LETTERS)}")
    if kind is None:
        kind = planet_classes.BY_LETTER[letter].kind
    chosen = [cls for cls in rows if cls.kind == kind]
    if not chosen:
        raise ConditionError(f"class {letter} has no row of kind {kind!r}")
    cls = chosen[0]
    conditions = [{"quantity": "body_type", "equals": cls.kind}]
    if cls.air is True:
        conditions.append({"quantity": "pressure_pa", "min": class_fit.GATE_PRESSURE_PA})
    elif cls.air is False:
        conditions.append({"quantity": "pressure_pa", "lt": class_fit.GATE_PRESSURE_PA})
    conditions.extend(dict(condition) for condition in cls.when)
    return tuple(conditions)


def _one(condition):
    """`condition` checked and as a clean dict, or `ConditionError`."""
    if not isinstance(condition, dict):
        raise ConditionError(f"a condition is a quantity with min, lt or equals, not {condition!r}")
    tests = [key for key in condition if key != "quantity"]
    if "quantity" not in condition or len(tests) != 1 or tests[0] not in dict(OPERATORS):
        raise ConditionError(f"condition {condition!r} is not one quantity with one of min, lt or equals")
    quantity = condition["quantity"]
    try:
        planet_classes.quantity_entry(quantity)
    except (AttributeError, KeyError, TypeError):      # a quantity that is not text (a number, a list) is not one either (GEN.2055)
        raise ConditionError(f"{quantity!r} is not a quantity a request can name; they are the ones the class table reads (mass_earth, gravity_g, temperature_k, pressure_pa, "
                             "ocean_fraction, share_o2, o2_partial_pa, hydrosphere ...)") from None
    value = condition[tests[0]]
    if tests[0] != "equals" and (isinstance(value, bool) or not isinstance(value, (int, float))):
        raise ConditionError(f"condition {condition!r}: {tests[0]} needs a number")
    return {"quantity": quantity, tests[0]: value}


def checked(conditions):
    """A request's `conditions` (a list or tuple of condition dicts) as a tuple of clean dicts; `ConditionError` when empty or any condition is wrong."""
    if isinstance(conditions, (str, bytes)) or not isinstance(conditions, (list, tuple)) or not conditions:
        raise ConditionError("conditions is a list of {quantity, min | lt | equals} entries, and it names at least one")
    return tuple(_one(condition) for condition in conditions)


def parse(text):
    """
    The conditions a typed request names: one or more of `quantity>=number`, `quantity<number` and `quantity=value`, separated by commas or semicolons (`mass_earth>=1,
    mass_earth<10`; `hydrosphere=surface ocean`). A number with a trailing percent sign is that share of one. `ConditionError` names the part it could not read.
    """
    conditions = []
    for part in re.split(r"[;,]", text or ""):
        if not part.strip():
            continue
        found = _TEXT.match(part)
        if not found:
            raise ConditionError(f"cannot read {part.strip()!r}: write a quantity, then >=, < or = and a value, as in pressure_pa>=50000")
        quantity, symbol, raw = found.groups()
        key = next(key for key, written in OPERATORS if written == symbol)
        percent = raw.endswith("%")
        try:
            value = float(raw[:-1] if percent else raw) / (100.0 if percent else 1.0)
        except ValueError:
            if key != "equals" or percent:
                raise ConditionError(f"cannot read {part.strip()!r}: {symbol} needs a number") from None
            value = raw
        conditions.append({"quantity": quantity, key: value})
    return checked(conditions)


def slot_conditions(slot):
    """
    The conditions a system file's slot asks for, as a tuple (empty when it asks for none). A slot names its conditions as a list of condition dicts or as the text `parse`
    reads; a slot that still names a class letter (`planet_class`) is refused in words that point at the new key. `ValueError` for anything else wrong.
    """
    if not isinstance(slot, dict):
        return ()
    if "planet_class" in slot:
        raise ConditionError('a slot no longer names a class letter ("planet_class"): write "conditions" instead, a list of {quantity, min | lt | equals} entries or text such as '
                             '"mass_earth>=1, mass_earth<10"; the conditions of a class are `condition_request.conditions_of_class(letter)` and `--class LETTER` on the command line')
    conditions = slot.get("conditions")
    if conditions is None:
        return ()
    return parse(conditions) if isinstance(conditions, str) else checked(conditions)


def meets(body, conditions):
    """Whether the finished planet or moon `body` meets every one of `conditions`. A quantity the body does not store fails the request."""
    return planet_classes.holds(conditions, class_fit.found_of(body), missing=None)


def words(conditions):
    """The conditions as plain words, joined with ``and``, for the report of a request."""
    return " and ".join(planet_classes.condition_words(condition) for condition in conditions)


def request_text(conditions):
    """The conditions in the form `parse` reads, so a request typed on a form or the command line can be shown again as it was typed."""
    symbols = dict(OPERATORS)
    return ", ".join(f"{condition['quantity']}{symbols[next(k for k in condition if k != 'quantity')]}{next(v for k, v in condition.items() if k != 'quantity')}"
                     for condition in conditions)
