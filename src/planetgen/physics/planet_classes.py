# planetgen/physics/planet_classes.py

"""
Planet and moon classes as a function of the finished body (GEN.645, GEN.647, GEN.1207, docs/design/habitability/condition-based-planet-classes.md)
==============================================================================================================================================

A class says what a world is. It is an output: `classify` reads the conditions a finished planet or moon stores (its mass
and gravity, its mean surface temperature, the pressure and mixture of its air, its water, and the variation of its
starlight) and returns one letter. Generation never draws a class (GEN.646): it builds the body, then calls `classify` on it, so
every generated body's stored letter is this one; the class sweep (`src/tests/class_sweep_cli.py`) reports the shares.

Since GEN.1207 the class is the **best fit**: every class has its own positive conditions in `physics/data/planet_class_fit.json`, each is graded, and
`physics/class_fit.py` picks the class with the highest percent match (no row relies on another having said no). `classify_detail` also gives the match, the
runner-up and its match, and the digit of the class code. `physics/data/planet_classes.json` holds what a class is called and says (name, sentence, basis), the
Asteroid object type (a body under a roundness ratio of 1, which has no letter) and the quantities the conditions are written in.

Quantities (all derived here from the stored columns, named as `db.models` names them):

* `mass_earth`, `gravity_g`, `temperature_k`, `pressure_pa` (0 for no air), `ocean_fraction`, `water_mass_fraction`,
  `hydrosphere`, `flux_variation` (no class reads it since GEN.1135; the At a glance flag does), `ocean_ph` (`None` without an ocean; no class reads it, the
  pigments of life do);
* `share_o2` ... `share_so2`: a stored gas's partial pressure over the surface pressure; `o2_partial_pa`, `co2_partial_pa`: the oxygen's and carbon dioxide's own partial pressures, Pa (GEN.1321: the oxygen-water classes judge both by pressure; class F, class G and the other gases keep the share);
* `reducing_share`: the methane and hydrogen shares together.

Letters no class uses are the `RESERVE`: a letter is never retired without asking Boss, and free letters are kept for new
designations.

Use:

    classify(planet)               # "M"
    classify(row_dict)             # the same, from the stored columns of a planets or moons row
    classify_detail(planet)        # Classification("M", "t", 0.97, "O", 0.41, 0)
    describe("M")                  # the Class row: name, sentence, kind, basis
"""

import json
from types import SimpleNamespace
import os
from collections.abc import Mapping

from planetgen.physics import atmosphere, constants, elements, giant_composition, planet_type, unit_registry as units
from planetgen.util.wordlist import join_words

_kg_to_mearth = units.converter("kg", "Mearth")

DATA_FILE = os.path.join(elements.DATA_DIRECTORY, "planet_classes.json")

TERRESTRIAL = "t"
GIANT = "g"

BAND_COUNT = constants.BAND_COUNT
"""int: How many latitude bands a body stores (`regional_temperature`, `latitude_bands`)."""

GASES = tuple(atmosphere.SPECIES)
"""tuple: The gases whose partial pressure a body stores (`share_<gas>` quantities)."""


LIQUID_WORDS = {
    "sea_methane_ethane": "seas of liquid methane or ethane cover at least half a percent of the surface",
    "acid_pool": "liquid sulfuric acid lies at the ground",
    "ammonia_ocean": "the ocean's liquid holds ammonia",
    "water_envelope": "the water over the rock is one supercritical fluid with no ground, a steam-dominated air at its top, over the critical temperature of water",
    "volcanic_heat": "the interior's heat is enough to melt rock and resurface the ground",
}
"""dict: A yes-or-no condition of the liquid classes (U, Y, X) and the volcanic class (A) in plain words (GEN.1617)."""

LIQUID_CLASS_FIELDS = ("surface_liquid", "surface_liquid_fraction", "surface_liquid_2", "surface_liquid_2_fraction", "surface_liquid_acid_layer",
                 "internal_heat_flux_w_m2", "tidal_flux_w_m2")
"""tuple: The stored fields beside the water ones that `class_domains.derived` reads for the liquid and volcanism conditions of classes U, Y, A and X (GEN.1617)."""


class ClassError(ValueError):
    """A body that cannot be classified (a quantity the rules read is missing) or a rule file that is refused."""


def values_from_body(body):
    """A planet or moon (in memory) as the column-named dict `classify` reads."""
    values = {
        "body_type": getattr(body, "body_type", None),
        "envelope_mass_fraction": getattr(body, "envelope_mass_fraction", None),
        "mass_kg": getattr(body, "mass", None),
        "gravity_g": getattr(body, "gravity", None),
        "surface_temperature_k": getattr(body, "surface_temperature", None),
        "atmospheric_pressure_pa": getattr(body, "atmospheric_pressure", None),
        "hydrosphere": getattr(body, "hydrosphere", None),
        "ocean_fraction": getattr(body, "ocean_fraction", None),
        "water_mass_fraction": getattr(body, "water_mass_fraction", None),
        "flux_variation": getattr(body, "flux_variation", None),
        "ocean_ph": getattr(body, "ocean_ph", None),
        "roundness_ratio": getattr(body, "roundness_ratio", None),
        **{name: getattr(body, name, None) for name in LIFE_RECORDS},       # GEN.1752: a body with life is not an Asteroid
        "relative_humidity": getattr(body, "relative_humidity", None),
        "groundwater": getattr(body, "groundwater", None),
        "aquifer_depth_km": getattr(body, "aquifer_depth_km", None),
        "aquifer_thickness_km": getattr(body, "aquifer_thickness_km", None),
        "ice_mass_fraction": getattr(body, "ice_mass_fraction", None),
        "metal_mass_fraction": getattr(body, "metal_mass_fraction", None),      # GEN.2219: a giant's class is named by its heavy-element share, from the bulk fractions
        "rock_mass_fraction": getattr(body, "rock_mass_fraction", None),
        "envelope_z_fraction": getattr(body, "envelope_z_fraction", None),
        "surface_liquid_ammonia_wt": getattr(body, "surface_liquid_ammonia_wt", None),
    }
    for field in LIQUID_CLASS_FIELDS:         # GEN.1617: the liquids a body holds at its surface, which classes U, Y and X test, and the heat that classes A tests
        values[field] = getattr(body, field, None)
    for number in range(1, BAND_COUNT + 1):         # the seven latitude bands (GEN.1108), which the regional, day and night temperatures of a class read (GEN.1221)
        for field in ("mean_k", "swing_k"):
            values[f"band{number}_{field}"] = getattr(body, f"band{number}_{field}", None)
    values[atmosphere.GAS_FIELD] = atmosphere.gas_partials_pa(body)
    return values


def quantities(values):
    """The named quantities the rules read, from a body's stored `values` (a column-named mapping)."""
    body_type = values.get("body_type")
    if body_type not in (TERRESTRIAL, GIANT):
        raise ClassError(f"body_type {body_type!r} is neither 't' nor 'g'")
    mass_kg = values.get("mass_kg")
    if mass_kg is None:
        raise ClassError("the body has no mass")
    pressure = values.get("atmospheric_pressure_pa") or 0.0
    # GEN.1323: a rocky body under a real hydrogen-helium envelope (the transitional type, `planet_type`: a sub-Neptune) is judged by the giant classes (the rocky giant T, the ice giant I and the gas giant J, GEN.2219), which are the classes of a core under
    # an envelope; a body with a thin air of its own (under `TERRESTRIAL_MAX_ENVELOPE`) stays a rocky class
    if body_type == TERRESTRIAL and (values.get("envelope_mass_fraction") or 0.0) >= planet_type.TERRESTRIAL_MAX_ENVELOPE:
        body_type = GIANT
    found = {
        "body_type": body_type,
        "mass_earth": _kg_to_mearth(mass_kg),
        "pressure_pa": pressure,
        "gravity_g": values.get("gravity_g"),
        "temperature_k": values.get("surface_temperature_k"),
        "hydrosphere": values.get("hydrosphere") or "dry",
        "ocean_fraction": values.get("ocean_fraction") or 0.0,
        "water_mass_fraction": values.get("water_mass_fraction") or 0.0,
        "flux_variation": values.get("flux_variation") or 0.0,
        "ocean_ph": values.get("ocean_ph"),
        "roundness_ratio": values.get("roundness_ratio"),
    }
    for gas in GASES:
        partial_pa = atmosphere.partial_kpa(values, gas) * 1000.0
        found[f"share_{gas}"] = min(1.0, partial_pa / pressure) if pressure > 0.0 else 0.0
    found["reducing_share"] = found["share_ch4"] + found["share_h2"]
    found.update(_giant_composition(values))
    found["o2_partial_pa"] = atmosphere.partial_kpa(values, "o2") * 1000.0       # GEN.1321: breathable oxygen is a pressure, not a share
    found["co2_partial_pa"] = atmosphere.partial_kpa(values, "co2") * 1000.0     # GEN.1321: so is the carbon dioxide of the oxygen-water classes
    return found


def _giant_composition(values):
    """`heavy_element_fraction` and `ice_share_of_heavy` (GEN.2219, `giant_composition`) from the stored bulk fractions; both `None` for a body with no composition stored."""
    parts = [values.get(name) for name in ("metal_mass_fraction", "rock_mass_fraction", "water_mass_fraction", "ice_mass_fraction", "envelope_mass_fraction")]
    if any(part is None for part in parts):
        return {"heavy_element_fraction": None, "ice_share_of_heavy": None}
    parts.append(values.get("envelope_z_fraction"))
    return {"heavy_element_fraction": giant_composition.heavy_share(*parts), "ice_share_of_heavy": giant_composition.ice_share(*parts)}


class Class:
    """One class: a letter, its name and sentence and the body kind it covers. Its conditions are its row of `class_fit` (`class_fit.CLASSES`)."""

    __slots__ = ("letter", "name", "kind", "phrase", "sentence", "basis", "core")

    def __init__(self, row, core):
        self.letter = row["letter"]
        self.name = row["name"]
        self.kind = row["kind"]
        self.phrase = row["phrase"]
        self.sentence = row["sentence"]
        self.basis = row["basis"]
        self.core = self.letter in core


def holds(conditions, found, owner="a rule", missing=ClassError):
    """Whether every condition (`quantity` with `min`, `lt` or `equals`) holds for the named quantities in `found`.
    A quantity the body does not store raises `missing` (a rule that reads it is wrong for the body), or, with
    `missing=None`, fails the condition (the body lacks what the rule asks for, e.g. an ocean's pH on a dry world)."""
    for condition in conditions:
        name = condition["quantity"]
        value = found.get(name)
        if value is None:
            if missing is None:
                return False
            raise missing(f"{owner} reads {name!r}, which the body does not store")
        if "min" in condition and value < condition["min"]:
            return False
        if "lt" in condition and value >= condition["lt"]:
            return False
        if "equals" in condition and value != condition["equals"]:
            return False
        if "not_equals" in condition and value == condition["not_equals"]:
            return False
    return True


def _load():
    with open(DATA_FILE, encoding="utf-8") as handle:
        document = json.load(handle)
    core = tuple(document["core"])
    classes = tuple(Class(row, core) for row in document["rows"])
    letters = [c.letter for c in classes]
    if len({(c.letter, c.kind) for c in classes}) != len(letters):
        raise ClassError("a class letter is used by two rows of one kind")
    if any(len({c.name for c in classes if c.letter == letter}) != 1 for letter in letters):
        raise ClassError("the rows of one letter in the two kinds have different names")
    for row in (*classes, SimpleNamespace(letter="Asteroid", **{k: document["asteroid"][k] for k in ("phrase", "sentence")})):
        if not row.phrase[:1].islower():
            raise ClassError(f"class {row.letter}: the phrase is empty or does not start in lower case: {row.phrase!r}")
        if any(character.isdigit() for character in row.sentence):
            raise ClassError(f"class {row.letter}: the sentence holds a number typed by hand; the page lists the conditions from class_fit: {row.sentence!r}")
    if any(len({c.phrase for c in classes if c.letter == letter}) != 1 for letter in letters):
        raise ClassError("the rows of one letter in the two kinds have different phrases")
    reserve = tuple(document["reserve"])
    if set(reserve) & set(letters):
        raise ClassError("a reserved letter is also a class")
    return document, classes, reserve


DOCUMENT, CLASSES, RESERVE = _load()
"""tuple: The `Class` rows; `RESERVE` the free letters kept for new designations."""

BY_LETTER = {}
for _c in CLASSES:
    BY_LETTER.setdefault(_c.letter, _c)     # GEN.1142: class T has a giant row and a terrestrial one; the first is the letter's own
del _c
LETTERS = tuple(sorted(BY_LETTER))
CORE_LETTERS = tuple(DOCUMENT["core"])
VERSION = DOCUMENT["version"]


class AsteroidType:
    """The object type of a body under a roundness ratio of 1 (GEN.1160): not a planet class, so no letter. It can be a moon."""

    __slots__ = ("letter", "name", "kind", "phrase", "sentence", "basis", "when", "core")

    def __init__(self, row):
        self.letter = None
        self.name = row["name"]
        self.kind = row["kind"]
        self.phrase = row["phrase"]
        self.sentence = row["sentence"]
        self.basis = row["basis"]
        self.when = tuple(row["when"])
        self.core = False

    def matches(self, found):
        return found["roundness_ratio"] is not None and holds(self.when, found, owner="the Asteroid type")


ASTEROID = AsteroidType(DOCUMENT["asteroid"])
"""AsteroidType: What a terrestrial body whose roundness ratio is under 1 is. `classify_values` gives it and `classify` gives `None` for it."""


LIFE_RECORDS = ("life_stage", "life_microbial", "life_flora", "life_fauna", "life_sentient")
"""tuple: The stored fields that say a body has had life (GEN.1752): the stage its timeline reached (kept when the life later ends or falls back, GEN.1746) and the four kind scores. `life_class` alone does not
say so: a world whose star is younger than the first step of its schedule suits a class and has no life yet (`life_classes.living_class_id`, GEN.1001)."""


def has_life(values):
    """Whether a body's stored `values` record life that is or was there: a stage reached, or a kind score above 0."""
    return values.get("life_stage") is not None or any((values.get(name) or 0) > 0 for name in LIFE_RECORDS[1:])


def holds_air_liquid_or_life(values, found=None):
    """
    Whether a body (its stored `values`, a column-named mapping, and `found` its `quantities` when the caller has them) has something a class can fit besides its size: an air at or above the
    fit's gate pressure (`class_fit.GATE_PRESSURE_PA`), a liquid at its surface (the fields of `LIQUID_CLASS_FIELDS`) or life (`has_life`: the stage its timeline reached, which stays when the life ends, or a kind score). GEN.1752 (Boss, 6:11 PM EST 2026-11-15): class comes last
    even for a small or belt body, so a body under a roundness ratio of 1 is an Asteroid only while it holds none of these; one that does is classed by the fit, on its fudge edges.
    """
    from planetgen.physics import class_fit        # class_fit reads this module's quantities
    pressure = (found["pressure_pa"] if found is not None else values.get("atmospheric_pressure_pa")) or 0.0
    return bool(pressure >= class_fit.GATE_PRESSURE_PA or values.get("surface_liquid") or has_life(values))


def is_asteroid(values, found=None):
    """Whether a body's stored `values` make it an Asteroid (GEN.1160, GEN.1752): a terrestrial body under a roundness ratio of 1 that holds no air, no surface liquid and no life."""
    found = quantities(values) if found is None else found
    return found["body_type"] == TERRESTRIAL and ASTEROID.matches(found) and not holds_air_liquid_or_life(values, found)


def classify_detail(body):
    """
    The `class_fit.Classification` of a finished planet or moon (an object, or a column-named mapping of its stored values): its letter and kind, the percent
    match as a fraction, the runner-up letter and match, and the digit of the class code. A terrestrial body under a roundness ratio of 1 that holds no air, no surface liquid and no
    life is an `ASTEROID`, which has no letter, and is returned as `None` (GEN.1160); one that holds any of them is classed by the fit like any other body (GEN.1752: class comes last).
    """
    values = body if isinstance(body, Mapping) else values_from_body(body)
    found = quantities(values)
    if is_asteroid(values, found):
        return None
    from planetgen.physics import class_fit        # class_fit reads this module's quantities
    return class_fit.classify(values)


def classify_values(values):
    """The `Class` of a body's stored `values` (a column-named mapping): its best-fit class. A terrestrial body under a roundness ratio of 1 is `ASTEROID`, which has no letter."""
    detail = classify_detail(values)
    if detail is None:
        return ASTEROID
    return class_of(detail.letter, detail.kind)


def classify(body):
    """The class letter of a finished planet or moon (an object, or a column-named mapping of its stored values); `None` for an Asteroid."""
    detail = classify_detail(body)
    return None if detail is None else detail.letter


def class_of(letter, kind):
    """The `Class` row of a letter in a body kind."""
    for cls in CLASSES:
        if cls.letter == letter and cls.kind == kind:
            return cls
    raise ClassError(f"{letter!r} is not a class of kind {kind!r}")


def describe(letter):
    """The `Class` row of `letter`."""
    try:
        return BY_LETTER[letter]
    except KeyError:
        raise ClassError(f"{letter!r} is not a class letter") from None


def _number(value, percent):
    if percent:
        return f"{value * 100:.12g} percent"
    return f"{value:,.12g}"


def quantity_entry(name):
    """`(label, unit, percent)` of a class quantity as the class table names it: the words, the unit (empty for none) and whether a value is shown as a percent (a gas share)."""
    if name.startswith("share_"):
        gas = name[len("share_"):]
        entry = DOCUMENT["quantities"]["share_<gas>"]
        return entry["label"].replace("<gas>", atmosphere.species_name(gas)), "", True
    if name.startswith("phase_"):
        from planetgen.physics import phase_gate      # here, not at the top: the phase gate reads the liquid tables, which read this module (a cycle at import)
        if name[len("phase_"):] not in phase_gate.FAMILIES:
            raise KeyError(f"{name!r}: a phase quantity names one of the families {phase_gate.FAMILIES}")
        entry = DOCUMENT["quantities"]["phase_<family>"]
        return entry["label"].replace("<family>", name[len("phase_"):].replace("_", "-")), "", False
    entry = DOCUMENT["quantities"][name]
    return entry["label"], entry.get("unit", ""), entry.get("percent", False)


def condition_words(condition, measure=None):
    """
    A rule condition as plain words, e.g. `surface pressure below 10 Pa` or `oxygen share of the air at least 10 percent`.

    Args:
        condition (dict): The condition.
        measure (callable, optional): `measure(value, unit)` for a number that has a unit (`unit` is the quantity's unit as the document writes it:
            "Pa", "K", "C", "g", "Earth masses") returns the text to write in place of the number and its unit, or None to write them as usual; the web
            page gives a number that follows the visitor's unit setting (UX.295). Defaults to None.
    """
    name = condition["quantity"]
    label, unit, percent = quantity_entry(name)
    suffix = f" {unit}" if unit else ""

    def number(value):
        measured = measure(value, unit) if measure is not None and unit else None
        return measured if measured is not None else f"{_number(value, percent)}{suffix}"

    parts = []
    if "min" in condition:
        parts.append(f"{label} at least {number(condition['min'])}")
    if "lt" in condition:
        parts.append(f"{label} below {number(condition['lt'])}")
    if "equals" in condition and name.startswith("phase_") and condition["equals"] == 1.0:
        parts.append(f"the {name[len('phase_'):].replace('_', '-')} family's liquid is a liquid at the surface temperature and pressure")
    elif "equals" in condition and name in LIQUID_WORDS and condition["equals"] == 1.0:
        parts.append(LIQUID_WORDS[name])
    elif "equals" in condition and name == "groundwater_present" and condition["equals"] == 1.0:
        parts.append("liquid water under a dry surface, or a water table under the land of a world with a small sea")
    elif "equals" in condition:
        parts.append(f"{label} is {condition['equals']}")
    if "not_equals" in condition:
        parts.append(f"{label} is not {condition['not_equals']}")
    return join_words(parts)
