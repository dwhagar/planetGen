# planetgen/generation/phenomena/registry.py

"""
The phenomena registry (GEN.250): one row per kind of object the generator
makes, in one place. A kind used to be spelled out in five places (the
sector roll list, the scatter list, the density table, the object ID codes
and the class pages); each of those now reads its list from here, and
`tests/test_phenomena_registry.py` checks that every other place that names a kind
(the database tables, the insert functions, the class pages, the scatter
table's constraint) agrees with it. Adding a kind is one row, a builder and
a test.

This module holds data only and imports nothing from the package, so the
ID codec, the tuning tables and the generators can all import it.

Columns (`Kind`):
    kind: The kind's spelling everywhere (the density key, the scatter
        row's `kind`, the object ID kind).
    family: `star`, `compact-remnant`, `nebula`, `small-body` or
        `nucleus`.
    status: `built` (every row today; a kind that is only designed is
        added by the item that builds it).
    rate: The key of the kind's density in
        `tuning.PHENOMENON_DENSITY_PC3` (the number stays there, with its
        sources), or `None` for a kind with no per-star rate.
    gate: What decides whether a cell can hold the kind today:
        `stellar density` (the cell's star count scales the rate),
        `nebula field` (the seeded cloud field), `hot stars` (grows around
        a sector's own hot stars), `young stars` (follows the young
        population and its arm contrast; used by the classes in
        `SCATTER_CLASS_GATES`) or `none`.
    mode: How the kind comes about: `scatter` (a row placed after the
        plan), `fill` (made when a sector is filled), `field` (derived from
        a seed), `flag` (an attribute of an ordinary system) or
        `component` (made by its parent).
    scatter_pass: For a `scatter` kind, which pass places it:
        `band-density` (the per-band Poisson walk of
        `phenomenon_scatter`), `bright-star` (the bright-star scatter),
        `wanderer` (hypervelocity stars) or `nucleus` (the one nucleus
        row); else `None`.
    sector_roll: `True` when `generate_sector_phenomena` rolls the kind
        for a sector that was not pre-scattered (draw order is registry
        order).
    rate_source: For a `sector_roll` kind, where its mean per star comes from (GEN.1663): `tuning` (its `rate` key
        in `tuning.PHENOMENON_DENSITY_PC3`, times the sector profile's factor) or `remnant density` (the
        metallicity-dependent share of the massive stars, `galaxy.remnant_density`); `None` for a kind not rolled.
    aged_by_population: `True` for a kind whose age follows the population the sector's fill gives it (GEN.553):
        it is made with `FillContext.apply_population`.
    builder: A `module:attr` path to what makes the kind. Every
        `sector_roll` builder takes `(config, galactic_center_dist_ly)`.
    host: The kind's host class (a name in `generation/phenomena/hosts.py`): what can accompany and orbit it (GEN.552), or `None`
        for a kind that holds nothing (a nebula, a comet, a quasar).
    carries: Kinds the object holds inside it, by registry kind.
    page_class: The slug of the class page (`web/lib/classref`), or `None`.
    marker: The map marker (MAP.132 builds these), or `None`.
    phenomenon_type: The `--type` value / table type the kind is saved as
        (`tuning.PHENOMENON_TYPE_CHOICES`), or `None` for a kind that is not
        a stored phenomenon.
    evidence_note: Where the rate and the rules come from.
"""

import importlib
from dataclasses import dataclass


MODES = ("scatter", "fill", "field", "flag", "component")
"""tuple: The valid `Kind.mode` values."""

SCATTER_PASSES = ("band-density", "bright-star", "wanderer", "nucleus")
"""tuple: The valid `Kind.scatter_pass` values."""

FAMILIES = ("star", "compact-remnant", "nebula", "small-body", "nucleus")
"""tuple: The valid `Kind.family` values."""

GATES = ("stellar density", "nebula field", "hot stars", "young stars", "none")
"""tuple: The valid `Kind.gate` values."""

COLUMNS = ("kind", "family", "status", "rate", "gate", "mode", "scatter_pass", "sector_roll", "builder",
           "host", "carries", "page_class", "marker", "phenomenon_type", "evidence_note", "rate_source",
           "aged_by_population")
"""tuple: Every column of a row, in order; the completeness test reads it."""

RATE_SOURCES = ("tuning", "remnant density")
"""tuple: The valid `Kind.rate_source` values of a `sector_roll` kind."""


@dataclass(frozen=True)
class Kind:
    """One row of the registry (see the module docstring for the columns)."""
    kind: str
    family: str
    status: str
    rate: str | None
    gate: str
    mode: str
    scatter_pass: str | None
    sector_roll: bool
    builder: str | None
    host: str | None
    carries: tuple
    page_class: str | None
    marker: str | None
    phenomenon_type: str | None
    evidence_note: str
    rate_source: str | None = None
    aged_by_population: bool = False


# The module part of the `builder` paths below: `_P` for the builders of `generation/phenomena/builders.py`, `_S` for the functions
# of the sector run (`run_sector.py`) that place or flag a kind themselves.
_P = "planetgen.generation.phenomena.builders:"
_S = "planetgen.generation.run_sector:"

KINDS = (
    Kind("star-system", "star", "built", None, "stellar density", "fill", None, False,
         "planetgen.generation.system:StarSystem", "star-like", (), None, None, None,
         "The ordinary system every star gets; docs/design/systems/phenomena-catalogue-and-fill.md 4.1."),
    Kind("bright-star", "star", "built", None, "stellar density", "scatter", "bright-star", False,
         _S + "_add_preplaced_systems", "star-like", (), None, None, None,
         "The bright and massive stars placed by the bright-star scatter (bright_stars.py)."),
    Kind("black-hole", "compact-remnant", "built", None, "stellar density", "scatter", "band-density",
         True, _P + "build_black_hole", "remnant", (), "black-hole", None, "black-hole",
         "About 1e8 in the Galaxy; the metallicity-dependent share of the massive stars (galaxy.remnant_density).",
         rate_source="remnant density", aged_by_population=True),
    Kind("neutron-star", "compact-remnant", "built", "neutron-star", "stellar density", "scatter", "band-density",
         True, _P + "build_neutron_star", "remnant", (), None, None, "neutron-star",
         "About 1e9 in the Galaxy; tuning.PHENOMENON_DENSITY_PC3.", rate_source="remnant density", aged_by_population=True),
    Kind("black-hole-core", "compact-remnant", "built", None, "none", "component", None, False,
         None, None, (), None, None, None,
         "The collapsed core of a core-collapse supernova remnant (a name of its own)."),
    Kind("neutron-star-core", "compact-remnant", "built", None, "none", "component", None, False,
         None, None, (), None, None, None,
         "The collapsed core of a core-collapse supernova remnant (a name of its own)."),
    Kind("nebula", "nebula", "built", None, "hot stars", "fill", None, False,
         _P + "build_nebula", None, (), "nebula", None, "nebula",
         "Emission and reflection nebulae grow around a sector's own hot stars (add_star_hosted_nebulae)."),
    Kind("planetary-nebula", "nebula", "built", "planetary-nebula", "stellar density", "scatter", "band-density",
         True, _P + "build_planetary_nebula", "star-like", ("star-system",), None, None, "nebula",
         "About 20,000 in the Galaxy [R1460]; built around its own white dwarf.", rate_source="tuning"),
    Kind("molecular-cloud", "nebula", "built", "molecular-cloud", "nebula field", "field", None, True,
         _P + "build_molecular_cloud", None, (), None, None, "nebula",
         "Giant molecular clouds [R2320], from the seeded nebula field.", rate_source="tuning"),
    Kind("supernova-remnant", "nebula", "built", "supernova-remnant", "stellar density", "scatter", "band-density",
         True, _P + "build_supernova_remnant", None, ("neutron-star-core", "black-hole-core"), "supernova-remnant", None, "supernova-remnant",
         "About 3,000 in the Galaxy [R1675]; a core-collapse remnant may hold a compact core.", rate_source="tuning"),
    Kind("rogue-planet", "small-body", "built", None, "none", "component", None, False,
         None, "planet", (), "rogue-planet", None, "rogue-planet",
         "Made by the system that threw it out (ejection_events and rogue_yield) and saved where it landed; no rate of its own."),
    Kind("brown-dwarf", "small-body", "built", "brown-dwarf", "stellar density", "fill", None, True,
         _P + "build_brown_dwarf", "brown-dwarf", (), None, None, "rogue-planet",
         "0.025 to 0.035 per pc^3 [R2374]; saved as a `rogue_planets` row of the brown-dwarf bin.",
         rate_source="tuning", aged_by_population=True),
    Kind("comet", "small-body", "built", "comet", "stellar density", "fill", None, True,
         _P + "build_comet", "small-body", (), "comet", None, "comet",
         "Notable interstellar comets kept as rows, a design rate.", rate_source="tuning"),
    Kind("asteroid-field", "small-body", "built", "asteroid-field", "none", "fill", None, True,
         _P + "build_asteroid_field", "small-body", (), "asteroid-field", None, "asteroid-field",
         "The rate of the one source a sector rolls, a collision of two rogue planets (about 7e-21 standing per pc^3, `collision_field`); the other physical sources are not rolled (a belt unbound by a supernova is hosted by its remnant, the Rogues top-up adds its own). A field spreads at the speed of its pieces and retires past a light year (`field_dispersal`); a hand-made one is given a speed and an age.", rate_source="tuning"),
    Kind("quasar", "nucleus", "built", None, "none", "scatter", "nucleus", False,
         _P + "build_quasar", None, (), None, None, "quasar",
         "One per galaxy, at the nucleus, with QUASAR_ACTIVE_NUCLEUS_CHANCE."),
    Kind("runaway-star", "star", "built", "runaway-star", "stellar density", "flag", None, False,
         _S + "flag_fast_stars", "star-like", (), None, None, None,
         "Stars above 30 km/s, 1 to 2% [R4310]; a flag on an ordinary system."),
    Kind("hypervelocity-star", "star", "built", "hypervelocity-star", "stellar density", "scatter", "wanderer",
         False, _S + "_add_hypervelocity_star", "star-like", (), None, None, None,
         "Stars above 500 km/s ejected by the central black hole [R0556]; an ordinary young system at fill."),
)
"""tuple: The registry, one `Kind` per kind, in the order the generators draw
them: the sector roll order and the `--type` order are this order."""

BY_KIND = {row.kind: row for row in KINDS}
"""dict: `kind` -> its row."""

SCATTER_CLASS_GATES = {("neutron-star", "magnetar"): "young stars"}
"""dict: `(kind, subtype)` of a scatter class that is placed by a gate other than its kind's (GEN.278): the magnetars,
a class of `neutron-star`, follow the young population. A class not listed takes its kind's gate."""


def scatter_class_gate(kind, subtype):
    """The gate (one of `GATES`) that places the scatter class `(kind, subtype)`."""
    return SCATTER_CLASS_GATES.get((kind, subtype)) or BY_KIND[kind].gate


def rows(**match):
    """The rows whose columns equal every keyword in `match`, in registry order."""
    return tuple(row for row in KINDS if all(getattr(row, column) == value for column, value in match.items()))


def kinds(**match):
    """The `kind` of each row `rows(**match)` returns."""
    return tuple(row.kind for row in rows(**match))


def phenomenon_types():
    """The stored phenomenon types (`tuning.PHENOMENON_TYPE_CHOICES`) in registry order."""
    return tuple(dict.fromkeys(row.phenomenon_type for row in KINDS if row.phenomenon_type))


def rated_kinds():
    """The kinds with a density in `tuning.PHENOMENON_DENSITY_PC3`, in registry order."""
    return tuple(row.rate for row in KINDS if row.rate)


def resolve(path):
    """The object a `module:attr` path names (a builder), imported on demand."""
    module, _, attr = path.partition(":")
    return getattr(importlib.import_module(module), attr)
