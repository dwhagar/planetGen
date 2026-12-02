# planetgen/web/population_pages.py

"""
The population pages (POP.1 to POP.4), read from the population API
(`api/population.py`, schema v44):

- `/species`: every species, a data table (UX.41) that sorts and filters
  by spacefaring and era.
- `/species/<id>`: one species: its homeworld, body plan, era and polity.
- `/polities`: every polity, a data table that sorts and filters by
  government and era.
- `/polities/<id>`: one polity and the systems it owns (a data table,
  nearest its capital first).

The lists answer before a population pass has made species (or, for
the polity list, polities) with an empty page that says so (UX.133); the
one-species and one-polity pages are a 404 until then, and the header has
no Species section (`helpers.population_status`).
"""

from flask import abort, request
from markupsafe import Markup

from planetgen.physics.quantity import Quantity
from planetgen.util import chem
from planetgen.web.lib import apiclient
from planetgen.web.lib.fmt import format_number
from planetgen.web.lib.datatable import Column, Facet, Result, Table

from . import bp, tables
from .helpers import crumb, db_name, page_url, population_status, render_page


def _label(value):
    """`"technological_civilization"` -> `"Technological civilization"`."""
    return str(value).replace("_", " ").capitalize() if value else ""


def format_years(years):
    """A civilization's age in words: `"about 340 years"`, `"about 1.20 × 10⁴
    years"`, `"about 3.4 million years"`; `""` when unknown."""
    if years is None:
        return ""
    age = Quantity("duration", years, "yr")
    if years >= 1e9:
        return f"about {age.Gyr:.1f} billion years"
    if years >= 1e6:
        return f"about {age.Myr:.1f} million years"
    rounded = round(years, -2) if years >= 1000 else round(years, -1)
    return f"about {format_number(rounded)} years"


def format_ly(value):
    """A distance in light-years to one decimal (`"12.3 ly"`); `""` when unknown."""
    return f"{format_number(value, ',.1f')} ly" if value is not None else ""


def _require(kind):
    """404 unless population data of `kind` (`"species"`/`"polities"`)
    exists."""
    if not population_status().get(kind):
        abort(404)


NOT_RUN_NOTES = {
    "species": "The population pass has not run on this galaxy yet, so it has no species.",
    "polities": "The population pass has not run on this galaxy yet, so it has no polities.",
}
"""dict: The line an empty list page shows, by kind (UX.133)."""

NO_POLITIES_NOTE = "No species in this galaxy has founded a polity."
"""str: The line the empty polity list shows once the galaxy has species and none of them has founded a polity."""

NO_SPECIES_NOTES = {
    "species": "The population pass has run on this galaxy and made no species.",
    "polities": "The population pass has run on this galaxy and made no species, so it has no polities.",
}
"""dict: The line an empty list page shows once the pass has run (its stored watermark, `status["generated"]`) and made no species (UX.323)."""


def _empty_note(kind, status):
    """What an empty `kind` list page says: the population pass has not run, or it made none of this kind."""
    if kind == "polities" and status.get("species"):
        return NO_POLITIES_NOTE
    if status.get("generated"):
        return NO_SPECIES_NOTES[kind]
    return NOT_RUN_NOTES[kind]


def _system_url(system_id):
    """The page of a system; `None` for no system."""
    return page_url("system", system_id=system_id) if system_id is not None else None


TECH_DOMAIN_NAMES = (
    ("energy", "Energy"), ("materials", "Materials"), ("information", "Information"), ("medical", "Medical"),
    ("propulsion", "Propulsion"), ("defense", "Defense"),
)
"""tuple: The six tech domains in `tuning.TECH_DOMAINS` order, with the label each shows under."""


def _tech_text(item):
    """The tech level with its band name (`"3.40 Industrial"`), or `None` before the level is drawn."""
    if item.get("tech_level") is None:
        return None
    return f"{item['tech_level']:.2f} {item['tech_band']}"


def _species_row(item):
    """One species of the API as the pages show it: its name and page, homeworld, system, era (for a species with no era, the
    stage of its most advanced life), tech level, whether it is spacefaring, and its polity."""
    return {
        "name": item["name"],
        "url": page_url("species_page", species_id=item["id"]),
        "homeworld": item.get("homeworld_name"),
        "system": item.get("system_name"),
        "system_url": _system_url(item.get("star_system_id")),
        "era": _label(item.get("era")) or _label(item.get("life_stage")),
        "tech": _tech_text(item),
        "spacefaring": item.get("spacefaring"),
        "polity": item.get("polity_name"),
        "polity_url": page_url("polity_page", polity_id=item["polity_id"]) if item.get("polity_id") else None,
    }


def _link_cell(text, href):
    """A table cell of `text`, a link when there is an `href`."""
    return {"text": text, "href": href} if href else {"text": text}


def _species_cells(item):
    """The cells of one species, in the order of `SPECIES_TABLE`'s columns; a dash for an era, a tech level or a polity it lacks."""
    row = _species_row(item)
    return [
        _link_cell(row["name"], row["url"]),
        {"text": row["homeworld"] or ""},
        _link_cell(row["system"] or "", row["system_url"]),
        {"text": row["era"] or "\u2013"},
        {"text": row["tech"] or "\u2013"},
        {"text": "Yes" if row["spacefaring"] else "No"},
        _link_cell(row["polity"], row["polity_url"]) if row["polity"] else {"text": "\u2013"},
    ]


_SPACEFARING_LABELS = {"yes": "Spacefaring", "no": "Not spacefaring"}
"""dict[str, str]: The two choices of the Spacefaring filter menu, with the label of each."""


def _one_flag(values):
    """The API's `spacefaring` flag for `yes`/`no` menu choices: one choice filters, none or both don't."""
    chosen = {value for value in values if value in _SPACEFARING_LABELS}
    return None if len(chosen) != 1 else chosen == {"yes"}


def _options(options, labels=None):
    """The API's facet options as a filter menu's: `{value, label, count}`, the label from `labels`, else the value in words."""
    return [{"value": option["value"], "label": (labels or {}).get(option["value"]) or _label(option["value"]),
             "count": option["count"]} for option in options]


def _species_load(state, limit, offset, want_facets, after=None):
    """The species table's loader: one keyset page from `apiclient.get_species_list`, with the filter menus' counts when asked."""
    envelope = apiclient.get_species_list(
        db_name(), spacefaring=_one_flag(state.filters["spacefaring"]), limit=limit, offset=offset, after=after,
        sort=state.sort, descending=state.descending, eras=state.filters["era"], facets=want_facets)
    facets = None
    if want_facets:
        facets = {"spacefaring": _options(envelope["facets"]["spacefaring"], _SPACEFARING_LABELS),
                  "era": _options(envelope["facets"]["era"])}
    items = envelope["items"]
    return Result([_species_cells(item) for item in items], envelope["total"], facets, False,
                  items[-1]["id"] if items else None)


SPECIES_TABLE = tables.register(Table(
    "species", "Species",
    [Column("name", "Name"), Column("homeworld", "Homeworld"), Column("system", "System"), Column("era", "Era"),
     Column("tech", "Tech level"), Column("spacefaring", "Spacefaring"), Column("polity", "Polity")],
    _species_load, facets=[Facet("spacefaring", "Spacefaring"), Facet("era", "Era")], prefix="species_",
    noun=("species", "species"), keyset=True,
))
"""Table: The species list, registered as `species`."""


@bp.route("/species")
def species():
    """Every species, as a data table (an empty page with a note before the population pass)."""
    status = population_status()
    empty = not status.get("species")
    view = None if empty else tables.render(SPECIES_TABLE, request.path, anchor="species")
    return render_page(
        "species_list.html",
        title="Species",
        section="species",
        breadcrumbs=[crumb("Species")],
        description="Every species this generated galaxy has, from life worlds to spacefaring civilizations.",
        table=view,
        total=0 if empty else view["total"],
        empty_note=_empty_note("species", status) if empty else None,
        polities_url=page_url("polities") if status.get("polities") else None,
    )


_LIMIT_SUFFIXES = ("_kpa", "_sv_yr", "_sv", "_c")
"""tuple: The unit endings a limit's key may carry, which `_limit_label` takes off (the first that fits)."""


def _limit_label(name):
    """A limit's key as a label: `comfort_high_c` is "Comfort high", `inspired_o2_min_kpa` "Inspired O<sub>2</sub> min"
    (a gas in the key keeps its formula, UX.149)."""
    for suffix in _LIMIT_SUFFIXES:
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    text = " ".join(word.upper() if chem.is_formula(word.upper()) else word for word in name.split("_"))
    return Markup(chem.mark_html(text[:1].upper() + text[1:]))


def _limit_value(value, unit):
    """A limit's number with its unit, in at most four significant figures."""
    unit = {"C": "\u00b0C"}.get(unit, unit)
    return f"{value:,.4g} {unit}"


def _limit_rows(limits):
    """POP.12: the species page's environment limits table rows."""
    return [{"label": _limit_label(row["name"]), "human": _limit_value(row["human"], row["unit"]),
             "value": _limit_value(row["value"], row["unit"]), "differs": row["changed"], "meaning": Markup(chem.mark_html(row["meaning"]))}
            for row in limits]


@bp.route("/species/<int:species_id>")
def species_page(species_id):
    """One species."""
    _require("species")
    try:
        item = apiclient.get_species(db_name(), species_id)
    except apiclient.NotFoundError:
        abort(404)
    row = _species_row(item)
    facts = [
        ("Homeworld", item.get("homeworld_name")),
        ("Star system", item.get("system_name")),
        ("Most advanced life", _label(item.get("life_stage"))),
        ("Life class", _label(item.get("life_class"))),
        ("Build", _label(item.get("build"))),
        ("Climate", _label(item.get("climate"))),
        ("Size", _label(item.get("size"))),
        ("Era", _label(item.get("era"))),
        ("Civilization age", format_years(item.get("civilization_age_years"))),
        ("Spacefaring", "Yes" if item.get("spacefaring") else "No"),
        ("Tech level", _tech_text(item)),
    ]
    if item.get("tech_level") is not None:
        facts += [(f"{label} index", f"{item[f'{domain}_index']} of 7") for domain, label in TECH_DOMAIN_NAMES]
        facts.append(("Limited by", dict(TECH_DOMAIN_NAMES)[item["limiting_domain"]]))
        if item.get("lopsided"):
            facts.append(("Development", "Lopsided: its strongest and weakest fields are three or more levels apart"))
    return render_page(
        "species.html",
        title=item["name"],
        section="species",
        breadcrumbs=[crumb("Species", "species"), crumb(item["name"])],
        description=f"The {item['name']}, a species of this generated galaxy.",
        species=row,
        facts=[(label, text) for label, text in facts if text],
        limits=_limit_rows(item.get("limits", [])),
    )


def _polity_row(item):
    """One polity of the API as the pages show it: its name and page, color, government, species, capital, era, how many systems
    it holds and its reach."""
    return {
        "name": item["name"],
        "url": page_url("polity_page", polity_id=item["id"]),
        "color": item.get("color"),
        "government": item.get("government"),
        "species": item.get("species_name"),
        "species_url": page_url("species_page", species_id=item["species_id"]) if item.get("species_id") else None,
        "capital": item.get("capital_name"),
        "capital_url": _system_url(item.get("capital_system_id")),
        "era": _label(item.get("era")),
        "systems": item.get("system_count") or 0,
        "reach": format_ly(item.get("reach_ly")),
    }


def _polity_cells(item):
    """The cells of one polity, in the order of `POLITIES_TABLE`'s columns; the name carries the polity's color as a swatch."""
    row = _polity_row(item)
    return [
        {**_link_cell(row["name"], row["url"]), **({"swatch": row["color"]} if row["color"] else {})},
        _link_cell(row["species"] or "", row["species_url"]),
        {"text": row["government"] or ""},
        _link_cell(row["capital"] or "", row["capital_url"]),
        {"text": format_number(row["systems"])},
        {"text": row["reach"]},
    ]


def _polities_load(state, limit, offset, want_facets):
    """The polity table's loader: one page by offset from `apiclient.get_polities`, with the filter menus' counts when asked."""
    envelope = apiclient.get_polities(
        db_name(), limit=limit, offset=offset, sort=state.sort, descending=state.descending,
        governments=state.filters["government"], eras=state.filters["era"], facets=want_facets)
    facets = None
    if want_facets:
        facets = {"government": _options(envelope["facets"]["government"]),
                  "era": _options(envelope["facets"]["era"])}
    return Result([_polity_cells(item) for item in envelope["items"]], envelope["total"], facets)


POLITIES_TABLE = tables.register(Table(
    "polities", "Polities",
    [Column("name", "Name"), Column("species", "Species"), Column("government", "Government"),
     Column("capital", "Capital"), Column("systems", "Systems"), Column("reach", "Reach")],
    _polities_load, facets=[Facet("government", "Government"), Facet("era", "Era")], prefix="polities_",
    noun=("polity", "polities"),
))
"""Table: The polity list, registered as `polities`."""


@bp.route("/polities")
def polities():
    """Every polity, as a data table (an empty page with a note before the population pass)."""
    status = population_status()
    empty = not status.get("polities")
    view = None if empty else tables.render(POLITIES_TABLE, request.path, anchor="polities")
    return render_page(
        "polities.html",
        title="Polities",
        section="species",
        breadcrumbs=[crumb("Species", "species"), crumb("Polities")],
        description="Every interstellar polity in this generated galaxy.",
        table=view,
        total=0 if empty else view["total"],
        empty_note=_empty_note("polities", status) if empty else None,
        territories=status.get("territories"),
    )


def _polity_systems_load(state, limit, offset, want_facets):
    """The systems a polity owns (its id is the page's, or the table route's `polity`)."""
    polity_id = request.view_args.get("polity_id") or request.args.get("polity", type=int)
    try:
        item = apiclient.get_polity(db_name(), polity_id, limit=limit, offset=offset, sort=state.sort,
                                    descending=state.descending)
    except apiclient.NotFoundError:
        abort(404)
    rows = [[_link_cell(system["name"], _system_url(system["id"])),
             {"text": format_ly(system.get("distance_ly"))}] for system in item["systems"]]
    return Result(rows, item.get("system_count") or 0, None)


POLITY_SYSTEMS_TABLE = tables.register(Table(
    "polity-systems", "Systems",
    [Column("name", "System"), Column("distance", "From the capital")],
    _polity_systems_load, prefix="systems_", default_sort="distance", noun=("system", "systems"),
))
"""Table: The systems of one polity, registered as `polity-systems`; it starts nearest the capital."""


@bp.route("/polities/<int:polity_id>")
def polity_page(polity_id):
    """One polity and the systems it owns, as a data table, nearest its capital first."""
    _require("polities")
    db = db_name()
    try:
        item = apiclient.get_polity(db, polity_id, limit=1, offset=0)
    except apiclient.NotFoundError:
        abort(404)
    view = tables.render(POLITY_SYSTEMS_TABLE, request.path, anchor="polity-systems", polity=polity_id)
    return render_page(
        "polity.html",
        title=item["name"],
        section="species",
        breadcrumbs=[crumb("Species", "species"), crumb("Polities", "polities"), crumb(item["name"])],
        description=f"{item['name']}, a polity of this generated galaxy, and the systems it holds.",
        polity=_polity_row(item),
        table=view,
        territories=population_status().get("territories"),
    )
