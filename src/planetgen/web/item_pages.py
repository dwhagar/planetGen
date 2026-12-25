# planetgen/web/item_pages.py

"""
The dedicated page of an item (UX.143, UX.170): `/object/<ref>` for any object reference
(`planet:FE81000A2B-0000005-001`, a bare system ID). Every kind a reference can name has a page, from one registry:

- a sector, a system and each phenomenon type already have a page of their own (`/sector`, `/system`, `/phenomenon`),
  so their reference goes there;
- a star, planet, moon, belt or comet gets the page here, top to bottom: its name, kind, Object ID, class and PHI-6
  symbols with the bookmark, Navigate, Nearby and (for an admin) the Admin menu; where it is (the Location chain, every
  name a link: galaxy, sector, system, star, planet, and the previous and next body at its own level); the property
  sheet (`describe/sheet.py`, every stored property with its unit); what the system's description says about it (the
  prose, facts and ratings, `describe/`); and the summary tree of everything that belongs to it
  (`web/lib/objecttree.py`, `GET /api/objects/<ref>/children`);
- a facility (UX.183), a globular cluster or a superbubble (UX.184) gets a shorter page here: where it is, what it is and its
  stored properties, and for a cluster or a superbubble what sits inside it. It has no tree and is no end of a course;
- a moon of a free planet (DB.94) has no system: its page has its own description (UX.138), no previous or next body and no
  admin actions, and links to the free planet.

The routes are `system_pages.py`'s (`/object/<ref>` and `/object/<ref>/tree`); they call `object_page_response` and
`tree_response` here.

The prose is the description's section for the body (`GET /api/systems/<id>/description`), so the page and the system's
description never say different things. A reference that names nothing is a plain not-found page. A POST with an
`edit_action` is the admin Regenerate or Delete of this body (`web/edit_actions.py`).
"""

from flask import abort, jsonify, redirect, request

from planetgen.describe import sheet as sheet_registry
from planetgen.describe.html import blocks_html, inline_html
from planetgen.describe.model import sections
from planetgen.galaxy import objectref
from planetgen.names import bodies as body_names
from planetgen.web import formerly
from planetgen.web.lib import apiclient
from planetgen.web.lib import bodyview, day_counter, facility_display, life_air_chart, planet_layout, planet_summary
from planetgen.web.lib.habitability_chips import chips_html
from planetgen.web.lib.fmt import esc
from planetgen.web.lib.systempage import facilities_by_host, facilities_html
from planetgen.web.lib.objecttree import CHILD_NOUNS, TreeContext, has_poi_mark, nodes_html, tree_html

from . import edit_actions, static_url
from .class_pages import class_url, codes_url
from .helpers import bookmark, crumb, current_admin, db_name, page_url, population_status, render_page, trusted_html
from .nav_page import endpoint, nav_url
from .nearby_page import nearby_url

OWN_PAGE_KINDS = ("sector", "system") + objectref.PHENOMENON_KINDS
"""tuple: The kinds whose reference opens a page the site already has."""

ITEM_PAGE_KINDS = objectref.BODY_KINDS + objectref.FACILITY_KINDS + objectref.CONTAINER_KINDS
"""tuple: The kinds this module renders."""

KIND_LABELS = {"star": "Star", "planet": "Planet", "moon": "Moon", "belt": "Asteroid belt", "comet": "Comet",
               "facility": "Facility", "globular_cluster": "Globular cluster", "superbubble": "Superbubble"}
"""dict[str, str]: What each kind this module draws is called: the kind line of its page and, in lowercase, the page's description."""


def page_kinds():
    """Every kind a reference can name that has a page: the registry `tests/test_item_pages.py` holds equal to
    `objectref.KINDS`."""
    return OWN_PAGE_KINDS + ITEM_PAGE_KINDS


def own_page_url(kind, printed_id):
    """The page of a sector, system or phenomenon, for its printed Object ID."""
    if kind == "sector":
        return page_url("sector", sector_id=printed_id)
    if kind == "system":
        return page_url("system", system_id=printed_id)
    return page_url("phenomenon", phenomenon_type=kind, phenomenon_id=printed_id)


def item_url(ref):
    """Where a reference (`kind:ID`) opens: its own page, or the item page."""
    kind, printed_id = objectref.parse_public(ref)
    return own_page_url(kind, printed_id) if kind in OWN_PAGE_KINDS else page_url("object_page", ref=f"{kind}:{printed_id}")


def _crumbs(found, name):
    """Home > Galaxy > sector > System > star > ... > this item, from the API's parent chain. The system link reads
    "System" and the star's the star's own name, so a system and a star that share a name do not show twice."""
    crumbs = []
    for parent in found["parents"]:
        if parent["kind"] == "galaxy":
            crumbs.append(crumb("Galaxy", "galaxy"))
        else:
            label = "System" if parent["kind"] == "system" else parent["name"]
            crumbs.append({"label": label, "url": item_url(parent["ref"])})
    crumbs.append(crumb(name))
    return crumbs


def linked_crumbs(found, name, ref):
    """`_crumbs` with the item itself a link (`item_url(ref)`): the trail of a page under the item's own, which appends its crumb."""
    crumbs = _crumbs(found, name)
    crumbs[-1] = {"label": name, "url": item_url(ref)}
    return crumbs


def cluster_name(name, printed_id):
    """MAP.224: a globular cluster is called by its name, or by its designation (the kind and its printed Object ID) while it has none."""
    return name or f"{KIND_LABELS['globular_cluster']} {printed_id}"


def location(parents, inside, cluster=None):
    """
    The Location block (UX.144): the places above an item as links, and the cloud it sits inside. The galaxy is left out
    (UX.200: it is the galaxy anyway), and a star that shares the name of the system above it is listed once, as the system.

    Args:
        parents (list[dict]): The API's parent chain (`ref`, `kind`, `name`), galaxy first.
        inside (dict or None): The detail's `inside` (`type`, `id`, `name`), or `None` in open space.
        cluster (dict or None): The detail's `cluster` (`ref`, `name`) of a star that belongs to a globular cluster (MAP.224).

    Returns:
        dict: `chain` (`[{"label", "url"}]`, outermost first), `inside` (`{"name", "url"}` of the cloud, or `None`) and
            `cluster` (`{"name", "url"}` of the globular cluster, or `None`).
    """
    chain = []
    for parent in parents:
        if parent["kind"] == "galaxy":
            continue
        if parent["kind"] == "star" and chain and chain[-1]["label"] == parent["name"]:
            continue
        chain.append({"label": parent["name"], "url": item_url(parent["ref"])})
    cloud = None if not inside else {"name": inside["name"], "url": own_page_url(inside["type"], inside["id"])}
    member = None
    if cluster:
        printed = cluster["ref"].partition(":")[2]
        member = {"name": cluster_name(cluster.get("name"), printed), "url": item_url(cluster["ref"])}
    return {"chain": chain, "inside": cloud, "cluster": member}


def sector_location(sector_id, sector_name, inside):
    """`location` for something whose only place above it is its sector (a system or a phenomenon): `sector_id` is
    `None` for one with no sector."""
    parents = [{"ref": "galaxy", "kind": "galaxy"}]
    if sector_id is not None:
        parents.append({"ref": f"sector:{sector_id}", "kind": "sector", "name": sector_name or "Sector"})
    return location(parents, inside)


CONTENT_LABELS = {
    "star": "Stars of the cluster", "system": "Star systems", "nebula": "Nebulae", "supernova_remnant": "Supernova remnants",
    "asteroid_field": "Asteroid fields", "rogue_planet": "Rogue planets", "interstellar_comet": "Interstellar comets",
    "black_hole": "Black holes", "neutron_star": "Neutron stars",
}
"""dict[str, str]: The heading of each kind of thing a cloud or a container can hold, in the order the "What is inside it" block
lists them (`contents`, `_container_contents_html`)."""


def contents(listing):
    """The "What is inside it" block from `GET /api/phenomena/<type>/<id>/contents`, grouped by kind.
    `{"total", "shown", "groups"}`: how many things lie inside, how many of them the listing names, and for each kind with any
    (`CONTENT_LABELS`) `{"label", "count", "entries": [{"name", "url"}]}`."""
    groups = []
    for kind, label in CONTENT_LABELS.items():
        count = listing["counts"].get(kind)
        if count:
            items = [{"name": item["name"], "url": own_page_url(kind, item["id"])}
                     for item in listing["items"] if item["kind"] == kind]
            groups.append({"label": label, "count": count, "entries": items})
    return {"total": listing["total"], "shown": len(listing["items"]), "groups": groups}


def _section(document, ref):
    """The description's section for `ref`, or `None`."""
    wanted = ref.lower()
    return next((piece for piece in sections(document) if piece["ref"] and piece["ref"].lower() == wanted), None)


def _ref_link(ref):
    """The link a description reference (`planet:ID`) gets: its item page."""
    return item_url(ref) if ref else None


BODY_REF_KINDS = ITEM_PAGE_KINDS
"""tuple: The kinds whose page this module draws (a reference to one is `<kind>:<printed ID>`)."""

TREE_PAGE = 50
"""int: Rows of a tree level the page and each "Show more" read at once."""


def tree_context():
    """The `TreeContext` of a page in this request: where a row links, where a row's children come from, and the class
    pages and habitability page its summary line links into."""
    return TreeContext(
        item_url=item_url, tree_url=lambda ref: page_url("object_tree", ref=ref), class_url=class_url,
        sprite_url=static_url("icons.svg"), help_url=page_url("habitability_levels"), static_url=static_url,
        belt_url=lambda ref: page_url("belt_info_page", belt_ref=ref))


def tree_response(ref):
    """`GET /object/<ref>/tree[?after=]`: one page of an object's children as the HTML rows of a tree level
    (`{"html", "next"}`), for `static/objecttree.js`. A reference that names nothing is a 404, a bad `after` a 400."""
    try:
        kind, printed_id = objectref.parse_public(ref)
    except ValueError:
        abort(404)
    try:
        page = apiclient.get_object_children(db_name(), f"{kind}:{printed_id}", limit=TREE_PAGE,
                                             after=request.args.get("after") or None)
    except apiclient.NotFoundError:
        abort(404)
    except apiclient.ApiError as exc:
        if exc.status_code == 400:
            abort(400)
        raise
    response = jsonify({"html": nodes_html(page["items"], tree_context()), "next": page["next"]})
    response.headers["Cache-Control"] = "no-store"
    return response


def tree_panel(ref, name, page, loaded=None):
    """The "Belonging to it" tree of one object from its first children page, or `None` when it holds nothing. `loaded`
    is `objecttree.node_html`'s: the levels below already read, drawn open."""
    if not page["items"]:
        return None
    noun = CHILD_NOUNS.get(page["kind"], "children")
    return trusted_html(tree_html(page["items"], tree_context(), f"{noun.capitalize()} of {name}",
                                  token=page["next"], ref=ref, loaded=loaded))


def tree_has_marks(page, loaded=None):
    """Whether a tree drawn from `page` (and the levels `loaded` below it) carries a point-of-interest symbol, so the page shows
    the key to them (UX.233)."""
    levels = [page["items"], *(items for items, _ in (loaded or {}).values())]
    return any(has_poi_mark(items) for items in levels)


def system_tree(db, system_id, name):
    """The system page's tree: the system's stars (and whatever orbits the whole system, for a close pair), with each
    star's own bodies already open below it. `(panel, marks)`: the panel (`None` for a system with no stars or bodies) and whether
    its rows carry a point-of-interest symbol (UX.233)."""
    ref = f"system:{system_id}"
    page = apiclient.get_object_children(db, ref, limit=TREE_PAGE)
    loaded = {}
    for item in page["items"]:
        if item["kind"] == "star" and item["child_count"]:
            below = apiclient.get_object_children(db, item["ref"], limit=TREE_PAGE)
            loaded[item["ref"]] = (below["items"], below["next"])
    return tree_panel(ref, name, page, loaded), tree_has_marks(page, loaded)


def _listed(row):
    """Whether a page lists a sheet row: it holds something, or its absence is itself worth knowing (UX.188). A value that
    was never stored is not listed (UX.199)."""
    if not row.get("stored", True):    # UX.199: "not stored" is a gap in the data, not a fact about the object
        return False
    return not row.get("absent") or row.get("show_absent", False)


def _value_html(row):
    """A sheet row's value as HTML. A body's class letter is a link to what that class is (UX.218); a class the catalog
    does not know stays plain text."""
    html = trusted_html(inline_html(row["value"]))
    if row.get("key") == "planet_class" and row.get("stored", True):
        code = row["value"][0] if row["value"] and isinstance(row["value"][0], str) else row["text"]
        url = class_url("planet", code) or class_url("planet", code.lower())
        if url:
            return trusted_html(f'<a href="{esc(url)}">{esc(code)}</a>')
    return html


def sheet_view(sheet):
    """A property sheet (`GET /api/objects/<ref>/sheet`) as the page draws it: `[{"key", "label", "rows"}]` with each
    row's value as HTML (`describe.html.inline_html`, so a quantity reads in the reader's unit system). A row that holds
    nothing is left out unless its absence matters (`describe.sheet.SHOW_WHEN_ABSENT`); a group left empty goes too."""
    absent = set(sheet.get("missing") or ())
    groups = [{"key": group["key"], "label": group["label"],
               "rows": [{"key": row["key"], "label": row["label"], "html": _value_html(row), "stored": row["stored"],
                         "source": row.get("source")}
                        for row in group["rows"] if _listed(row)]}
              for group in sheet["groups"] if group["key"] not in absent]    # UX.203: a section of zeros is one sentence
    if "atmosphere" in absent:
        groups.insert(next((i for i, group in enumerate(groups) if group["key"] == "climate"), len(groups)),
                      {"key": "atmosphere", "label": "Atmosphere", "rows": [
                          {"key": "atmosphere_none", "label": "Atmosphere", "html": trusted_html("None"), "stored": True}]})
    return [group for group in groups if group["rows"]]


EJECTA_ROWS = (("Mass", "ejecta_mass_sol", "swept_mass_sol"), ("Hydrogen share", "ejecta_mass_fraction_h", "swept_mass_fraction_h"),
               ("Helium share", "ejecta_mass_fraction_he", "swept_mass_fraction_he"),
               ("Heavy-element share", "ejecta_mass_fraction_z", "swept_mass_fraction_z"))
"""tuple: The rows of a remnant's two-column table (GEN.1272): the label, the key of the ejecta's value and the key of the swept-up gas's value."""


def ejecta_view(sheet):
    """
    A supernova remnant's ejecta and swept-up gas side by side (GEN.1272): `{"columns": ["Ejecta", "Swept-up gas"], "rows": [{"label", "cells": [html]}]}`
    with the mass and the hydrogen, helium and heavy-element shares of each, a figure the remnant does not store a dash. `None` for anything that is not a
    remnant, or a remnant with none of them stored.
    """
    rows = {row["key"]: row for group in sheet["groups"] for row in group["rows"]}
    if not any(rows.get(key, {}).get("stored") for _, ejecta, swept in EJECTA_ROWS for key in (ejecta, swept)):
        return None
    dash = trusted_html("&mdash;")
    return {"columns": ["Ejecta", "Swept-up gas"],
            "rows": [{"label": label, "cells": [_value_html(rows[key]) if rows.get(key, {}).get("stored") else dash for key in (ejecta, swept)]}
                     for label, ejecta, swept in EJECTA_ROWS]}


def bands_view(sheet):
    """
    The table of the seven bands of a planet or moon (GEN.1108) as the page draws it: `{"caption", "columns": [label], "rows": [{"label", "cells": [html]}]}`, the bands as columns
    (north pole to south pole, or day center to night center for a world that turns once an orbit) and the figures of each as rows, a cell with nothing in it a dash.
    `None` for a body with no bands.
    """
    table = sheet.get("bands")
    if not table:
        return None
    caption = ("The climate of the world in rings from the point under its star to the point away from it" if table["locked"]
               else "The climate of the world in seven bands of latitude, from the north pole to the south pole")
    return {"caption": caption, "columns": [band["label"] for band in table["bands"]],
            "rows": [{"label": row["label"], "cells": [trusted_html(inline_html(cell)) if cell else trusted_html("&mdash;") for cell in row["cells"]]}
                     for row in table["rows"]]}


def glance_view(sheet):
    """The rows of a page's "At a glance" panel (UX.188): the kind's `describe.sheet.GLANCE` rows in that order, each
    `{"label", "html"}`, and only those the page lists. Empty for a kind with no panel yet."""
    rows = {row["key"]: row for group in sheet["groups"] for row in group["rows"]}
    view = []
    for key in sheet_registry.GLANCE.get(sheet["kind"], ()):
        if key not in rows or not _listed(rows[key]):
            continue
        if key == "flux_variation":     # GEN.1135: a flag, only when the swing is very high; the number is on the full sheet
            swing = rows[key].get("raw")
            if swing is None or swing < sheet_registry.SWING_FLAG_MIN:
                continue
            view.append({"label": sheet_registry.SWING_FLAG_LABEL, "html": trusted_html(f"Very high, {_value_html(rows[key])} peak to peak")})
            continue
        view.append({"label": rows[key]["label"], "html": _value_html(rows[key])})
    return view


def life_air_view(db, kind, printed_id, row):
    """The Life and air chart of a planet's or moon's page (UX.237): `web.lib.life_air_chart.chart` of the body's air history, or `None` for a
    body with no stored history and no living class (or whose air the life did not change), or when the API cannot say. A body with a stored history
    (API.51, GEN.1745 slice 4b) has the chart whether or not it is alive."""
    if kind not in ("planet", "moon") or not row:
        return None
    try:
        answer = apiclient.get_life_air(db, kind, printed_id)
    except (apiclient.NotFoundError, apiclient.ApiError):
        return None
    grade = int(row.get("life_animal_grade") or 0)
    view = life_air_chart.chart(answer.get("life_air"), row.get("life_class_id"), grade)
    return None if view is None else {**view, "svg": trusted_html(view["svg"]), "legend": trusted_html(view["legend"]),
                                      "marks": trusted_html(view["marks"]), "note": trusted_html(view["note"])}


def life_readings_view(db, kind, printed_id, row):
    """The three words for each kind of life on a planet or moon (UX.251, `GET /api/planets/<id>/life-readings`), or `[]` for a body with no
    living class or when the API cannot say."""
    if kind not in ("planet", "moon") or not row or not row.get("life_class_id"):
        return []
    try:
        return apiclient.get_life_readings(db, kind, printed_id).get("readings") or []
    except (apiclient.NotFoundError, apiclient.ApiError):
        return []


def _life_class_help_url(class_id):
    """The address of the help page of life class `class_id` ("3a"), at its own variant."""
    number = int("".join(ch for ch in class_id if ch.isdigit()))
    return page_url("life_help_class", number=number, _anchor=f"class-{class_id}")


def life_class_with_links(row, readings):
    """`planet_layout.life_class_view` with the class names of its glance and paragraph linked to their help pages, marked safe for the
    template (the view escapes every value it writes)."""
    view = planet_layout.life_class_view(row, readings, _life_class_help_url)
    if view is not None:
        view = {**view, "glance": trusted_html(view["glance"]) if view["glance"] else None,
                "paragraph": trusted_html(view["paragraph"]) if view["paragraph"] else None,
                "sentences": [trusted_html(item) for item in view["sentences"]]}
    return view


def planet_sections(name, row, sheet, species, piece, readings=()):
    """
    The sections of a planet's or moon's page in the order Boss set (UX.215 to UX.222), as template variables in
    `planet`: the summary sentences (UX.220), the Life and civilization paragraphs when there is something to say
    (UX.221), the PHI-6 section (the rating, radiation and survival equipment tables and the habitability rows), the
    Atmosphere section (its rows and the table of the air by mole fraction) and the Composition section (its rows and the
    table of the body by mass), and `sheet`, the property groups left for the Properties section (UX.219). Also `bands`
    (the seven-band climate table, `bands_view`), `readout` (the description's "Sensors show ..." line, which goes under the
    Sensor view, UX.276), `life_class` (the life class with its help links) and `notes` (whatever else of the description the
    page still shows).

    Args:
        name (str): The body's name.
        row (dict or None): The body's row of the system's detail; `None` for a moon of a free planet, or a body the detail
            does not list.
        sheet (dict): The body's property sheet (`GET /api/objects/<ref>/sheet`).
        species (dict or None): The dominant species (`dominant_species`).
        piece (dict or None): The description's section for the body.
        readings (list): The life readings (`life_readings_view`).
    """
    parts = planet_layout.split_blocks(piece["blocks"] if piece else [])
    values = {r["key"]: _value_html(r) for g in sheet["groups"] for r in g["rows"] if r.get("stored", True)}
    raw = {r["key"]: r.get("raw") for g in sheet["groups"] for r in g["rows"] if r.get("stored", True)}
    groups = {group["key"]: group for group in sheet_view(sheet)}

    def without(key, drop):
        """The sheet group `key`, taken out of `groups`, without the rows whose key `drop` says to leave out; `None` when the
        sheet has no such group."""
        group = groups.pop(key, None)
        return None if group is None else {**group, "rows": [r for r in group["rows"] if not drop(r["key"])]}

    atmosphere = without("atmosphere", lambda key: key.startswith("p_"))
    colour = planet_layout.atmosphere_colour_fact(piece["blocks"] if piece else [])
    if colour is not None:        # the sky colour (GEN.420) is a row of the description's facts table, which the page drops
        colour_row = {"key": colour["key"], "label": colour["label"], "html": trusted_html(inline_html(colour["value"])), "stored": True, "source": None}
        atmosphere = {**(atmosphere or {"key": "atmosphere", "label": "Atmosphere"}), "rows": [colour_row, *(atmosphere["rows"] if atmosphere else [])]}
    composition = without("composition", lambda key: key in planet_layout.MASS_SHARED_KEYS)
    phi6 = without("habitability", lambda key: False)
    return {
        "summary": [trusted_html(sentence) for sentence in planet_summary.summary_sentences(name, row or {}, values, raw, codes_url())],
        "life": trusted_html(blocks_html(parts["life"], _ref_link)),
        "life_class": life_class_with_links(row, readings),
        "civilization": [trusted_html(sentence) for sentence in planet_layout.civilization_sentences(row, species)],
        "notes": trusted_html(blocks_html(parts["rest"], _ref_link)),
        "readout": trusted_html(blocks_html(parts["flavor"], _ref_link)),      # "Sensors show ...", under the Sensor view (UX.276)
        "phi6_blocks": trusted_html(blocks_html(parts["phi6"], _ref_link)),
        "phi6": phi6 if phi6 and phi6["rows"] else None,
        "atmosphere": atmosphere if atmosphere and atmosphere["rows"] else None,
        "bands": bands_view(sheet),
        "gases": [{**gas, "pressure": trusted_html(gas["pressure"])} for gas in planet_layout.gas_table(sheet)],
        "composition": composition if composition and composition["rows"] else None,
        "mass": planet_layout.mass_table(sheet),
        "sheet": [group for group in groups.values() if group["rows"]],
    }


def sheet_context(sheet):
    """The template variables of a page's sheet: `sheet` (the groups), `glance` (the At a glance rows) and
    `hidden_rows` (how many rows hold nothing and are not listed, for the line that says so) and `absences` (the sentences
    for the sections left out because they hold only zeros, UX.203). Also `ejecta`, a supernova remnant's two-column table
    (`ejecta_view`), `None` for anything else."""
    listed = sum(1 for group in sheet["groups"] for row in group["rows"] if _listed(row))
    total = sum(len(group["rows"]) for group in sheet["groups"])
    notes = [sheet_registry.MISSING_SENTENCES[key] for key in sheet_registry.MISSING_SENTENCES
             if key in (sheet.get("missing") or ())]
    return {"sheet": sheet_view(sheet), "glance": glance_view(sheet), "hidden_rows": total - listed, "absences": notes,
            "ejecta": ejecta_view(sheet)}


def region_row(found):
    """
    The row that names the charted region an object lies in (UX.231): "in Vang Zarh Region". `found` is an API answer that carries
    `region` (`{"name", "parent"}`; a sector, a system or `GET /api/objects/<ref>`); `None` when it has none, which is a position in
    no charted region (a cell with no generated sector has no region), so the row is not drawn. The row's html is escaped text.
    """
    region = found.get("region") or {}
    if not region.get("name"):
        return None
    return {"label": "Region", "html": esc(f"in {region['name']}")}


def _with_glance_rows(context, rows):
    """A page's sheet context with `rows` (escaped text) added to the end of its At a glance panel; unchanged for none."""
    if not rows:
        return context
    return {**context, "glance": context["glance"] + [{"label": row["label"], "html": trusted_html(row["html"])} for row in rows]}


def with_region(context, found):
    """A page's sheet context with the region the object lies in as the last row of its At a glance panel (UX.231), when it lies
    in a charted one. `found` is `GET /api/objects/<ref>`."""
    row = region_row(found)
    return _with_glance_rows(context, [row] if row is not None else [])


def annotated_sheet(sheet, found):
    """The template variables of an object's sheet (`sheet_context`) with its oddities and then its region on the At a glance
    panel. `found` is `GET /api/objects/<ref>`."""
    return with_region(with_oddities(sheet_context(sheet), found), found)


def parent_of(found, kind):
    """The parent of `kind` in an object's parent chain (`GET /api/objects/<ref>`), or `None`."""
    return next((p for p in found["parents"] if p["kind"] == kind), None)


def oddity_rows(found):
    """
    The rows that say what is odd about an object (GEN.1047): one "Odd" row for each oddity, the name and then the sentence that says why, as
    the table gives them. `found` is `GET /api/objects/<ref>`, which carries `oddities` (`[{"id", "name", "text"}]`); empty for an object with none.
    """
    return [{"label": "Odd", "html": esc(f"{item['name']}. {item['text']}")} for item in found.get("oddities") or []]


def with_oddities(context, found):
    """A page's sheet context with the object's oddities as rows of its At a glance panel, before the region row (GEN.1047)."""
    return _with_glance_rows(context, oddity_rows(found))


def _bodies(detail):
    """`[(kind, row)]` for every star, planet, moon, belt and comet of a system's detail, each row with the `kind` it is
    and (a moon's) its planet."""
    found = [("star", star) for star in detail["stars"]]
    for planet in detail["planets"]:
        found.append(("planet", planet))
        found.extend(("moon", dict(moon, planet=planet)) for moon in planet.get("moons") or [])
    found += [("belt", belt) for belt in detail["belts"]] + [("comet", comet) for comet in detail["comets"]]
    return found


def belt_name(belt, belts):
    """A belt's name: it has none stored, so it is numbered among the belts of its own star by its place out from the star, from 1 (GEN.1508)."""
    return body_names.belt_label(body_names.belt_number(belt, belts))


def region_name(region, planets):
    """The name of a giant's trojan region (GEN.1150): `<host> L4 trojan region`, the host found among the system's `planets` rows by the region's parent; a region whose host is not listed is `Trojan region L4`."""
    host = next((planet for planet in planets if planet.get("id") == region.get("parent_id")), None)
    return body_names.region_label(host["name"], region["lagrange_point"]) if host else f"Trojan region {region['lagrange_point']}"


def _name_of(kind, row, detail):
    """A body's name as its page says it: a trojan region's (`region_name`), a belt's number (`belt_name`), else the stored name."""
    if kind == "belt" and row.get("lagrange_point"):
        return region_name(row, detail["planets"])
    return belt_name(row, detail["belts"]) if kind == "belt" else row["name"]


def _find(detail, kind, printed_id):
    """The detail's row for a body, or `None`."""
    wanted = printed_id.upper()
    return next((row for found_kind, row in _bodies(detail) if found_kind == kind and str(row["id"]).upper() == wanted), None)


def _ref(kind, row):
    """The reference of a body's row: `<kind>:<its printed ID>`."""
    return f"{kind}:{row['id']}"


def chain_places(detail, kind, row):
    """The places between a body's system and the body itself, as `[{"ref", "kind", "name"}]`: the star it orbits (none
    for a close pair's circumbinary body) and, for a moon, its planet."""
    host_id = (row["planet"] if kind == "moon" else row).get("star_id")
    places = []
    star = next((s for s in detail["stars"] if s["id"] == host_id), None) if kind != "star" else None
    if star is not None:
        places.append({"ref": _ref("star", star), "kind": "star", "name": star["name"]})
    if kind == "moon":
        places.append({"ref": _ref("planet", row["planet"]), "kind": "planet", "name": row["planet"]["name"]})
    return places


def neighbours(detail, kind, row):
    """`(previous, next)` of the body at its own level, each `{"ref", "kind", "name"}` or `None`: the planets that share
    its star in their order out, a planet's moons, the system's stars, the belts or the comets of its star. Each also
    carries `url`, its page."""
    if kind == "star":
        peers = detail["stars"]
    elif kind == "planet":
        peers = [p for p in detail["planets"] if p.get("star_id") == row.get("star_id")]
    elif kind == "moon":
        peers = row["planet"].get("moons") or []
    elif kind == "belt":
        peers = [b for b in detail["belts"] if b.get("star_id") == row.get("star_id")]
    else:
        peers = [c for c in detail["comets"] if c.get("star_id") == row.get("star_id")]
    index = next((i for i, peer in enumerate(peers) if peer["id"] == row["id"]), None)
    if index is None:
        return None, None

    def entry(peer):
        """A peer as `{"ref", "kind", "name", "url"}`; `None` for none."""
        return None if peer is None else {"ref": _ref(kind, peer), "kind": kind, "name": _name_of(kind, peer, detail),
                                          "url": item_url(_ref(kind, peer))}

    return (entry(peers[index - 1]) if index > 0 else None), (entry(peers[index + 1]) if index + 1 < len(peers) else None)


def hosted_facilities(db, system_id, kind, row):
    """The facilities stored on this body (`GET /api/systems/<id>/facilities`), as the list its page shows."""
    found = facilities_by_host(apiclient.get_system_facilities(db, system_id)).get((kind, row["id"]))
    return trusted_html(facilities_html(found, lambda facility: item_url(f"facility:{facility['id']}")))


def dominant_species(db, kind, row):
    """`{"name", "url"}` of a life world's dominant species, or `None` (also before population has made any)."""
    if kind != "planet" or not row.get("life_class_id") or not population_status()["species"]:
        return None
    try:
        species = apiclient.get_planet_species(db, row["id"])
    except (apiclient.ApiError, apiclient.NotFoundError):
        return None
    return {"name": species["name"], "url": page_url("species_page", species_id=species["id"])} if species else None


def _admin_context(kind, printed_id, system_id):
    """What the Admin menu of a body's page needs: `{"target"}` for an admin allowed to edit, else `None`."""
    if not edit_actions.can_edit(current_admin()):
        return None
    return {"target": f"{kind}:{printed_id}"}


def _edit_post(kind, printed_id, system_id):
    """An admin Regenerate or Delete POST for this body (`web/edit_actions.py`); after a delete it goes up to
    the body's system."""
    here = item_url(f"{kind}:{printed_id}")
    return edit_actions.handle_post({(kind, printed_id)}, here,
                                    after_delete={kind: page_url("system", system_id=system_id)})


def _free_moon_piece(db, printed_id):
    """The description section of a moon of a free planet (UX.138), or `None` when the API has none: the page does not wait on it."""
    try:
        document = apiclient.get_free_moon_description(db, printed_id)
    except (apiclient.NotFoundError, apiclient.ApiError):
        return None
    return next(iter(sections(document)), None)


def _free_moon_page(db, kind, printed_id, found, free_planet):
    """The page of a moon of a free planet (DB.94): its sheet and places and, from UX.138, its own description (a moon of a wanderer
    has no system to read one from), with no neighbours or admin actions, and a link to the free planet instead of a system."""
    ref = f"{kind}:{printed_id}"
    name = found["name"]
    nav_ref = endpoint(kind, printed_id)
    piece = _free_moon_piece(db, printed_id) if kind == "moon" else None
    sheet = apiclient.get_object_sheet(db, ref)
    return render_page(
        "item.html",
        title=name,
        section="systems",
        breadcrumbs=_crumbs(found, name),
        description=f"The {KIND_LABELS[kind].lower()} {name}: where it is and what it is like.",
        kind=kind,
        kind_label=KIND_LABELS[kind],
        habitability=found if kind in ("planet", "moon") else None,
        object_id=printed_id,
        former=formerly.view(found.get("former_designations")),
        facts=trusted_html(blocks_html(piece["blocks"], _ref_link) if piece else ""),
        **annotated_sheet(sheet, found),
        **({"planet": planet_sections(name, None, sheet, None, piece)} if kind == "moon" else {}),      # the sections a moon's page has: its words and its PHI-6 and property groups
        tree=tree_panel(ref, name, apiclient.get_object_children(db, ref, limit=TREE_PAGE)),
        location=location(found["parents"], None),
        owner_url=item_url(free_planet["ref"]),
        owner_name=esc(free_planet["name"]),
        bookmark=bookmark(kind, nav_ref, name, item_url(ref)),
        nav_links={"from": nav_url(origin=nav_ref), "to": nav_url(destination=nav_ref)},
        nearby_url=nearby_url(nav_ref),
        admin=current_admin(),
        object_ref=ref,
    )


def _facility_facts(facility, found):
    """The About text of a facility (UX.183): what it is built on, its type and affiliation, its description and its
    rating chips, as HTML."""
    lines = []
    host = found["parents"][-1] if found["parents"] and found["parents"][-1]["kind"] not in ("galaxy", "sector", "system") \
        else None
    if host is not None:
        lines.append(f'<p>Built on <a href="{esc(item_url(host["ref"]))}">{esc(host["name"])}</a>.</p>')
    kind_words = esc(facility["kind"].replace("-", " "))
    typed = facility_display.type_html(facility)
    lines.append(f"<p>A {kind_words}{' of the type ' + typed if typed else ''}"
                 f"{', affiliated with ' + esc(facility_display.affiliation_text(facility)) if facility.get('affiliation_name') else ''}.</p>")
    if facility.get("description"):
        lines.append(f"<p>{esc(facility['description'])}</p>")
    lines.append(facility_display.rating_chips(facility))
    return "".join(lines)


def _facility_page(db, printed_id, found):
    """The page of a facility (UX.183): where it stands, its stored properties and what its record says. It holds
    nothing, so it has no tree; a facility not in a system has no system to link to."""
    ref = f"facility:{printed_id}"
    name = found["name"]
    facility = apiclient.get_facility(db, printed_id)
    system = parent_of(found, "system")
    nav_ref = endpoint("facility", printed_id)
    return render_page(
        "item.html",
        title=name,
        section="systems",
        breadcrumbs=_crumbs(found, name),
        description=f"The facility {name}: where it stands, what it is and everything stored about it.",
        kind="facility",
        kind_label=KIND_LABELS["facility"],
        object_id=printed_id,
        former=formerly.view(found.get("former_designations")),
        facts=trusted_html(_facility_facts(facility, found)),
        **annotated_sheet(apiclient.get_object_sheet(db, ref), found),
        tree="",
        location=location(found["parents"], None),
        system_url=page_url("system", system_id=system["ref"].partition(":")[2]) if system else None,
        system_name=esc(system["name"]) if system else None,
        bookmark=bookmark("facility", nav_ref, name, item_url(ref)),
        nav_links=None,    # a course names a system, a body or a phenomenon, not a facility
        nearby_url=None,
        admin=current_admin(),
        object_ref=ref,
    )


_CONTAINER_WORDS = {
    "globular_cluster": "a globular cluster, a dense ball of old stars",
    "superbubble": "a superbubble, a cavity that supernovae and stellar winds have blown in the gas",
}
"""dict[str, str]: What each kind of container is, as its About text says it after "This is"."""


def _content_url(kind, printed_id):
    """Where an item of a container's list opens: a star on its item page, the rest as a phenomenon or a system."""
    return item_url(f"star:{printed_id}") if kind == "star" else own_page_url(kind, printed_id)


def _content_name(kind, printed_id):
    """What a listed thing with no name is called."""
    return f"{kind.replace('_', ' ').capitalize()} {printed_id}"


def _container_contents_html(listing):
    """The "What is inside it" lists of a container (UX.184), one linked list per kind, as HTML."""
    shown = {}
    for item in listing["items"]:
        shown.setdefault(item["kind"], []).append(item)
    parts = []
    for kind, label in CONTENT_LABELS.items():
        count = listing["counts"].get(kind)
        if not count:
            continue
        links = "".join(f'<li><a href="{esc(_content_url(kind, item["id"]))}">{esc(item["name"] or _content_name(kind, item["id"]))}</a></li>'
                        for item in shown.get(kind, []))
        more = count - len(shown.get(kind, []))
        tail = f"<li><em>and {more:,} more</em></li>" if more > 0 else ""
        parts.append(f"<h3>{esc(label)} ({count:,})</h3><ul>{links}{tail}</ul>")
    uncharted = listing.get("uncharted_stars")
    if uncharted:    # MAP.224: the stars the plan has placed in a cluster whose sector no one has filled yet
        parts.append(f"<p class=\"cluster-uncharted\">{uncharted:,} more {'star' if uncharted == 1 else 'stars'} of the cluster "
                     f"{'is' if uncharted == 1 else 'are'} not yet charted.</p>")
    if not parts:
        return "<p>Nothing the galaxy stores lies inside it.</p>"
    return "<h3>What is inside it</h3>" + "".join(parts)


def _container_facts(container, found, listing):
    """The About text of a cluster or a superbubble (UX.184): what it is, where its center lies, a cluster's mass, age
    and metallicity, and what sits inside it, as HTML."""
    kind = found["kind"]
    lines = [f"<p>This is {_CONTAINER_WORDS[kind]}. Its sphere is {container['extent_pc']:,.0f} parsecs "
             "in radius.</p>"]
    center = found["positions"]["galaxy_pc"]
    if center:
        lines.append("<p>Its center lies at (" + ", ".join(f"{value:,.0f}" for value in center)
                     + ") parsecs in the galaxy frame.</p>")
    component = container.get("component")
    if component:
        facts = [f"{component['mass_solar']:,.0f} solar masses" if component.get("mass_solar") else None,
                 f"{component['age_gy']:.1f} billion years old" if component.get("age_gy") is not None else None,
                 f"[Fe/H] {component['metallicity_fe_h']:+.2f}" if component.get("metallicity_fe_h") is not None else None]
        lines.append("<p>" + esc(", ".join(fact for fact in facts if fact).capitalize()) + ".</p>")
    lines.append(_container_contents_html(listing))
    return "".join(lines)


def _container_page(db, kind, printed_id, found):
    """The page of a globular cluster or a superbubble (UX.184): where it lies, its stored properties and what sits
    inside it. It has no tree and is no endpoint of a course."""
    ref = f"{kind}:{printed_id}"
    container = apiclient.get_container(db, printed_id)
    listing = apiclient.get_container_contents(db, printed_id)
    name = cluster_name(found["name"], printed_id) if kind == "globular_cluster" else found["name"] or f"{KIND_LABELS[kind]} {printed_id}"
    return render_page(
        "item.html",
        title=name,
        section="galaxy",
        breadcrumbs=_crumbs(found, name),
        description=f"The {KIND_LABELS[kind].lower()} {name}: where it lies, what it is and what sits inside it.",
        kind=kind,
        kind_label=KIND_LABELS[kind],
        object_id=printed_id,
        former=formerly.view(found.get("former_designations")),
        facts=trusted_html(_container_facts(container, found, listing)),
        **annotated_sheet(apiclient.get_object_sheet(db, ref), found),
        tree="",
        location=location(found["parents"], None),
        bookmark=bookmark(kind, endpoint(kind, printed_id), name, item_url(ref)),
        nav_links=None,
        nearby_url=None,
        admin=current_admin(),
        object_ref=ref,
    )


def _moon_system_url(system_id, kind, printed_id, row):
    """MAP.308: the System Map's moon system map of a planet that has moons (the system page opens the diagram that holds
    a `?scene=`); a planet without moons, and anything but a planet, has none."""
    if kind != "planet" or row is None or not (row.get("moons") or row.get("irregular_moons")):
        return None
    return page_url("system", system_id=system_id, scene=f"planet-{row['id']}" if row.get("moons") else f"planet-{row['id']}-irregular")    # GEN.1086: a planet with only irregular moons opens theirs


def _irregular_moons_url(db, kind, ref):
    """GEN.1086: the list of the irregular moons a planet keeps, when it keeps any; nothing for another kind, a planet with none or when the API cannot say."""
    if kind != "planet":
        return None
    try:
        kept = apiclient.get_irregular_moons(db, ref)["moons"]
    except (apiclient.NotFoundError, apiclient.ApiError):    # the page does not wait on a second call: without the list it just has no link
        return None
    return page_url("irregular_moons_page", planet_ref=ref) if kept else None


def render_item(kind, printed_id):
    """The page of one star, planet, moon, belt, comet, facility, globular cluster or superbubble; a missing one is a 404.
    A POST with an `edit_action` is the admin's Regenerate or Delete of a body in a system (`_edit_post`)."""
    ref = f"{kind}:{printed_id}"
    post = request.method == "POST"
    db = db_name()
    try:
        found = apiclient.get_object(db, ref)
    except apiclient.NotFoundError:
        abort(404)
    if kind == "facility":
        return _facility_page(db, printed_id, found)
    if kind in objectref.CONTAINER_KINDS:
        return _container_page(db, kind, printed_id, found)
    system = parent_of(found, "system")
    if system is None:
        free_planet = parent_of(found, "rogue_planet")
        if free_planet is None:
            abort(404)
        return _free_moon_page(db, kind, printed_id, found, free_planet)    # DB.94: no system, so no system description to read; a moon has its own (UX.138)
    system_id = system["ref"].partition(":")[2]
    if post and "edit_action" in request.form:
        return _edit_post(kind, printed_id, system_id)
    detail = apiclient.get_system(db, system_id)
    row = _find(detail, kind, printed_id)
    document = apiclient.get_system_description(db, system_id)
    piece = _section(document, ref)
    name = found["name"]
    label = KIND_LABELS[kind]
    parents = found["parents"]
    chain_parents = parents
    if row is not None:
        chain_parents = [p for p in parents if p["kind"] != "planet"] + chain_places(detail, kind, row)
    previous, following = neighbours(detail, kind, row) if row is not None else (None, None)
    sheet = apiclient.get_object_sheet(db, ref)
    species = dominant_species(db, kind, row) if row is not None else None
    children = apiclient.get_object_children(db, ref, limit=TREE_PAGE)
    tree = tree_panel(ref, name, children)
    admin = _admin_context(kind, printed_id, system_id)
    nav_ref = endpoint(kind, printed_id)
    return render_page(
        "item.html",
        title=name,
        section="systems",
        breadcrumbs=_crumbs({"parents": chain_parents}, name),
        description=f"The {label.lower()} {name}: where it is, what it is like and everything stored about it.",
        kind=kind,
        kind_label=label,
        habitability={**found, "life_class_id": (row or {}).get("life_class_id")} if kind in ("planet", "moon") else None,
        chips=trusted_html(chips_html(row, page_url("habitability_levels"))) if kind in ("planet", "moon") and row else "",
        facilities=hosted_facilities(db, system_id, kind, row) if row is not None else "",
        species=species,
        object_id=printed_id,
        former=formerly.view(found.get("former_designations")),
        facts=trusted_html(blocks_html(piece["blocks"], _ref_link) if piece else ""),
        example=bodyview.view(kind, row, detail["stars"], detail["planets"], detail["belts"]) if row is not None else None,
        day_counter=day_counter.counter(row, kind) if kind in ("planet", "moon") and row is not None else None,
        life_air=life_air_view(db, kind, printed_id, row),
        **annotated_sheet(sheet, found),
        **({"planet": planet_sections(name, row, sheet, species, piece, life_readings_view(db, kind, printed_id, row))} if kind in ("planet", "moon") else {}),
        tree=tree,
        tree_marks=tree_has_marks(children),
        location=location(chain_parents, detail.get("inside"), found.get("cluster")),
        previous=previous,
        following=following,
        system_url=page_url("system", system_id=system_id),
        system_name=esc(system["name"]),
        moon_system_url=_moon_system_url(system_id, kind, printed_id, row),
        bookmark=bookmark(kind, nav_ref, name, item_url(ref)),
        nav_links={"from": nav_url(origin=nav_ref), "to": nav_url(destination=nav_ref)},
        nearby_url=nearby_url(nav_ref),
        admin=current_admin(),
        edit=admin,
        object_ref=ref,
        belt_info_url=page_url("belt_info_page", belt_ref=ref) if kind == "belt" else None,
        irregular_moons_url=_irregular_moons_url(db, kind, ref),
    )


def object_page_response(ref):
    """The response for `/object/<ref>`: the redirect to a page the site already has, the item page, or a 404."""
    try:
        kind, printed_id = objectref.parse_public(ref)
    except ValueError:
        abort(404)
    if kind in OWN_PAGE_KINDS:
        return redirect(own_page_url(kind, printed_id), code=302)
    return render_item(kind, printed_id)
