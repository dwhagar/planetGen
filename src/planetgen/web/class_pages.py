# planetgen/web/class_pages.py

"""
The class reference pages, built from `planetgen/web/lib/classref.py`'s catalog (made
once when the site starts, from the generator's own tables):

- `/classes`: every class type, with how many classes each has.
- `/classes/<type_slug>`: one type's classes, each linking to its page.
- `/classes/<type_slug>/<code>`: one class's facts.

The help pages that are not a module of their own are here too, under the Help menu with the class pages:

- `/help`: the index of every help page (`lib/help_registry.py`).
- `/help/habitability`: the equipment levels and the domain colors.
- `/help/sky` (VIEW.38): the sky behind a system in the System View.
- `/help/life`, `/help/life/<topic>` and `/help/life/classes/<number>` (DOC.84): the kinds of life, the scales and
  stages, and the life classes (`lib/life_help.py`).

An unknown type or code is a 404. `class_url` is what the system,
phenomenon and other pages use to link a class label here.
"""

from flask import abort, redirect
from markupsafe import Markup

from planetgen.physics import class_code
from planetgen.web.lib import habitability_ref, help_registry, life_help, sky_help  # noqa: F401  (each registers its help page)
from planetgen.web.lib.classref import alphabetical, catalog, class_entry, class_type, class_url_parts

from . import bp
from .helpers import crumb, page_url, population_status, render_page


def class_url(type_slug, code):
    """
    The URL of a class's page, or `None` when `code` is not a class of
    that type (an old or unknown value stays plain text). Needs a request
    or app context (`page_url`).
    """
    parts = class_url_parts(type_slug, code)
    if parts is None:
        return None
    return page_url("class_page", type_slug=parts[0], code=parts[1])


def _plain(summary):
    """A class summary as the page's plain-text description: one with formulas written out (UX.149) loses its tags."""
    return summary.striptags() if isinstance(summary, Markup) else summary


CODE_TYPES = ("planet", "rogue-planet")
"""tuple: The class types whose codes are a letter and a digit (GEN.2072: their pages point to the class-code table of `/classes`)."""


def codes_url():
    """The URL of the class-code table (the digit help), an anchor of the `/classes` page. Needs a request or app context."""
    return page_url("classes") + "#class-codes"


def _code_rows():
    """The rows of the class-code table (`physics/class_code.py` `DIGIT_HELP`): `{digit, position, differs}`."""
    return [{"digit": digit, "position": position, "differs": differs} for digit, position, differs in class_code.DIGIT_HELP]


@bp.route("/classes")
def classes():
    """Every class type."""
    rows = [{
        "name": entry["name"],
        "url": page_url("class_type_page", type_slug=slug),
        "summary": entry["summary"],
        "count": len(entry["classes"]),
    } for slug, entry in catalog().items()]
    rows = alphabetical(rows)
    return render_page(
        "classes.html",
        title="Classes",
        section="classes",
        breadcrumbs=[crumb("Classes")],
        description="Every class of star, planet, nebula, and other object this galaxy survey assigns.",
        rows=rows,
        code_rows=_code_rows(),
        population=_population_links(),
    )


def _population_links():
    """The Species and Polities pages, listed beside the classes once
    population data exists."""
    status = population_status()
    links = []
    if status["species"]:
        links.append({"label": "Species", "url": page_url("species")})
    if status["polities"]:
        links.append({"label": "Polities", "url": page_url("polities")})
    return links


@bp.route("/help")
def help_index():
    """The help index: every help page of `web/lib/help_registry.py` under its category, with the pages beneath it (the class types, the
    life topics and the life classes) read from the program's tables."""
    groups = []
    for category in help_registry.categories():
        topics = []
        for topic in category["topics"]:
            topics.append({
                "label": topic.label, "summary": topic.summary, "url": page_url(topic.endpoint),
                "children": [{"label": child.label, "summary": child.summary, "url": page_url(child.endpoint, **child.values)}
                             for child in help_registry.children(topic)]})
        groups.append({"title": category["title"], "summary": category["summary"], "slug": category["slug"], "topics": topics})
    return render_page(
        "help_index.html",
        title="Help",
        section="help",
        breadcrumbs=[crumb("Help")],
        description="Every help page: the classes, the properties, the habitability ratings, and the kinds of life.",
        groups=groups,
    )


@bp.route("/help/habitability")
def habitability_levels():
    """UX.90, UX.180: what the equipment levels and PHI-6 colors on the planet pages mean. The symbols, life scores
    and chips on every page link to its sections (UX.181)."""
    return render_page(
        "habitability.html",
        title="Habitability",
        section="help",
        breadcrumbs=[crumb("Habitability")],
        description="What the equipment levels, the Blue to Red domain colors and the Habitable chips mean.",
        **habitability_ref.page(),
    )


def _life_help_href(topic, number=None):
    """The address of a life help page (`life_help.page`'s `href`)."""
    if number is not None:
        return page_url("life_help_class", number=number)
    return page_url("life_help_page") if topic == "kinds" else page_url("life_help_topic", topic=topic)


def _render_life_help(topic, number=None):
    """The page of the life help for `topic` (and, under `classes`, the class `number`); a 404 for one `life_help.page` has
    nothing for."""
    built = life_help.page(topic, number, _life_help_href)
    if built is None:
        abort(404)
    return render_page(
        "life_help.html",
        title=built["title"],
        section="help",
        breadcrumbs=[crumb("Life", "life_help_page")] + ([crumb(built["title"])] if built["topic"] != "kinds" else []),
        description=built["description"],
        page=built,
    )


@bp.route("/help/sky")
def sky_help_page():
    """VIEW.38: what the stars, the glow and the clouds behind a system in the System View are, and how to read them."""
    built = sky_help.page()
    return render_page(
        "sky_help.html",
        title=built["title"],
        section="help",
        breadcrumbs=[crumb("The sky behind a system")],
        description=built["description"],
        page=built,
    )


@bp.route("/help/life")
def life_help_page():
    """DOC.84: the four kinds of life (microbes, flora, fauna, sentient life), with links to the pages on the scales, the stages and the classes."""
    return _render_life_help("kinds")


@bp.route("/help/life/<topic>")
def life_help_topic(topic):
    """DOC.84: one page of the life help: `abundance`, `trend`, `security`, `suitability`, `stages` or `classes`."""
    if topic == "kinds":
        abort(404)
    return _render_life_help(topic)


@bp.route("/help/life/classes/<int:number>")
def life_help_class(number):
    """DOC.84: one life class (1 to 9): what it drinks, eats, breathes and gives off, where it can live and how sure we are."""
    return _render_life_help("classes", number)


@bp.route("/classes/<type_slug>")
def class_type_page(type_slug):
    """One type's table of classes."""
    entry = class_type(type_slug)
    if entry is None:
        abort(404)
    rows = [{
        "code": code,
        "url": page_url("class_page", type_slug=type_slug, code=code),
        "name": item["name"],
        "summary": item["summary"],
    } for code, item in entry["classes"].items()]
    return render_page(
        "class_type.html",
        title=entry["name"],
        section="classes",
        breadcrumbs=[crumb("Classes", "classes"), crumb(entry["name"])],
        description=_plain(entry["summary"]),
        class_type=entry,
        rows=rows,
        codes_url=codes_url() if type_slug in CODE_TYPES else None,
    )


@bp.route("/classes/<type_slug>/<code>")
def class_page(type_slug, code):
    """One class's facts."""
    entry = class_type(type_slug)
    item = class_entry(type_slug, code)
    if item is None:
        parts = class_url_parts(type_slug, code) if type_slug in ("planet", "rogue-planet") else None      # GEN.1208: a written class code ("F2") goes to the page of its letter
        if parts is not None and parts[1] != code:
            return redirect(page_url("class_page", type_slug=parts[0], code=parts[1]), code=301)
        abort(404)
    # A letter reads well after its label ("Planet class M"); a word code
    # ("jupiter_family") is shown by its name instead.
    title = f"{entry['label']} {code}" if len(code) <= 3 else item["name"]
    return render_page(
        "class.html",
        title=title,
        section="classes",
        breadcrumbs=[crumb("Classes", "classes"), crumb(entry["name"], "class_type_page", type_slug=type_slug),
                     crumb(title)],
        description=_plain(item["summary"]),
        class_type=entry,
        type_url=page_url("class_type_page", type_slug=type_slug),
        item=item,
        codes_url=codes_url() if type_slug in CODE_TYPES else None,
    )
