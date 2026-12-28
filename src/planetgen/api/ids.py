# planetgen/api/ids.py

"""
Object IDs as the API's public reference (API.23).

Row ids (`star_systems.id` and the rest) stay the foreign and join keys inside the database and the
code that queries it; what the API, the pages, the URLs and `objectref` carry is the object's ID:
the 96-bit `uid` column printed as `00FA10001804D2-0000005-000` (`galaxy/object_uid.py`), or for a sector
its designation printed as hex (`galaxy/uid.py`). This module is the one place that turns one into
the other:

- `row_id` / `row_ids` look a printed ID up in the object tables, `printed` / `printed_many` go the
  other way, in batches;
- `UidConverter` (the `uid` URL converter) accepts the printed forms in a route and returns the text
  upper-cased, so a page route needs no database to carry one;
- `resolve_view_args` turns the printed IDs in a route's URL into row ids before the view runs, so
  every view keeps working with row ids: the app's `before_request` hook (`_resolve_request_ids`) calls
  it for a route anyone may ask, and `authz.require_admin` (through `resolve_kwargs`) for a route that
  needs an admin, once the caller is known;
- `translate` rewrites the row ids in a JSON answer into printed IDs, at the places `ID_PATHS` lists
  for the endpoint, in one query per kind.

A kind prefix (`planet:00FA...`) is only a hint: the IDs of the object tables are unique on their own.
"""

import re
from collections import defaultdict, namedtuple

from werkzeug.routing import BaseConverter, ValidationError

from planetgen.db import designation_rows, kind_tables
from planetgen.galaxy import designations, object_uid, uid as sector_uid

SECTOR = "sector"
"""str: The kind of a sector, whose ID is a plain integer (its designation)."""

OBJECT_TABLES = kind_tables.kind_tables("uid", order="ids")
"""dict: Each kind with a 96-bit `uid` column and the table that holds it. A phenomenon's kind is its type."""

PHENOMENON_KINDS = tuple(kind_tables.kind_tables("phenomenon", order="phenomenon_kinds"))
"""tuple: The kinds a generic `phenomenon` rule can resolve to (the row's `type`)."""

CONTAINER_KINDS = ("globular_cluster", "superbubble")
"""tuple: The kinds of container (UX.184): both are rows of `galaxy_containers`, told apart by its `kind` column."""

CONTAINER_TABLE = "galaxy_containers"
"""str: The table both container kinds are rows of."""

PRINTED_PATTERN = r"[0-9A-Fa-f]+(?:-[0-9A-Fa-f]+){0,2}"
"""str: What a printed ID looks like in a URL (the exact digit counts are checked by `parse`)."""

_SECTOR_RE = re.compile(r"^[0-9A-F]{1,16}$")
"""re.Pattern: A sector's printed ID once upper-cased: 1 to 16 hex digits."""
CHUNK = 1000
"""int: Ids looked up per query."""


class IdError(ValueError):
    """Text that is not a printed ID."""


def _table(kind):
    """The table that holds the rows of `kind`: `sectors`, `CONTAINER_TABLE` for the two container kinds, else the
    kind's own in `OBJECT_TABLES`. Raises `IdError` for a kind that is none of those."""
    if kind == SECTOR:
        return "sectors"
    if kind in CONTAINER_KINDS:
        return CONTAINER_TABLE
    try:
        return OBJECT_TABLES[kind]
    except KeyError:
        raise IdError(f"unknown object kind: {kind!r}") from None


def former_designations(conn, kind, row_id):
    """The `former_designations` field of the JSON of object `row_id` of `kind` (any kind `_table` knows, a sector included): the names and IDs
    it used to have, newest first (`designations.former_json`); `[]` for an object that never changed."""
    return designation_rows.former_designations(conn, _table(kind), row_id)


def parse(kind, text):
    """
    The stored value a printed ID names: an int for a sector, the 12 bytes for any other kind.

    Raises:
        IdError: For text that is not that kind's printed ID.
    """
    cleaned = str(text).strip().upper()
    if kind == SECTOR:
        if not _SECTOR_RE.match(cleaned):
            raise IdError(f"a sector ID is hex digits, got {text!r}")
        return int(cleaned, 16)
    _table(kind)
    try:
        return object_uid.to_bytes(object_uid.parse_id(cleaned))
    except ValueError as exc:
        raise IdError(str(exc)) from None


def format_stored(kind, value):
    """The printed form of a stored `uid` value (an int for a sector, bytes otherwise); `None` stays `None`."""
    if value is None:
        return None
    if kind == SECTOR:
        return sector_uid.format_sector_uid(int(value))
    return object_uid.format_id(object_uid.from_bytes(bytes(value)))


def looks_printed(text):
    """Whether `text` could be a printed ID (any kind)."""
    return bool(re.fullmatch(PRINTED_PATTERN, str(text).strip()))


def row_ids(conn, kind, printed_ids):
    """`{printed: row id}` for the printed IDs of `kind` that exist (the spelling is normalized to the
    upper-case printed form). Text that is not an ID is left out like one that names nothing."""
    table = _table(kind)
    wanted = {}
    for text in printed_ids:
        try:
            value = parse(kind, text)
            wanted[value] = format_stored(kind, value)
        except IdError:
            continue
    found = {}
    values = list(wanted)
    for start in range(0, len(values), CHUNK):
        chunk = values[start:start + CHUNK]
        marks = ", ".join("?" for _ in chunk)
        # A cluster's ID must not name a superbubble: both kinds share one table.
        only = " AND kind = ?" if kind in CONTAINER_KINDS else ""
        args = [*chunk, kind] if only else chunk
        for row in conn.execute(f"SELECT id, uid FROM {table} WHERE uid IN ({marks}){only}", args).fetchall():
            stored = int(row["uid"]) if kind == SECTOR else bytes(row["uid"])
            found[wanted[stored]] = row["id"]
    if kind == SECTOR:
        found.update(_unplaced_sectors(conn, wanted, found))
    return found


def _unplaced_sectors(conn, wanted, found):
    """`{printed: row id}` for the IDs among `wanted` that name a sector made by hand before it had a stored ID:
    one with no grid address and no `uid`, whose ID is `uid.unplaced_sector_uid(id)`."""
    base = sector_uid.UNPLACED_SECTOR_BASE
    out = {}
    for value, text in wanted.items():
        if text in found or not base < value < 2 * base:
            continue
        row = conn.execute("SELECT id FROM sectors WHERE id = ? AND uid IS NULL AND shell_index IS NULL",
                           (value - base,)).fetchone()
        if row is not None:
            out[text] = row["id"]
    return out


def row_id(conn, kind, printed_id):
    """The row id of the object a printed ID names, or `None`."""
    try:
        text = format_stored(kind, parse(kind, printed_id))
    except IdError:
        return None
    return row_ids(conn, kind, [text]).get(text)


def printed_many(conn, kind, ids):
    """`{row id: printed ID}` for the rows of `kind` among `ids`. A sector with no stored ID gets the ID it would
    be given (its designation from its address, else `uid.unplaced_sector_uid`)."""
    table = _table(kind)
    unique = sorted({int(i) for i in ids if i is not None})
    out = {}
    for start in range(0, len(unique), CHUNK):
        chunk = unique[start:start + CHUNK]
        marks = ", ".join("?" for _ in chunk)
        if kind == SECTOR:
            rows = conn.execute(
                f"SELECT id, uid, shell_index, band_index, wedge_index FROM sectors WHERE id IN ({marks})",
                chunk).fetchall()
            for row in rows:
                out[row["id"]] = format_stored(SECTOR, _sector_value(row))
        else:
            for row in conn.execute(f"SELECT id, uid FROM {table} WHERE id IN ({marks})", chunk).fetchall():
                out[row["id"]] = format_stored(kind, row["uid"])
    return out


def _sector_value(row):
    """The value a `sectors` row's ID prints: its stored `uid`, else the designation its grid address gives
    (`uid.sector_uid`), else the stand-in of a sector made by hand with no address (`uid.unplaced_sector_uid`)."""
    if row["uid"] is not None:
        return row["uid"]
    if row["shell_index"] is not None:
        return sector_uid.sector_uid(row["shell_index"], row["band_index"], row["wedge_index"])
    return sector_uid.unplaced_sector_uid(row["id"])


def printed(conn, kind, row_id_):
    """The printed ID of one row, or `None` when there is no such row."""
    return printed_many(conn, kind, [row_id_]).get(int(row_id_))


_REF_FORM = re.compile(r"^(?:([a-z_]+):)?(" + PRINTED_PATTERN + ")$")
"""re.Pattern: A public reference as `resolve_ref` reads it: an optional `<kind>:` and a printed ID."""


def resolve_ref(conn, text):
    """
    The row-id reference (`system:12`, `objectref.parse`'s form) of a public reference: `<kind>:<printed ID>`
    (a bare three-part ID is a system's). A kind the API does not speak IDs for yet still takes its row id.

    Returns:
        str or None: `None` when the reference is well formed but names nothing.

    Raises:
        IdError: For text that is not a reference.
    """
    from planetgen.galaxy import objectref

    match = _REF_FORM.match(str(text).strip())
    if not match:
        raise IdError(f"not an object reference: {text!r}")
    kind, written = match.group(1), match.group(2).upper()
    if kind is None:
        if "-" not in written:
            raise IdError(f"not an object reference: {text!r}")
        kind = "system"
    if kind not in objectref.KINDS:
        raise IdError(f"unknown object kind: {kind!r}")
    if kind in ACTIVE_KINDS:
        parse(kind, written)  # IdError for text that cannot be this kind's ID
        found = row_id(conn, kind, written)
    elif written.isdigit():
        found = int(written)
    else:
        raise IdError(f"a {kind} is written with its row number for now, got {text!r}")
    return None if found is None else objectref.format(kind, found)


class RetiredAnswer(namedtuple("RetiredAnswer", ["status", "message", "extra", "headers"])):
    """What a request for a retired ID gets (GEN.1139): the status (301, 409 or 410), the words, the keys for the error body and the headers."""


def redirect_location(path, query, retired_text, current_text):
    """`path` with the segment that is the retired ID (whatever its case) replaced by the current one, and the query string kept."""
    segments = [current_text if segment.upper() == retired_text.upper() else segment for segment in path.split("/")]
    return "/".join(segments) + (f"?{query}" if query else "")


def retired_answer(conn, kind, text, method):
    """
    What a printed ID that names no object now says if an object once had it: `None` when nobody did (or `kind` is a sector or a container,
    whose IDs do not change); otherwise a `RetiredAnswer` by `designations.status_of`: a read is a 301 to the object's current ID, a write a
    409 that does nothing, the ID of a deleted object a 410. The body names the current ID (`id`), the one asked for (`retired_id`) and the
    `former_designations` of the object, newest first. One indexed read, made only when the live lookup missed.
    """
    if kind not in ACTIVE_KINDS or kind == SECTOR or kind in CONTAINER_KINDS:
        return None
    table = _table(kind)
    try:
        uid = object_uid.parse_id(str(text).strip().upper())
    except ValueError:
        return None
    row = designation_rows.retired_uid(conn, uid)
    if row is None or row.object_kind != table:
        return None
    current = conn.execute(f"SELECT uid FROM {table} WHERE id = ?", (row.object_row_id,)).fetchone()
    resolution = designations.resolve_uid(uid, lambda _uid: None, [row])
    exists = current is not None and resolution.status == designations.REDIRECT
    if resolution.status == designations.REDIRECT and not exists:
        resolution = designations.Resolution(designations.GONE, table, row.object_row_id, (row,))  # the row went without its tombstone
    status = designations.status_of(method, resolution)
    asked = object_uid.format_id(uid)
    extra = {"retired_id": asked, "former_designations": designations.former_json(designation_rows.history(conn, table, row.object_row_id))}
    if not exists:
        extra["gone_epoch"] = row.gone_epoch
        return RetiredAnswer(status, f"the {kind} that had ID {asked} was deleted", extra, None)
    now = format_stored(kind, current["uid"])
    extra["id"] = now
    if status == designations.STATUS_REDIRECT:
        return RetiredAnswer(status, f"{asked} is now {now}", extra, {"X-Designation-Formerly": asked})
    return RetiredAnswer(status, f"{asked} is a retired ID of the {kind} that is now {now}; nothing was changed", extra, None)


class UidConverter(BaseConverter):
    """The `uid` URL converter: a printed ID of any kind, upper-cased. It checks the shape only, so a page route
    needs no database; the API resolves it with `resolve_view_args`."""

    regex = PRINTED_PATTERN

    def to_python(self, value):
        """The URL's text upper-cased: what the view (or the resolver before it) is handed."""
        return value.upper()

    def to_url(self, value):
        """The upper-cased printed ID for a URL being built (`url_for`); `ValidationError` for a value that is not
        shaped like one."""
        text = str(value).strip().upper()
        if not looks_printed(text):
            raise ValidationError(f"not an object ID: {value!r}")
        return text


# URL arguments of the API that carry an ID, and the kind each names. A `phenomenon_id` takes the kind of
# the route's `phenomenon_type` argument, and a `body_id` the kind its URL names (`BODY_URL_KINDS`).
VIEW_ARG_KINDS = {
    "sector_id": SECTOR,
    "system_id": "system",
    "star_id": "star",
    "planet_id": "planet",
    "moon_id": "moon",
    "facility_id": "facility",
    "body_id": "body",
    "phenomenon_id": "phenomenon",
    "nebula_id": "nebula",
}


BODY_URL_KINDS = {"planets": "planet", "moons": "moon", "belts": "belt", "comets": "comet", "stars": "star"}
"""dict: The first path segment after `/api/` of a body route -> the kind its `body_id` names."""


def resolve_view_args(conn_factory, view_args, abort_not_found, fallback=None, body_kind=None, retired=None):
    """
    Replaces the printed IDs in `view_args` (in place) with row ids. `conn_factory()` opens the request's
    read-only connection when an ID has to be looked up; `abort_not_found(message)` is called, and must
    raise, for an ID that names nothing; when it returns, `fallback` stands in. `retired(kind, text)`,
    when given, is asked first about an ID that names nothing now (GEN.1139): it raises for an ID an
    object once had.
    """
    for name, kind in VIEW_ARG_KINDS.items():
        if name not in view_args:
            continue
        if kind == "phenomenon":
            kind = view_args.get("phenomenon_type")
        elif kind == "body":
            kind = body_kind
        text = view_args[name]
        found = row_id(conn_factory(), kind, text) if kind in ACTIVE_KINDS else None
        if found is None:
            if retired is not None and kind in ACTIVE_KINDS:
                retired(kind, text)
            abort_not_found(f"no {kind or 'object'} with ID {text}")
            found = fallback
        view_args[name] = found


ACTIVE_KINDS = frozenset(("sector", "system", "star", "planet", "moon", "belt", "comet", "facility",
                          *CONTAINER_KINDS, *PHENOMENON_KINDS))
"""frozenset: The kinds whose IDs the API speaks."""

KEY_KINDS = {
    "sector_id": "sector",
    "star_system_id": "system",
    "system_id": "system",
    "capital_system_id": "system",
    "star_id": "star",
    "planet_id": "planet",
    "moon_id": "moon",
    "belt_id": "belt",
    "comet_id": "comet",
    "facility_id": "facility",
    "host_id": "host",
    "parent_id": "parent",
    "neighbor_system_id": "system",
    "first_star_system_id": "system",
    "first_sector_id": "sector",
    "nebula_id": "nebula",
    "compact_remnant_neutron_star_id": "neutron_star",
    "compact_remnant_black_hole_id": "black_hole",
    "inside_nebula_id": "nebula",
    "inside_remnant_id": "supernova_remnant",
    "homeworld_planet_id": "planet",
    "lagrange_host_id": "planet",      # the giant a planet at L4 or L5 follows (GEN.1151)
    "asteroid_belt_id": "belt",
    "asteroid_field_id": "asteroid_field",
    "ref": "ref",
}
"""dict: Keys that name the same kind wherever they appear in an answer that has rules."""

_REF_TEXT = re.compile(r"^([a-z_]+):(\d+)$")
"""re.Pattern: A row-id reference inside an answer, `<kind>:<row id>` (`objectref`'s form)."""
_NAV_KEY = re.compile(r"^phenomenon:([a-z_]+):(\d+)$")
"""re.Pattern: A NAV node key that names a phenomenon by its row id: `phenomenon:<type>:<row id>`."""


def _kind_of(kind, container, context):
    """A rule's kind. `phenomenon` is the row's own `type` (else the route's `phenomenon_type`) and `by-kind` is the
    row's own `kind`."""
    if kind == "phenomenon":
        if isinstance(container, dict) and isinstance(container.get("type"), str):
            return container["type"]
        return context.get("phenomenon_type")
    if kind == "by-kind":
        return container.get("kind") if isinstance(container, dict) else None
    if kind == "parent":
        return container.get("parent_type") if isinstance(container, dict) else None
    if kind == "host":
        host_type = container.get("host_type") if isinstance(container, dict) else None
        return {"asteroid_belt": "belt", "space": "sector"}.get(host_type, host_type)
    return kind


def _targets(kind, value, container, context):
    """`[(kind, row id)]` the value at a rule names: nothing for a value this rule does not apply to."""
    if kind == "ref":
        match = _REF_TEXT.match(value) if isinstance(value, str) else None
        return [(match.group(1), int(match.group(2)))] if match else []
    if kind == "navkey":
        if isinstance(value, int) and not isinstance(value, bool):
            return [("system", value)]
        match = _NAV_KEY.match(value) if isinstance(value, str) else None
        return [(match.group(1), int(match.group(2)))] if match else []
    if isinstance(value, int) and not isinstance(value, bool):
        return [(_kind_of(kind, container, context), value)]
    return []


def _replacement(kind, value, container, maps, context):
    """The value with its row id replaced by the printed ID, else `value` itself."""
    found = _targets(kind, value, container, context)
    if not found:
        return value
    target_kind, row = found[0]
    text = maps.get(target_kind, {}).get(row)
    if text is None:
        return value
    if kind == "ref":
        return f"{target_kind}:{text}"
    if kind == "navkey" and isinstance(value, str):
        return f"phenomenon:{target_kind}:{text}"
    return text


class _Rules(dict):
    """`rules` plus the patterns of its wildcard paths: a `*` stands for one key, which may itself hold dots (`nodes.*.placed[].id`, key `1.3.4.2`)."""

    def __init__(self, rules):
        """`rules` (`{path: kind}`) kept as the dict itself, with `wild`: `[(compiled pattern, kind)]` for the paths
        that hold a `*`."""
        super().__init__(rules)
        self.wild = [(re.compile("^" + re.escape(path).replace(r"\*", r"[^\[\]]+") + "$"), kind)
                     for path, kind in rules.items() if "*" in path]


def _rule(rules, here, key):
    """The kind of the rule that applies at the path `here`: the path's own rule, else the first wildcard rule that
    matches it, else `KEY_KINDS`' kind for the key itself; `None` when none does."""
    kind = rules.get(here)
    if kind is None and getattr(rules, "wild", None):
        kind = next((found for pattern, found in rules.wild if pattern.match(here)), None)
    return kind or (KEY_KINDS.get(key) if isinstance(key, str) else None)


def _want(wanted, kind, value, container, context):
    """Adds the row ids the value at a rule names to `wanted` (`kind -> row ids`), for the kinds the API speaks."""
    for target_kind, row in _targets(kind, value, container, context):
        if target_kind in ACTIVE_KINDS:
            wanted[target_kind].add(row)


def _collect(node, path, rules, wanted, context):
    """Adds the `kind -> row ids` every rule match under `node` names to `wanted`."""
    if isinstance(node, dict):
        for key, value in node.items():
            here = f"{path}.{key}" if path else str(key)
            kind = _rule(rules, here, key)
            if kind is not None:
                _want(wanted, kind, value, node, context)
            keys_kind = rules.get(here + "{}")
            if keys_kind is not None and isinstance(value, dict):
                for raw in value:
                    _want(wanted, keys_kind, int(raw) if str(raw).isdigit() else raw, value, context)
            _collect(value, here, rules, wanted, context)
    elif isinstance(node, list):
        here = path + "[]"
        kind = rules.get(here)
        for value in node:
            if kind is not None:
                _want(wanted, kind, value, node, context)
            _collect(value, here, rules, wanted, context)


def _rebuild(node, path, rules, maps, context):
    """A copy of `node` with the rule matches replaced by printed IDs (containers are copied, leaves shared)."""
    if isinstance(node, dict):
        out = {}
        for key, value in node.items():
            here = f"{path}.{key}" if path else str(key)
            kind = _rule(rules, here, key)
            if kind is not None and not isinstance(value, (dict, list)):
                value = _replacement(kind, value, node, maps, context)
            else:
                value = _rebuild(value, here, rules, maps, context)
                keys_kind = rules.get(here + "{}")
                if keys_kind is not None and isinstance(value, dict):
                    value = {(_replacement(keys_kind, int(k) if str(k).isdigit() else k, value, maps, context)
                              if str(k).isdigit() or keys_kind in ("navkey", "ref") else k): v for k, v in value.items()}
            out[key] = value
        return out
    if isinstance(node, list):
        here = path + "[]"
        kind = rules.get(here)
        return [_replacement(kind, value, node, maps, context)
                if kind is not None and not isinstance(value, (dict, list)) else _rebuild(value, here, rules, maps, context)
                for value in node]
    return node


def translate(data, rules, conn, context=None):
    """
    A copy of `data` (a JSON answer) with the row ids that `rules` name replaced by printed IDs, one query per kind.
    `conn` is an open connection, or a function that opens one when an ID has to be looked up. `rules` is `{path: kind}` where a path is dotted keys with `[]` for each list level (`items[].id`,
    `route.path[]`); a path ending in `{}` renames the keys of that object (they are ids too). A kind is an
    object kind, or `phenomenon` (the row's `type`, else the route's `phenomenon_type` from `context`),
    `by-kind` (the row's `kind`), `ref` (an object reference `kind:id`) or `navkey` (a system id or a
    `phenomenon:type:id` NAV node). The keys in `KEY_KINDS` are translated wherever they appear. Only the kinds in
    `ACTIVE_KINDS` are; an id that names no row is left as it is. `data` itself is not touched, so a cached
    answer stays in row ids.
    """
    context = context or {}
    rules = _Rules(rules)
    wanted = defaultdict(set)
    _collect(data, "", rules, wanted, context)
    wanted = {kind: ids for kind, ids in wanted.items() if kind in ACTIVE_KINDS and ids}
    if not wanted:
        return data
    conn = conn() if callable(conn) else conn
    maps = {kind: printed_many(conn, kind, ids) for kind, ids in wanted.items()}
    return _rebuild(data, "", rules, maps, context)


def _api_request():
    """Whether the request is to the JSON API (a path under `/api/`)."""
    from flask import request

    return request.path.startswith("/api/")


def _uncharted_cell_of(conn, printed):
    """The `(shell, band, wedge)` a printed sector ID names when no sector row has it but the cell holds a waiting object and is not charted (OPS.154), else `None`."""
    from planetgen.db import query

    if row_id(conn, SECTOR, printed) is not None:
        return None
    address = query.sector_address_of_uid(printed)
    return address if address is not None and query.virtual_cells_listed(conn) and query.uncharted_cell_has_no_row(conn, address) else None


def _resolve(view_args, strict):
    """Replaces the printed IDs in `view_args` (in place) with row ids. With `strict` an ID that names nothing ends
    in a 404; otherwise row 0 (which names nothing) stands in."""
    from flask import request
    from planetgen.api.common import ApiError
    from planetgen.api.routes import get_db

    def missing(message):
        """`resolve_view_args`' `abort_not_found`: a 404 when `strict`; otherwise it returns and row 0 stands in."""
        if strict:
            raise ApiError(message, 404)

    def retired(kind, text):
        """`resolve_view_args`' `retired`: ends the request with the answer of an ID an object once had (a 301 with
        its `Location`, a 409 or a 410, GEN.1139) and returns when no object ever had it."""
        answer = retired_answer(get_db(), kind, text, request.method)
        if answer is None:
            return
        headers = answer.headers
        if answer.status == designations.STATUS_REDIRECT:
            headers = {**headers, "Location": redirect_location(request.path, request.query_string.decode("utf-8"), text, answer.extra["id"])}
        raise ApiError(answer.message, answer.status, extra=answer.extra, headers=headers)

    segments = request.path.split("/")
    body_kind = BODY_URL_KINDS.get(segments[2]) if len(segments) > 2 else None
    if request.endpoint == "api.sector_detail" and "sector_id" in view_args:       # OPS.154: an uncharted cell with no sector row answers by its designation
        cell = _uncharted_cell_of(get_db(), view_args["sector_id"])
        if cell is not None:
            view_args["sector_id"] = cell
            return
    resolve_view_args(get_db, view_args, missing, fallback=0, body_kind=body_kind, retired=retired)


def _resolve_request_ids():
    """The app's `before_request` hook (after the query-string and body checks): row ids for the printed IDs in an
    API route's URL. A route that needs an admin resolves its own, in `authz.require_admin` once the caller is
    known; a write resolves to row 0 when nothing has the ID, and the route answers 404 itself."""
    from flask import current_app, request

    view_args = request.view_args
    if not view_args or not _api_request():
        return
    view = current_app.view_functions.get(request.endpoint)
    if getattr(view, "admin_required", None) is not None:
        return
    _resolve(view_args, strict=request.method in ("GET", "HEAD"))


def resolve_kwargs(kwargs):
    """`require_admin`'s call, with the view's keyword arguments: their printed IDs become row ids (a 404 for one
    that names nothing)."""

    if kwargs and _api_request():
        _resolve(kwargs, strict=True)


def translate_response(obj):
    """`obj` (a JSON answer about to be written) with the row ids of this endpoint's `ID_PATHS` printed; `obj`
    itself when the request is not an API one or its endpoint has no rules."""
    from flask import has_request_context, request

    from planetgen.api.idpaths import ID_PATHS

    if not has_request_context() or not _api_request():
        return obj
    rules = ID_PATHS.get(request.endpoint)
    if rules is None or not isinstance(obj, (dict, list)):
        return obj
    from planetgen.api.routes import get_db

    def connection():
        """The request's read connection, for the lookups; after a write its snapshot is ended first, so the IDs of
        rows the write just made are found."""
        conn = get_db()
        if request.method not in ("GET", "HEAD"):
            conn.rollback()  # a write may have committed since this connection's snapshot began
        return conn

    context = {"phenomenon_type": (request.view_args or {}).get("phenomenon_type")}
    return translate(obj, rules, connection, context)


def install(app):
    """Registers the `uid` URL converter and the hook that resolves printed IDs in API routes. Call it after the
    app's own request checks, which must see a request before any database is asked."""
    app.url_map.converters["uid"] = UidConverter
    app.before_request(_resolve_request_ids)
