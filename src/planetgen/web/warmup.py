# planetgen/web/warmup.py

"""
Builds the site's caches ahead of the first visitor (MAP.134, PERF.104; design in
docs/design/operations/cache-warm-up.md), so the first visit after a release, or after a cache was
cleared, finds the Galaxy Map, any sector, any system, the lists and the search already
there instead of waiting for the database.

The work is split into families (`FAMILIES`), each of which is a command of its own on the work queue
(`warm-galaxy-map`, `warm-lists`, ... `queue/commands.py`; PERF.127) whose unit is the function here, or runs
inline (`warm_family`). `planetgen warm` hands the list of them to the wrapper. A family warms by visiting
the pages the way a visitor does, through the site's own Flask app, so what it caches is
exactly what the page asks for and the two can't drift apart; the answers go to the shared
page cache in Redis (`web/lib/pagecache.py`), the counts to `db/countcache.py`, the Galaxy
Map's nodes to the disk cache (`web/lib/tilecache.py`).

`opening_request` is the one place that says which nodes the Galaxy Map's first frame needs;
the `/galaxy` page asks for exactly them. `planetgen warm` runs it all.
"""

import contextlib
import hashlib
import json
import re
import time

from planetgen.admin import activity_log
from planetgen.api.config import Config
from planetgen.api.limiter import PAGE_LIMITS_OFF
from planetgen.db import nodes, objectindex, store
from planetgen.galaxy.nodecut import node_cut
from planetgen.physics.units import ly_to_pc
from planetgen.queue import commands, redisqueue, runrecord, splitter, unitbeat
from planetgen.queue import units as units_module
from planetgen.tuning import DEFAULT_SECTOR_EDGE_LY
from planetgen.util import log, logrecord
from planetgen.util.settings import get_settings
from planetgen.web.lib import apiclient, tilecache
from planetgen.web.lib.tilecache import fetch_nodes, fetch_stage
from planetgen.util.format import format_bytes, format_duration_seconds
from planetgen.web.maps.galaxymap3d import (
    camera_position_pc, initial_node_request, node_bounds_pc,
    view_radius_bounds)

PAGE_SIZE = 100
"""int: Rows asked for at a time when the warm-up lists the objects to visit."""

PHASES = (
    ("opening", "the galaxy's cluster field, the object index, the opening views and the first page of each list",
     ("cluster-field", "object-index", "galaxy-map", "lists")),
    ("built-levels", "the Galaxy Map's sector-block nodes down to the built level", ("galaxy-nodes",)),
    ("deep-nodes", "the deep nodes along the zoom run in to the center", ("galaxy-deep-nodes",)),
    ("objects", "the sector, system, and phenomenon pages", ("sectors", "systems", "phenomena")),
    ("search", "the search page and its answers", ("search",)),
)
"""tuple: The warm-up's phases in the order they run (PERF.141): `(name, what it warms, the families in it)`. A phase
is the unit the run reports and the admin page shows; each family is a command of its own."""

_FAMILY_TEXT = {
    "cluster-field": "the galaxy's clusters and satellites as one field: each age's mean system mass worked out in small "
                     "parts, then the field kept as a file in the state folder (`galaxy/field_job.py`)",
    "object-index": "the object index: one row per object of every kind the site lists",
    "galaxy-map": "the Galaxy Map's opening view, its shape, sectors and phenomena",
    "lists": "the first page of every list, and its counts",
    "galaxy-nodes": "the Galaxy Map's sector-block nodes: every populated block from the whole galaxy down to level "
                    "`NODE_WARM_FLOOR`",
    "galaxy-deep-nodes": "the Galaxy Map's deep nodes: the zoom run in to the center, down to `tile_cache.warm_zoom_floor`",
    "sectors": "every sector page",
    "systems": "every system page",
    "phenomena": "every phenomenon page",
    "search": "the search page",
}
"""dict[str, str]: What each family warms, in words; `FAMILIES` holds them in the order they run."""

FAMILIES = {family: _FAMILY_TEXT[family] for _name, _text, families in PHASES for family in families}
"""dict: Every family, in the order they run (the phases', see `PHASES`), and what it warms."""


class PhaseTally:
    """
    Adds up the results of the families of a warm-up run and says, as each phase ends, what it did (PERF.141): how
    much it built, how much was already stored or cached, how much the budget or a cap left out, and, when it built
    nothing at all, that it was `unchanged`.

    Args:
        families (list[str]): The families of the run, in the order they run.
    """

    def __init__(self, families, clock=time.monotonic):
        """`clock` gives the seconds a phase's own time is read from (a test hands its own)."""
        self._clock = clock
        self._began = {}
        self._wall = {}
        self.families = [family for family in FAMILIES if family in families]
        self.totals = {family: {"built": 0, "cached": 0, "warmed": 0, "left_out": 0, "seconds": 0.0}
                       for family in self.families}
        self.failed = {family: [] for family in self.families}
        """dict: The pages of each family that did not answer, each as `path answered status (what it said)` (OPS.312)."""
        self._done = set()
        self._reported = set()
        self.ended = []
        """list[str]: The phases `start` or `finish` reported last, in order."""

    def add(self, family, result):
        """Adds one unit's result (the dict a family's unit returns) to `family`'s totals."""
        total = self.totals[family]
        for key in ("built", "cached", "warmed", "left_out"):
            total[key] += int(result.get(key) or 0)
        total["seconds"] += float(result.get("seconds") or 0.0)
        self.failed[family].extend(result.get("failed") or ())

    def _failed(self, name):
        """The pages of phase `name` that did not answer."""
        return [page for family in self.failed if phase_of(family) == name for page in self.failed[family]]

    def _said(self, name):
        """The sentence that names the pages of phase `name` that did not answer (the first few of them), or an empty one."""
        pages = self._failed(name)
        if not pages:
            return ""
        more = f"; and {len(pages) - 5} more" if len(pages) > 5 else ""
        return f" {len(pages):,} page{'s' if len(pages) != 1 else ''} did not answer: {'; '.join(pages[:5])}{more}."

    def _sums(self, name):
        """`(built, cached, warmed, left_out, seconds)` added up over phase `name`'s families, or `None` when none of them ran."""
        families = [family for family in self.totals if phase_of(family) == name]
        if not families:
            return None
        return tuple(sum(self.totals[family][key] for family in families)
                     for key in ("built", "cached", "warmed", "left_out", "seconds"))

    def result(self, name):
        """What phase `name` did, as the admin page keeps it: `{"state", "built", "cached", "left_out", "seconds",
        "line"}` with `state` one of `built`, `unchanged`, `stopped` and `nothing` (`None` when none of its families ran)."""
        sums = self._sums(name)
        if sums is None:
            return None
        built, cached, warmed, left_out, seconds = sums
        if not warmed and not left_out:
            state = "nothing"
        elif not built and not left_out:
            state = "unchanged"
        else:
            state = "stopped" if left_out else "built"
        return {"state": state, "built": built, "cached": cached, "left_out": left_out,
                "seconds": round(self._wall.get(name, seconds), 1), "worker_seconds": round(seconds, 1),
                "failed": len(self._failed(name)), "line": self.line(name)}

    def line(self, name):
        """The one line for phase `name`: `Phase 2 of 5, built-levels: ...` (`None` when none of its families ran)."""
        number = next(index for index, (phase, _text, _families) in enumerate(PHASES, 1) if phase == name)
        sums = self._sums(name)
        if sums is None:
            return None
        built, cached, warmed, left_out, seconds = sums
        head = f"{logrecord.counting_text('Phase', number, len(PHASES))}, {name}"
        seconds = self._wall.get(name, seconds)         # the time the phase took, not its units' own seconds added up
        said = self._said(name)
        if not warmed and not left_out:
            return f"{head}: nothing to warm.{said}"
        if not built and not left_out:
            return f"{head}: unchanged, nothing built ({cached:,} already stored) in {format_duration_seconds(seconds)}.{said}"
        return (f"{head}: {built:,} built, {cached:,} already stored, {left_out:,} left out in {format_duration_seconds(seconds)}"
                f"{'; stopped at the cache budget' if left_out and name in ('built-levels', 'deep-nodes') else ''}.{said}")

    def _ready(self):
        """The lines of the phases whose families are all done now and that were not reported before, in the order of `PHASES`.
        Notes how long each took since its first `start`, and leaves their names in `ended`."""
        lines, ended = [], []
        for name, _text, _families in PHASES:
            ours = [family for family in self.totals if phase_of(family) == name]
            if ours and name not in self._reported and all(family in self._done for family in ours):
                self._reported.add(name)
                if name in self._began:
                    self._wall[name] = self._clock() - self._began[name]
                lines.append(self.line(name))
                ended.append(name)
        self.ended = ended
        return lines

    def start(self, step_key):
        """A step is starting: every family before it is done. Returns the lines of the phases that ended."""
        if step_key in self.totals:
            self._began.setdefault(phase_of(step_key), self._clock())
            self._done.update(self.families[:self.families.index(step_key)])
        else:
            self._done.update(self.families)
        return self._ready()

    def finish(self):
        """The run ended: returns the lines of the phases not reported yet."""
        self._done.update(self.families)
        return self._ready()


def phase_of(family):
    """The name of the phase `family` belongs to."""
    return next(name for name, _text, families in PHASES if family in families)


def expand_phases(names):
    """
    `names`, family names and phase names mixed, as the families they stand for (a phase is all of its families),
    each once, in the order of `FAMILIES`.

    Raises:
        ValueError: A name that is neither a family nor a phase.
    """
    wanted = set()
    for name in names:
        phase = next((families for phase_name, _text, families in PHASES if phase_name == name), None)
        if phase is not None:
            wanted.update(phase)
        elif name in FAMILIES:
            wanted.add(name)
        else:
            raise ValueError(f"no such cache family or phase {name!r}; families: {', '.join(FAMILIES)}; "
                             f"phases: {', '.join(name for name, _text, _families in PHASES)}")
    return [family for family in FAMILIES if family in wanted]

MAX_WARM_NODES = 100000
"""int: Most nodes the zoom run's `warm-galaxy-deep-nodes` will build in one run. A `tile_cache.warm_zoom_floor` that
reaches more is refused, saying how many nodes it would build, rather than filling the disk."""

ZOOM_STEP = 1.3
"""float: The zoom run's camera distance falls by this factor between two cuts; the cut of nodes changes by less than
the fetch of one step, so every node the map would ask for on the way is in a cut of the run."""

tilecache.ON_DIRECTORY = unitbeat.moving
"""PERF.274: a walk of the disk cache (`tilecache.cache_is_full`, before each chunk of nodes) moves the running unit's clock for each folder it passes; outside a unit this does nothing."""

NODE_CHUNK = 64
"""int: Nodes one unit of `warm-galaxy-nodes` and `warm-galaxy-deep-nodes` builds (`tilecache.MAX_NODES_PER_REQUEST` is
the most a request holds)."""

NODE_WARM_FLOOR = 243
"""int: The finest block level `warm-galaxy-nodes` builds ahead (MAP.260): the populated blocks of that level and every
bigger one, the nodes the map opens on its way in; finer blocks are built as a visit asks, then prefetched around it."""

NODE_SECONDS = 0.3
"""float: The longest a node is allowed to take to build, seconds: the longest unit the commands declare (`queue.commands`)
and the weight of an empty stage. What a node really takes is `ITEM_SECONDS`."""

ITEM_SECONDS = {"galaxy-nodes": 0.062, "galaxy-deep-nodes": 0.02, "sectors": 3.0, "systems": 0.23, "phenomena": 0.15}
"""dict: About how long one item of a family takes on one worker, seconds, measured (PERF.233/234: `galaxy-nodes` from a
server's warm-up log, the rest on a test galaxy, one worker): the cost a unit declares per item, so a stage's cost is its
expected seconds and the warm-up's overall bar weighs a stage by it. Systems and phenomena take about a hundred times a deep
node, so the object stages are most of a warm-up."""

EXPECTED_SECONDS = {"cluster-field": 10.0, "object-index": 2.0, "galaxy-map": 5.0, "lists": 2.0, "galaxy-nodes": 1800.0,
                    "galaxy-deep-nodes": 120.0, "sectors": 40.0, "systems": 600.0, "phenomena": 700.0, "search": 1.0}
"""dict: What each family is expected to cost, in one worker's seconds, on a galaxy of the size measured (`ITEM_SECONDS`), for
the overall bar before a family has been queued and its real cost is known (`cli.warm_progress`). A guess, said to be one."""

class WarmupFailed(Exception):
    """A family could not warm what it covers; the message says what."""


def _edge_pc(galaxy_shape):
    """The sector edge the Galaxy Map is laid out on: the galaxy's own, or the default before one is stored."""
    return galaxy_shape["edge_pc"] if galaxy_shape else ly_to_pc(DEFAULT_SECTOR_EDGE_LY)


def opening_request(galaxy_shape):
    """
    The node keys the Galaxy Map's first frame needs.

    Args:
        galaxy_shape (dict or None): `apiclient.get_galaxy_shape`.

    Returns:
        list: Node keys, the coarsest first (`galaxymap3d.initial_node_request`).
    """
    edge_pc = _edge_pc(galaxy_shape)
    _min_radius, max_radius = view_radius_bounds(edge_pc, galaxy_shape)
    return initial_node_request(max_radius, (0.0, 0.0, 0.0), edge_pc, node_bounds_pc(edge_pc, galaxy_shape))


def warm_opening_view(db):
    """
    Fetches (and so caches) the opening view's nodes and the galaxy
    stage. Must run inside a Flask request context, so `apiclient` reaches
    the API in process.

    Returns:
        dict: `nodes` (how many), `cached` (how many of them were already
            on disk) and `seconds`.
    """
    started = time.monotonic()
    keys = opening_request(apiclient.get_galaxy_shape(db))
    result = fetch_nodes(db, keys)
    fetch_stage(db)
    return {"nodes": len(result["nodes"]), "cached": result["cached"], "seconds": time.monotonic() - started}


def zoom_run_nodes(edge_pc, bounds_pc, start_radius_pc, finest_block):
    """
    The nodes the map fetches on a zoom from the opening view in to the galaxy's center, along the opening camera's
    line (the page's starting angles round the origin, the central black hole): the union of `nodecut.node_cut` for the
    camera at `start_radius_pc`, then each `ZOOM_STEP` closer, down to blocks of `finest_block` shells (a block of that
    size is in the cut from about a few of its own sizes in), keeping the nodes finer than `NODE_WARM_FLOOR` and not
    finer than `finest_block`, coarsest first.

    Returns:
        list[str]: Node keys, each once.
    """
    direction = camera_position_pc(1.0, (0.0, 0.0, 0.0))
    target = (0.0, 0.0, 0.0)
    nearest = finest_block * edge_pc
    seen = {}
    distance = start_radius_pc
    while distance >= nearest:
        camera = tuple(distance * axis for axis in direction)
        for key in node_cut(camera, target, edge_pc, bounds_pc=bounds_pc).keys:
            if finest_block <= int(key.split(".", 1)[0]) < NODE_WARM_FLOOR:
                seen[key] = None
        distance /= ZOOM_STEP
    return sorted(seen, key=lambda key: (-int(key.split(".", 1)[0]), key))


def deep_nodes_to_warm(galaxy_shape, finest_block):
    """
    The nodes `warm-galaxy-deep-nodes` builds: `zoom_run_nodes` for the galaxy's shape, down to blocks of
    `finest_block` shells.

    Args:
        galaxy_shape (dict or None): `apiclient.get_galaxy_shape`.
        finest_block (int): `tile_cache.warm_zoom_floor`; at `NODE_WARM_FLOOR` or more there is nothing to build.

    Returns:
        list[str]: Node keys, each once, in the order they are built.

    Raises:
        WarmupFailed: The run would build more than `MAX_WARM_NODES` nodes.
    """
    if finest_block >= NODE_WARM_FLOOR:
        return []
    edge_pc = _edge_pc(galaxy_shape)
    _min_radius, start_radius = view_radius_bounds(edge_pc, galaxy_shape)
    keys = zoom_run_nodes(edge_pc, node_bounds_pc(edge_pc, galaxy_shape), start_radius, finest_block)
    if len(keys) > MAX_WARM_NODES:
        raise WarmupFailed(f"the zoom run to blocks of {finest_block} shells would build {len(keys)} nodes, more than "
                           f"the {MAX_WARM_NODES} one run builds; raise tile_cache.warm_zoom_floor")
    return keys


def build_app(config=None):
    """The site's Flask app as the warm-up uses it: open to its own requests during maintenance (the sector
    switch keeps the site closed until the maps are rebuilt) and not rate limited.

    Args:
        config (MySQLConfig, optional): The database to show; the site's own when not given.
    """
    from planetgen.web.app import create_app

    class WarmupConfig(Config):
        """The site's configuration for the warm-up's app: marked as the warm-up's (`WARMUP`, which the pages read to let its
        visits through a closed site) and with the rate limits off."""
        WARMUP = True
        RATELIMIT_ENABLED = False
        RATELIMIT_PAGES = PAGE_LIMITS_OFF

    if config is not None:
        WarmupConfig.MYSQL_CONFIG = WarmupConfig.WRITE_MYSQL_CONFIG = WarmupConfig.CONTROL_MYSQL_CONFIG = config

    app = create_app(WarmupConfig)
    app.testing = False
    return app


def warm_app():
    """The warm set of the maintenance lane's template (OPS.229, `jobhost.WARM_SETS`): builds the site's app once and drops it, so what it imports and sets up stays in the template and a job forked from it
    builds its own in 0.07 s, not 6.8 s (PERF.245). Opens no connection or thread, so every job forked from the template shares it safely."""
    build_app()


_KEPT = {}
"""dict: The warm-up app this process keeps (`app_for`), under `None`; empty until the process asks for one."""


def app_for(config=None):
    """The warm-up app for `config`: when `config` is not given the one this process built the first time it was asked and keeps (the imports are nearly all of the cost: 8.6 s the first time in a process, 0.06 s the second), else a new one (`build_app`)."""
    if config is not None:
        return build_app(config)
    if None not in _KEPT:
        _KEPT[None] = build_app()
    return _KEPT[None]


GENERATING_POLL_SECONDS = 15.0
"""float: How often a visitor whose page answered 503 during generation looks whether the run has ended."""


class _Visitor:
    """Visits pages through the app the way a browser does, counting what answered from the cache."""

    def __init__(self, app, db):
        """`app` is the warm-up app (`build_app`) and `db` the database the site shows. The API client's cache counters are
        noted as they stand, so `cached` and `built` count this visitor's answers alone."""
        self.app, self.db = app, db
        self.client = app.test_client()
        self.pages = 0
        self.failed = []
        self.report = None
        """callable or None: `report(done, estimate)` of the unit this visitor warms for (a slice of an object family says how many of its
        objects are warmed, so the warm-up's progress moves inside a unit, not only when one ends)."""
        self.skipped_answers = 0
        """int: Answers of the slices `_warm_objects` found current and did not visit (PERF.239); they count as already cached."""
        self._hits, self._misses = apiclient.cache_stats["hits"], apiclient.cache_stats["misses"]

    def visit(self, path):
        """Asks for `path`, and once more when it did not answer 200 (OPS.312); a page that still does not is added to
        `failed` with what it said. Returns the last response."""
        response = self.client.get(path)
        self.pages += 1
        if response.status_code == 503 and self._wait_while_generating(path):
            response = self.client.get(path)
        if response.status_code != 200:
            # OPS.312: a page that does not answer is asked once more (a server or database hiccup that passes), and one that still does not is named with what it said.
            response = self.client.get(path)
            if response.status_code != 200:
                self.failed.append(f"{path} answered {response.status_code}{_said(response)}")
        return response

    def _wait_while_generating(self, path):
        """
        The Galaxy Map answers `503` while a generation run changes the galaxy (`galaxy_views._generating_page`). That is not a failure of
        the page: this waits, polling every `GENERATING_POLL_SECONDS`, for the run to end (a dead one is let go), and says so once. Returns
        whether it waited, so the page is asked again; a `503` with no run live is left to the ordinary second ask.
        """
        try:
            conn = redisqueue.connect()
            holder = runrecord.active_run(conn, runrecord.GENERATION)
            if holder is None or runrecord.holder_is_dead(conn, holder):
                return False
            log.normal(f"{path} answered 503 while a generation run changes the galaxy ({runrecord.busy_message(conn, holder)}): waiting for it to end.")
            while holder is not None and not runrecord.holder_is_dead(conn, holder):
                time.sleep(GENERATING_POLL_SECONDS)
                holder = runrecord.active_run(conn, runrecord.GENERATION)
        except Exception as exc:       # noqa: BLE001 -- no Redis: the page's own second ask says what answered
            log.swallowed("web/warmup", "_wait_while_generating", exc)
            return False
        return True

    @property
    def cached(self):
        """int: The answers that came from the cache since this visitor began, with those of the slices it did not visit
        (`skipped_answers`)."""
        return apiclient.cache_stats["hits"] - self._hits + self.skipped_answers

    @property
    def built(self):
        """int: The answers that had to be built since this visitor began (the API client's cache misses)."""
        return apiclient.cache_stats["misses"] - self._misses


def _said(response):
    """What a page that did not answer said, a few words of it (its error message, the page's text without its markup), for the line that names it."""
    body = response.get_data(as_text=True)
    title = re.search(r"<title>(.*?)</title>", body, re.S)
    text = title.group(1) if title else re.sub(r"<[^>]*>", " ", body)       # an error page's title says what it is; any other body, its text
    text = " ".join(text.replace(" - planetGen", "").split())[:100]
    return f" ({text})" if text else ""


def _cap(cap):
    """The most objects of an object family to warm: `cap`, or the setting `page_cache.warm_max_objects` when it is `None`."""
    return get_settings().page_cache.warm_max_objects if cap is None else int(cap)


def _objects(visitor, fetch, cap, start=0, aligned=False):
    """
    Yields the rows of a paginated listing from place `start`, at most `cap` of them, and sets `visitor.total` to how many
    exist.

    With `aligned` (a slice of a unit) it asks for the listing's own windows, `PAGE_SIZE` rows from a multiple of `PAGE_SIZE`, which are the windows a visitor's listing page asks for and the
    cache keeps: a slice of one object and a slice of a thousand leave the same windows in the cache, so the cut of the stage does not change what it stores (PERF.260).
    """
    visitor.total = 0
    if aligned:
        position, end = start, start + cap
        while position < end:
            page = position - position % PAGE_SIZE
            envelope = fetch(limit=PAGE_SIZE, offset=page)
            visitor.total = envelope["total"]
            if not envelope["items"]:
                return
            for place, row in enumerate(envelope["items"], page):
                if place >= end:
                    return
                if place >= position:
                    yield row
            position = page + len(envelope["items"])
            if position >= envelope["total"]:
                return
        return
    seen = 0
    while seen < cap:
        envelope = fetch(limit=min(PAGE_SIZE, cap - seen), offset=start + seen)
        visitor.total = envelope["total"]
        if not envelope["items"]:
            return
        for row in envelope["items"]:
            yield row
        seen += len(envelope["items"])
        if start + seen >= envelope["total"]:
            return


def _say(visitor, done, total):
    """The family's count inside its one piece (`visitor.report`, the second level of the unit's beat), where it has one."""
    if visitor.report is not None:
        visitor.report(done, total)


def _warm_galaxy_map(visitor, cap):
    """Warms the Galaxy Map's opening view (`warm_opening_view`), then its page, `/galaxy`, and says each of the two steps
    (`_say`). The warmer's result counts the opening view's nodes."""
    _say(visitor, 0, 2)
    opening = warm_opening_view(visitor.db)
    _say(visitor, 1, 2)
    visitor.visit("/galaxy")
    _say(visitor, 2, 2)
    return {"warmed": opening["nodes"], "noun": "nodes", "already": opening["cached"], "left_out": 0}


def _populated_nodes(database):
    """The keys `warm-galaxy-nodes` builds, from the stored block rows (`nodes.populated_node_keys`)."""
    conn = store.get_connection(store.MySQLConfig(database=database), ensure_schema=False)
    try:
        return nodes.populated_node_keys(conn, NODE_WARM_FLOOR)
    finally:
        conn.close()


def _warm_cluster_field(visitor, cap):
    """Makes the cluster field in this process (`warm_family`, the command's inline twin), part after part."""
    from planetgen.galaxy import field_job
    built, cached = field_job.warm_inline(visitor.db)
    return {"warmed": built + cached, "noun": "parts", "already": cached, "left_out": 0}


def _warm_galaxy_nodes(visitor, cap):
    """Warms every node `warm-galaxy-nodes` builds, in this process (`warm_family`, the command's inline twin)."""
    return _warm_node_keys(visitor, _populated_nodes(visitor.db))


def _warm_lists(visitor, cap):
    """Visits the first page of every list: the home page, the sectors, the systems (the uncharted ones too), the phenomena,
    the classes, the lists and the list of each kind (`object_lists.KIND_LABELS`), and the polities and the species once the
    population pass has made them. The warmer's result counts the pages."""
    from planetgen.web.object_lists import KIND_LABELS
    paths = ["/", "/sectors", "/systems", "/systems?uncharted=1", "/phenomena", "/classes", "/lists"]
    paths += [f"/lists/{kind}" for kind in KIND_LABELS]   # UX.141: a keyset page costs the same at any depth
    status = apiclient.get_population_status(visitor.db)   # the pages are not there before the population pass
    paths += [path for kind, path in (("polities", "/polities"), ("species", "/species")) if status.get(kind)]
    for number, path in enumerate(paths, 1):
        visitor.visit(path)
        _say(visitor, number, len(paths))
    return {"warmed": visitor.pages, "noun": "pages", "left_out": 0}


def _warm_objects(visitor, cap, fetch, pages, noun, window=None):
    """Warms the pages of a listing's objects, up to `cap`. With a `window` (`{"offset", "count", "left_out"}`, PERF.180) it warms
    that slice of the listing alone, one unit of the family's stage, and `left_out` is the share of the cap's leaving-out that
    unit reports.

    A slice whose pages were all warmed before, with every answer still in the cache and every tag it read still at the
    counter it had (`pagecache.ResponseCache.slice_is_current`, PERF.239), is not visited again: an unchanged warm-up costs a
    few round trips to Redis a slice, not two requests through the app for every object. Its answers count as already cached."""
    start = 0 if window is None else window["offset"]
    rows = list(_objects(visitor, fetch, _cap(cap) if window is None else window["count"], start, aligned=window is not None))
    cache = apiclient.response_cache()
    name = f"{noun}:" + hashlib.sha256(json.dumps([[row.get("type"), row["id"]] for row in rows]).encode("utf-8")).hexdigest()
    answers = cache.slice_is_current(visitor.db, name) if cache is not None and rows else None
    failed = len(visitor.failed)
    if answers is not None:
        visitor.skipped_answers += answers
    else:
        with cache.recording() if cache is not None else contextlib.nullcontext() as recorded:
            for number, row in enumerate(rows, 1):
                for page in pages(row):
                    visitor.visit(page)
                if visitor.report is not None:
                    visitor.report(number, len(rows))
        if cache is not None and rows and len(visitor.failed) == failed:
            cache.save_slice(visitor.db, name, recorded)
    left_out = max(0, visitor.total - len(rows)) if window is None else window["left_out"]
    return {"warmed": len(rows), "noun": noun, "left_out": left_out, "chunk": len(rows)}


def _warm_sectors(visitor, cap, window=None):
    """`_warm_objects` for the sectors: each one's page and its scene."""
    return _warm_objects(
        visitor, cap, lambda **page: apiclient.get_sectors(visitor.db, **page),
        lambda row: (f"/sector/{row['id']}", f"/sector/{row['id']}/scene"), "sectors", window)


def _warm_systems(visitor, cap, window=None):
    """`_warm_objects` for the systems: each one's page and its scene."""
    return _warm_objects(
        visitor, cap, lambda **page: apiclient.get_systems(visitor.db, **page),
        lambda row: (f"/system/{row['id']}", f"/system/{row['id']}/scene"), "systems", window)


def _warm_phenomena(visitor, cap, window=None):
    """`_warm_objects` for the phenomena: each one's page. A scattered row has no page of that kind and is passed over."""
    return _warm_objects(
        visitor, cap, lambda **page: apiclient.get_phenomena(visitor.db, **page),
        lambda row: () if row.get("scattered") else (f"/phenomenon/{row['type']}/{row['id']}",), "phenomena", window)


def _warm_search(visitor, cap):
    """Visits the search page, `/search`. The warmer's result counts the pages."""
    _say(visitor, 0, 1)
    visitor.visit("/search")
    _say(visitor, 1, 1)
    return {"warmed": visitor.pages, "noun": "pages", "left_out": 0}


def _warm_galaxy_deep_nodes(visitor, cap):
    """Warms every node `warm-galaxy-deep-nodes` builds, in this process."""
    return _warm_node_keys(visitor, deep_nodes_to_warm(apiclient.get_galaxy_shape(visitor.db), get_settings().tile_cache.warm_zoom_floor))


def _warm_node_keys(visitor, keys):
    """Fetches the nodes `keys` name, `NODE_CHUNK` at a time, through the cache; the warmer's result (`warmed`, `already` cached)."""
    warmed = already = 0
    for start in range(0, len(keys), NODE_CHUNK):
        result = fetch_nodes(visitor.db, keys[start:start + NODE_CHUNK])
        warmed += len(result["nodes"])
        already += result["cached"]
    return {"warmed": warmed, "noun": "nodes", "already": already, "left_out": 0}


_WARMERS = {"cluster-field": _warm_cluster_field, "galaxy-map": _warm_galaxy_map, "galaxy-nodes": _warm_galaxy_nodes,
            "galaxy-deep-nodes": _warm_galaxy_deep_nodes, "lists": _warm_lists, "sectors": _warm_sectors,
            "systems": _warm_systems, "phenomena": _warm_phenomena, "search": _warm_search}
"""dict: The warmer of each family, `fn(visitor, cap)` (an object family's takes `window` too), for `warm_family`. `object-index`
has none: its work is `do_warm_object_index`."""


def warm_family(db, family, cap=None, app=None, config=None, window=None, report=None):
    """
    Warms one family inline.

    Args:
        db (str): The database the site shows.
        family (str): A key of `FAMILIES` that has a warmer here (`_WARMERS`: every family but `object-index`).
        cap (int, optional): Most objects of an object family (default `page_cache.warm_max_objects`).
        app (flask.Flask, optional): The warm-up app (`build_app`).
        config (MySQLConfig, optional): The database to build the app on when `app` is not given.
        window (dict, optional): For an object family, the slice of its listing to warm (`{"offset", "count", "left_out"}`): one
            unit of the family's stage (PERF.180). Without it the whole listing up to the cap.
        report (callable, optional): `report(done, estimate)`, called as the objects of a slice, the pages of the lists or the steps of the opening view are
            warmed (the second level of the unit's beat).

    Returns:
        dict: `family`, `warmed`, `noun`, `cached` (answers that were already cached), `built`, `left_out` (objects
            past the cap), `seconds` and `line`, the one line that says it all. When some pages did not answer, also
            `failed`, the list of them (OPS.312), which the line names too.

    Raises:
        WarmupFailed: No page answered 200 (OPS.312: a unit in which some did goes on), or the family has no warmer.
    """
    if family not in _WARMERS:
        raise WarmupFailed(f"no such cache family {family!r}; one of {', '.join(FAMILIES)}")
    started = time.monotonic()
    app = app or app_for(config)
    visitor = _Visitor(app, db)
    visitor.report = report
    with app.test_request_context("/"):
        result = _WARMERS[family](visitor, cap, **({} if window is None else {"window": window}))
    seconds = time.monotonic() - started
    result.update(family=family, cached=visitor.cached, built=visitor.built, seconds=seconds)
    result["line"] = (f"{family}: {result['warmed']} {result['noun']} warmed ({visitor.built} answers built, "
                      f"{visitor.cached} already cached, {result['left_out']} left out by the cap) in {format_duration_seconds(seconds)}")
    if visitor.failed:
        shown = "; ".join(visitor.failed[:5]) + (f"; and {len(visitor.failed) - 5} more" if len(visitor.failed) > 5 else "")
        message = f"{family}: {len(visitor.failed)} of {visitor.pages} pages did not answer: {shown}"
        if len(visitor.failed) >= visitor.pages:
            raise WarmupFailed(message)          # nothing answered: the site or its data is down, and the unit fails
        # OPS.312: a page that does not answer is shown (the phase's line on the Queue page names it) and the warm-up goes on; only a unit in which no page answered fails.
        activity_log.event("GEN", "warm.pages_failed", db=db, family=family, failed=len(visitor.failed), pages=visitor.pages, first=shown[:300])
        result["failed"] = list(visitor.failed)
        result["line"] += f"; {message}"
    return result


def _warm_unit(family, args, report=None):
    """One family's work for the arguments of a unit (or of one piece of it): warms it and leaves a line in the activity log, the result's line of it. A slice of an object
    family (`args["offset"]`, PERF.180) leaves no line of its own: the stage's `finish` leaves one for all."""
    window = None if "offset" not in args else {key: args[key] for key in ("offset", "count", "left_out")}
    options = {} if window is None else {"window": window}
    if report is not None:
        options["report"] = report
    try:
        result = warm_family(args["database"], family, args.get("cap"), **options)
    except Exception as exc:
        activity_log.event("GEN", "warm.failed", db=args["database"], family=family, error=str(exc)[:300])
        raise
    if window is None:
        activity_log.event("GEN", "warm.family", db=args["database"], family=family, warmed=result["warmed"],
                           left_out=result["left_out"], seconds=round(result["seconds"], 1))
    return result


def _expand_family(params):
    """The one unit of a family's stage: the site's database, the cap and the index mode, as the step gave them."""
    unit = {"database": params["database"], "cap": params.get("cap")}
    if params.get("index_mode"):
        unit["index_mode"] = params["index_mode"]
    return commands.Expansion([(unit, 1.0)], {})


# --- The pieces of the warm commands (OPS.205): the engine (`queue/engine.py`) owns the loop of each unit --------------------------------------------------------------

def _second_level(ctx, name):
    """The `report(done, estimate)` a family gives while it works, as the unit's second-level count (OPS.192): a bar under the unit's own with the real numbers, the rate and the time left."""
    seen = {"total": None, "done": 0}

    def report(done, estimate):
        """Hands the count to the unit: a new `estimate` starts the step again at that total, and `done` moves it on by what
        was added since the last call."""
        if estimate != seen["total"]:
            ctx.step(name, estimate)
            seen["total"], seen["done"] = estimate, 0
        if done > seen["done"]:
            ctx.advance(done - seen["done"])
            seen["done"] = done
    return report


def pieces_of_one(args, cursor):
    """The pieces of a unit that is one family of a few pages (the opening view, the lists, the search page): one, which counts what it visits inside it (`_second_level`)."""
    return [{}][cursor:]


def gather_first(args, results, ctx):
    """The unit's result of a unit of one piece: the piece's."""
    return results[0]


def do_warm_galaxy_map(args, piece, ctx):
    """The one piece of `warm-galaxy-map` (PERF.127): the Galaxy Map's opening view, shape, sectors and phenomena, counted in its three steps."""
    return _warm_unit("galaxy-map", args, _second_level(ctx, "Warming the opening view"))


def do_warm_lists(args, piece, ctx):
    """The one piece of `warm-lists`: the first page of every list, and its counts, counted a page at a time."""
    return _warm_unit("lists", args, _second_level(ctx, "Warming the lists"))


def do_warm_search(args, piece, ctx):
    """The one piece of `warm-search`: the search page."""
    return _warm_unit("search", args, _second_level(ctx, "Warming the search page"))


pieces_warm_galaxy_map = pieces_warm_lists = pieces_warm_search = pieces_of_one
gather_warm_galaxy_map = gather_warm_lists = gather_warm_search = gather_first
"""callable: The `pieces` and `gather` functions of `warm-galaxy-map`, `warm-lists` and `warm-search`, as `queue/commands.py`
names them: each is a unit of one piece."""


PIECE_OBJECTS = 50
"""int: How many objects of a unit's slice one piece of `warm-sectors`, `warm-systems` and `warm-phenomena` warms (OPS.205): the engine counts pieces done of pieces, and a piece counts its
objects inside it. Defined by the program: the slice of `OBJECT_CHUNK` objects is five of them."""


def _pieces_of_objects(args, cursor):
    """The pieces of an object unit: its slice cut in pieces of `PIECE_OBJECTS`, each the `offset` and `count` of a part of it (the first carries the objects the cap leaves out); an empty
    slice is one piece that says so; a unit with no slice (`offset` absent) is one piece, the whole family."""
    if "offset" not in args:
        return [{}][cursor:]
    offset, count, left_out = args["offset"], args["count"], args.get("left_out", 0)
    if count <= 0:
        return [{"offset": offset, "count": 0, "left_out": left_out}][cursor:]
    pieces = [{"offset": start, "count": min(PIECE_OBJECTS, offset + count - start), "left_out": left_out if start == offset else 0}
              for start in range(offset, offset + count, PIECE_OBJECTS)]
    return pieces[cursor:]


def _do_objects(family, args, piece, ctx):
    """One piece of an object family's unit: warms the part of the slice that `piece` names (`_warm_unit`) and counts its
    objects as the unit's second level."""
    return _warm_unit(family, {**args, **piece}, _second_level(ctx, f"Warming {_OBJECT_NOUNS[family]}"))


_OBJECT_NOUNS = {"sectors": "sectors", "systems": "systems", "phenomena": "phenomena"}
"""dict[str, str]: What the objects of each object family are called in its progress line ("Warming sectors") and in a
result with no noun of its own."""


def _gather_objects(family, args, results):
    """The unit's result of the results of its pieces: what `warm_family` gives for the whole slice, added up."""
    if len(results) == 1:                      # a unit of one piece (a slice of 50 objects or fewer): the piece's own result says it all
        return results[0]
    warmed, cached = sum(r["warmed"] for r in results), sum(r.get("cached", 0) for r in results)
    built, left_out = sum(r.get("built", 0) for r in results), sum(r.get("left_out", 0) for r in results)
    seconds = sum(r.get("seconds", 0.0) for r in results)
    noun = results[0].get("noun", _OBJECT_NOUNS[family]) if results else _OBJECT_NOUNS[family]
    failed = [page for r in results for page in r.get("failed", ())]
    return {"family": family, "warmed": warmed, "noun": noun, "left_out": left_out, "chunk": sum(r.get("chunk", 0) for r in results),
            "cached": cached, "built": built, "seconds": seconds, "failed": failed,
            "line": f"{family}: {warmed} {noun} warmed ({built} answers built, {cached} already cached, {left_out} left out by the cap) in {format_duration_seconds(seconds)}"}


def pieces_warm_sectors(args, cursor):
    """The pieces of a unit of `warm-sectors`: parts of its slice of the sector listing."""
    return _pieces_of_objects(args, cursor)


def do_warm_sectors(args, piece, ctx):
    """One piece of `warm-sectors`: every sector page of a part of the slice, up to the cap."""
    return _do_objects("sectors", args, piece, ctx)


def gather_warm_sectors(args, results, ctx):
    """The result of a unit of `warm-sectors`, from its pieces' (`_gather_objects`)."""
    return _gather_objects("sectors", args, results)


def pieces_warm_systems(args, cursor):
    """The pieces of a unit of `warm-systems`: parts of its slice of the system listing."""
    return _pieces_of_objects(args, cursor)


def do_warm_systems(args, piece, ctx):
    """One piece of `warm-systems`: every system page of a part of the slice."""
    return _do_objects("systems", args, piece, ctx)


def gather_warm_systems(args, results, ctx):
    """The result of a unit of `warm-systems`, from its pieces' (`_gather_objects`)."""
    return _gather_objects("systems", args, results)


def pieces_warm_phenomena(args, cursor):
    """The pieces of a unit of `warm-phenomena`: parts of its slice of the phenomenon listing."""
    return _pieces_of_objects(args, cursor)


def do_warm_phenomena(args, piece, ctx):
    """One piece of `warm-phenomena`: every phenomenon page of a part of the slice."""
    return _do_objects("phenomena", args, piece, ctx)


def gather_warm_phenomena(args, results, ctx):
    """The result of a unit of `warm-phenomena`, from its pieces' (`_gather_objects`)."""
    return _gather_objects("phenomena", args, results)


def pieces_warm_object_index(args, cursor):
    """The pieces of `warm-object-index` (PERF.140): one per kind of object the index holds, so the engine counts the kinds done of all of them."""
    return list(objectindex.KINDS)[cursor:]


def do_warm_object_index(args, kind, ctx):
    """
    One piece of `warm-object-index`: refreshes the index of one kind of object (builds the kind that has no record of a run), or with `index_mode` `build` writes every object of
    it again. Returns what `objectindex` says of the kind.
    """
    database = args["database"]
    try:
        conn = store.get_connection(store.MySQLConfig(database=database), ensure_schema=False)
        try:
            build = args.get("index_mode") == "build"
            return (objectindex.build if build else objectindex.refresh)(conn, kinds=[kind], database=database)[kind]
        finally:
            conn.close()
    except Exception as exc:
        activity_log.event("GEN", "warm.failed", db=database, family="object-index", error=str(exc)[:300])
        raise


def gather_warm_object_index(args, results, ctx):
    """The unit's result from the kinds'. Reports like a page family: the rows are what was warmed, the rows it wrote are what it built."""
    rows = sum(kind["rows"] for kind in results)
    written = sum(kind["changed"] + kind["removed"] for kind in results)
    seconds = sum(kind.get("seconds", 0.0) for kind in results)
    activity_log.event("GEN", "warm.family", db=args["database"], family="object-index", warmed=rows, left_out=0, seconds=round(seconds, 1))
    return {"family": "object-index", "warmed": rows, "noun": "objects", "cached": max(rows - written, 0),
            "built": written, "left_out": 0, "seconds": seconds,
            "line": (f"object-index: {rows:,} objects indexed ({written:,} rows written, {max(rows - written, 0):,} "
                     f"already current, 0 left out by the cap) in {format_duration_seconds(seconds)}")}


OBJECT_CHUNK = 250
"""int: How many objects of a sector, system or phenomenon family one unit warms (PERF.180): the page and its scene, two answers
each. The stage is cut into units of this many (a whole multiple of it past `units.MAX_UNITS` units, `units.coarsen`)."""

OBJECT_SECONDS = 0.3
"""float: The longest an object is allowed to take to warm (its page and scene built, none cached), seconds: times
`OBJECT_CHUNK`, the longest unit the command declares (`queue.commands`) and the weight of an empty stage. What an object
really takes is `ITEM_SECONDS`."""

_OBJECT_TOTALS = {"sectors": "get_sectors", "systems": "get_systems", "phenomena": "get_phenomena"}
"""dict[str, str]: The `apiclient` function that lists each object family; `_expand_objects` asks it for one row to read the
listing's `total`."""


def _expand_objects(params, family):
    """
    The units of an object family's stage (PERF.180): the listing up to the cap, in slices of `OBJECT_CHUNK` objects, each unit the
    `offset` and `count` of its slice. The first unit also carries the objects the cap leaves out. A listing with nothing in it is one
    unit that says so.
    """
    database = params["database"]
    cap = _cap(params.get("cap"))
    app = app_for()
    with app.test_request_context("/"):
        total = int(getattr(apiclient, _OBJECT_TOTALS[family])(database, limit=1)["total"])
    wanted = min(total, cap)
    slices, decision = splitter.cut(f"warm-{family}", range(wanted), units_module.coarsen(wanted, OBJECT_CHUNK), units_module.MAX_UNITS)   # OPS.243: the engine's cut
    units = [({"database": database, "cap": params.get("cap"), "offset": piece.start, "count": len(piece),
               "left_out": total - wanted if piece.start == 0 else 0}, ITEM_SECONDS[family] * len(piece))
             for piece in slices]
    if not units:
        units = [({"database": database, "cap": params.get("cap"), "offset": 0, "count": 0, "left_out": 0}, OBJECT_SECONDS)]
    return commands.Expansion(units, {family: total, "cap": cap}, split=decision)


def expand_warm_sectors(params):
    """The units of the `warm-sectors` stage: slices of the sector listing (`_expand_objects`)."""
    return _expand_objects(params, "sectors")


def expand_warm_systems(params):
    """The units of the `warm-systems` stage: slices of the system listing (`_expand_objects`)."""
    return _expand_objects(params, "systems")


def expand_warm_phenomena(params):
    """The units of the `warm-phenomena` stage: slices of the phenomenon listing (`_expand_objects`)."""
    return _expand_objects(params, "phenomena")


def finish_warm_sectors(params, plan, results, seconds):
    """Leaves one line in the activity log for the whole `warm-sectors` stage."""
    return _finish_nodes(params, results, seconds, "sectors")


def finish_warm_systems(params, plan, results, seconds):
    """Leaves one line in the activity log for the whole `warm-systems` stage."""
    return _finish_nodes(params, results, seconds, "systems")


def finish_warm_phenomena(params, plan, results, seconds):
    """Leaves one line in the activity log for the whole `warm-phenomena` stage."""
    return _finish_nodes(params, results, seconds, "phenomena")


expand_warm_object_index = _expand_family
expand_warm_galaxy_map = expand_warm_lists = _expand_family
expand_warm_search = _expand_family
"""callable: The `expand` function of `warm-object-index`, `warm-galaxy-map`, `warm-lists` and `warm-search`: each stage is
one unit (`_expand_family`)."""


def _node_result(family, warmed, cached, built, left_out, seconds, line):
    """A node unit's result, in the shape every warm unit returns (`warm_family`)."""
    return {"family": family, "warmed": warmed, "noun": "nodes", "cached": cached, "built": built, "left_out": left_out,
            "seconds": seconds, "line": line}


def _pieces_of_nodes(args, cursor):
    """
    The pieces of a unit of `warm-galaxy-nodes` or `warm-galaxy-deep-nodes` (MAP.260, OPS.205): its `args["keys"]` in chunks of `NODE_CHUNK`, the most one request holds. A unit holds more
    keys than one chunk on a big galaxy, when the stage's cut is made coarser to stay within `units.MAX_UNITS` (`units.coarsen`). A unit with no key has no piece.
    """
    keys = args["keys"]
    return [keys[start:start + NODE_CHUNK] for start in range(0, len(keys), NODE_CHUNK)][cursor:]


def _do_node_chunk(args, keys, ctx):
    """
    One piece: builds the chunk of nodes into the disk cache, the same call the map's own request makes (`tilecache.fetch_nodes`), so what it stores is what a visitor is served. A node
    that is already stored and current is not built again. The cache is looked at before each chunk: once it is full the chunk is left out, as are the rest of the unit's.
    """
    started = time.monotonic()
    if tilecache.cache_is_full():
        return {"count": len(keys), "cached": 0, "left_out": len(keys), "full": True, "seconds": 0.0}
    with app_for().test_request_context("/"):
        cached = fetch_nodes(args["database"], keys, ahead=True)["cached"]
    return {"count": len(keys), "cached": cached, "left_out": 0, "full": False, "seconds": time.monotonic() - started}


def _gather_nodes(family, args, results):
    """
    The unit's result of its chunks': `args["stored"]`, on the stage's first unit, is the nodes the stage's opening found stored and current and left out of every unit's keys (PERF.257), which
    count as warmed and already stored here.
    """
    count = len(args["keys"])
    stored = int(args.get("stored", 0))
    if not count:
        if stored:
            return _node_result(family, stored, stored, 0, 0, 0.0, f"{family}: {stored} nodes warmed (0 built, {stored} already stored)")
        return _node_result(family, 0, 0, 0, 0, 0.0,
                            f"{family}: no node to warm" + (", no block is stored yet" if family == "galaxy-nodes" else ""))
    left_out = sum(result["left_out"] for result in results)
    if left_out == count and results[0]["full"]:
        return _node_result(family, stored, stored, 0, count, 0.0, f"{family}: {count} nodes left out, " + (
            "the disk cache is off (cache.max_mb is 0)" if tilecache.max_cache_bytes() <= 0 else
            f"the cache is full ({format_bytes(tilecache.max_cache_bytes())}, cache.max_mb)"))
    cached = sum(result["cached"] for result in results)
    seconds = sum(result["seconds"] for result in results)
    warmed = count - left_out
    built = warmed - cached
    return _node_result(family, warmed + stored, cached + stored, built, left_out, seconds,
                        f"{family}: {warmed + stored} nodes warmed ({built} built, {cached + stored} already stored) in {format_duration_seconds(seconds)}"
                        + (f", {left_out} left out as the cache filled" if left_out else ""))


def _node_units(database, keys, family):
    """
    PERF.257: the units of a node stage and how many nodes it left out. The stage opens with a check of the stamp (`tilecache.stored_nodes`): the nodes the cache holds in
    the current generation are not given to any unit, so an unchanged rerun cuts one empty unit that says how many were stored, in place of hundreds of chunks that each find
    their nodes stored. A check that fails is no reason to skip a node: every node is then cut as before.

    Returns:
        tuple: `(units, stored, decision)`: the `(args, cost)` pairs, the number of nodes left out because they are stored, and the engine's split decision (OPS.243).
    """
    stored = set()
    if keys:
        try:
            with app_for().test_request_context("/"):
                stored = tilecache.stored_nodes(database, keys)
        except Exception as exc:  # noqa: BLE001 -- best effort: without the check every node is cut, as before
            log.debug(f"{family}: the stamp check failed ({exc!r}); every node is cut into units.", area="cache")
    todo = [key for key in keys if key not in stored]
    chunks, decision = splitter.cut(f"warm-{family}", todo, units_module.coarsen(len(todo), NODE_CHUNK), units_module.MAX_UNITS)   # OPS.243: the engine's cut
    units = [({"database": database, "keys": chunk}, ITEM_SECONDS[family] * len(chunk)) for chunk in chunks]
    if stored:
        if units:
            units[0][0]["stored"] = len(stored)
        else:
            units = [({"database": database, "keys": [], "stored": len(stored)}, NODE_SECONDS)]
    return units or [({"database": database, "keys": []}, NODE_SECONDS)], len(stored), decision    # nothing is stored yet: one unit with no nodes, so the stage still runs and says so


def pieces_warm_galaxy_nodes(args, cursor):
    """The pieces of a unit of `warm-galaxy-nodes` (MAP.260): chunks of the built levels' nodes."""
    return _pieces_of_nodes(args, cursor)


def do_warm_galaxy_nodes(args, keys, ctx):
    """One piece of `warm-galaxy-nodes`: one chunk of the built levels' nodes."""
    return _do_node_chunk(args, keys, ctx)


def gather_warm_galaxy_nodes(args, results, ctx):
    """The result of a unit of `warm-galaxy-nodes`, from its chunks' (`_gather_nodes`)."""
    return _gather_nodes("galaxy-nodes", args, results)


def pieces_warm_galaxy_deep_nodes(args, cursor):
    """The pieces of a unit of `warm-galaxy-deep-nodes`: chunks of the zoom run's deep nodes."""
    return _pieces_of_nodes(args, cursor)


def do_warm_galaxy_deep_nodes(args, keys, ctx):
    """One piece of `warm-galaxy-deep-nodes`: one chunk of the zoom run's deep nodes."""
    return _do_node_chunk(args, keys, ctx)


def gather_warm_galaxy_deep_nodes(args, results, ctx):
    """The result of a unit of `warm-galaxy-deep-nodes`, from its chunks' (`_gather_nodes`)."""
    return _gather_nodes("galaxy-deep-nodes", args, results)


def expand_warm_galaxy_nodes(params):
    """The units of the `warm-galaxy-nodes` stage: the populated blocks of `NODE_WARM_FLOOR` and above that the cache does not already hold in chunks of
    `NODE_CHUNK` (a whole multiple of it past `units.MAX_UNITS` chunks), coarsest first."""
    keys = _populated_nodes(params["database"])
    units, stored, decision = _node_units(params["database"], keys, "galaxy-nodes")
    return commands.Expansion(units, {"nodes": len(keys), "stored": stored, "floor": NODE_WARM_FLOOR}, split=decision)


def finish_warm_galaxy_nodes(params, plan, results, seconds):
    """Leaves one line in the activity log for the whole `warm-galaxy-nodes` stage."""
    return _finish_nodes(params, results, seconds, "galaxy-nodes")


def expand_warm_galaxy_deep_nodes(params):
    """The units of the `warm-galaxy-deep-nodes` stage: `deep_nodes_to_warm` for the galaxy's shape and
    `tile_cache.warm_zoom_floor`, less the nodes the cache already holds, in chunks of `NODE_CHUNK` (a whole multiple of it past `units.MAX_UNITS` chunks), coarsest first."""
    database = params["database"]
    floor = get_settings().tile_cache.warm_zoom_floor
    with app_for().test_request_context("/"):
        shape = apiclient.get_galaxy_shape(database)
    keys = deep_nodes_to_warm(shape, floor)
    units, stored, decision = _node_units(database, keys, "galaxy-deep-nodes")
    return commands.Expansion(units, {"nodes": len(keys), "stored": stored, "zoom_floor": floor}, split=decision)


def _finish_nodes(params, results, seconds, family):
    """Leaves the one line of a whole stage in the activity log (`warm.family`): what the units of `family` warmed, built and
    left out, and the seconds the stage took. The object families' stages use it as the node families' do. Returns `{}`."""
    activity_log.event("GEN", "warm.family", db=params["database"], family=family,
                       warmed=sum(result["warmed"] for result in results),
                       built=sum(result.get("built", 0) for result in results),
                       left_out=sum(result.get("left_out", 0) for result in results), seconds=round(seconds, 1))
    return {}


def finish_warm_galaxy_deep_nodes(params, plan, results, seconds):
    """Leaves one line in the activity log for the whole `warm-galaxy-deep-nodes` stage."""
    return _finish_nodes(params, results, seconds, "galaxy-deep-nodes")


def pieces_end_map_rebuild(args, cursor):
    """The one piece of `end-map-rebuild-maintenance`: opening the site is one step."""
    return ["reopen"][cursor:]


def do_end_map_rebuild(args, piece, ctx):
    """
    The piece of the `end-map-rebuild-maintenance` command: opens the site if the sector-grid switch closed it
    (`maintenance.SECTOR_SWITCH`, UX.112), the Galaxy Map being back on the new grid. An admin's own maintenance, and one
    with another cause, stays.

    Raises:
        planetgen.admin.maintenance.MaintenanceWriteError: The site could not be opened; the run fails with it.
    """
    from planetgen.admin import maintenance
    if maintenance.turn_off_for(maintenance.SECTOR_SWITCH, by="map rebuild"):
        return {"reopened": True, "line": "Maintenance mode is off: the Galaxy Map is rebuilt."}
    return {"reopened": False, "line": "Maintenance mode was not the map rebuild's, so it is left as it is."}


gather_end_map_rebuild = gather_first
"""callable: The `gather` function of `end-map-rebuild-maintenance`: the result of its one piece."""


def expand_end_map_rebuild(params):
    """The one unit of the stage that opens the site."""
    return commands.Expansion([({}, 1.0)], {})
