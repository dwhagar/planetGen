# tests/test_cache_warmup.py

"""
PERF.104, PERF.127: the warm-up (`planetgen/web/warmup.py`, `planetgen warm`) fills the shared
caches so the first visit answers from them, one command per family, loudly.

The families visit the pages of a real app on a throwaway database; a second, separate app
(a web worker that never saw the warm-up) is then asked for the same pages with a spy on the API
calls, to show nothing is rebuilt. The wrapper's list of the commands runs on the real Redis queue (the
tests' workers run the units here), with the families themselves faked where only the list is under test.
"""

import threading
import time
import types
import uuid

import pymysql
import pytest

from planetgen.admin import maintenance
from planetgen.api.config import Config
from planetgen.cli import generate as generate_cli
from planetgen.cli import warm as warm_cli
from planetgen.cli import warm_log, warm_progress
from planetgen.db import block_stats, dataversion, store
from planetgen.galaxy import spherical
from planetgen.galaxy.sector import SpaceSector
from planetgen.physics.units import ly_to_pc
from planetgen.tuning import DEFAULT_SECTOR_EDGE_LY
from planetgen.util.settings import get_settings
from planetgen.queue import allowlist, commands, lightjobs, redisclient, redisqueue, runrecord, units, wrapper
from planetgen.web import warmup
from planetgen.web.app import create_app
from planetgen.web.lib import apiclient, tilecache
from tests import conftest, dbpool, inline_queue
from tests.publicids import pid
from tests.test_api import _place_sector, seeded_sector  # noqa: F401 -- the fixture


@pytest.fixture
def galaxy(seeded_sector, redis_server, tmp_path, monkeypatch):  # noqa: F811
    """The seeded sector (two systems) and an empty one, a nebula in the first, and a node cache of its own."""
    config, sector_id, system_ids = seeded_sector
    monkeypatch.setenv("PLANETGEN_TILE_CACHE_DIR", str(tmp_path / "tiles"))
    monkeypatch.setattr(tilecache, "PRUNE_PROBABILITY", 0.0)
    other_id = store.save_sector(SpaceSector(name="Other Sector", edge_ly=10.0), config=config)
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.phenomena.nebula import Nebula

    conn = store.get_connection(config)
    try:
        nebula_id = store.insert_nebula(conn, Nebula(SystemConfig(), name="Warm Cloud"), placement={
            "center_x_pc": 5.0, "center_y_pc": 1.0, "center_z_pc": 2.0, "galactic_radius_pc": 5.5})
        conn.commit()
        pid("nebula", nebula_id, conn)   # issues the printed ID the pages and the API use
    finally:
        conn.close()

    class Galaxy:
        pass

    found = Galaxy()
    found.config, found.sector, found.other, found.systems = config, sector_id, other_id, system_ids
    found.sector_pid, found.other_pid = pid("sector", sector_id, config), pid("sector", other_id, config)
    found.system_pids = [pid("system", system_id, config) for system_id in system_ids]
    yield found
    for key in redisclient.client(decode_responses=True).scan_iter(f"planetgen:*:{config.database}*"):
        redisclient.client().delete(key)


class _Visitor(Config):
    SESSION_COOKIE_SECURE = False
    SECRET_KEY = "test-secret"


def _web_worker(config):
    """A web process that has not seen the warm-up: its own empty in-process copies, the shared Redis."""

    class Site(_Visitor):
        MYSQL_CONFIG = WRITE_MYSQL_CONFIG = CONTROL_MYSQL_CONFIG = config
        WEB_DATABASE = ""

    app = create_app(Site)
    app.testing = True
    return app.test_client()


@pytest.fixture
def spy(monkeypatch):
    seen = []
    real = apiclient._send

    def counting(method, target, *args, **kwargs):
        if method == "GET":
            seen.append(target.partition("?")[0])
        return real(method, target, *args, **kwargs)
    monkeypatch.setattr(apiclient, "_send", counting)
    return seen


def _warm(galaxy, family, **options):
    return warmup.warm_family(galaxy.config.database, family, app=warmup.build_app(galaxy.config), **options)


# --- The families ------------------------------------------------------------------------------


def test_the_first_visit_to_a_sector_and_a_system_is_answered_from_the_cache(galaxy, spy):
    sectors = _warm(galaxy, "sectors")
    systems = _warm(galaxy, "systems")
    assert sectors["warmed"] == 2 and sectors["left_out"] == 0 and sectors["built"] > 0
    assert systems["warmed"] == 2 and "systems: 2 systems warmed" in systems["line"]
    web = _web_worker(galaxy.config)
    del spy[:]
    for path in (f"/sector/{galaxy.sector_pid}", f"/sector/{galaxy.other_pid}", f"/system/{galaxy.system_pids[0]}",
                 f"/system/{galaxy.system_pids[1]}", f"/system/{galaxy.system_pids[0]}/scene",
                 f"/sector/{galaxy.sector_pid}/scene"):
        assert web.get(path).status_code == 200, path
    rebuilt = [call for call in spy if call.startswith(("/sectors/", "/systems/"))]
    assert rebuilt == [], f"the first visit rebuilt {rebuilt}"


def test_the_first_visit_to_a_list_and_the_search_is_answered_from_the_cache(galaxy, spy):
    lists = _warm(galaxy, "lists")
    search = _warm(galaxy, "search")
    from planetgen.web.object_lists import KIND_LABELS
    assert lists["warmed"] == 7 + len(KIND_LABELS) and search["warmed"] == 1
    web = _web_worker(galaxy.config)
    del spy[:]
    for path in ("/sectors", "/systems", "/phenomena", "/", "/search", "/lists", "/lists/planet", "/lists/black_hole"):
        assert web.get(path).status_code == 200, path
    rebuilt = [call for call in spy if call != "/galaxy/changes"]   # the stamp check is never cached
    assert rebuilt == [], f"the first visit rebuilt {rebuilt}"


def test_the_first_visit_to_a_phenomenon_is_answered_from_the_cache(galaxy, spy):
    result = _warm(galaxy, "phenomena")
    assert result["warmed"] == 1
    web = _web_worker(galaxy.config)
    envelope = web.get(f"/api/phenomena?db={galaxy.config.database}").get_json()
    [nebula] = [row for row in envelope["items"] if row["name"] == "Warm Cloud"]
    del spy[:]
    assert web.get(f"/phenomenon/{nebula['type']}/{nebula['id']}").status_code == 200
    assert [call for call in spy if call.startswith("/phenomena/")] == []


def test_the_galaxy_map_family_builds_the_opening_view_and_the_page(galaxy, spy):
    result = _warm(galaxy, "galaxy-map")
    assert result["noun"] == "nodes" and result["warmed"] > 0
    web = _web_worker(galaxy.config)
    del spy[:]
    assert web.get("/galaxy").status_code == 200
    assert [call for call in spy if call.startswith(("/galaxy/sectors", "/galaxy/shape", "/galaxy/phenomena"))] == []


def test_the_galaxy_map_family_warms_while_the_site_is_held_in_maintenance(galaxy, tmp_path, monkeypatch):
    """The update warms the caches with the site closed; the page's maintenance redirect is not the warm-up's failure."""
    monkeypatch.setenv(maintenance.FILE_ENV, str(tmp_path / "maintenance.json"))
    maintenance.turn_on(by="update")
    assert _web_worker(galaxy.config).get("/galaxy").status_code == 302, "a visitor is still sent to the maintenance page"
    result = _warm(galaxy, "galaxy-map")
    assert result["warmed"] > 0


def test_the_galaxy_map_family_warms_an_empty_galaxy_in_maintenance(mysql_config, redis_server, tmp_path, monkeypatch):
    """After a reset the galaxy holds nothing and the update still has to get through stage 1."""
    monkeypatch.setenv(maintenance.FILE_ENV, str(tmp_path / "maintenance.json"))
    monkeypatch.setenv("PLANETGEN_TILE_CACHE_DIR", str(tmp_path / "tiles"))
    maintenance.turn_on(by="update")
    result = warmup.warm_family(mysql_config.database, "galaxy-map", app=warmup.build_app(mysql_config))
    assert result["family"] == "galaxy-map"


def test_a_second_warm_up_finds_it_all_built(galaxy):
    first = _warm(galaxy, "sectors")
    second = _warm(galaxy, "sectors")
    assert first["built"] > 0 and second["built"] == 0 and second["cached"] >= first["built"]


def test_a_cap_leaves_the_rest_and_says_so(galaxy):
    result = _warm(galaxy, "sectors", cap=1)
    assert result["warmed"] == 1 and result["left_out"] == 1
    assert "1 left out by the cap" in result["line"]


def test_a_family_in_which_no_page_answers_fails(galaxy, monkeypatch):
    """OPS.312: the site or its data is down when not one page of a family answers: the family fails, naming the pages."""
    class Down:
        status_code = 500

        def get_data(self, as_text=False):
            return "down"

        def get_json(self, *args, **kwargs):
            return {}

    monkeypatch.setattr(warmup._Visitor, "visit", lambda self, path: (self.failed.append(f"{path} answered 500"), setattr(self, "pages", self.pages + 1), Down())[2])
    with pytest.raises(warmup.WarmupFailed) as failure:
        _warm(galaxy, "systems")
    assert "did not answer" in str(failure.value)


def test_a_page_that_does_not_answer_is_named_and_the_warm_up_goes_on(galaxy, monkeypatch):
    """OPS.312: one page that does not answer (a listed object with no page, a server error) is asked again, then named in the family's line with what it said, and the family does not fail."""
    real = apiclient.get_system
    asked = []

    def broken(db, system_id):
        if system_id == galaxy.system_pids[0]:
            asked.append(system_id)
            raise apiclient.ApiError("boom", status_code=500)
        return real(db, system_id)
    monkeypatch.setattr(apiclient, "get_system", broken)
    result = _warm(galaxy, "systems")
    assert len(asked) >= 2, "the page was asked for again"
    assert len(result["failed"]) == 1 and galaxy.system_pids[0] in result["failed"][0]
    assert "did not answer" in result["line"] and galaxy.system_pids[0] in result["line"]


def test_an_unknown_family_is_refused(galaxy):
    with pytest.raises(warmup.WarmupFailed):
        _warm(galaxy, "nonsense")


def test_changing_one_sector_after_the_warm_up_rebuilds_only_it(galaxy, spy):
    _warm(galaxy, "sectors")
    dataversion.record(galaxy.config.database, "sector-edited", sector_id=galaxy.other_pid)
    web = _web_worker(galaxy.config)
    del spy[:]
    for pid_ in (galaxy.sector_pid, galaxy.other_pid):
        assert web.get(f"/sector/{pid_}").status_code == 200
    assert f"/sectors/{galaxy.other_pid}" in spy and f"/sectors/{galaxy.sector_pid}" not in spy


# --- The commands ----------------------------------------------------------------------------------


def test_a_family_command_runs_alone_and_warms_only_its_family(galaxy, monkeypatch):
    real = warmup.build_app
    monkeypatch.setattr(warmup, "build_app", lambda config=None: real(galaxy.config))
    result = commands.run_alone("warm-search", {"database": galaxy.config.database, "cap": None})
    assert result["family"] == "search" and result["line"].startswith("search: 1 pages warmed")
    # Every registered command is cut into units now, so the refusal is shown with an inline one made for the test.
    monkeypatch.setitem(commands.REGISTRY, "inline-demo", commands.CommandSpec("inline-demo", "Not cut into units"))
    with pytest.raises(ValueError, match="cannot be cut"):
        commands.expand_function("inline-demo")


def test_every_cache_family_is_its_own_registered_command_with_one_unit():
    assert list(commands.KIND_OF_WARM_FAMILY) == list(warmup.FAMILIES)
    for family, kind in commands.KIND_OF_WARM_FAMILY.items():
        assert not commands.spec(kind).inline
        if family in ("cluster-field", "galaxy-nodes", "galaxy-deep-nodes", "sectors", "systems", "phenomena"):
            continue   # many units, one a part of the cluster field, a chunk of nodes or a slice of a listing: their own tests
        expansion = commands.expand_function(kind)({"database": "x", "cap": 4})
        assert expansion.units == [({"database": "x", "cap": 4}, 1.0)], "one unit that warms that family and no other"
    assert commands.spec(commands.END_MAP_REBUILD).summary


@pytest.fixture
def object_site(galaxy, monkeypatch):
    real = warmup.build_app
    monkeypatch.setattr(warmup, "build_app", lambda config=None: real(galaxy.config))
    return galaxy


@pytest.mark.parametrize("family, kind", [("sectors", "warm-sectors"), ("systems", "warm-systems"), ("phenomena", "warm-phenomena")])
def test_an_object_family_is_cut_into_slices_that_warm_every_object_once_and_none_is_longer_than_the_ceiling(
        object_site, monkeypatch, family, kind):
    """PERF.180: the sector, system and phenomenon pages were one unit each, minutes on a large galaxy; each is now slices of its
    listing, `OBJECT_CHUNK` objects (a whole multiple past `units.MAX_UNITS` slices), and the longest the command declares fits the ceiling."""
    database = object_site.config.database
    monkeypatch.setattr(warmup, "OBJECT_CHUNK", 1)
    expansion = commands.expand_function(kind)({"database": database, "cap": None})
    slices = [args for args, _cost in expansion.units]
    assert [args["offset"] for args in slices] == list(range(len(slices))) and all(args["count"] in (0, 1) for args in slices)
    results = [commands.run_alone(kind, args) for args in slices]
    assert sum(result["warmed"] for result in results) == sum(args["count"] for args in slices)
    assert sum(result["left_out"] for result in results) == 0
    spec = commands.spec(kind)
    assert not spec.one_unit and 0 < spec.unit_seconds <= 300
    assert spec.unit_seconds >= warmup.OBJECT_SECONDS * 250      # the declared longest is for the real slice size


def test_a_cap_below_the_listing_is_left_out_by_the_first_slice_alone(object_site, monkeypatch):
    database = object_site.config.database
    monkeypatch.setattr(warmup, "OBJECT_CHUNK", 1)
    expansion = commands.expand_function("warm-sectors")({"database": database, "cap": 1})
    [(first, _cost)] = expansion.units
    assert (first["offset"], first["count"]) == (0, 1) and first["left_out"] >= 1
    result = commands.run_alone("warm-sectors", first)
    assert result["warmed"] == 1 and result["left_out"] == first["left_out"] and "left out by the cap" in result["line"]


def test_a_slice_warms_the_objects_at_its_place_in_the_listing(object_site):
    database = object_site.config.database
    app = warmup.build_app(object_site.config)
    everything = warmup.warm_family(database, "systems", app=app)
    second = warmup.warm_family(database, "systems", app=app, window={"offset": 1, "count": 1, "left_out": 0})
    assert everything["warmed"] >= 2 and second["warmed"] == 1 and second["left_out"] == 0


def test_an_unchanged_slice_is_not_visited_again_and_a_change_to_one_of_its_objects_visits_it(object_site, monkeypatch):
    """PERF.239: a slice whose pages were warmed, every answer still stored and every tag at its counter, costs a few round trips
    to Redis, not two requests through the app per object; its answers still count as already cached."""
    database = object_site.config.database
    app = warmup.build_app(object_site.config)
    visits = []
    real_visit = warmup._Visitor.visit
    monkeypatch.setattr(warmup._Visitor, "visit", lambda self, path: visits.append(path) or real_visit(self, path))
    window = {"offset": 0, "count": 2, "left_out": 0}
    first = warmup.warm_family(database, "systems", app=app, window=window)
    assert visits and first["built"] > 0
    visited = len(visits)
    again = warmup.warm_family(database, "systems", app=app, window=window)
    assert len(visits) == visited                                    # nothing was visited
    assert again["built"] == 0 and again["cached"] >= first["built"]
    from planetgen.db import dataversion
    dataversion.bump(database, "epoch")                              # a change nothing places
    changed = warmup.warm_family(database, "systems", app=app, window=window)
    assert len(visits) > visited and changed["built"] > 0


# --- The Galaxy Map's nodes (PERF.130, MAP.260) --------------------------------------------------

DEEP_SLICE = 40
"""int: How many of the zoom run's nodes a test builds (the real run is some thousands)."""


@pytest.fixture
def node_levels(galaxy, monkeypatch):
    """`warm-galaxy-nodes` and `warm-galaxy-deep-nodes` on the seeded galaxy: a zoom run to blocks of 81 shells, cut to
    its first `DEEP_SLICE` nodes."""
    real = warmup.build_app
    monkeypatch.setattr(warmup, "build_app", lambda config=None: real(galaxy.config))
    levels = types.SimpleNamespace(warm_zoom_floor=81)
    monkeypatch.setattr(warmup, "get_settings", lambda: types.SimpleNamespace(tile_cache=levels))
    whole = warmup.zoom_run_nodes
    monkeypatch.setattr(warmup, "zoom_run_nodes", lambda *args: whole(*args)[:DEEP_SLICE])
    return levels


def _run_deep_units(galaxy):
    expansion = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    return expansion, [commands.run_alone("warm-galaxy-deep-nodes", args) for args, _cost in expansion.units]


def test_the_zoom_run_is_the_nodes_between_the_floor_and_the_built_levels_coarsest_first():
    keys = warmup.deep_nodes_to_warm(None, 81)
    levels = [int(key.split(".")[0]) for key in keys]
    assert keys and len(set(keys)) == len(keys)
    assert levels == sorted(levels, reverse=True) and max(levels) < warmup.NODE_WARM_FLOOR and min(levels) >= 81
    finer = warmup.deep_nodes_to_warm(None, 27)
    assert {int(key.split(".")[0]) for key in finer} >= {81, 27} and set(keys) <= set(finer)
    assert warmup.deep_nodes_to_warm(None, warmup.NODE_WARM_FLOOR) == [], "no zoom run below the built levels"


def test_a_floor_that_would_build_too_many_nodes_is_refused_with_the_count(monkeypatch):
    monkeypatch.setattr(warmup, "MAX_WARM_NODES", 10)
    with pytest.raises(warmup.WarmupFailed, match=r"blocks of 27 shells would build \d+ nodes.*raise tile_cache.warm_zoom_floor"):
        warmup.deep_nodes_to_warm(None, 27)


def _place_addressed(config, name, center_pc):
    """A sector with the grid address its position falls in, as the generation commands save it (the nodes over it are
    named by the address)."""
    edge_pc = ly_to_pc(DEFAULT_SECTOR_EDGE_LY)
    sector_id = _place_sector(config, name, center_pc, address=spherical.sector_address_at(center_pc, edge_pc))
    conn = store.get_connection(config)
    try:
        block_stats.rebuild(conn)           # the blocks over the sector, which `warm-galaxy-nodes` lists
        conn.commit()
    finally:
        conn.close()
    return sector_id


def _rename_sector(galaxy, sector_id):
    conn = store.get_connection(galaxy.config)
    try:
        conn.execute("UPDATE sectors SET name = ? WHERE id = ?", ("Renamed By A Test", sector_id))
        conn.commit()
    finally:
        conn.close()


def test_the_warm_up_stops_when_the_cache_is_full_and_what_it_built_stays(galaxy, node_levels, monkeypatch):
    """PERF.139 / PERF.133 (Boss, 2026-10-18, 5:56 PM EDT): at the `cache.max_mb` budget the warm-up builds nothing
    more, says how many nodes it left out, and `prune` keeps the nodes it built."""
    monkeypatch.setattr(warmup, "NODE_CHUNK", 4)
    monkeypatch.setenv("PLANETGEN_CACHE_MAX_MB", "0.0004")               # about 400 bytes: the first chunk fills it
    expansion, results = _run_deep_units(galaxy)
    assert len(expansion.units) > 3
    built = [result for result in results if result["built"]]
    left_out = [result for result in results if result["left_out"]]
    assert built and left_out and results.index(left_out[0]) > results.index(built[0]), "full after some, not before"
    assert all(not result["warmed"] for result in left_out) and "cache is full" in left_out[0]["line"]
    assert sum(result["built"] for result in results) < sum(len(args["keys"]) for args, _cost in expansion.units)
    root = tilecache.cache_dir()
    before = sorted(path for path, _size, _mtime, _ahead in tilecache.cache_files(root))
    assert tilecache.cache_is_full(root)
    tilecache.prune(root)
    assert sorted(path for path, _size, _mtime, _ahead in tilecache.cache_files(root)) == before, "built ahead, kept"


def test_a_stage_with_more_chunks_than_the_unit_cap_is_cut_into_bigger_units_and_still_warms_every_node(
        galaxy, node_levels, monkeypatch):
    """Boss, 2026-10-24: "unit 0 of stage 3 failed: a stage queues at most 4000 units, not 4051"."""
    monkeypatch.setattr(warmup, "NODE_CHUNK", 4)
    plain = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    keys = [key for args, _cost in plain.units for key in args["keys"]]
    assert len(plain.units) > 6
    monkeypatch.setattr(units, "MAX_UNITS", 6)
    capped = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    assert len(capped.units) <= 6 and [key for args, _cost in capped.units for key in args["keys"]] == keys
    assert all(len(args["keys"]) % 4 == 0 for args, _cost in capped.units[:-1])
    asked = []
    real = warmup.fetch_nodes
    monkeypatch.setattr(warmup, "fetch_nodes",
                        lambda db, wanted, **kwargs: asked.append(len(wanted)) or real(db, wanted, **kwargs))
    results = [commands.run_alone("warm-galaxy-deep-nodes", args) for args, _cost in capped.units]
    assert sum(result["warmed"] for result in results) == len(keys) and sum(result["left_out"] for result in results) == 0
    assert max(asked) <= 4, "a request never holds more than NODE_CHUNK nodes, however big the unit"
    assert sum(asked) == len(keys)


def test_a_big_unit_stops_part_way_when_the_cache_fills_and_counts_the_rest_as_left_out(galaxy, node_levels, monkeypatch):
    monkeypatch.setattr(warmup, "NODE_CHUNK", 2)
    monkeypatch.setenv("PLANETGEN_CACHE_MAX_MB", "0.0004")
    keys = warmup.deep_nodes_to_warm(None, 81)[:8]
    result = commands.run_alone("warm-galaxy-deep-nodes", {"database": galaxy.config.database, "keys": keys})
    assert 0 < result["warmed"] < len(keys) and result["warmed"] + result["left_out"] == len(keys)
    assert result["warmed"] % 2 == 0 and "left out as the cache filled" in result["line"]


def test_a_cache_with_room_warms_everything_and_says_nothing_was_left_out(galaxy, node_levels):
    expansion, results = _run_deep_units(galaxy)
    assert sum(result["left_out"] for result in results) == 0
    assert sum(result["warmed"] for result in results) == DEEP_SLICE == expansion.plan["nodes"]


def test_a_second_warm_up_with_nothing_changed_builds_no_node(galaxy, node_levels, monkeypatch):
    """PERF.133 / Boss 2026-10-18 6:05 PM EDT: a node is not compiled again when nothing it holds has changed."""
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)   # every call asks the API what changed
    _expansion, first = _run_deep_units(galaxy)
    assert sum(result["built"] for result in first) > 0
    _expansion, again = _run_deep_units(galaxy)
    assert sum(result["built"] for result in again) == 0
    assert sum(result["cached"] for result in again) == sum(result["warmed"] for result in again) > 0
    assert "0 built" in again[0]["line"] and "already stored" in again[0]["line"]


def test_a_change_inside_one_sector_rebuilds_only_the_nodes_holding_it(galaxy, node_levels, monkeypatch):
    placed = _place_addressed(galaxy.config, "Placed", (5.0, 1.0, 2.0))
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    _expansion, first = _run_deep_units(galaxy)
    time.sleep(0.01)
    _rename_sector(galaxy, placed)
    _expansion, again = _run_deep_units(galaxy)
    rebuilt = sum(result["built"] for result in again)
    assert 0 < rebuilt < sum(result["warmed"] for result in first), "the nodes over the sector, not the rest"
    _expansion, settled = _run_deep_units(galaxy)
    assert sum(result["built"] for result in settled) == 0


def test_a_release_alone_does_not_rebuild_a_node(galaxy, node_levels, monkeypatch):
    """PERF.133 / PERF.41: the stored nodes survive a release that changes neither the node format nor the epoch."""
    from planetgen.db import query
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    _expansion, first = _run_deep_units(galaxy)
    assert sum(result["built"] for result in first) > 0
    monkeypatch.setattr(query, "__version__", "99.0.0")
    _expansion, after_release = _run_deep_units(galaxy)
    assert sum(result["built"] for result in after_release) == 0
    # A new node format, though, drops them all once.
    monkeypatch.setattr(query, "TILE_FORMAT", query.TILE_FORMAT + 1)
    _expansion, after_format = _run_deep_units(galaxy)
    assert sum(result["built"] for result in after_format) == sum(result["warmed"] for result in first)


def _all_settings(monkeypatch, levels):
    """The warm-up's settings as they are, except the zoom floor of `node_levels` (which fakes the whole lot)."""
    real = get_settings()

    class Settings:
        tile_cache = levels

        def __getattr__(self, name):
            return getattr(real, name)

    monkeypatch.setattr(warmup, "get_settings", lambda: Settings())


def _phase_lines(caplog):
    return [record.getMessage() for record in caplog.records if record.getMessage().startswith("Phase ")]


def test_a_small_galaxy_runs_through_every_phase_and_a_second_run_changes_nothing(galaxy, node_levels, monkeypatch,
                                                                                 caplog):
    """PERF.141 / Boss's no-recompile rule: a warm-up over a galaxy that has not changed builds nothing, and every
    phase says so."""
    import logging
    _place_addressed(galaxy.config, "Warm", (5.0, 1.0, 2.0))      # the built levels have a block to warm
    caplog.set_level(logging.INFO)
    _all_settings(monkeypatch, node_levels)
    monkeypatch.setattr(warm_cli, "_site_database", lambda: galaxy.config.database)
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    warm_cli.run_warm(_args())
    first = _phase_lines(caplog)
    assert [line.split(":")[0] for line in first] == [
        "Phase 1 of 5, opening", "Phase 2 of 5, built-levels", "Phase 3 of 5, deep-nodes", "Phase 4 of 5, objects",
        "Phase 5 of 5, search"]
    assert "built" in first[1] and "unchanged" not in first[1] and "unchanged" not in first[2]
    caplog.clear()
    warm_cli.run_warm(_args())
    again = _phase_lines(caplog)
    assert len(again) == 5
    # The sector page of a sector with a grid address asks for its Profile, which this galaxy (no plan) refuses with a 404 every
    # time: no answer is built, so the objects phase is unchanged like the others (MAP.289).
    assert all(": unchanged, nothing built" in line for line in again), again


def _plan_galaxy(config):
    """The galaxy's plan (its stored shape), which a sector's Profile is read from (`GET /api/galaxy/profile`)."""
    import math
    from planetgen import tuning
    from planetgen.galaxy.density import build_galaxy_shape
    shape = build_galaxy_shape(disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
                               bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4)
    store.save_galaxy_shape(shape, edge_pc=float(tuning.DEFAULT_SECTOR_EDGE_PC), outer_shell_index=1500,
                            expected_system_count_at_density_1=600.0, config=config, galaxy_seed=bytes(range(16)))


def test_a_planned_galaxy_with_addressed_sectors_warms_their_profiles_once_and_a_second_run_builds_nothing(
        galaxy, node_levels, monkeypatch, caplog):
    """MAP.289: the sector page reads its Profile, an answer the warm-up caches like any other, so a second run over the
    same galaxy finds the objects phase unchanged (the profile counted as an answer built every run before)."""
    import logging
    caplog.set_level(logging.INFO)
    _place_addressed(galaxy.config, "Warm", (5.0, 1.0, 2.0))
    _place_addressed(galaxy.config, "Warmer", (9.0, -3.0, 4.0))
    _plan_galaxy(galaxy.config)
    _all_settings(monkeypatch, node_levels)
    monkeypatch.setattr(warm_cli, "_site_database", lambda: galaxy.config.database)
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    warm_cli.run_warm(_args("objects"))
    first = _phase_lines(caplog)
    assert first and "unchanged" not in first[0], first
    caplog.clear()
    warm_cli.run_warm(_args("objects"))
    assert any(": unchanged, nothing built" in line for line in _phase_lines(caplog)), _phase_lines(caplog)


def test_a_change_in_one_sector_rebuilds_only_the_nodes_holding_it_in_the_phases_that_hold_them(
        galaxy, node_levels, monkeypatch, caplog):
    import logging
    caplog.set_level(logging.INFO)
    placed = _place_addressed(galaxy.config, "Placed", (5.0, 1.0, 2.0))
    monkeypatch.setattr(warm_cli, "_site_database", lambda: galaxy.config.database)
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    warm_cli.run_warm(_args("built-levels", "deep-nodes"))
    caplog.clear()
    time.sleep(0.01)
    _rename_sector(galaxy, placed)
    warm_cli.run_warm(_args("built-levels", "deep-nodes"))
    lines = {line.split(":")[0]: line for line in _phase_lines(caplog)}
    deep = lines["Phase 3 of 5, deep-nodes"]
    assert not deep.split(":")[1].strip().startswith("0 built"), lines


def test_a_run_stops_cleanly_at_a_small_budget_and_the_node_phases_say_so(galaxy, node_levels, monkeypatch, caplog):
    import logging
    caplog.set_level(logging.INFO)
    _all_settings(monkeypatch, node_levels)
    monkeypatch.setattr(warm_cli, "_site_database", lambda: galaxy.config.database)
    monkeypatch.setattr(warmup, "NODE_CHUNK", 4)
    monkeypatch.setenv("PLANETGEN_CACHE_MAX_MB", "0.0004")      # about 400 bytes: the first chunk fills it
    warm_cli.run_warm(_args("deep-nodes"))
    lines = {line.split(":")[0]: line for line in _phase_lines(caplog)}
    assert "left out" in lines["Phase 3 of 5, deep-nodes"] and lines["Phase 3 of 5, deep-nodes"].endswith(
        "stopped at the cache budget.")
    assert "Cache warm-up done" in caplog.text, "stopping at the budget is not a failure"


def test_the_phases_hold_every_family_once_in_the_order_they_run():
    assert [name for name, _text, _families in warmup.PHASES] == [
        "opening", "built-levels", "deep-nodes", "objects", "search"]
    assert [family for _name, _text, families in warmup.PHASES for family in families] == list(warmup.FAMILIES)
    assert list(commands.KIND_OF_WARM_FAMILY) == list(warmup.FAMILIES)
    assert warmup.phase_of("systems") == "objects" and warmup.phase_of("galaxy-deep-nodes") == "deep-nodes"


def test_a_phase_name_stands_for_all_its_families_in_the_order_of_the_run():
    assert warmup.expand_phases(["objects"]) == ["sectors", "systems", "phenomena"]
    assert warmup.expand_phases(["search", "lists", "deep-nodes", "lists"]) == [
        "lists", "galaxy-deep-nodes", "search"]
    steps = wrapper.steps_for("warm", _args("deep-nodes", "opening"))
    assert [step.kind for step in steps] == ["warm-cluster-field", "warm-object-index", "warm-galaxy-map", "warm-lists",
                                                  "warm-galaxy-deep-nodes"]
    with pytest.raises(ValueError, match="no such cache family or phase"):
        warmup.expand_phases(["phase-seven"])


def test_a_phase_that_built_nothing_says_unchanged_and_one_cut_short_says_how_many_were_left_out():
    now = [0.0]
    tally = warmup.PhaseTally(["galaxy-map", "lists", "galaxy-nodes", "galaxy-deep-nodes", "search"], clock=lambda: now[0])
    tally.start("galaxy-map")
    now[0] = 12.0
    tally.add("galaxy-map", {"built": 0, "cached": 4, "warmed": 4, "seconds": 0.5})
    tally.add("lists", {"built": 0, "cached": 20, "warmed": 20, "seconds": 1.0})
    assert tally.start("lists") == []
    assert tally.start("galaxy-nodes") == ["Phase 1 of 5, opening: unchanged, nothing built (24 already stored) in 12s."]
    now[0] = 14.0
    tally.add("galaxy-nodes", {"built": 3, "cached": 125, "warmed": 128, "seconds": 2.0})
    tally.add("galaxy-deep-nodes", {"built": 0, "cached": 0, "warmed": 0, "left_out": 128, "seconds": 0.0})
    now[0] = 15.0
    assert tally.start("galaxy-deep-nodes") == ["Phase 2 of 5, built-levels: 3 built, 125 already stored, 0 left out in 3s."]
    tally.add("search", {"built": 0, "cached": 1, "warmed": 1, "seconds": 0.1})
    assert tally.start("search") == [
        "Phase 3 of 5, deep-nodes: 0 built, 0 already stored, 128 left out in 0s; stopped at the cache budget."]
    now[0] = 15.1
    assert tally.finish() == ["Phase 5 of 5, search: unchanged, nothing built (1 already stored) in 100 ms."]
    assert tally.finish() == [], "each phase is reported once"


def test_a_phase_names_the_pages_that_did_not_answer_in_its_line_and_result():
    """OPS.312: the Queue page shows the phase's line, so the pages that did not answer are in it, with what they answered."""
    now = [0.0]
    tally = warmup.PhaseTally(["phenomena", "search"], clock=lambda: now[0])
    failed = ["/phenomenon/black_hole/A answered 404 (no black_hole with ID A)", "/phenomenon/rogue_planet/B answered 502"]
    tally.add("phenomena", {"built": 40, "cached": 2, "warmed": 42, "seconds": 3.0, "failed": failed})
    result = tally.result("objects")
    assert result["failed"] == 2
    assert "2 pages did not answer: /phenomenon/black_hole/A answered 404 (no black_hole with ID A); /phenomenon/rogue_planet/B answered 502." in result["line"]
    assert tally.result("search") is None or tally.result("search")["failed"] == 0


def test_the_deep_node_command_is_cut_into_chunks_and_the_map_then_finds_every_node_stored(galaxy, node_levels,
                                                                                         monkeypatch):
    expansion, results = _run_deep_units(galaxy)
    keys = [key for args, _cost in expansion.units for key in args["keys"]]
    assert len(keys) == expansion.plan["nodes"] == len(set(keys)) > 0
    assert all(0 < len(args["keys"]) <= warmup.NODE_CHUNK and cost > 0 for args, cost in expansion.units)
    assert sum(result["warmed"] for result in results) == len(keys)
    assert sum(result["built"] for result in results) == len(keys) and results[0]["noun"] == "nodes"
    # A second run finds every node stored and current: it builds nothing.
    _expansion, again = _run_deep_units(galaxy)
    assert sum(result["built"] for result in again) == 0 and sum(result["warmed"] for result in again) == len(keys)
    # A web worker that never saw the warm-up asks the API for none of them.
    asked = []
    real = tilecache.get_galaxy_nodes
    monkeypatch.setattr(tilecache, "get_galaxy_nodes", lambda db, wanted: asked.append(list(wanted)) or real(db, wanted))
    for start in range(0, len(keys), tilecache.MAX_NODES_PER_REQUEST):
        got = tilecache.fetch_nodes(galaxy.config.database, keys[start:start + tilecache.MAX_NODES_PER_REQUEST])
        assert got["cached"] == len(got["nodes"])
    assert [wanted for wanted in asked if wanted] == []


def test_the_views_the_map_asks_for_on_the_way_in_are_stored(galaxy, node_levels):
    with warmup.build_app().test_request_context("/"):
        shape = apiclient.get_galaxy_shape(galaxy.config.database)
    opening = warmup.opening_request(shape)
    assert opening and len(opening) <= tilecache.MAX_NODES_PER_REQUEST
    with warmup.build_app().test_request_context("/"):
        warmed = warmup.warm_opening_view(galaxy.config.database)
    assert warmed["nodes"] == len(opening) and warmed["cached"] == 0


# --- Building around a visit (PERF.132, MAP.260) ---------------------------------------------------

ASKED = "81.2.1.1"
"""str: A node the prefetch tests visit; 60 nodes lie around it (its children, its parent and the parent's children)."""


@pytest.fixture
def prefetch(galaxy, monkeypatch):
    """The background build on the seeded galaxy, with the nodes it queues (light jobs, OPS.230) built in this process when a test runs them (`_run_queued`), and the limits as told."""
    from planetgen.web.lib import tileprefetch
    real = warmup.build_app
    monkeypatch.setattr(warmup, "build_app", lambda config=None: real(galaxy.config))
    real(galaxy.config)                 # a web process: the app installs the in-process transport the node cache reads by

    class Rules:
        prefetch_per_visit, prefetch_per_minute, prefetch_max_queued = 20, 100, 8
    monkeypatch.setattr(tileprefetch, "get_settings", lambda: types.SimpleNamespace(tile_cache=Rules))
    ran = []
    monkeypatch.setattr(tileprefetch.lightjobs, "ask_supervisor", lambda *args, **kwargs: ran.append(args) or None)      # the jobs wait until `_run_queued`
    token = uuid.uuid4().hex[:12]           # this test's own claims and minute counters on the shared Redis
    monkeypatch.setattr(tileprefetch, "CLAIM_KEY", f"planetgen-test:{token}:claim:")
    monkeypatch.setattr(tileprefetch, "MINUTE_KEY", f"planetgen-test:{token}:minute:")
    Rules.module, Rules.ran, Rules.db = tileprefetch, ran, galaxy.config.database

    def schedule(keys):
        with real(galaxy.config).test_request_context("/"):
            return tileprefetch.schedule(galaxy.config.database, keys)
    Rules.schedule = staticmethod(schedule)
    connection = redisqueue.connect()
    connection.delete(lightjobs.pending_key())         # the nodes the earlier tests of the run queued are not this test's to count
    yield Rules
    connection.delete(lightjobs.pending_key())
    client = redisclient.client(decode_responses=True)
    for key in client.scan_iter(f"planetgen-test:{token}:*"):
        client.delete(key)


def _run_queued(prefetch):
    inline_queue.run_light_jobs(redisqueue.connect())


def test_a_visit_queues_the_nodes_around_it_and_they_are_then_stored(galaxy, prefetch):
    with warmup.build_app().test_request_context("/"):
        tilecache.fetch_nodes(prefetch.db, [ASKED])          # the visit: the map asked for this node
    queued = prefetch.schedule([ASKED])
    assert queued == 20 and prefetch.ran, "the supervisor was asked for"
    _run_queued(prefetch)
    around = list(prefetch.module.candidates([ASKED]))[:20]
    with warmup.build_app().test_request_context("/"):
        stored = tilecache.fetch_nodes(prefetch.db, around)
    assert stored["cached"] == 20, "a visitor asking for them next is served from the disk"


def test_a_visit_to_a_built_area_queues_nothing_and_a_second_visitor_causes_no_build(galaxy, prefetch):
    assert prefetch.schedule([ASKED]) == 20
    assert prefetch.schedule([ASKED]) == 0, "the same area is claimed already"
    _run_queued(prefetch)
    assert prefetch.schedule([ASKED]) == 20, "the next 20 of the area's 60 nodes, not the 20 built"
    _run_queued(prefetch)
    assert prefetch.schedule([ASKED]) == 20
    _run_queued(prefetch)
    every = list(prefetch.module.candidates([ASKED]))
    with warmup.build_app().test_request_context("/"):
        assert tilecache.fetch_nodes(prefetch.db, every)["cached"] == len(every) == 60
    assert prefetch.schedule([ASKED]) == 0, "built: nothing left to queue"


def test_the_background_build_keeps_to_its_limits(galaxy, prefetch):
    prefetch.prefetch_per_visit, prefetch.prefetch_per_minute = 50, 30
    assert prefetch.schedule([ASKED]) == 30, "the minute's cap trims the visit"
    assert prefetch.schedule(["243.1.1.1"]) == 0, "and the minute is spent"
    prefetch.prefetch_per_visit = 0
    assert prefetch.schedule(["81.3.4.15"]) == 0, "off"


def test_the_background_build_waits_while_the_cache_is_full_or_the_queue_busy(galaxy, prefetch):
    root = tilecache.cache_dir()
    prefetch.module.mark_full(root)
    assert prefetch.module.is_full(root) and prefetch.schedule([ASKED]) == 0
    import os
    os.unlink(os.path.join(root, prefetch.module.FULL_FILE))
    prefetch.prefetch_max_queued = 1
    assert prefetch.schedule([ASKED]) == 20      # one job per 16 nodes: two wait now
    assert prefetch.schedule(["243.1.1.1"]) == 0, "its jobs are waiting"


def test_an_answered_request_for_nodes_queues_the_nodes_around_it(galaxy, prefetch, monkeypatch):
    asked = []
    monkeypatch.setattr(prefetch.module, "schedule", lambda db, keys: asked.append((db, list(keys))) or 0)
    response = _web_worker(galaxy.config).get(f"/galaxy/nodes?keys={ASKED},243.1.1.1")
    assert response.status_code == 200
    response.close()
    assert asked == [(galaxy.config.database, [ASKED, "243.1.1.1"])]


def test_a_change_builds_the_stored_nodes_it_touched_again_at_once(galaxy, prefetch, monkeypatch):
    """PERF.133: the nodes a change deleted are queued for a rebuild, so the next visit finds them built."""
    placed = _place_addressed(galaxy.config, "Placed", (5.0, 1.0, 2.0))
    keys = warmup.deep_nodes_to_warm(None, 81)[:60]
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    app = warmup.build_app()
    with app.test_request_context("/"):
        tilecache.fetch_nodes(prefetch.db, keys)
    assert tilecache.take_rebuilds(prefetch.db) == (None, []), "nothing changed, nothing is owed"
    time.sleep(0.01)
    _rename_sector(galaxy, placed)
    with app.test_request_context("/"):
        tilecache.fetch_nodes(prefetch.db, keys[:1])             # the request that notices the change
    generation, owed = tilecache.take_rebuilds(prefetch.db)
    assert generation and owed and set(owed) <= set(keys), "every stored node that held the sector"
    assert tilecache.take_rebuilds(prefetch.db) == (None, []), "owed once"
    with app.test_request_context("/"):
        assert prefetch.module.rebuild(prefetch.db, generation, owed) == len(owed)
        assert prefetch.module.rebuild(prefetch.db, generation, owed) == 0, "a node already queued is not queued twice"
    _run_queued(prefetch)
    with app.test_request_context("/"):
        assert tilecache.fetch_nodes(prefetch.db, owed)["cached"] == len(owed)


def test_the_rebuild_of_a_change_is_off_with_the_prefetch_and_during_an_update(galaxy, prefetch, monkeypatch):
    keys = [ASKED, "243.1.1.1"]
    with warmup.build_app().test_request_context("/"):
        generation = tilecache.current_stamp(prefetch.db, tilecache.cache_dir())["generation"]
        monkeypatch.setattr(prefetch, "prefetch_per_minute", 0)
        assert prefetch.module.rebuild(prefetch.db, generation, keys) == 0
        monkeypatch.setattr(prefetch, "prefetch_per_minute", 100)
        monkeypatch.setattr(prefetch.module.updateguard, "is_updating", lambda: True)
        assert prefetch.module.rebuild(prefetch.db, generation, keys) == 0


def test_an_answered_request_builds_what_a_change_touched_again(galaxy, prefetch, monkeypatch):
    rebuilt = []
    monkeypatch.setattr(prefetch.module, "schedule", lambda db, keys: 0)
    monkeypatch.setattr(prefetch.module, "rebuild", lambda db, generation, keys: rebuilt.append((db, generation, keys)))
    tilecache._owe_rebuild(galaxy.config.database, "00000000000000aa", [ASKED, "243.1.1.1"])
    response = _web_worker(galaxy.config).get(f"/galaxy/nodes?keys={ASKED}")
    response.close()
    assert rebuilt == [(galaxy.config.database, "00000000000000aa", [ASKED, "243.1.1.1"])]


def test_prune_marks_the_cache_full_for_the_background_build(tmp_path, monkeypatch):
    from planetgen.web.lib import tileprefetch
    for name in ("t1.bin", "t2.bin"):
        (tmp_path / name).write_bytes(b"x" * 100)
        (tmp_path / name).chmod(0o600)     # a node a visit asked for (PERF.233: those built ahead are not counted)
    tilecache.prune(str(tmp_path), max_bytes=500)
    assert not tileprefetch.is_full(str(tmp_path))
    tilecache.prune(str(tmp_path), max_bytes=100)
    assert tileprefetch.is_full(str(tmp_path))


WARM_DATABASE = dbpool.owned_name("planetgen_test_warm_")
"""str: The database the warm-up tests of this process work in. One name for the whole server ("x") was shared by every xdist worker: the first worker to finish the module dropped it under the others, which then
failed with "Unknown database 'x'" (TEST.884). `dbpool.owned_name` is this process's own, and `dbpool.drop_abandoned` sweeps it if the process is killed."""


def _args(*argv):
    parser, _parsers = generate_cli.build_parser()
    args = parser.parse_args(["warm", *argv])
    args.database = WARM_DATABASE
    return args


def test_the_list_is_every_family_in_order_and_then_the_command_that_opens_the_site():
    steps = wrapper.steps_for("warm", _args())
    assert [step.kind for step in steps] == [f"warm-{family}" for family in warmup.FAMILIES] + [commands.END_MAP_REBUILD]
    assert [step.key for step in steps][:-1] == list(warmup.FAMILIES)
    assert all(step.params == {"database": WARM_DATABASE, "cap": None} for step in steps[:-1])
    assert steps == wrapper.steps_for("warm", _args()), "the same arguments give the same list"


def test_a_part_of_the_families_is_in_the_order_of_the_families_and_does_not_open_the_site():
    steps = wrapper.steps_for("warm", _args("search", "lists", "--cap", "7"))
    assert [step.kind for step in steps] == ["warm-lists", "warm-search"]
    assert all(step.params == {"database": WARM_DATABASE, "cap": 7} for step in steps)
    with pytest.raises(ValueError, match="no such cache family or phase 'nonsense'"):
        wrapper.steps_for("warm", _args("nonsense"))


# --- `planetgen warm` ------------------------------------------------------------------------------


@pytest.fixture
def state_file(tmp_path, monkeypatch):
    path = tmp_path / "maintenance.json"
    monkeypatch.setenv(maintenance.FILE_ENV, str(path))
    return path


@pytest.fixture(scope="module", autouse=False)
def named_x():
    """A unit takes its attempt in the galaxy (OPS.219, `attempts.begin`), so the database of the warm-up tests (`WARM_DATABASE`) is a real one with the schema, empty (TEST.771)."""
    server = conftest._test_server_kwargs()
    with pymysql.connect(**server) as admin:
        admin.cursor().execute(f"CREATE DATABASE IF NOT EXISTS `{WARM_DATABASE}`")
    store.get_connection(store.MySQLConfig(database=WARM_DATABASE, **server)).close()
    yield
    dbpool.drop_database(server, WARM_DATABASE)


@pytest.fixture
def script(monkeypatch, redis_server, named_x):
    """`planetgen warm` with the site's database named and the families that succeed or fail as told."""
    class Plan:
        failing = {}
        ran = []
        owners = []

    def warm_family(db, family, cap=None, app=None, config=None, window=None, report=None):
        conn = redisqueue.connect(redis_server)
        Plan.owners.append((runrecord.active_run(conn), runrecord.active_run(conn, runrecord.MAINTENANCE)))
        Plan.ran.append((family, cap, db))
        if family in Plan.failing:
            raise warmup.WarmupFailed(Plan.failing[family])
        return {"family": family, "warmed": 3, "cached": 3, "built": 0, "left_out": 0, "seconds": 0.1,
                "line": f"{family}: 3 pages warmed (0 answers built, 3 already cached, 0 left out by the cap) in 0.1 s"}

    monkeypatch.setattr(warm_cli, "_site_database", lambda: WARM_DATABASE)
    # OPS.114: a warm-up of a database with no galaxy says so and warms nothing; the database is only a name here, so the run goes as if it held one.
    monkeypatch.setattr(warm_cli, "galaxy_is_empty", lambda _database: False)
    monkeypatch.setattr(warmup, "warm_family", warm_family)
    # The node commands are many units on a real galaxy; here, like the other families, each is one unit that is faked.
    monkeypatch.setattr(warmup, "expand_warm_galaxy_nodes", lambda params: commands.Expansion(
        [({"database": params["database"], "cap": params.get("cap")}, 1.0)], {}))
    monkeypatch.setattr(warmup, "pieces_warm_galaxy_nodes", lambda args, cursor: [{}][cursor:])
    monkeypatch.setattr(warmup, "do_warm_galaxy_nodes", lambda args, piece, ctx: warmup._warm_unit("galaxy-nodes", args))
    monkeypatch.setattr(warmup, "gather_warm_galaxy_nodes", warmup.gather_first)
    monkeypatch.setattr(warmup, "expand_warm_galaxy_deep_nodes", lambda params: commands.Expansion(
        [({"database": params["database"], "cap": params.get("cap")}, 1.0)], {}))
    monkeypatch.setattr(warmup, "pieces_warm_galaxy_deep_nodes", lambda args, cursor: [{}][cursor:])
    monkeypatch.setattr(warmup, "do_warm_galaxy_deep_nodes", lambda args, piece, ctx: warmup._warm_unit("galaxy-deep-nodes", args))
    monkeypatch.setattr(warmup, "gather_warm_galaxy_deep_nodes", warmup.gather_first)
    # The object families are slices of a listing the site answers; here, like the node ones, each is one faked unit.
    for family in ("sectors", "systems", "phenomena"):
        monkeypatch.setattr(warmup, f"expand_warm_{family}", lambda params: commands.Expansion(
            [({"database": params["database"], "cap": params.get("cap")}, 1.0)], {}))
    # The object index is built on the database itself, not through the site; here it is one more faked family.
    monkeypatch.setattr(warmup, "pieces_warm_object_index", lambda args, cursor: [{}][cursor:])
    monkeypatch.setattr(warmup, "do_warm_object_index", lambda args, piece, ctx: warmup._warm_unit("object-index", args))
    monkeypatch.setattr(warmup, "gather_warm_object_index", warmup.gather_first)
    # The cluster field is made from the database's own rows (PERF.225); here it is one more faked family.
    from planetgen.galaxy import field_job
    monkeypatch.setattr(field_job, "expand_field", lambda params: commands.Expansion(
        [({"database": params["database"], "cap": params.get("cap")}, 1.0)], {}))
    monkeypatch.setattr(field_job, "pieces_field", lambda args, cursor: [{}][cursor:])
    monkeypatch.setattr(field_job, "do_field", lambda args, piece, ctx: warmup._warm_unit("cluster-field", args))
    monkeypatch.setattr(field_job, "gather_field", warmup.gather_first)
    Plan.ran, Plan.failing, Plan.owners = [], {}, []
    return Plan


def test_the_script_prints_one_line_per_family(script, capsys):
    warm_cli.run_warm(_args())
    out = capsys.readouterr().out
    assert [family for family, _cap, _db in script.ran] == list(warmup.FAMILIES)
    assert {db for _family, _cap, db in script.ran} == {WARM_DATABASE}
    for family in warmup.FAMILIES:
        assert f"{family}: 3 pages warmed" in out
    assert "Maintenance mode was not the map rebuild's" in out and f"Cache warm-up done: {len(warmup.FAMILIES)} families." in out


def test_a_failing_command_stops_the_list_exits_non_zero_and_is_named(script, caplog):
    script.failing = {"systems": "2 of 9 pages did not answer"}
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args())
    assert exit_info.value.code == 1
    err = caplog.text
    assert "The cache warm-up stopped: unit 0 of stage Warm systems: every system page failed: WarmupFailed: 2 of 9 pages did not answer" in err
    assert [family for family, _cap, _db in script.ran] == ["cluster-field", "object-index", "galaxy-map", "lists",
                                                            "galaxy-nodes", "galaxy-deep-nodes", "sectors", "systems"], \
        "the wrapper's list stops at the failing command"


def test_the_families_and_the_cap_are_passed_on(script):
    warm_cli.run_warm(_args("sectors", "lists", "--cap", "7"))
    assert [(family, cap) for family, cap, _db in script.ran] == [("lists", 7), ("sectors", 7)]


def test_an_unknown_family_is_an_error_before_anything_runs(script):
    with pytest.raises(SystemExit, match="no such cache family or phase 'nonsense'"):
        warm_cli.run_warm(_args("nonsense"))
    assert script.ran == []


def test_a_part_of_the_warm_up_does_not_reopen_the_site(script, state_file, capsys):
    maintenance.turn_on(by="migration", cause=maintenance.SECTOR_SWITCH)
    warm_cli.run_warm(_args("lists"))
    assert maintenance.is_on()
    warm_cli.run_warm(_args())
    assert not maintenance.is_on()
    assert "Maintenance mode is off: the Galaxy Map is rebuilt." in capsys.readouterr().out


def test_a_failed_warm_up_leaves_the_site_closed(script, state_file, capsys):
    maintenance.turn_on(by="migration", cause=maintenance.SECTOR_SWITCH)
    script.failing = {"search": "x"}
    with pytest.raises(SystemExit):
        warm_cli.run_warm(_args())
    assert maintenance.is_on()


def test_the_warm_up_is_a_maintenance_run_that_leaves_the_machine_free(script, redis_server):
    conn = redisqueue.connect(redis_server)
    generating = runrecord.start_run(conn, "A generation run", [runrecord.Stage("a", "A")])
    warm_cli.run_warm(_args("lists"))
    assert script.owners == [(generating, script.owners[0][1])] and script.owners[0][1] is not None, \
        "the generation run keeps the machine and the warm-up has a place of its own"
    [warm_id] = [run_id for run_id in runrecord.recent_runs(conn) if run_id != generating]
    run = runrecord.read_run(conn, warm_id)
    assert run["kind"] == runrecord.MAINTENANCE and run["state"] == "done"
    assert runrecord.active_run(conn) == generating and runrecord.active_run(conn, runrecord.MAINTENANCE) is None
    from planetgen.web.lib import galaxystatus
    assert galaxystatus.compute(conn, WARM_DATABASE)["active"] is True, "the banner is the generation run's"
    runrecord.finish_run(conn, generating)
    assert galaxystatus.compute(conn, WARM_DATABASE)["active"] is False


def test_a_second_warm_up_while_one_runs_is_refused(script, redis_server, caplog):
    conn = redisqueue.connect(redis_server)
    runrecord.start_run(conn, "A warm-up", [runrecord.Stage("a", "A")], kind=runrecord.MAINTENANCE)
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args("lists"))
    assert exit_info.value.code == 1 and "is running" in caplog.text
    assert script.ran == []


def test_no_redis_is_an_error_not_a_silent_skip(script, monkeypatch, caplog):
    monkeypatch.setattr(redisqueue, "redis_url", lambda: "redis://127.0.0.1:1/0")
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args("lists"))
    assert exit_info.value.code == 1
    assert "no Redis server answers" in caplog.text and script.ran == []


def test_the_script_waits_for_an_update_and_gives_up_after_the_wait(monkeypatch):
    states = iter([True, True, False])
    monkeypatch.setattr(warm_cli.updateguard, "is_updating", lambda: next(states))
    monkeypatch.setattr(warm_cli.time, "sleep", lambda seconds: None)
    warm_cli._wait_for_update()
    monkeypatch.setattr(warm_cli.updateguard, "is_updating", lambda: True)
    monkeypatch.setattr(warm_cli, "UPDATE_WAIT_SECONDS", -1)
    with pytest.raises(warm_cli.Failed, match="still running"):
        warm_cli._wait_for_update()


def _holder(redis_server, title=None, argv=None, who=None):
    """A maintenance run that holds the machine, followed by another process that is alive."""
    conn = redisqueue.connect(redis_server)
    run_id = runrecord.start_run(conn, title or warm_cli.RUN_TITLE, [runrecord.Stage("lists", "Lists", units=1)],
                                 kind=runrecord.MAINTENANCE, argv=argv, who=who)
    conn.hset(runrecord.run_key(run_id), "owner", "elsewhere:1")
    return conn, run_id


def test_the_kind_of_a_warm_up_comes_from_its_reason_and_what_started_it():
    assert warm_log.origin("positions, epoch", {}) == warm_log.AUTOMATIC
    assert warm_log.origin(None, {warm_log.STARTED_BY_ENV: "update.sh, part 2 of 2, the full warm-up"}) == warm_log.UPDATE
    assert warm_log.origin("positions", {warm_log.STARTED_BY_ENV: "update.sh, part 2 of 2"}) == warm_log.AUTOMATIC, \
        "a warm-up a stage of the update started because it changed data is the change's, not the update's"
    assert warm_log.origin(None, {}) == warm_log.HAND


def test_a_warm_up_by_hand_does_not_start_while_another_run_holds_the_machine(script, redis_server):
    conn, first = _holder(redis_server)
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args("lists"))
    assert exit_info.value.code == 1 and script.ran == []
    assert runrecord.read_run(conn, first)["state"] == "running", "the run it found is left alone"
    runrecord.finish_run(conn, first, "done")


def test_a_warm_up_by_hand_says_which_run_holds_the_machine(script, redis_server, caplog):
    conn, first = _holder(redis_server)
    with pytest.raises(warm_cli.Failed) as failed:
        warm_cli._settle_with_other_runs(warm_log.HAND)
    assert f"run {first} is running" in str(failed.value) and "planetgen warm --follow" in str(failed.value)
    runrecord.finish_run(conn, first, "done")


def test_the_warm_up_a_change_started_waits_for_the_one_that_holds_the_machine_and_then_runs(script, redis_server, monkeypatch, capsys):
    """The epoch's warm-up and the update's part 2 used to collide: the second failed at once with 'run ... is running'. A change's warm-up
    never starts while another runs; it waits for it to end, then goes on."""
    conn, first = _holder(redis_server)
    monkeypatch.setattr(warm_cli, "OTHER_WARM_POLL_SECONDS", 0.05)
    threading.Timer(0.4, runrecord.finish_run, args=(conn, first, "done")).start()
    warm_cli._warm_once(_args("lists"), reason="positions")
    out = capsys.readouterr().out
    assert f"run {first} is running" in out and "waiting for it to end" in out
    assert [family for family, _cap, _db in script.ran] == ["lists"], "it ran once the first had ended"


def test_the_warm_up_a_change_started_gives_up_waiting_after_the_wait(script, redis_server, monkeypatch):
    conn, first = _holder(redis_server)
    monkeypatch.setattr(warm_cli, "OTHER_WARM_POLL_SECONDS", 0.01)
    monkeypatch.setattr(warm_cli, "OTHER_WARM_WAIT_SECONDS", 0.05)
    with pytest.raises(warm_cli.Failed, match="still after"):
        warm_cli._warm_once(_args("lists"), reason="epoch")
    assert script.ran == []
    runrecord.finish_run(conn, first, "done")


@pytest.mark.parametrize("title, argv, who", [
    ("Cache warm-up", ["warm", "--on-change", "x"], "the epoch's warm-up"),
    ("Cache warm-up", ["warm", "--on-change", "x"], "the maintenance warm-up after the orbital update"),
    ("Cache warm-up", ["warm", "lists"], "a warm-up started by hand"),
])
def test_the_update_warm_up_cancels_any_other_warm_up_and_runs(script, redis_server, monkeypatch, capsys, title, argv, who):
    conn, first = _holder(redis_server, title=title, argv=argv, who=who)
    monkeypatch.setenv(warm_log.STARTED_BY_ENV, "update.sh, part 2 of 2, the full warm-up")
    warm_cli.run_warm(_args("lists"))
    run = runrecord.read_run(conn, first)
    assert run["state"] == "canceled" and run["error"] == f"canceled by {warm_cli.SUPERSEDED_BY}", "the normal cancel path"
    assert "has priority over every other warm-up" in capsys.readouterr().out
    assert [family for family, _cap, _db in script.ran] == ["lists"], "the update's own run went on"
    assert runrecord.active_run(conn, runrecord.MAINTENANCE) is None


def test_the_update_warm_up_waits_for_a_maintenance_run_that_is_no_warm_up(script, redis_server, monkeypatch):
    conn, first = _holder(redis_server, title="Rebuild the object index")
    monkeypatch.setenv(warm_log.STARTED_BY_ENV, "update.sh, part 2 of 2")
    monkeypatch.setattr(warm_cli, "OTHER_WARM_POLL_SECONDS", 0.05)
    threading.Timer(0.3, runrecord.finish_run, args=(conn, first, "done")).start()
    warm_cli.run_warm(_args("lists"))
    assert runrecord.read_run(conn, first)["state"] == "done", "it was not canceled"
    assert [family for family, _cap, _db in script.ran] == ["lists"]


def test_the_update_warm_up_waits_for_the_jobs_of_the_one_it_canceled_to_stop(script, redis_server, monkeypatch):
    conn, first = _holder(redis_server)
    from planetgen.queue import controls
    still = [1, 1, 0]
    monkeypatch.setattr(controls, "running_jobs", lambda _conn, _run: still.pop(0) if still else 0)
    slept = []
    warm_cli._cancel_other_warm_up(conn, first, sleep=slept.append, clock=time.monotonic)
    assert len(slept) == 2 and runrecord.read_run(conn, first)["state"] == "canceled"


def test_the_update_warm_up_goes_on_when_the_canceled_units_do_not_stop(script, redis_server, monkeypatch, caplog):
    conn, first = _holder(redis_server)
    from planetgen.queue import controls
    monkeypatch.setattr(controls, "running_jobs", lambda _conn, _run: 1)
    now = [0.0]

    def sleep(seconds):
        now[0] += seconds * 50
    warm_cli._cancel_other_warm_up(conn, first, sleep=sleep, clock=lambda: now[0])       # returns instead of waiting for ever
    assert runrecord.read_run(conn, first)["state"] == "canceled"


def test_the_update_warm_up_cancels_what_took_the_machine_between_the_look_and_the_start(script, redis_server, monkeypatch):
    conn = redisqueue.connect(redis_server)
    calls = []
    real = wrapper.run

    def run(*args, **kwargs):
        if not calls:
            calls.append("busy")
            holder = _holder(redis_server)[1]
            calls.append(holder)
            raise runrecord.Busy(f"run {holder} is running")
        return real(*args, **kwargs)

    monkeypatch.setattr(wrapper, "run", run)
    monkeypatch.setenv(warm_log.STARTED_BY_ENV, "update.sh, part 2 of 2")
    warm_cli.run_warm(_args("lists"))
    assert runrecord.read_run(conn, calls[1])["state"] == "canceled"
    assert [family for family, _cap, _db in script.ran] == ["lists"]


def test_a_warm_up_by_hand_that_meets_a_busy_machine_at_the_start_fails_as_before(script, redis_server, monkeypatch):
    def run(*_args, **_kwargs):
        raise runrecord.Busy("run 1 is running")
    monkeypatch.setattr(wrapper, "run", run)
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args("lists"))
    assert exit_info.value.code == 1


def test_a_warm_up_the_update_canceled_ends_quietly_and_leaves_the_phase_record_to_the_update(script, redis_server, monkeypatch, capsys):
    """It is the update's doing, not a failure: no error line, and nothing it writes while it winds down lands in the record of the run that
    came after it."""
    def run(*_args, **_kwargs):
        raise units.RunStopped(f"canceled by {warm_cli.SUPERSEDED_BY}")
    monkeypatch.setattr(wrapper, "run", run)
    with pytest.raises(warm_cli.Superseded):
        warm_cli._warm_once(_args("lists"), reason="positions")
    monkeypatch.setattr(warm_cli, "_warm_once", lambda args, reason=None: (_ for _ in ()).throw(warm_cli.Superseded("x")))
    args = _args("--on-change", WARM_DATABASE)
    monkeypatch.setattr(warm_cli.warmstart, "drain", lambda database, runner, **kw: runner(["positions"]))
    warm_cli._warm_on_change(args)                  # returns: no SystemExit, no error
    assert "has priority over every other warm-up" in capsys.readouterr().out


def test_a_warm_up_by_hand_that_the_update_canceled_says_so_and_exits_1(script, monkeypatch, capsys):
    monkeypatch.setattr(warm_cli, "_warm_once", lambda args, reason=None: (_ for _ in ()).throw(warm_cli.Superseded("x")))
    with pytest.raises(SystemExit) as exit_info:
        warm_cli.run_warm(_args("lists"))
    assert exit_info.value.code == 1 and "canceled by the update's cache warm-up" in capsys.readouterr().out


def test_the_warm_up_the_update_runs_does_not_wait_for_the_update(monkeypatch):
    """update.sh runs `planetgen warm` itself, before the reload: waiting for the update it belongs to would never end."""
    monkeypatch.setattr(warm_cli.updateguard, "is_updating", lambda: True)
    monkeypatch.setattr(warm_cli.updateguard, "inside_update", lambda: True)
    monkeypatch.setattr(warm_cli, "UPDATE_WAIT_SECONDS", -1)
    warm_cli._wait_for_update()


def test_a_log_gets_a_family_s_own_line_and_no_bar_line_after_it():
    """OPS.99: the ASCII bar line after every family is gone; a family of one unit leaves the line it made, a log's progress is by time."""
    lines = []
    progress = warm_progress.WarmProgress(["lists", "search"], lines.append, show=True, expected={"lists": 1.0, "search": 1.0})
    progress.plan(0, {"units": 1, "cost": 1.0})
    progress.result({"line": "lists: 20 pages warmed"})
    progress.plan(1, {"units": 1, "cost": 1.0})
    progress.result({"line": "search: warmed"})
    assert lines == ["lists: 20 pages warmed", "search: warmed"]


def test_follow_says_so_when_no_warm_up_is_running(script, capsys):
    warm_cli.run_warm(_args("--follow"))
    assert "No cache warm-up is running." in capsys.readouterr().out
    assert script.ran == [], "following starts nothing"


def test_follow_draws_the_warm_up_that_another_process_runs_and_starts_nothing(script, redis_server, capsys, monkeypatch):
    """PERF.235: `planetgen warm --follow` in a second session watches a running warm-up from its run record to its end."""
    import threading
    release = threading.Event()
    real = warmup.warm_family

    def held(db, family, cap=None, app=None, config=None, window=None, report=None):
        release.wait(600)       # TEST.846: held until the follower is watching (the helper sets it); a failure sets it in `finally`
        return real(db, family, cap=cap, app=app, config=config)

    errors, seen = [], {}
    # TEST.846: the real event the release waits on: the follower has found the run and is watching it (not a half second after its thread
    # started, which a loaded machine's slow start of a second warm-up run overran, and the held family let go before anyone watched).
    attached = threading.Event()
    real_follow = warm_cli.wrapper.follow

    def watching(*args, **kwargs):
        attached.set()
        return real_follow(*args, **kwargs)

    monkeypatch.setattr(warm_cli.wrapper, "follow", watching)

    def follower():
        try:
            warm_cli.run_warm(_args("--follow"))
        except BaseException as exc:    # noqa: BLE001 -- reported below
            errors.append(exc)

    def watch_then_release():
        conn = redisqueue.connect(redis_server)
        deadline = time.monotonic() + 30
        # TEST.846: until the run is the warm-up's, with its steps written (a follower that comes between the run's start and its title or its
        # steps finds "No cache warm-up is running" and ends at once: the race a loaded machine showed).
        def warm_run_is_written():
            run_id = runrecord.active_run(conn, runrecord.MAINTENANCE)
            run = runrecord.read_run(conn, run_id) if run_id else None
            return bool(run) and run.get("title") == warm_cli.RUN_TITLE and bool(runrecord.read_steps(conn, run_id))

        while not warm_run_is_written() and time.monotonic() < deadline:
            time.sleep(0.05)
        watcher = threading.Thread(target=follower)
        watcher.start()
        attached.wait(120)
        seen["waiting"] = attached.is_set() and watcher.is_alive()        # the follower waits for the held family
        release.set()
        watcher.join(60)
        seen["ended"] = not watcher.is_alive()

    script_family = warmup.warm_family
    warmup.warm_family = held
    helper = threading.Thread(target=watch_then_release)
    try:
        helper.start()
        warm_cli._warm_once(_args("lists"))         # the starter: the main thread, which owns the signals
        helper.join(90)
    finally:
        release.set()
        warmup.warm_family = script_family
    assert not errors and seen == {"waiting": True, "ended": True}
    out = capsys.readouterr().out
    assert out.count("lists: 3 pages warmed") >= 2, "the starter and the follower both print the family's line"
    assert "Following the cache warm-up" in out and "Cache warm-up done." in out
    assert [family for family, _cap, _db in script.ran] == ["lists"], "the follower warmed nothing itself"


def test_follow_replays_a_finished_run_from_its_record(script, redis_server):
    warm_cli.run_warm(_args("lists"))
    conn = redisqueue.connect(redis_server)
    run_id = runrecord.recent_runs(conn, 1)[0]
    planned, results = [], []
    steps = wrapper.follow(run_id, lambda index, plan: planned.append(index),
                           lambda index, unit, result: results.append((index, result["family"])))
    assert [step.key for step in steps] == ["lists"] and planned == [0] and results == [(0, "lists")]


def test_a_sigterm_ends_the_run_as_canceled_not_stranded(script, redis_server, monkeypatch):
    """SIGTERM (the update guard's cancel, update.sh's timeout) reaches the starter as Ctrl+C does, and the run ends
    as canceled in Redis, freeing its place; the command ends with one line and a status, not a traceback (OPS.95)."""
    import os
    import signal
    original = signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGHUP)
    warm_cli._stop_on_signals()
    try:
        with pytest.raises(KeyboardInterrupt):
            os.kill(os.getpid(), signal.SIGTERM)
    finally:
        signal.signal(signal.SIGTERM, original[0])
        signal.signal(signal.SIGHUP, original[1])

    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(units, "follow_stage", interrupted)
    with pytest.raises(SystemExit) as stopped:
        warm_cli.run_warm(_args("lists"))
    assert stopped.value.code == 130
    conn = redisqueue.connect(redis_server)
    assert runrecord.read_run(conn, runrecord.recent_runs(conn)[0])["state"] == "canceled"
    assert runrecord.active_run(conn, runrecord.MAINTENANCE) is None


# --- The Galaxy Map's sector-block nodes (MAP.260) --------------------------------------------------


def _make_block_rows(config):
    """The block aggregates of the seeded galaxy: a few pre-placed stars (the seeded sectors have no grid address, so
    the stored light of the stars is what makes blocks), the totals `generate` makes after a run."""
    from planetgen.db import block_lights, block_stats
    from tests.test_galaxy_nodes import _bright_row
    conn = store.get_connection(config)
    try:
        store.insert_bright_stars(conn, [_bright_row(position, 1e4) for position in
                                         ((900.0, 20.0, 5.0), (-700.0, 300.0, 40.0), (10.0, 10.0, 1.0))])
        block_stats.rebuild(conn)
        block_lights.rebuild(conn)
        conn.commit()
    finally:
        conn.close()


def _run_node_units(galaxy):
    expansion = commands.expand_function("warm-galaxy-nodes")({"database": galaxy.config.database, "cap": None})
    return expansion, [commands.run_alone("warm-galaxy-nodes", args) for args, _cost in expansion.units]


def test_the_nodes_to_warm_are_the_populated_blocks_from_the_top_down_and_a_second_run_builds_none(
        galaxy, node_levels, monkeypatch):
    from planetgen.db import nodes
    from planetgen.galaxy.drill import parse_node_key
    _make_block_rows(galaxy.config)
    conn = store.get_connection(galaxy.config)
    try:
        keys = nodes.populated_node_keys(conn, warmup.NODE_WARM_FLOOR)
    finally:
        conn.close()
    assert keys, "the seeded sector's blocks are stored"
    levels = [parse_node_key(key).m for key in keys]
    assert levels == sorted(levels, reverse=True) and min(levels) >= warmup.NODE_WARM_FLOOR
    assert len(keys) == len(set(keys))
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    expansion, first = _run_node_units(galaxy)
    assert expansion.units and expansion.plan["nodes"] == len(keys)
    assert sum(result["warmed"] for result in first) == len(keys)
    assert sum(result["built"] for result in first) == len(keys) and all(result["left_out"] == 0 for result in first)
    _expansion, again = _run_node_units(galaxy)
    assert sum(result["built"] for result in again) == 0
    assert sum(result["cached"] for result in again) == len(keys)
    assert "already stored" in again[0]["line"]


def test_a_full_cache_leaves_the_nodes_out_and_says_so(galaxy, node_levels, monkeypatch):
    _make_block_rows(galaxy.config)
    monkeypatch.setattr(tilecache, "cache_is_full", lambda *args, **kwargs: True)
    _expansion, results = _run_node_units(galaxy)
    assert sum(result["warmed"] for result in results) == 0
    assert sum(result["left_out"] for result in results) > 0 and "left out" in results[0]["line"]


def test_the_nodes_family_warms_inline_and_belongs_to_the_built_levels_phase(galaxy, node_levels):
    _make_block_rows(galaxy.config)
    assert warmup.phase_of("galaxy-nodes") == "built-levels"
    result = warmup.warm_family(galaxy.config.database, "galaxy-nodes", config=galaxy.config)
    assert result["warmed"] > 0 and result["noun"] == "nodes"


def test_the_nodes_after_a_visit_are_its_children_then_its_parent_and_the_parents_children():
    from planetgen.galaxy.drill import drill_children, drill_parent, format_drill_key, parse_node_key
    from planetgen.web.lib import tileprefetch
    asked = ["243.30.4.2", "243.31.4.2"]
    found = list(tileprefetch.candidates(asked))
    assert len(found) == len(set(found)) and not set(found) & set(asked)
    first = parse_node_key(asked[0])
    children = [format_drill_key(child) for _shell, group in drill_children(first) for child in group]
    assert found[:len(children)] == children, "the children of the first (nearest) node come first"
    parent = format_drill_key(drill_parent(first))
    assert parent in found
    assert list(tileprefetch.candidates(["not-a-key"])) == []
    sector = parse_node_key("3.30.4.2")
    assert all(parse_node_key(key).m in (1, 3, 9) for key in tileprefetch.candidates([format_drill_key(sector)]))




def _plan_and_place(galaxy, count):
    """A planned galaxy and `count` more sectors with a grid address (the sector page shows their Profile)."""
    import math
    from planetgen import tuning
    from planetgen.galaxy.density import build_galaxy_shape
    shape = build_galaxy_shape(disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
                               bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4)
    store.save_galaxy_shape(shape, edge_pc=float(tuning.DEFAULT_SECTOR_EDGE_PC), outer_shell_index=1500,
                            expected_system_count_at_density_1=600.0, config=galaxy.config, galaxy_seed=bytes(range(16)))
    edge_pc = ly_to_pc(DEFAULT_SECTOR_EDGE_LY)
    for number in range(count):
        center = (5.0 + 9.0 * number, 5.0, 5.0)
        _place_sector(galaxy.config, f"Addressed {number}", center, address=spherical.sector_address_at(center, edge_pc))


def test_the_warm_up_counts_the_profile_answers_of_addressed_sectors_as_cached_on_a_second_run(galaxy):
    """MAP.289: the Profile each sector page asks for (`/galaxy/profile`) is one more cached answer, so a second run
    over the same sectors builds none."""
    _plan_and_place(galaxy, 3)
    first = _warm(galaxy, "sectors")
    second = _warm(galaxy, "sectors")
    assert first["warmed"] == 5
    assert second["built"] == 0, second["line"]


def test_the_warm_up_a_change_started_does_not_run_during_generation(script, redis_server, monkeypatch, capsys):
    """Boss 11-08: warm-up requests failed while a generation run changed the data. A change's warm-up waits for the generation run to end."""
    conn = redisqueue.connect(redis_server)
    run_id = runrecord.start_run(conn, "Generate", [runrecord.Stage("lists", "Lists", units=1)], kind=runrecord.GENERATION)
    monkeypatch.setattr(warm_cli, "OTHER_WARM_POLL_SECONDS", 0.05)
    threading.Timer(0.4, runrecord.finish_run, args=(conn, run_id, "done")).start()
    warm_cli._warm_once(_args("lists"), reason="positions")
    out = capsys.readouterr().out
    assert "no warm-up runs during generation" in out
    assert runrecord.read_run(conn, run_id)["state"] == "done"
    assert [family for family, _cap, _db in script.ran] == ["lists"], "it ran only after the generation run had ended"


# --- PERF.257: the warm-up keeps its app per worker and opens a node stage with a stamp check ---------------------------


@pytest.fixture
def kept_apps(monkeypatch):
    """`warmup._KEPT` as it is in a process that kept no app, restored after."""
    monkeypatch.setattr(warmup, "_KEPT", {})
    return warmup._KEPT


def test_a_worker_builds_the_app_once_and_every_unit_after_it_uses_that_app(kept_apps, monkeypatch):
    built = []
    monkeypatch.setattr(warmup, "build_app", lambda config=None: built.append(config) or object())
    other = warmup.app_for()
    assert built == [None], "a process that kept no app builds one for the caller, as before"
    warmup.keep_app({"database": "x"})
    kept = warmup.app_for()
    assert built == [None, None] and warmup.app_for() is kept and warmup.app_for() is kept and kept is not other
    assert warmup.app_for(object()) is not kept and len(built) == 3, "an app for another database is its own"


@pytest.mark.parametrize("name", ["warm-galaxy-nodes", "warm-galaxy-deep-nodes", "warm-sectors", "warm-systems", "warm-phenomena"])
def test_every_warm_command_whose_units_visit_pages_keeps_the_app_in_the_worker(name):
    assert commands.spec(name).warm == ("planetgen.web.warmup", "keep_app")
    assert commands.warm_function(name) is warmup.keep_app


def test_an_unchanged_node_stage_opens_on_one_empty_unit_that_says_what_was_stored(galaxy, node_levels, monkeypatch):
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    first, results = _run_deep_units(galaxy)
    total = first.plan["nodes"]
    assert total > 0 and first.plan["stored"] == 0 and sum(result["built"] for result in results) == total
    again = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    assert again.plan["nodes"] == total and again.plan["stored"] == total
    assert len(again.units) == 1 and again.units[0][0]["keys"] == [] and again.units[0][0]["stored"] == total
    monkeypatch.setattr(warmup, "fetch_nodes", lambda *args, **kwargs: pytest.fail("a node was asked for"))
    monkeypatch.setattr(warmup, "build_app", lambda config=None: pytest.fail("the app was built for an unchanged stage"))
    result = commands.run_alone("warm-galaxy-deep-nodes", again.units[0][0])
    assert (result["warmed"], result["cached"], result["built"], result["left_out"]) == (total, total, 0, 0)
    assert f"{total} already stored" in result["line"]


def test_a_changed_node_is_cut_again_and_the_nodes_that_stand_are_counted_on_the_first_unit(galaxy, node_levels, monkeypatch):
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    monkeypatch.setattr(warmup, "NODE_CHUNK", 4)
    first, _results = _run_deep_units(galaxy)
    total = first.plan["nodes"]
    placed = _place_addressed(galaxy.config, "Placed", (5.0, 1.0, 2.0))
    time.sleep(0.01)
    _rename_sector(galaxy, placed)
    again = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    cut = [key for args, _cost in again.units for key in args["keys"]]
    stored = again.plan["stored"]
    assert cut and stored + len(cut) == total and 0 < stored, "only what the change touched is cut"
    assert again.units[0][0]["stored"] == stored and all("stored" not in args for args, _cost in again.units[1:])
    results = [commands.run_alone("warm-galaxy-deep-nodes", args) for args, _cost in again.units]
    assert sum(result["warmed"] for result in results) == total and sum(result["built"] for result in results) == len(cut)


def test_a_stamp_check_that_fails_cuts_every_node_as_before(galaxy, node_levels, monkeypatch):
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    _run_deep_units(galaxy)
    monkeypatch.setattr(tilecache, "stored_nodes", lambda db, keys: (_ for _ in ()).throw(OSError("no disk")))
    again = commands.expand_function("warm-galaxy-deep-nodes")({"database": galaxy.config.database, "cap": None})
    assert again.plan["stored"] == 0 and sum(len(args["keys"]) for args, _cost in again.units) == again.plan["nodes"]


def test_stored_nodes_names_the_nodes_the_current_generation_holds_and_nothing_with_the_cache_off(galaxy, node_levels, monkeypatch):
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    keys = warmup.deep_nodes_to_warm(None, 81)[:6]
    with warmup.build_app().test_request_context("/"):
        assert tilecache.stored_nodes(galaxy.config.database, keys) == set()
        tilecache.fetch_nodes(galaxy.config.database, keys[:4])
        assert tilecache.stored_nodes(galaxy.config.database, keys) == set(keys[:4])
    monkeypatch.setattr(tilecache, "cache_dir", lambda: None)
    assert tilecache.stored_nodes(galaxy.config.database, keys) == set()
