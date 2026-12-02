# tests/test_admin_stats.py

"""
Tests for the admin stats endpoints (`planetgen/api/admin.py`, backed by
`planetgen.db.stats`): `GET /api/admin/stats` and `GET
/api/admin/duplicate-names`. Needs a MySQL test server like every other
database-backed test (see `conftest.py`).
"""

import os

import pytest

from planetgen.db import stats as adminStats
from planetgen.web.app import create_app
from planetgen.api.config import Config
from planetgen.db import store
from planetgen.util import generator_epoch
from planetgen.admin import auth as adminAuth
from planetgen.generation.config import SystemConfig
from planetgen.names.uniqueness import strip_decoration
from planetgen.galaxy.sector import SpaceSector
from planetgen.generation.system import StarSystem


@pytest.fixture
def client(mysql_config):
    class TestConfig(Config):
        MYSQL_CONFIG = mysql_config
        WRITE_MYSQL_CONFIG = mysql_config
        CONTROL_MYSQL_CONFIG = mysql_config

    app = create_app(TestConfig)
    app.testing = True
    return app.test_client()


def _login(client, first_password, change_credentials=True):
    response = client.post("/api/auth/login", json={
        "username": adminAuth.DEFAULT_ADMIN_USERNAME, "password": first_password,
    })
    assert response.status_code == 200
    if change_credentials:
        response = client.post("/api/auth/change-credentials", json={
            "current_password": first_password,
            "new_username": "stats-admin",
            "new_password": "a-strong-test-password-123",
        })
        assert response.status_code == 200


@pytest.fixture
def admin_client(mysql_config, client):
    _username, first_password = adminAuth.bootstrap_control_schema(mysql_config)
    store.get_connection(mysql_config).close()
    _login(client, first_password)
    return client


def _insert_system(conn, name):
    cfg = SystemConfig()
    cfg.PLANETS = False
    cfg.BINARY_SYSTEM = False
    system = StarSystem(system_config=cfg)
    system.name = name
    with conn:
        return store.insert_star_system(conn, system, cfg)


@pytest.fixture
def colliding_names(mysql_config):
    """Two sectors named "Sol", two systems named "Terra", and a system
    named after a sector ("Mars"), so every registry has a row."""
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            store.insert_sector(conn, SpaceSector(name="Sol"))
        with conn:
            store.insert_sector(conn, SpaceSector(name="Sol"))
        with conn:
            mars_sector_id = store.insert_sector(conn, SpaceSector(name="Mars"))
        _insert_system(conn, "Terra")
        _insert_system(conn, "Terra")
        little_mars_id = _insert_system(conn, "Mars")
        _insert_system(conn, "Unique Vega")
    finally:
        conn.close()
    return {"mars_sector_id": mars_sector_id, "little_mars_id": little_mars_id}


def test_admin_endpoints_require_a_fresh_admin(mysql_config, client):
    assert client.get("/api/admin/stats").status_code == 401
    assert client.get("/api/admin/duplicate-names").status_code == 401

    _username, first_password = adminAuth.bootstrap_control_schema(mysql_config)
    _login(client, first_password, change_credentials=False)
    assert client.get("/api/admin/stats").status_code == 403
    assert client.get("/api/admin/duplicate-names").status_code == 403


def test_stats_reports_health_and_database_numbers(admin_client, colliding_names):
    response = admin_client.get("/api/admin/stats")
    assert response.status_code == 200
    body = response.get_json()

    assert body["api"]["version"]
    from planetgen.api.version import API_VERSION
    assert body["api"]["api_version"] == API_VERSION
    assert body["api"]["uptime_seconds"] >= 0
    assert body["api"]["python_prefix"]
    # The directory Flask is imported from, i.e. the one that holds flask/.
    assert os.path.isdir(os.path.join(body["api"]["libraries_dir"], "flask"))
    assert body["mysql"]["version"]
    assert set(body["redis"]) >= {"url", "answering", "error"}      # ADM.54: answering or not, it is reported

    database = body["database"]
    assert database["reachable"] is True
    assert database["schema_version"] == store.SCHEMA_VERSION
    assert database["schema_current"] is True
    assert database["generator_version"] == generator_epoch.generator_epoch()      # OPS.37
    assert database["counts"] == {"sectors": 3, "star_systems": 4}
    assert database["bright_stars"] == {"placed": 0, "filled": 0, "unfilled": 0}
    # PERF.11: these sectors aren't on the grid, so nothing is measured.
    assert database["sector_stats"] == {"measured": 0, "backfilled": 0, "ratio": None, "fills": 0}
    assert {"sectors", "star_systems", "planets", "moons"} <= {t["name"] for t in database["tables"]}

    stamps = {t["table"]: t for t in database["timestamps"]}
    assert set(stamps) == set(store.TIMESTAMPED_TABLES)
    assert stamps["star_systems"]["newest_created_at"] is not None
    assert stamps["star_systems"]["last_modified_at"] is not None
    assert stamps["black_holes"]["last_modified_at"] is None

    collisions = database["name_collisions"]
    assert collisions["sector"] == 1
    assert collisions["system"] == 2
    assert "body" not in collisions
    assert collisions["distinct_base_names"] == 3


def test_slow_database_figures_are_kept_and_made_again_before_they_go_stale(admin_client, monkeypatch):
    """PERF.110: figures that took long to make are served for a while, and a fast galaxy always shows live ones."""
    from planetgen.api import admin
    from planetgen.web.lib import xfetch

    class Clock:
        now = 1000.0

    builds = []
    real = admin._database_figures

    def slow(conn, config, name):
        builds.append(Clock.now)
        Clock.now += cost[0]
        return dict(real(conn, config, name), built=len(builds))

    cost = [2.0]
    monkeypatch.setattr(admin, "_database_figures", slow)
    monkeypatch.setattr(admin, "_DATABASE_FIGURES",
                        xfetch.AgedCache(30, min_cost=0.5, clock=lambda: Clock.now, rand=lambda: 0.5))

    def built():
        return admin_client.get("/api/admin/stats").get_json()["database"]["built"]

    assert [built(), built()] == [1, 1]          # the second answer is the kept one
    Clock.now += 25.0                              # stored at 1002, stale at 1032: 1027 is before the window (1030.6)
    assert built() == 1
    Clock.now = 1031.0                             # inside the window: one request makes the figures again
    assert built() == 2 and built() == 2
    Clock.now = 2000.0
    cost[0] = 0.01                                 # a galaxy that counts quickly is never kept
    assert [built(), built()] == [3, 4]


def test_duplicate_names_lists_every_row_for_each_base_name(admin_client, colliding_names):
    response = admin_client.get("/api/admin/duplicate-names")
    assert response.status_code == 200
    body = response.get_json()
    assert body["total"] == 3

    items = {item["base_name"]: item for item in body["items"]}
    assert list(items) == ["Mars", "Sol", "Terra"]

    assert items["Sol"]["levels"] == ["sector"]
    assert [(r["kind"], r["name"]) for r in items["Sol"]["rows"]] == [("sector", "Alpha Sol"), ("sector", "Beta Sol")]

    assert [(r["kind"], r["name"]) for r in items["Terra"]["rows"]] == [
        ("system", "Alpha Terra"), ("system", "Beta Terra"),
    ]
    assert all("sector_id" in r for r in items["Terra"]["rows"])

    mars = items["Mars"]
    assert mars["levels"] == ["system"]
    assert [(r["kind"], r["id"], r["name"]) for r in mars["rows"]] == [
        ("sector", colliding_names["mars_sector_id"], "Mars"),
        ("system", colliding_names["little_mars_id"], "Little Mars"),
    ]


def test_duplicate_names_paginates_by_base_name(admin_client, colliding_names):
    body = admin_client.get("/api/admin/duplicate-names?limit=1&offset=1").get_json()
    assert body["total"] == 3
    assert [item["base_name"] for item in body["items"]] == ["Sol"]
    assert admin_client.get("/api/admin/duplicate-names?limit=0").status_code == 400


def test_duplicate_names_leaves_out_planets_named_after_a_decorated_system(mysql_config):
    """Planets are named from their system (`Alpha Terra I`), which reads
    like a roman-numeral decoration of "Terra" -- they aren't listed."""
    conn = store.get_connection(mysql_config)
    try:
        for _ in range(2):
            cfg = SystemConfig()
            cfg.PLANETS = True
            cfg.MAX_PLANETS = True
            cfg.BINARY_SYSTEM = False
            system = StarSystem(system_config=cfg)
            system.name = "Terra"
            with conn:
                store.insert_star_system(conn, system, cfg)

        result = adminStats.duplicate_names(conn)
        (item,) = [item for item in result["items"] if item["base_name"] == "Terra"]
        assert item["levels"] == ["system"]
        assert {r["kind"] for r in item["rows"]} == {"system"}
    finally:
        conn.close()


def test_every_decorated_candidate_strips_back_to_its_base_name():
    for name in adminStats.decorated_name_candidates("Nova Vesta"):
        assert strip_decoration(name) == "Nova Vesta"


def test_the_stats_page_shows_the_cache_folders_with_the_level_of_their_drive(admin_client, tmp_path, monkeypatch):
    """OPS.327: a low or almost full drive of a cache folder is a badge in words on the Server health table, a calm one says nothing."""
    import collections
    from planetgen.datasets import fetch
    from planetgen.queue import diskgate
    Usage = collections.namedtuple("Usage", "total used free")
    (tmp_path / "datasets").mkdir()
    monkeypatch.setattr(fetch, "cache_dir", lambda: str(tmp_path / "datasets"))
    monkeypatch.setattr(diskgate.shutil, "disk_usage", lambda path: Usage(70 * 1024 ** 3, 0, 40 * 1024 ** 3))
    html = admin_client.get("/admin/stats").get_data(as_text=True)
    assert "<th scope=\"row\">Datasets</th>" in html and str(tmp_path / "datasets") in html and "disk space low" not in html
    monkeypatch.setattr(diskgate.shutil, "disk_usage", lambda path: Usage(70 * 1024 ** 3, 0, 1024 ** 3 // 4))
    html = admin_client.get("/admin/stats").get_data(as_text=True)
    assert '<span class="badge disk-starved">disk almost full</span>' in html
