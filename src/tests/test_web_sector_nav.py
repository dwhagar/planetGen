# tests/test_web_sector_nav.py

"""
The Flask-served sector page (`/sector/<id>`, `web/sector_page.py`) and
NAV page (`/nav`, `web/nav_page.py`), plus the old `sector.py`/`nav.py`
URLs that now redirect to them.

Most tests fake the data layer by monkeypatching the `apiclient`
functions the views call (see `test_web_pages.py`). The tests at the
bottom use a real throwaway database through the in-process transport and
are skipped without a MySQL test server.
"""

import json
import re

import pytest

from planetgen.galaxy import objectref
from markupsafe import escape

from planetgen.web.app import create_app
from planetgen.api.authz import SESSION_COOKIE_NAME
from planetgen.api.config import Config

from planetgen.web.lib import apiclient  # noqa: E402
from planetgen.db import store  # noqa: E402
from planetgen.admin import auth as adminAuth
from planetgen import tuning
from planetgen.generation.config import SystemConfig  # noqa: E402
from planetgen.galaxy.sector import SpaceSector  # noqa: E402
from planetgen.generation.system import StarSystem  # noqa: E402
from planetgen.web import csrf, generate_page, jobs, sector_page  # noqa: E402
from planetgen.web.helpers import page_url  # noqa: E402
from planetgen.web.nav_page import endpoint, nav_url  # noqa: E402
from tests.publicids import pid


DB = "planetgen_web_test"


class _FakeConfig(Config):
    WEB_DATABASE = DB
    SESSION_COOKIE_SECURE = False
    SECRET_KEY = "test-secret"


def _star(star_type="G2V"):
    return {"star_type": star_type, "temperature_k": 5772.0, "radius_km": 696000.0, "luminosity_w": 3.8e26}


def _sector_system(system_id, name, distance, x=1.0):
    return {
        "id": system_id, "name": name, "is_binary": 0, "binary_type": None, "stars": [_star()],
        "quadrant": "+x+y+z", "nearest": [{"id": 1002, "name": "Other", "distance_ly": distance}],
        "center_distance_ly": distance,
        "position_x_mpc": x, "position_y_mpc": 0.5, "position_z_mpc": -0.5,
    }


def _sector_detail(sector_id=5, name="Fake Sector", systems=None, placed=True):
    return {
        "id": sector_id, "name": name, "edge_mpc": 3066.0, "edge_ly": 10.0,
        "shell_index": 5 if placed else None, "band_index": 1 if placed else None,
        "wedge_index": 20 if placed else None,
        "placed": placed,
        "region": {"name": "Vang Zarh Region", "parent": "Vang Reach"} if placed else None,
        "center_x_pc": 500.0 if placed else None, "center_y_pc": 200.0 if placed else None,
        "center_z_pc": 10.0 if placed else None,
        "systems": systems if systems is not None else [
            _sector_system(1001, "Alpha", 2.0), _sector_system(1002, "Other", 1.0, x=-1.0),
        ],
        "phenomena": [{
            "id": 3, "type": "nebula", "name": "Veil", "descriptor": "emission", "radius_ly": 2.5,
            "distance_ly": 4.0, "offset_x_ly": 1.0, "offset_y_ly": 0.0, "offset_z_ly": 0.0,
        }],
        "neighbors": [{
            "direction_pc": (1.0, 0.0, 0.0), "shell_index": 5, "band_index": 1, "wedge_index": 21,
            "designation": "ABC", "exists": True, "sector_id": 6, "sector_name": "Next Door",
        }],
    }


class FakeData:
    """Stands in for the `apiclient` functions these pages call."""

    def __init__(self):
        self.sectors = {5: _sector_detail(), 9: _sector_detail(9, "Far Sector", systems=[
            _sector_system(2001, "Distant", 3.0)])}
        self.systems = {
            1001: {"id": 1001, "name": "Alpha", "sector_id": 5},
            1002: {"id": 1002, "name": "Other", "sector_id": 5},
            1500: {"id": 1500, "name": "Waypoint", "sector_id": 5},
            2001: {"id": 2001, "name": "Distant", "sector_id": 9},
            3000: {"id": 3000, "name": "Loner", "sector_id": None},
        }
        self.phenomena = {("nebula", 3): {"id": 3, "name": "Veil", "galactic_radius_pc": 540.0}}
        self.admin = None
        self.calls = []
        self.nav_error = None
        self.nav_galaxy_scope = False
        self.nav_system_scope = False
        self.nav_legs = None
        self.nav_unknown_space = False
        self.nav_stone = False
        self.nav_graph = False
        self.nav_adjusted = None
        self.nav_chart_error = None
        self.nav_chart = {"unknown_hops": 2, "cells": [[1980, 0, 1], [1980, 0, 2]], "outside_galaxy": 1,
                          "route_distance_ly": 40.0, "confirm_over": 5000,
                          "bypass": {"found": False, "distance_ly": None, "checked": True}}
        self.action_error = None
        self.bright_stars = {}

    def get_sector(self, db, sector_id):
        self.calls.append(("get_sector", db, sector_id))
        try:
            return self.sectors[int(sector_id)]
        except (KeyError, ValueError):
            raise apiclient.NotFoundError(f"No such sector: {sector_id}")

    def get_galaxy_shape(self, db):
        self.calls.append(("get_galaxy_shape", db))
        return None

    def get_bright_stars_in_cell(self, db, shell_index, band_index, wedge_index):
        self.calls.append(("get_bright_stars_in_cell", shell_index, band_index, wedge_index))
        return self.bright_stars.get((shell_index, band_index, wedge_index), [])

    def get_sector_facilities(self, db, sector_id):
        self.calls.append(("get_sector_facilities", db, sector_id))
        return []

    def get_sectors(self, db, limit=None, offset=None):
        self.calls.append(("get_sectors", db, limit))
        items = [{"id": key, "name": value["name"]} for key, value in sorted(self.sectors.items())]
        return {"items": items, "total": len(items), "limit": limit, "offset": 0}

    def get_system(self, db, system_id):
        self.calls.append(("get_system", db, system_id))
        try:
            return self.systems[int(system_id)]
        except KeyError:
            raise apiclient.NotFoundError(f"No such system: {system_id}")

    def get_object(self, db, ref):
        self.calls.append(("get_object", db, ref))
        if ref not in ("planet:3", "planet:4"):
            raise apiclient.NotFoundError(f"No such object: {ref}")
        return {"ref": ref, "kind": "planet", "name": "Aster III" if ref == "planet:3" else "Aster IV", "parents": [
            {"ref": "galaxy", "kind": "galaxy", "name": "Galaxy"},
            {"ref": "sector:5", "kind": "sector", "name": "Sector"},
            {"ref": "system:1001", "kind": "system", "name": "Aster"}]}

    def get_phenomenon(self, db, phenomenon_type, phenomenon_id):
        self.calls.append(("get_phenomenon", db, phenomenon_type, phenomenon_id))
        try:
            return self.phenomena[(phenomenon_type, int(phenomenon_id))]
        except KeyError:
            raise apiclient.NotFoundError("No such phenomenon")

    def get_nav(self, db, from_ref, to_ref, stay=None, graph=False, adjusted=False):
        self.calls.append(("get_nav", db, from_ref, to_ref) if stay is None else ("get_nav", db, from_ref, to_ref, stay))
        if self.nav_error:
            raise self.nav_error
        hops = [] if getattr(self, "nav_direct_hop", False) else [1500]
        if self.nav_stone:  # NAV.47: a stop in unknown space, named by the route
            hops = ["stone:black-hole:77"]
        direct = {"distance_ly": 3.25, "bearing_deg": 45.2, "mark_deg": 357.5,
                  "elevation_deg": -2.5, "frame": "sector"}
        kind, from_id = objectref.parse(from_ref)
        to_id = objectref.parse(to_ref)[1]
        result = {
            "scope": "system" if self.nav_system_scope else "galaxy" if self.nav_galaxy_scope else "sector",
            "origin": {"ref": from_ref, "kind": kind, "name": f"Start {from_id}"},
            "destination": {"ref": to_ref, "kind": objectref.parse(to_ref)[0], "name": f"End {to_id}"},
            "direct": direct,
            "warp_times": [{"warp_factor": 1, "velocity_multiple_of_c": 1.0, "formatted": "3 years"}],
            "fold_times": [{"fold_factor": 4, "velocity_multiple_of_c": 256.0, "formatted": "4 days"}],
            "origin_position": (0.0, 0.0, 0.0), "destination_position": (3.0, 1.0, 0.0),
            "route": {"path": [from_id if kind == "system" else f"phenomenon:{kind}:{from_id}",
                               *hops, to_id],
                      "distance_ly": 3.5, "positions": {"1500": (1.5, 0.5, 0.0), "stone:black-hole:77": (1.5, 0.5, 0.0)},
                      "stop_places": ([{"node": "stone:black-hole:77", "sector_id": None, "sector_position_ly": None,
                                        "kind": "black-hole", "name": "Black hole in uncharted sector ABC"}]
                                      if self.nav_stone else []),
                      "longest_hop_ly": 2.25, "stops": len(hops), "stay_minutes": stay or 0.0,
                      "warp_times": [{"warp_factor": 1, "velocity_multiple_of_c": 1.0, "formatted": "3 years, 2 days"}],
                      "fold_times": [{"fold_factor": 4, "velocity_multiple_of_c": 256.0, "formatted": "5 days"}],
                      "hops": [{"from": 0, "to": 1, "distance_ly": 1.25, "unknown_space": False,
                                "bearing_deg": 44.6, "mark_deg": 11.6, "elevation_deg": 11.6, "frame": "sector",
                                "warp_times": [{"warp_factor": 1, "velocity_multiple_of_c": 1.0, "formatted": "1 year"}]},
                               {"from": 1, "to": 2, "distance_ly": 2.25, "unknown_space": self.nav_unknown_space,
                                "bearing_deg": 359.6, "mark_deg": 350.0, "elevation_deg": -10.0, "frame": "galactic",
                                "warp_times": [{"warp_factor": 1, "velocity_multiple_of_c": 1.0, "formatted": "2 years"}]}]},
            "legs": ([{"kind": "out", "from": from_ref, "to": "system:1001", "direct": direct}]
                     if kind in objectref.BODY_KINDS else []) + [
                {"kind": "between", "from": from_ref, "to": to_ref, "direct": direct}],
            "note": "Same warp and fold tables." if kind in objectref.BODY_KINDS else None,
        }
        if self.nav_system_scope:   # NAV.27: a trip inside one system is one leg, no route of hops
            result["route"] = None
            result["legs"] = [{"kind": "within", "from": from_ref, "to": to_ref, "direct": direct}]
        if self.nav_legs is not None:   # NAV.22: legs inside systems, as the API plans them
            result["legs"] = self.nav_legs
        if adjusted and self.nav_adjusted is not None:   # NAV.28: the course bent round keep-out spheres
            result["adjusted"] = self.nav_adjusted
            if result["route"]:
                result["route"]["adjusted_distance_ly"] = 3.9
        if graph and self.nav_graph and len(result["route"]["path"]) > 2:   # NAV.65: the links round the route, NAV.68 draws them
            stops = result["route"]["path"]
            result["route"]["graph"] = {
                "nodes": [{"id": 7001, "position_ly": (0.5, 1.0, 0.0)}, {"id": 7002, "position_ly": (0.5, -1.0, 0.0)},
                          {"id": 7003, "position_ly": (2.0, 1.0, 0.0)}],
                "edges": [{"from": stops[0], "to": stops[1], "distance_ly": 1.25, "on_route": True},
                          {"from": stops[1], "to": stops[2], "distance_ly": 2.25, "on_route": True},
                          {"from": stops[0], "to": 7001, "distance_ly": 1.1, "on_route": False},
                          {"from": stops[0], "to": 7002, "distance_ly": 1.4, "on_route": False},
                          {"from": stops[1], "to": 7003, "distance_ly": 0.9, "on_route": False},
                          {"from": stops[0], "to": stops[2], "distance_ly": 3.25, "on_route": False}],
                "more": {stops[1]: 4}}
        return result

    def get_nav_chart(self, db, from_ref, to_ref, border=False):
        self.calls.append(("get_nav_chart", db, from_ref, to_ref, border))
        if self.nav_chart_error:
            raise self.nav_chart_error
        return {**self.nav_chart, "count": len(self.nav_chart["cells"]) + (3 if border else 0)}

    def auth_me(self, cookie_header):
        self.calls.append(("auth_me", cookie_header))
        return self.admin

    def get_containers(self, db, kind=None):
        """The globular clusters (MAP.381 asks for them to draw the ones that reach into a sector): none in these fixtures."""
        self.calls.append(("get_containers", db, kind))
        return []

    estimate = {"sectors": 4, "summary": "About 280 KB and 3 s for 4 sectors.", "refused": False, "refusal": None}

    def generate_sector_neighborhood(self, cookie_header, sector_id, radius_ly=None, estimate_only=False):
        self.calls.append(("estimate" if estimate_only else "generate", sector_id))
        if self.action_error:
            raise self.action_error
        if estimate_only:
            return {"generated": 0, "already_existed": 2, "candidates": 6, "estimate": self.estimate}
        return {"generated": 4, "already_existed": 2, "candidates": 6}


_FAKED = ("get_sector", "get_galaxy_shape", "get_sector_facilities", "get_bright_stars_in_cell", "get_sectors", "get_system", "get_object", "get_phenomenon", "get_nav", "get_nav_chart",
          "auth_me", "generate_sector_neighborhood", "get_containers")


@pytest.fixture
def fake(monkeypatch):
    data = FakeData()
    for name in _FAKED:
        monkeypatch.setattr(apiclient, name, getattr(data, name))
    # The map's first frame of galaxy nodes (the sector page embeds the Galaxy Map's engine).
    monkeypatch.setattr(sector_page, "fetch_nodes", lambda db, keys, known_stamp=None: {
        "stamp": "0" * 16, "nodes": {}, "edge_pc": 3.066, "has_shape": False})
    return data


@pytest.fixture
def app():
    application = create_app(_FakeConfig)
    application.testing = True
    return application


@pytest.fixture
def client(app):
    return app.test_client()


def _log_in(client, fake, must_change=False):
    fake.admin = {"username": "admin", "must_change_credentials": must_change}
    client.set_cookie(SESSION_COOKIE_NAME, "token-value")


def _csrf(app, client):
    nonce = "n" * 43
    client.set_cookie(csrf.COOKIE_NAME, nonce)
    session = client.get_cookie(SESSION_COOKIE_NAME)
    with app.app_context():
        return csrf._sign(nonce, session.value if session else "")  # bound to the login session


def _scene(client, path):
    """The sector's scene JSON (`/sector/<id>/scene`, what the map draws) for a
    sector page's `path`, query and all."""
    base, _, query = path.partition("?")
    response = client.get(f"{base}/scene" + (f"?{query}" if query else ""))
    assert response.status_code == 200
    return response.get_json()


# --- Sector page ------------------------------------------------------------------------

def test_sector_page_renders_badges_map_and_contents(client, fake):
    resp = client.get("/sector/5")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert "<title>Fake Sector - " in html
    assert '<h1 class="page-title">Fake Sector</h1>' in html
    assert re.search(r'<a href="/sectors" aria-current="page">Sectors</a>', html)
    crumbs = re.search(r'<nav class="breadcrumbs".*?</nav>', html, re.S).group(0)
    assert '<a href="/sectors">Sectors</a>' in crumbs and '<span aria-current="page">Fake Sector</span>' in crumbs
    assert "Edge 3.07 pc (10 ly)" in html and "2 systems" in html and "1 phenomenon" in html
    assert "Quadrant" not in html and "In the Vang Zarh Region, part of Vang Reach" in html
    assert re.search(r'<script type="module" src="/static/galaxymap3d.js\?v=[^"]+"></script>', html)
    # The map is the Galaxy Map locked to this sector (MAP.68).
    assert 'id="galaxymap3d-canvas"' in html and "galaxymap3d-crumbs" not in html
    assert json.loads(re.search(r'id="galaxymap3d-data">(.*?)</script>', html, re.S).group(1))["pinned"] == {
        "shell": 5, "band": 1, "wedge": 20}
    # Contents: nearest first, systems and phenomena, plain links.
    contents = html[html.index('id="sector-contents"'):]
    assert contents.index("Other") < contents.index("Alpha") < contents.index("Veil")
    assert '<a href="/system/1001">Alpha</a>' in contents
    assert '<a href="/phenomenon/nebula/3">Veil</a>' in contents
    assert "Emission, 2.5 ly radius" in contents
    # The Nearest column links the stored neighbors.
    assert "Fake Sector --" not in contents and '<a href="/system/1002">Other</a> (1.0 ly)' in contents
    # Anonymous visitors get no forms at all.
    assert "<form method=\"post\"" not in html and "data-nav" not in html


def test_sector_map_entries_are_plain_links(client, fake):
    scene = _scene(client, "/sector/5")
    assert {star["href"] for star in scene["stars"]} == {
        "/system/1001", "/system/1002"}
    assert scene["clouds"][0]["href"] == "/phenomenon/nebula/3"
    assert scene["neighbors"][0]["href"] == "/sector/6"
    assert not any("navTarget" in entry for entry in scene["stars"] + scene["clouds"] + scene["neighbors"])


def test_sector_scene_json_is_the_pages_own_scene_for_the_galaxy_map(client, fake):
    """MAP.66: /sector/<id>/scene is the scene the map draws, with where the
    sector sits (centerPc) and its half edge (halfEdgePc, in parsecs), for
    the Galaxy Map to open the sector in place."""
    resp = client.get("/sector/5/scene")
    assert resp.status_code == 200 and resp.mimetype == "application/json"
    assert resp.headers["Cache-Control"] == "no-store"
    scene = resp.get_json()
    assert len(scene["centerPc"]) == 3
    assert scene["halfEdgePc"] == pytest.approx(fake.sectors[5]["edge_mpc"] / 2000)
    assert {star["href"] for star in scene["stars"]} == {"/system/1001", "/system/1002"}


def test_sector_scene_names_each_endpoint_and_leaves_the_nav_buttons_to_the_page(client, fake):
    scene = client.get("/sector/5/scene").get_json()
    assert {star["endpoint"] for star in scene["stars"]} == {"system:1001", "system:1002"}
    assert not any("nav" in entry for entry in scene["stars"] + scene["clouds"])


def test_sector_contents_pager_uses_get_links(client, fake):
    fake.sectors[5]["systems"] = [_sector_system(4000 + i, f"S{i:03d}", float(i)) for i in range(55)]
    html = client.get("/sector/5").get_data(as_text=True)
    assert "Showing 1&ndash;50 of 56" in html
    assert 'href="/sector/5?contents_page=2#sector-contents"' in html
    page2 = client.get("/sector/5?contents_page=2").get_data(as_text=True)
    assert "Showing 51&ndash;56 of 56" in page2
    contents = page2[page2.index('id="sector-contents"'):]
    assert ">S054</a>" in contents and ">S000</a>" not in contents
    # The map still plots every system.
    assert len(_scene(client, "/sector/5?contents_page=2")["stars"]) == 55


def _with_rogues(fake):
    rogue = {"type": "rogue_planet", "descriptor": "jupiter", "class": "J", "radius_ly": 0.0,
             "offset_x_ly": 0.1, "offset_y_ly": 0.0, "offset_z_ly": 0.0,
             "octant": "+x+y+z", "nearest": [{"id": 1002, "name": "Other", "distance_ly": 0.5}]}
    fake.sectors[5]["phenomena"] += [
        {**rogue, "id": 21, "name": "Drifter", "distance_ly": 0.1},
        {**rogue, "id": 22, "name": "Wanderer", "distance_ly": 0.2, "octant": "-x-y-z"},
    ]
    fake.sectors[5]["phenomena"][0]["distance_ly"] = 9.0


def test_sector_contents_list_systems_then_phenomena_then_rogues(client, fake):
    """UX.24: systems first, then other phenomena, then rogue planets, each nearest first; the
    rogue planets are one folded row that links to the table filtered to them."""
    _with_rogues(fake)
    html = client.get("/sector/5").get_data(as_text=True)
    contents = html[html.index('id="sector-contents"'):]
    assert contents.index(">Other<") < contents.index(">Alpha<") < contents.index(">Veil<") < contents.index("2 rogue planets")
    assert 'href="/sector/5?contents_type=Rogue+Planet#sector-contents">2 rogue planets</a>' in contents
    assert ">Drifter<" not in contents
    # The Type menu counts the planets, not the one folded row.
    assert "Rogue Planet</span> <span class=\"datatable-count\">(2)" in contents


def test_a_rogue_planets_row_shows_its_surface_gravity(client, fake):
    """UX.99: the surface gravity is in the rogue planet's row when each is listed on its own."""
    _with_rogues(fake)
    for row in fake.sectors[5]["phenomena"]:
        if row["type"] == "rogue_planet":
            row["gravity_g"] = 2.5 if row["id"] == 21 else 0.0417
    listed = client.get("/sector/5?contents_type=Rogue+Planet").get_data(as_text=True)
    assert "Class J, Jupiter, 2.5 g" in listed and "Class J, Jupiter, 0.0417 g" in listed


def test_sector_contents_filtered_to_rogue_planets_lists_each(client, fake):
    _with_rogues(fake)
    html = client.get("/sector/5?contents_type=Rogue+Planet").get_data(as_text=True)
    contents = html[html.index('id="sector-contents"'):]
    assert ">Drifter</a>" in contents and ">Wanderer</a>" in contents and "rogue planets<" not in contents
    assert "+x+y+z" in contents and "-x-y-z" in contents
    assert '<a href="/system/1002">Other</a>' in contents
    # UX.25: "Show on map" is a small map icon beside each name, its
    # words in the aria-label and tooltip.
    assert re.search(r'>Drifter</a> <button type="button" class="icon-btn" data-map-target="rogue_planet:21" '
                     r'title="Show on map" aria-label="Show Drifter on the map" hidden><svg class="icon" '
                     r'aria-hidden="true" focusable="false"><use href="/static/icons\.svg\?v=[^"]+#show-on-map">',
                     contents)


def test_sector_contents_table_route_sorts_and_filters(client, fake):
    _with_rogues(fake)
    data = client.get("/table/sector-contents?sector=5&sort=name&order=desc&facets=1").get_json()
    names = [row[0]["text"] for row in data["rows"]]
    assert names == sorted(names, key=str.casefold, reverse=True) and data["total"] == len(names)
    types = {option["value"] for option in data["facets"]["contents_type"]}
    assert {"Star System", "Rogue Planet"} <= types
    only = client.get("/table/sector-contents?sector=5&contents_octant=%2Bx%2By%2Bz").get_json()
    assert all(row[3]["text"] == "+x+y+z" for row in only["rows"]) and only["total"] >= 1
    drifter = client.get("/table/sector-contents?sector=5&contents_type=Rogue+Planet").get_json()["rows"]
    assert drifter[0][0] == {"text": "Drifter", "href": "/phenomenon/rogue_planet/21", "map_target": "rogue_planet:21"}
    assert drifter[0][4]["parts"][0] == {"text": "Other", "href": "/system/1002"}


def test_sector_page_takes_database_from_config(client, fake):
    client.get("/sector/5?db=someone_elses")
    assert {call[1] for call in fake.calls if call[0] == "get_sector"} == {DB}


def test_unknown_sector_is_404(client, fake):
    resp = client.get("/sector/404")
    assert resp.status_code == 404
    assert "No such sector" in resp.get_data(as_text=True)
    assert client.get("/sector/abc").status_code == 404


def test_sector_name_is_escaped(client, fake):
    fake.sectors[5]["name"] = '"><img src=x onerror=alert(1)>'
    html = client.get("/sector/5").get_data(as_text=True)
    assert "<img src=x" not in html
    assert "&lt;img src=x onerror=alert(1)&gt;" in html


def test_admin_sees_forms_with_csrf_token(client, fake):
    _log_in(client, fake)
    html = client.get("/sector/5").get_data(as_text=True)
    every_form = re.findall(r'<form method="post" action="/sector/5".*?</form>', html, re.S)
    for form in every_form:
        assert f'name="{csrf.FIELD_NAME}"' in form
        assert 'name="db"' not in form and 'name="id"' not in form
    # The Edit panel's Regenerate and Delete forms (ADM.8) aside:
    forms = [form for form in every_form if 'name="edit_action"' not in form]
    assert len(forms) == 1 and len(every_form) == 3
    assert 'value="generate_neighborhood"' in forms[0]


def test_admin_with_stale_credentials_gets_no_generate_form(client, fake):
    _log_in(client, fake, must_change=True)
    html = client.get("/sector/5").get_data(as_text=True)
    assert 'value="generate_neighborhood"' not in html


def test_unplaced_sector_explains_why_it_cannot_generate(client, fake):
    fake.sectors[5] = _sector_detail(placed=False)
    _log_in(client, fake)
    html = client.get("/sector/5").get_data(as_text=True)
    assert 'value="generate_neighborhood"' not in html
    assert "never been placed in a galaxy" in html


def test_admin_post_without_csrf_token_is_rejected(client, fake):
    _log_in(client, fake)
    resp = client.post("/sector/5", data={"action": "generate_neighborhood"})
    assert resp.status_code == 400
    assert not [call for call in fake.calls if call[0] == "generate"]


def test_generate_neighborhood_shows_the_estimate_first(app, client, fake):
    """PERF.3: the first press only works out the size and time; the
    page asks before anything is generated."""
    _log_in(client, fake)
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", csrf.FIELD_NAME: _csrf(app, client)})
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert ("estimate", "5") in fake.calls and ("generate", "5") not in fake.calls
    assert "About 280 KB and 3 s for 4 sectors." in html
    assert 'name="estimate_ok" value="1"' in html and "Generate these 4 sectors" in html


def test_a_refused_neighborhood_offers_generate_anyway(app, client, fake):
    """ADM.33: no room on the disk stops the plain button, but the admin
    can generate anyway."""
    _log_in(client, fake)
    fake.estimate = dict(fake.estimate, refused=True, refusal="Refused: not enough disk.")
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", csrf.FIELD_NAME: _csrf(app, client)})
    html = resp.get_data(as_text=True)
    assert "Refused: not enough disk." in html and "recorded in the activity log" in html
    assert 'name="estimate_ok" value="1"' in html and 'name="generate_anyway" value="1"' in html
    assert "Generate these 4 sectors anyway" in html
    assert ("generate", 5) not in fake.calls


def test_generate_anyway_starts_the_neighborhood_job_and_logs_it(app, client, fake, monkeypatch, tmp_path):
    monkeypatch.setenv("PLANETGEN_JOBS_DIR", str(tmp_path / "jobs"))
    real_start = jobs.start_job
    monkeypatch.setattr(jobs, "start_job", lambda kind, title, steps, **kw: real_start(kind, title, steps,
                                                                                       spawn=False, **kw))
    events = []
    monkeypatch.setattr(sector_page.activity_log, "event", lambda *args, **kwargs: events.append((args, kwargs)))
    _log_in(client, fake)
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", "estimate_ok": "1",
                                          "generate_anyway": "1", csrf.FIELD_NAME: _csrf(app, client)})
    assert resp.status_code == 303
    names = [args[1] for args, _kwargs in events if args[0] == "GEN"]
    assert names == ["job.start", "job.generate_anyway"]


def test_generate_neighborhood_starts_a_job_then_redirects_to_get(app, client, fake, monkeypatch, tmp_path):
    """ADM.11: the confirmed run is a Generate page job (detached from the
    request), not a request that only ends when the generation does."""
    monkeypatch.setenv("PLANETGEN_JOBS_DIR", str(tmp_path / "jobs"))
    started = []
    real_start = jobs.start_job
    monkeypatch.setattr(jobs, "start_job", lambda kind, title, steps, **kw: started.append((kind, steps, kw))
                        or real_start(kind, title, steps, spawn=False, **kw))
    _log_in(client, fake)
    token = _csrf(app, client)
    resp = client.post("/sector/5?contents_page=2",
                       data={"action": "generate_neighborhood", "estimate_ok": "1", csrf.FIELD_NAME: token})
    assert resp.status_code == 303
    assert resp.headers["Location"] == "/sector/5"
    assert ("generate", 5) not in fake.calls
    kind, steps, kw = started[0]
    assert kind == "galaxy" and kw["database"] == DB
    assert steps[0]["label"] == generate_page.DATA_CHECK_LABEL
    assert steps[-4]["argv"][-5:] == ["sectors", "--center-sector", "5", "--radius-pc",
                                      str(tuning.DEFAULT_GENERATE_RADIUS_PC)]
    html = client.get("/sector/5").get_data(as_text=True)
    assert "keeps running if you close this page" in html
    # The message is shown once.
    assert "keeps running if you close" not in client.get("/sector/5").get_data(as_text=True)
    # A second one while it runs takes a place in the one waiting list (PERF.154) instead of being refused.
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", "estimate_ok": "1",
                                          csrf.FIELD_NAME: _csrf(app, client)})
    assert resp.status_code == 303
    assert "waits its turn and starts by itself" in client.get("/sector/5").get_data(as_text=True)


def test_generate_error_is_shown_inline(app, client, fake):
    _log_in(client, fake)
    fake.action_error = apiclient.NotFoundError("Sector 5 has no galaxy placement")
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", csrf.FIELD_NAME: _csrf(app, client)})
    assert resp.status_code == 200
    assert "Sector 5 has no galaxy placement" in resp.get_data(as_text=True)


def test_post_without_admin_session_changes_nothing(app, client, fake):
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", csrf.FIELD_NAME: _csrf(app, client)})
    assert resp.status_code == 303 and resp.headers["Location"] == "/sector/5"
    assert not [call for call in fake.calls if call[0] in ("generate", "upload")]


def test_stale_credentials_cannot_generate(app, client, fake):
    _log_in(client, fake, must_change=True)
    resp = client.post("/sector/5", data={"action": "generate_neighborhood", csrf.FIELD_NAME: _csrf(app, client)})
    assert resp.status_code == 303
    assert ("generate", 5) not in fake.calls


def test_page_url_for_sector(app):
    with app.test_request_context("/"):
        assert page_url("sector", sector_id=5) == "/sector/5"
        assert page_url("sector", sector_id=5, contents_page=2) == "/sector/5?contents_page=2"


# --- NAV page ----------------------------------------------------------------------------

def _form(html, field):
    return re.search(rf'<form method="get" action="/nav"[^>]*>(?:(?!</form>).)*name="{field}".*?</form>',
                     html, re.S).group(0)


def test_nav_starts_with_a_sector_picker(client, fake):
    resp = client.get("/nav")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert re.search(r'class="site-nav-trigger"[^>]*aria-current="page">Nav</button>', html)
    assert '<sl-menu-item data-href="/nav" aria-current="page">Plot Course</sl-menu-item>' in html
    form = _form(html, "from_sector")
    assert '<option value="5">Fake Sector</option>' in form and '<option value="9">Far Sector</option>' in form
    assert 'type="hidden"' not in form
    assert "csrf" not in form  # a GET form needs no token


def test_nav_second_step_lists_systems_as_endpoints(client, fake):
    html = client.get("/nav?from_sector=5").get_data(as_text=True)
    form = _form(html, "from")
    assert '<option value="system:1001">Alpha</option>' in form
    assert '<a href="/nav">&larr; Start over</a>' in html


def test_nav_carries_a_preset_destination_through_the_origin_picker(client, fake):
    html = client.get("/nav?to=nebula:3").get_data(as_text=True)
    assert '<input type="hidden" name="to" value="nebula:3">' in _form(html, "from_sector")
    html = client.get("/nav?to=nebula:3&from_sector=5").get_data(as_text=True)
    assert '<input type="hidden" name="to" value="nebula:3">' in _form(html, "from")
    assert '<a href="/nav?to=nebula:3">&larr; Start over</a>' in html


def test_nav_destination_pickers_for_a_system(client, fake):
    html = client.get("/nav?from=system:1001").get_data(as_text=True)
    assert "<title>Nav: Alpha - " in html
    assert 'From: <a href="/system/1001">Alpha</a>' in html
    same = _form(html, "to")
    assert '<input type="hidden" name="from" value="system:1001">' in same
    assert '<option value="system:1002">Other</option>' in same
    assert '<option value="system:1001">' not in same
    cross = _form(html, "to_sector")
    assert '<option value="9">Far Sector</option>' in cross and 'value="5"' not in cross
    html = client.get("/nav?from=system:1001&to_sector=9").get_data(as_text=True)
    assert '<option value="system:2001">Distant</option>' in html
    assert '<a href="/nav?from=system:1001">&larr; Start over</a>' in html


def test_nav_unplaced_sector_offers_same_sector_only(client, fake):
    fake.sectors[5]["placed"] = False
    html = client.get("/nav?from=system:1001").get_data(as_text=True)
    assert 'name="to_sector"' not in html
    assert "no galaxy placement" in html


def test_nav_system_without_sector_is_unavailable(client, fake):
    html = client.get("/nav?from=system:3000").get_data(as_text=True)
    assert "NAV is not available: this system isn&#39;t assigned to a sector." in html


def test_nav_course_and_route(client, fake):
    resp = client.get("/nav?from=system:1001&to=system:1002")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert ("get_nav", DB, "system:1001", "system:1002") in fake.calls
    assert "3.25 ly" in html and "045 mark 358" in html and "3 years" in html
    assert "Sector Local Frame" in html and "Fold 4" in html and "4 days" in html
    assert "Same sector" in html
    assert "<title>Course: Alpha \u2192 Other - " in html  # UX.70
    assert 'To: <a' not in html and 'From: <a' not in html
    route = re.search(r'<ol class="nav-route"[^>]*>.*?</ol>', html, re.S).group(0)
    assert [name for name in re.findall(r">([^<]+)</a>", route)] == ["Alpha", "Waypoint", "Other"]
    assert "3 stops, 1.07 pc (3.5 ly) total." in html
    # The NAV map's points are plain links.
    assert '<a class="navmap-point navmap-hop" href="/system/1500">' in html
    assert "data-nav=" not in html
    assert '<a class="btn btn-small" href="/nav?from=system:1002&amp;to=system:1001">Reverse course</a>' in html


def test_nav_result_links_to_the_galaxy_map(client, fake):
    """The course panel offers "Show on Galaxy Map", which carries both
    endpoints to the map (the drill-down's section 9.4)."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'href="/galaxy?course=system:1001,system:1002"' in html
    assert ">Show on Galaxy Map</a>" in html


def test_galaxy_course_is_the_waypoints_in_parsecs(client, fake):
    """`nav_page.galaxy_course` hands the map galaxy-frame parsecs; a
    course inside one sector names that sector instead."""
    from planetgen.physics.units import ly_to_pc
    from planetgen.web.nav_page import galaxy_course

    app = client.application
    with app.test_request_context("/galaxy"):
        same_sector = galaxy_course("system:1001", "system:1002")
        assert same_sector["scope"] == "sector"
        assert same_sector["sector"]["id"] == 5
        # NAV.22: the course inside the sector is drawn in it, its stops placed in the galaxy frame from the sector's center.
        from planetgen.galaxy import frame
        assert [p["role"] for p in same_sector["points"]] == ["origin", "hop", "destination"]
        for point, local_ly in zip(same_sector["points"], [(0.0, 0.0, 0.0), (1.5, 0.5, 0.0), (3.0, 1.0, 0.0)]):
            expected = frame.local_to_galaxy_pc((500.0, 200.0, 10.0), tuple(ly_to_pc(c) for c in local_ly))
            assert (point["x"], point["y"], point["z"]) == pytest.approx(expected)
        assert [p["name"] for p in same_sector["direct"]] == ["Alpha", "Other"]
        assert same_sector["readout"]["distance"]
        assert same_sector["navUrl"] == "/nav?from=system:1001&to=system:1002"

        fake.nav_galaxy_scope = True
        course = galaxy_course("system:1001", "system:2001")
        assert course["scope"] == "galaxy"
        assert [p["name"] for p in course["points"]] == ["Alpha", "Waypoint", "Distant"]
        assert [p["role"] for p in course["points"]] == ["origin", "hop", "destination"]
        assert course["points"][-1]["x"] == pytest.approx(ly_to_pc(3.0))
        assert course["points"][0]["url"] == "/system/1001"
        # NAV.20: the straight line apart from the route, and the readout beside the map.
        assert [p["name"] for p in course["direct"]] == ["Alpha", "Distant"]
        assert course["readout"]["distance"] and course["readout"]["course"]
        assert [stop["name"] for stop in course["readout"]["stops"]] == ["Waypoint"]
        assert [t["label"] for t in course["readout"]["times"]] == ["Warp 1"]

        # A pair that can't be navigated together simply isn't drawn.
        fake.nav_error = apiclient.ApiError("planetGen API error (400): different sectors", status_code=400)
        assert galaxy_course("system:1001", "system:2001") is None


def test_nav_phenomenon_origin(client, fake):
    html = client.get("/nav?from=nebula:3&to=system:1002").get_data(as_text=True)
    assert ("get_nav", DB, "nebula:3", "system:1002") in fake.calls
    assert "<title>Course: Veil \u2192 Other - " in html
    route = re.search(r'<ol class="nav-route"[^>]*>.*?</ol>', html, re.S).group(0)
    assert 'href="/phenomenon/nebula/3">Veil</a>' in route


def test_nav_phenomenon_origin_picks_any_sector(client, fake):
    html = client.get("/nav?from=nebula:3").get_data(as_text=True)
    assert "Same-sector destination" not in html
    assert '<option value="5">Fake Sector</option>' in _form(html, "to_sector")


def test_nav_unplaced_phenomenon_is_unavailable(client, fake):
    fake.phenomena[("nebula", 3)]["galactic_radius_pc"] = None
    html = client.get("/nav?from=nebula:3").get_data(as_text=True)
    assert "this phenomenon has not been placed in the galaxy" in html


def test_nav_unsupported_pair_is_a_message_not_an_error(client, fake):
    fake.nav_error = apiclient.ApiError("planetGen API error (400): <different> sectors", status_code=400)
    resp = client.get("/nav?from=system:1001&to=system:2001")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert '<p class="error" role="alert">&lt;different&gt; sectors</p>' in html


def test_nav_api_failure_is_502(client, fake):
    fake.nav_error = apiclient.ApiError("planetGen API error (500): boom", status_code=500)
    assert client.get("/nav?from=system:1001&to=system:2001").status_code == 502


GRAVITY_URL = "/sector/100000000000001/gravity"


def _gravity_raises(monkeypatch, status):
    def refuse(*args, **kwargs):
        raise apiclient.ApiError(f"planetGen API error ({status}): the galaxy has no shape yet", status_code=status)
    monkeypatch.setattr(apiclient, "get_sector_gravity", refuse)


def test_the_gravity_of_a_galaxy_with_no_shape_is_not_computed_yet_and_not_a_502(client, monkeypatch):
    """MAP.405: the API says 409 for a galaxy with no shape; the route says so in JSON and never caches it."""
    _gravity_raises(monkeypatch, 409)
    resp = client.get(GRAVITY_URL)
    assert resp.status_code == 409 and resp.headers["Cache-Control"] == "no-store"
    body = resp.get_json()
    assert body["notComputed"] is True and "not computed yet" in body["error"]


def test_a_gravity_failure_that_is_not_a_conflict_is_still_a_502(client, monkeypatch):
    _gravity_raises(monkeypatch, 500)
    assert client.get(GRAVITY_URL).status_code == 502


def test_a_page_whose_api_call_answers_a_conflict_says_what_the_api_said_in_a_409_page(client, fake):
    """MAP.405: a 409 nothing on the page catches is the API refusing a state (not computed yet, an update running), not data that could not be loaded."""
    fake.nav_error = apiclient.ApiError("planetGen API error (409): <an update> is running", status_code=409)
    resp = client.get("/nav?from=system:1001&to=system:2001")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 409 and "Not possible now" in html and "&lt;an update&gt; is running" in html


@pytest.mark.parametrize("query", [
    "from=abc", "from=system:x", "from=bogus:3", "from=system:1001&to=abc", "to=nope", "from_sector=zz",
    "from=system:99999",
])
def test_nav_bad_parameters_are_404(client, fake, query):
    resp = client.get(f"/nav?{query}")
    assert resp.status_code == 404
    assert "Traceback" not in resp.get_data(as_text=True)


def test_nav_url_helpers(app):
    with app.test_request_context("/"):
        assert page_url("nav") == "/nav"
        assert nav_url(endpoint("system", 12)) == "/nav?from=system:12"
        assert nav_url(None, endpoint("black_hole", 3)) == "/nav?to=black_hole:3"
        assert page_url("nav", **{"from": "system:1", "to": "nebula:2"}) == \
            "/nav?from=system:1&to=nebula:2"


# --- Real database, in-process ------------------------------------------------------------

@pytest.fixture
def db_app(mysql_config):
    class RealConfig(Config):
        MYSQL_CONFIG = mysql_config
        WRITE_MYSQL_CONFIG = mysql_config
        CONTROL_MYSQL_CONFIG = mysql_config
        SESSION_COOKIE_SECURE = False
        SECRET_KEY = "test-secret"

    application = create_app(RealConfig)
    application.testing = True
    return application


@pytest.fixture
def db_client(db_app):
    return db_app.test_client()


def _system_config(star_type):
    cfg = SystemConfig()
    cfg.STAR_TYPE = star_type
    cfg.PLANETS = False
    cfg.BINARY_SYSTEM = False
    return cfg


def _two_system_sector(mysql_config, name="Test Sector"):
    sector = SpaceSector(name, edge_ly=10.0)
    for star_type, position in (("G2V", (1.0, 1.0, 1.0)), ("M5V", (-2.0, 0.5, 3.0))):
        cfg = _system_config(star_type)
        sector.add_system(StarSystem(system_config=cfg), position=position, system_config=cfg)
    sector_id = store.save_sector(sector, config=mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        rows = conn.execute("SELECT id, name FROM star_systems WHERE sector_id = ? ORDER BY id",
                            (sector_id,)).fetchall()
    finally:
        conn.close()
    return sector_id, rows


def test_real_sector_page_and_nav(db_client, mysql_config, monkeypatch):
    def no_http(*args, **kwargs):
        raise AssertionError("HTTP transport used inside a Flask request")
    monkeypatch.setattr(apiclient, "_http_transport", no_http)
    sector_id, systems = _two_system_sector(mysql_config)

    resp = db_client.get(f"/sector/{pid('sector', sector_id)}")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    for row in systems:
        assert escape(row["name"]) in html
    assert len(_scene(db_client, f"/sector/{pid('sector', sector_id)}")["stars"]) == 2

    html = db_client.get("/nav").get_data(as_text=True)
    assert f'<option value="{pid("sector", sector_id)}">Test Sector</option>' in html
    html = db_client.get(f"/nav?from_sector={pid('sector', sector_id)}").get_data(as_text=True)
    assert f'value="system:{pid("system", systems[0]["id"])}"' in html

    origin, destination = systems[0]["id"], systems[1]["id"]
    resp = db_client.get(f"/nav?from=system:{pid('system', origin)}&to=system:{pid('system', destination)}")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert "Direct Course" in html and "Same sector" in html and "NAV Map" in html
    assert 'class="nav-route"' not in html  # UX.70: a direct hop lists no route


def test_real_sector_page_unknown_id_is_404(db_client, mysql_config):
    _two_system_sector(mysql_config)
    resp = db_client.get("/sector/999999999")
    assert resp.status_code == 404
    assert "Traceback" not in resp.get_data(as_text=True)


def test_real_sector_page_with_galaxy_placement_renders_neighbor_indicators(db_client, mysql_config):
    from planetgen.galaxy.frame import galactic_radius_pc
    from planetgen.galaxy.spherical import sector_position_pc

    edge_pc = 3.526
    address = (5, 1, 20)
    position = sector_position_pc(*address, edge_pc)
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            sector_id = store.insert_sector(conn, SpaceSector(name="Placed Sector"), galaxy_position={
                "center_x_pc": position[0], "center_y_pc": position[1], "center_z_pc": position[2],
                "galactic_radius_pc": galactic_radius_pc(position),
                "shell_index": address[0], "band_index": address[1], "wedge_index": address[2],
            })
    finally:
        conn.close()

    resp = db_client.get(f"/sector/{pid('sector', sector_id)}")
    assert resp.status_code == 200
    scene = _scene(db_client, f"/sector/{pid('sector', sector_id)}")
    assert len(scene["neighbors"]) > 0
    for entry in scene["neighbors"]:
        assert entry["exists"] is False  # nothing else was ever placed
        assert entry["designation"]
        assert "href" not in entry


def test_real_sector_page_lists_and_maps_every_phenomenon_type(db_client, mysql_config):
    from planetgen.generation.phenomena.rogue import InterstellarComet, RoguePlanet
    from planetgen.generation.phenomena.supernova_remnant import SupernovaRemnant

    sector = SpaceSector(name="Phenomena Contents Sector", edge_ly=40.0)
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    cfg.PLANETS = False
    sector.add_system(StarSystem(system_config=cfg), system_config=cfg)
    remnant = SupernovaRemnant(SystemConfig())
    remnant.compact_remnant = None
    entries = [
        sector.add_phenomenon(remnant, "supernova-remnant"),
        sector.add_phenomenon(RoguePlanet(SystemConfig()), "rogue-planet"),
        sector.add_phenomenon(InterstellarComet(SystemConfig()), "comet"),
    ]
    sector_id = store.save_sector(sector, config=mysql_config, galaxy_position={
        "center_x_pc": 500.0, "center_y_pc": 200.0, "center_z_pc": 10.0,
        "galactic_radius_pc": (500.0 ** 2 + 200.0 ** 2 + 10.0 ** 2) ** 0.5,
    })

    html = db_client.get(f"/sector/{pid('sector', sector_id)}").get_data(as_text=True)
    contents = html.split('id="contents-heading">Contents</h2>', 1)[1].split("</section>", 1)[0]
    conn = store.get_connection(mysql_config)
    try:
        system_name = conn.execute("SELECT name FROM star_systems WHERE sector_id = ?",
                                   (sector_id,)).fetchone()["name"]
    finally:
        conn.close()
    for name in [system_name] + [entry.phenomenon.name for entry in entries]:
        assert escape(name) in contents
    for label in ("Supernova Remnant", "Rogue Planet", "Interstellar Comet", "Star System"):
        assert label in contents
    kinds = {cloud["kind"] for cloud in _scene(db_client, f"/sector/{pid('sector', sector_id)}")["clouds"]}
    assert {"supernovaRemnant", "roguePlanet", "interstellarComet"} <= kinds


def test_real_sector_page_escapes_its_name(db_client, mysql_config):
    sector = SpaceSector('"><img src=x onerror=alert(1)>', edge_ly=10.0)
    cfg = _system_config("G2V")
    sector.add_system(StarSystem(system_config=cfg), position=(0.0, 0.0, 0.0), system_config=cfg)
    sector_id = store.save_sector(sector, config=mysql_config)
    resp = db_client.get(f"/sector/{pid('sector', sector_id)}")
    assert resp.status_code == 200
    assert "<img src=x onerror=alert(1)>" not in resp.get_data(as_text=True)


def test_real_admin_action_error_shows_on_the_page(db_client, mysql_config):
    """A real admin session reaches the admin API in-process: generating
    around an unplaced sector fails with the API's own message, shown on
    the page next to the form (no redirect)."""
    sector_id, _systems = _two_system_sector(mysql_config)
    _username, first_password = adminAuth.bootstrap_control_schema(mysql_config)
    resp = db_client.post("/api/auth/login", json={
        "username": adminAuth.DEFAULT_ADMIN_USERNAME, "password": first_password})
    assert resp.status_code == 200
    resp = db_client.post("/api/auth/change-credentials", json={
        "current_password": first_password,
        "new_username": "sector-admin", "new_password": "a-strong-test-password-123"})
    assert resp.status_code == 200

    html = db_client.get(f"/sector/{pid('sector', sector_id)}").get_data(as_text=True)
    assert "never been placed in a galaxy" in html  # no generate form for an unplaced sector
    token_value = _csrf(db_client.application, db_client)
    resp = db_client.post(f"/sector/{pid('sector', sector_id)}",
                          data={"action": "generate_neighborhood", csrf.FIELD_NAME: token_value})
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200
    assert '<p class="error" role="alert">' in html
    assert "Traceback" not in html


# --- NAV links and pick mode (MAP.21, design doc sections 9.1-9.2) ----------------

def test_sector_map_page_offers_start_here_and_end_here_without_a_pick(client, fake):
    assert "pick-banner" not in client.get("/sector/5").get_data(as_text=True)


def nav_url_for(app, origin, destination):
    with app.test_request_context():
        return nav_url(origin=origin, destination=destination)


def test_pick_destination_mode(app, client, fake):
    html = client.get("/sector/5?pick=to&from=system:12").get_data(as_text=True)
    banner = re.search(r'<p class="pick-banner".*?</p>', html, re.S).group(0)
    assert "Choosing a destination" in banner and "End Here" in banner
    assert f'href="{escape(nav_url_for(app, "system:12", None))}">Cancel</a>' in banner
    assert 'data-pick="to"' in html and 'data-keep-value="system:12"' in html


def test_pick_start_mode_without_the_other_end(app, client, fake):
    html = client.get("/sector/5?pick=from").get_data(as_text=True)
    assert "Choosing a start" in html
    assert f'href="{escape(nav_url_for(app, None, None))}">Cancel</a>' in html
    assert 'data-pick="from"' in html


def test_a_body_can_be_a_nav_endpoint(client, fake):
    """NAV.16: a course may start or end at a body inside a system."""
    resp = client.get("/nav?from=planet:3&to=system:1002")
    html = resp.get_data(as_text=True)
    assert resp.status_code == 200, html[:400]
    assert ("get_nav", DB, "planet:3", "system:1002") in fake.calls
    assert "Aster III" in html
    assert "Out of the system" in html and "Between systems" in html and "Same warp and fold tables." in html
    assert client.get("/nav?from=planet:99&to=system:1002").status_code == 404
    assert client.get("/nav?from=sector:5&to=system:1002").status_code == 404


@pytest.mark.parametrize("query", ["pick=sideways", "pick=to&from=ship:3", "pick=to&from=system:x"])
def test_bad_pick_mode_is_ignored(client, fake, query):
    resp = client.get(f"/sector/5?{query}")
    assert resp.status_code == 200
    html = resp.get_data(as_text=True)
    assert "pick-banner" not in html
    assert "pick-banner" not in html


# --- Bright stars waiting in an unfilled neighbor -----------------------------------

def test_unfilled_neighbor_lists_its_waiting_bright_stars(client, fake):
    fake.sectors[5]["neighbors"].append({
        "direction_pc": (0.0, 1.0, 0.0), "shell_index": 5, "band_index": 1, "wedge_index": 22,
        "designation": "ABD", "exists": False,
    })
    fake.bright_stars[(5, 1, 22)] = [
        {"star_type": f"B{i}V", "luminosity_sol": 9000.0 - i} for i in range(7)
    ]
    scene = _scene(client, "/sector/5")
    existing, unfilled = scene["neighbors"]
    assert "brightStars" not in existing
    assert unfilled["brightStarCount"] == 7
    assert unfilled["brightStars"][0] == "B0V, 9,000 L\u2609"
    assert len(unfilled["brightStars"]) == 5
    # Only the unfilled cell is asked about.
    assert [c for c in fake.calls if c[0] == "get_bright_stars_in_cell"] == [
        ("get_bright_stars_in_cell", 5, 1, 22)]


def test_bright_stars_fail_open(client, fake, monkeypatch):
    fake.sectors[5]["neighbors"].append({
        "direction_pc": (0.0, 1.0, 0.0), "shell_index": 5, "band_index": 1, "wedge_index": 22,
        "designation": "ABD", "exists": False,
    })

    def broken(*args):
        raise apiclient.ApiError("down")
    monkeypatch.setattr(apiclient, "get_bright_stars_in_cell", broken)
    assert "brightStars" not in _scene(client, "/sector/5")["neighbors"][1]


# --- Map picks on the NAV page (MAP.22) and "Show on Galaxy Map" (MAP.25) ---------------

def _map_picks(html):
    match = re.search(r'<section class="panel" aria-labelledby="(?:map-picks|plan)-heading">.*?</section>', html, re.S)
    return match.group(0) if match else ""


def test_nav_origin_step_offers_map_picks(client, fake):
    picks = _map_picks(client.get("/nav").get_data(as_text=True))
    assert "Plan a course" in picks and "Start from" in picks  # UX.71: one card
    assert "Choose a starting sector" not in client.get("/nav").get_data(as_text=True)
    assert 'href="/galaxy?pick=from">Pick on Galaxy Map</a>' in picks
    assert "Pick in this sector" not in picks  # no other endpoint yet
    picks = _map_picks(client.get("/nav?to=system:2001").get_data(as_text=True))
    assert 'href="/sector/9?pick=from&amp;to=system:2001">Pick in this sector</a>' in picks
    assert 'href="/galaxy?pick=from&amp;to=system:2001">Pick on Galaxy Map</a>' in picks
    picks = _map_picks(client.get("/nav?to=nebula:3").get_data(as_text=True))
    assert "Pick in this sector" not in picks  # a phenomenon has no sector
    assert 'href="/galaxy?pick=from&amp;to=nebula:3"' in picks


def test_nav_destination_step_offers_map_picks(client, fake):
    picks = _map_picks(client.get("/nav?from=system:1001").get_data(as_text=True))
    assert "Or pick a destination on a map" in picks
    assert 'href="/sector/5?pick=to&amp;from=system:1001">Pick in this sector</a>' in picks
    assert 'href="/galaxy?pick=to&amp;from=system:1001">Pick on Galaxy Map</a>' in picks


def test_nav_course_has_no_map_picks(client, fake):
    assert _map_picks(client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)) == ""


def test_nav_bad_preset_destination_is_404(client, fake):
    assert client.get("/nav?to=system:999").status_code == 404


def test_sector_page_shows_it_on_the_galaxy_map(client, fake):
    from planetgen.galaxy.spherical import provisional_sector_designation

    html = client.get("/sector/5").get_data(as_text=True)
    designation = provisional_sector_designation(5, 1, 20)
    assert f'href="/galaxy?sector={designation}">Show on Galaxy Map</a>' in html
    fake.sectors[5] = _sector_detail(placed=False)
    assert "Show on Galaxy Map" not in client.get("/sector/5").get_data(as_text=True)


def test_galaxy_map_redirects(client, fake):
    from planetgen.galaxy.spherical import provisional_sector_designation

    designation = provisional_sector_designation(5, 1, 20)
    resp = client.get("/sector/5/galaxy")
    assert resp.status_code == 302 and resp.headers["Location"].endswith(f"/galaxy?sector={designation}")
    resp = client.get("/system/1001/galaxy")
    assert resp.status_code == 302 and resp.headers["Location"].endswith(f"/galaxy?sector={designation}")
    assert client.get("/system/3000/galaxy").headers["Location"].endswith("/galaxy")
    assert client.get("/sector/404/galaxy").status_code == 404
    fake.sectors[5] = _sector_detail(placed=False)
    assert client.get("/sector/5/galaxy").headers["Location"].endswith("/galaxy")


# --- Bookmarks (MAP.23) and the NAV page's Bookmarks select (MAP.22) ------------------

def _bookmark_button(html):
    match = re.search(r'<button type="button" class="btn btn-small btn-secondary btn-bookmark" data-bookmark-toggle[^>]*>[^<]*</button>',
                      html, re.S)
    return match.group(0) if match else ""


def test_sector_page_has_a_bookmark_button(client, fake):
    from planetgen.galaxy.spherical import provisional_sector_designation

    html = client.get("/sector/5").get_data(as_text=True)
    assert re.search(r'<script type="module" src="/static/bookmarks.js\?v=[^"]+"></script>', html)
    button = _bookmark_button(html)
    designation = provisional_sector_designation(5, 1, 20)
    for attribute in (f'data-bookmark-db="{DB}"', 'data-bookmark-kind="sector"',
                      f'data-bookmark-value="{designation}"', 'data-bookmark-name="Fake Sector"',
                      'data-bookmark-url="/sector/5"', 'data-bookmark-sector-id="5"', 'aria-pressed="false"'):
        assert attribute in button
    # Shown and wired by the script; bookmarks live in the browser.
    assert " hidden>" in button and "☆</button>" in button
    # No galaxy address: keyed by its page instead.
    fake.sectors[5] = _sector_detail(placed=False)
    assert 'data-bookmark-value="/sector/5"' in _bookmark_button(client.get("/sector/5").get_data(as_text=True))


def _nav_bookmarks(html):
    match = re.search(r'<form class="search-form nav-bookmarks" data-bookmarks-nav[^>]*>.*?</form>', html, re.S)
    return match.group(0) if match else ""


def test_nav_origin_step_has_a_bookmarks_select(client, fake):
    html = client.get("/nav?to=system:2001").get_data(as_text=True)
    assert re.search(r'<script type="module" src="/static/bookmarks.js\?v=[^"]+"></script>', html)
    form = _nav_bookmarks(_map_picks(html))
    for attribute in (f'data-bookmark-db="{DB}"', 'data-nav-url="/nav"', 'data-pick="from"',
                      'data-keep-name="to"', 'data-keep-value="system:2001"'):
        assert attribute in form
    assert " hidden>" in form  # until bookmarks.js finds bookmarks to offer
    assert '<select name="bookmark"></select>' in form
    assert ">Use as start</button>" in form
    assert 'data-keep-value=""' in _nav_bookmarks(client.get("/nav").get_data(as_text=True))


def test_nav_destination_step_has_a_bookmarks_select(client, fake):
    form = _nav_bookmarks(client.get("/nav?from=system:1001").get_data(as_text=True))
    assert 'data-pick="to"' in form and 'data-keep-name="from"' in form
    assert 'data-keep-value="system:1001"' in form
    assert ">Use as destination</button>" in form


def test_nav_course_offers_bookmarks_for_either_end(client, fake):
    """NAV.40: once both ends are set, a bookmark can replace either."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert re.search(r'<script type="module" src="/static/bookmarks.js\?v=[^"]+"></script>', html)
    group = re.search(r'<section class="panel"[^>]*data-bookmarks-nav-group hidden>.*?</section>', html, re.S)
    assert group, "the Change an End section, hidden until bookmarks.js fills it"
    forms = re.findall(r'<form class="search-form nav-bookmarks" data-bookmarks-nav[^>]*>.*?</form>', group.group(0), re.S)
    assert len(forms) == 2
    assert 'data-pick="from"' in forms[0] and 'data-keep-name="to"' in forms[0]
    assert 'data-keep-value="system:1002"' in forms[0] and "New start" in forms[0]
    assert 'data-pick="to"' in forms[1] and 'data-keep-name="from"' in forms[1]
    assert 'data-keep-value="system:1001"' in forms[1] and "New destination" in forms[1]


def test_sector_pick_mode_has_a_bookmarks_menu_that_keeps_the_pick(client, fake):
    """NAV.40: the sector page offers bookmarks while picking, carrying
    the pick for static/bookmarks.js."""
    html = client.get("/sector/5?pick=to&from=system:1001").get_data(as_text=True)
    menu = re.search(r'<details class="bookmarks-menu pick-bookmarks"[^>]*>', html, re.S)
    assert menu
    for attribute in ('data-bookmarks-menu', 'data-pick="to"', 'data-keep-name="from"',
                      'data-keep-value="system:1001"', 'data-nav-url="/nav"', f'data-bookmark-db="{DB}"'):
        assert attribute in menu.group(0)
    assert "pick-bookmarks" not in client.get("/sector/5").get_data(as_text=True)


def test_nav_result_orders_summary_map_route_then_travel_times(client, fake):
    """UX.70: summary, map, route, then the travel times in one collapsed section."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    order = [html.index(marker) for marker in ('id="course-heading"', "NAV Map", 'id="route-heading"', 'id="times-heading"')]
    assert order == sorted(order)
    times = re.search(r'<section class="panel" aria-labelledby="times-heading".*?</section>', html, re.S).group(0)
    assert "<details>" in times and "<details open" not in times
    assert 'data-travel-mode="warp"' in times and 'data-travel-mode="fold"' in times
    assert re.search(r'<script type="module" src="/static/navtimes.js\?v=[^"]+"></script>', html)


def test_nav_route_shows_the_longest_hop_and_unknown_space_jumps(client, fake):
    """NAV.12: the longest hop is shown, and so is any jump through unfilled sectors."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "Longest hop 2.25 ly" in html and "unknown space" not in html
    fake.nav_unknown_space = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "1 jump crosses unknown space" in html


def test_nav_map_and_galaxy_course_flag_the_unknown_space_hop(client, fake):
    """NAV.36: the NAV page's map draws the unknown-space hop apart (red, glowing) and the Galaxy Map's course points say which hop arrives
    through unknown space."""
    from planetgen.web.nav_page import galaxy_course

    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "navmap-route-unknown" not in html
    fake.nav_unknown_space = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'class="navmap-route-line navmap-route-unknown"' in html and "red, dashed and glowing" in html
    fake.nav_galaxy_scope = True
    with client.application.test_request_context("/galaxy"):
        flags = [point["hopUnknown"] for point in galaxy_course("system:1001", "system:2001")["points"]]
    assert flags == [False, False, True]          # the fake route's second hop is the unknown one
    fake.nav_unknown_space = False
    with client.application.test_request_context("/galaxy"):
        assert not any(point["hopUnknown"] for point in galaxy_course("system:1001", "system:2001")["points"])


def test_nav_route_names_a_stop_in_unknown_space_by_its_kind_and_does_not_link_it(client, fake):
    """NAV.47: a stepping stone in unfilled space is named from the route, is no link, and is on the map."""
    fake.nav_stone = True
    fake.nav_unknown_space = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert '<span class="nav-stone">Black hole in uncharted sector ABC</span>' in html
    assert ">Black hole in uncharted sector ABC</a>" not in html
    assert "navmap-stone" in html
    assert "Black hole in uncharted sector ABC" in html


def test_nav_route_shows_hop_and_total_times_and_takes_a_stay(client, fake):
    """NAV.11: the route panel lists the time of each hop and of the whole route, and a stay per stop recalculates."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "Warp 1: 1 year" in html and "Warp 1: 2 years" in html          # per hop
    assert "3 years, 2 days" in html and "Warp travel time by the route" in html   # in total
    assert 'name="stay"' in html
    html = client.get("/nav?from=system:1001&to=system:1002&stay=30").get_data(as_text=True)
    assert ("get_nav", "test_db", "system:1001", "system:1002", 30.0) in fake.calls or \
        any(call[0] == "get_nav" and call[-1] == 30.0 for call in fake.calls)
    assert 'value="30"' in html and "30m at each of the" in html
    html = client.get("/nav?from=system:1001&to=system:1002&stay=-5").get_data(as_text=True)
    assert "must be a number of minutes" in html


def test_nav_draws_the_course_diagram_below_the_map_and_above_the_route_list(client, fake):
    """NAV.67: the route as a ribbon of stops, after the NAV map and before the route list, a link on each stop with a page."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert html.index("navmap-viewport") < html.index('id="course-diagram-heading"') < html.index('id="route-heading"')
    diagram = re.search(r'<section class="panel nav-diagram".*?</section>', html, re.S).group(0)
    assert diagram.count('class="nav-diagram-svg') == 3 and diagram.count('class="nav-diagram-stop"') == 3 * 3
    assert 'href="/system/' in diagram and "1.25 ly" in diagram and "2.25 ly" in diagram
    assert "unknown space" not in diagram


def test_nav_course_diagram_marks_an_unknown_space_hop_and_does_not_link_a_stop_in_unknown_space(client, fake):
    """NAV.67, NAV.36: a hop through unknown space is red and in words; a stop in unknown space is no link."""
    fake.nav_stone = True
    fake.nav_unknown_space = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    diagram = re.search(r'<section class="panel nav-diagram".*?</section>', html, re.S).group(0)
    assert "nav-diagram-hop-unknown" in diagram and "crosses unknown space" in diagram
    assert "Black hole in uncharted sector ABC" in diagram
    assert diagram.count("<a ") == 2 * 3                                  # the stop in unknown space has no page


def test_nav_course_diagram_draws_the_neighbours_and_says_a_link_is_not_a_travel_lane(client, fake):
    """NAV.68: with the route's graph, stubs round the stops, the 'and N more' of a stop the cap cut, an arc between two stops that are
    neighbours but no hop, and the page says a link is a neighbor relation and not a travel lane."""
    fake.nav_graph = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    diagram = re.search(r'<section class="panel nav-diagram".*?</section>', html, re.S).group(0)
    assert diagram.count('class="nav-diagram-neighbour nav-diagram-stub"') >= 3 * 3
    assert diagram.count('class="nav-diagram-neighbour nav-diagram-link"') >= 2 and "and 4 more" in diagram
    assert "a link is a neighbor relation, not a travel lane" in diagram and "Neighbor (not a travel lane)" in diagram
    fake.nav_graph = False
    plain = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "nav-diagram-stub" not in plain and "neighbor relation" not in plain


def test_nav_hides_the_route_when_it_is_the_direct_hop(client, fake):
    """UX.70: Optimal Route would only list the two ends again (and the Course Diagram, the same two stops)."""
    fake.nav_direct_hop = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'id="route-heading"' not in html and 'class="nav-route"' not in html and 'id="course-diagram-heading"' not in html
    assert 'id="course-heading"' in html


def test_sector_header_chips_are_facts_only(client, fake):
    """UX.65: the chips hold only counts; the region is a plain line in the
    header, and the comet estimate is a Details line under the map."""
    fake.sectors[5]["interstellar_debris_count"] = 1.5e14
    html = client.get("/sector/5").get_data(as_text=True)
    chips = re.search(r'<p class="badges">(.*?)</p>', html, re.S).group(1)
    assert "<a " not in chips and "interstellar" not in chips and "Quadrant" not in chips
    assert re.search(r'<p class="location">In the Vang Zarh Region, part of Vang Reach</p>', html)
    assert re.search(r'<p class="hint sector-details"><strong>Details:</strong> About', html)



def test_a_sector_inside_a_superbubble_says_so_under_its_map(client, fake):
    """GEN.254: the cavity's size, the distance from its center, its gas, and that no molecular cloud survives."""
    assert 'id="superbubble"' not in client.get("/sector/5").get_data(as_text=True)
    fake.sectors[5]["superbubble"] = {"radius_pc": 180.5, "ambient_density_cm3": 0.005, "temperature_k": 1.0e6,
                                      "center_distance_pc": 42.0}
    html = client.get("/sector/5").get_data(as_text=True)
    text = re.search(r'<p class="hint sector-details" id="superbubble">(.*?)</p>', html, re.S).group(1)
    assert "361 pc across" in text and "42 pc from its center" in text
    assert "1e+06 K" in text and "0.005 atoms per cm" in text and "no molecular cloud survives" in text


def test_nav_route_runs_left_to_right_with_the_hop_after_each_stop(client, fake):
    """UX.35: a stop, then the hop to the next one; the last stop has none; still an ordered list."""
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    route = re.search(r'<ol class="nav-route"[^>]*>.*?</ol>', html, re.S).group(0)
    assert 'role="list"' in route
    assert re.findall(r'class="nav-hop[^"]*"', route) == ['class="nav-hop"', 'class="nav-hop"']
    assert "1.25 ly" in route and "2.25 ly" in route
    # NAV.42: each hop leads with its course to the next stop; the last stop has none.
    assert "045 mark 012, 1.25 ly" in route and "000 mark 350, 2.25 ly" in route
    assert route.index("Alpha") < route.index("1.25 ly") < route.index("Waypoint") < route.index("2.25 ly") < route.index("Other")
    assert "nav-all-stops" not in html.split('id="route-heading"')[1].split("</section>")[0]  # three stops: no collapse
    fake.nav_unknown_space = True
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'class="nav-hop nav-hop-unknown"' in html


def test_a_long_route_shows_its_ends_its_longest_hop_and_every_unknown_hop():
    from planetgen.web.nav_page import ROUTE_COLLAPSE_AT, _route_short_list

    count = ROUTE_COLLAPSE_AT + 6
    stops = [{"name": f"S{i}", "url": f"/system/{i}"} for i in range(count)]
    hops = [{"distance_ly": 1.0, "unknown_space": False} for _ in range(count - 1)]
    hops[6]["distance_ly"] = 9.0       # the longest hop: stops 6 and 7
    hops[10]["unknown_space"] = True   # an unknown-space hop: stops 10 and 11
    short = _route_short_list(stops, {"hops": hops})
    assert [item["name"] for item in short] == ["S0", "S6", "S7", "S10", "S11", f"S{count - 3}", f"S{count - 2}", f"S{count - 1}"]
    assert [bool(item["gap_before"]) for item in short] == [False, True, False, True, False, False, False, False]
    assert _route_short_list(stops[:ROUTE_COLLAPSE_AT], {"hops": hops}) is None


def test_nav_chart_is_for_admins_and_the_route_page_links_to_it_only_for_them(client, fake):
    """NAV.48: the link to chart the sectors that block a course shows only to a logged-in admin, and only when a hop is unknown."""
    fake.nav_unknown_space = True
    assert "Chart those sectors" not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    response = client.get("/nav/chart?from=system:1001&to=system:1002")
    assert response.status_code == 302 and "/login" in response.headers["Location"]

    _log_in(client, fake)
    html = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert re.search(r'<a href="/nav/chart\?[^"]*">Chart those sectors', html)
    fake.nav_unknown_space = False
    assert "Chart those sectors" not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)


def test_nav_chart_page_shows_the_plan_and_posts_the_job_to_the_generate_page(client, fake):
    _log_in(client, fake)
    html = client.get("/nav/chart?from=system:1001&to=system:1002").get_data(as_text=True)

    assert "2 hops of the route cross unknown space" in html and "fills in 2 sectors" in html
    assert "1 uncharted cell on the line lies outside the galaxy" in html
    assert "No route through charted space exists" in html
    form = re.search(r'<form method="post" action="/admin/generate".*?</form>', html, re.S).group(0)
    assert f'name="{csrf.FIELD_NAME}"' in form
    for field in ('name="action" value="galaxy"', 'name="mode" value="course"',
                  'name="course_from" value="system:1001"', 'name="course_to" value="system:1002"'):
        assert field in form
    assert "course_border" not in form and "course_confirm" not in form
    assert ("get_nav_chart", DB, "system:1001", "system:1002", False) in fake.calls


def test_nav_chart_border_confirmation_and_bypass(client, fake):
    _log_in(client, fake)
    html = client.get("/nav/chart?from=system:1001&to=system:1002&border=1").get_data(as_text=True)
    assert "fills in 5 sectors (a border of one cell included)" in html
    assert 'name="course_border" value="1"' in html and ("get_nav_chart", DB, "system:1001", "system:1002", True) in fake.calls

    fake.nav_chart = {**fake.nav_chart, "confirm_over": 1,
                      "bypass": {"found": True, "distance_ly": 55.0, "checked": True}}
    html = client.get("/nav/chart?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'name="course_confirm" value="1" required' in html and "need confirming" in html
    assert "A route through charted space exists, 16.9 pc (55 ly) against 12.3 pc (40 ly)" in html and "charting is optional" in html


def test_nav_chart_with_nothing_to_chart_or_no_course(client, fake):
    _log_in(client, fake)
    fake.nav_chart = {**fake.nav_chart, "unknown_hops": 0, "cells": [], "outside_galaxy": 0, "bypass": None}
    html = client.get("/nav/chart?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "nothing to chart" in html and "Chart these sectors" not in html

    fake.nav_chart_error = apiclient.ApiError("planetGen API error (400): NAV requires both endpoints to share a sector", 400)
    html = client.get("/nav/chart?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "NAV requires both endpoints to share a sector" in html and "planetGen API error" not in html
    assert client.get("/nav/chart").status_code == 302


def _adjusted(bent=True, warnings=()):
    waypoints = [{"p": [0.0, 0.0, 0.0], "kind": "start", "ref": None}]
    if bent:
        waypoints += [{"p": [0.4, 0.2, 0.0], "kind": "tangent_in", "ref": "system:1500"},
                      {"p": [0.6, 0.2, 0.0], "kind": "tangent_out", "ref": "system:1500"}]
    waypoints.append({"p": [1.0, 0.0, 0.0], "kind": "end", "ref": None})
    return {"frame": "galactic", "unit": "pc", "waypoints": waypoints, "avoided": ["system:1500", "asteroid_field:4"] if bent else [],
            "ignored_below_resolution": [], "names": {"system:1500": "Kepler", "asteroid_field:4": "Dust Ring"},
            "polyline": [[0.0, 0.0, 0.0], [0.4, 0.2, 0.0], [0.5, 0.25, 0.0], [0.6, 0.2, 0.0], [1.0, 0.0, 0.0]] if bent
            else [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            "straight_length_ly": 3.25, "length_ly": 3.45 if bent else 3.25, "extra_ly": 0.2 if bent else 0.0,
            "warnings": list(warnings),
            "warp_times": [{"warp_factor": 1, "formatted": "3 years, 6 months"}, {"warp_factor": 9, "formatted": "2 days"}],
            "passed_through": [{"ref": "nebula:2", "name": "Rose Cloud", "kind": "nebula", "note": "It is thin gas and dust, so a course passes through it.",
                                "inside_length_ly": 1.5, "column_cm2": 4.2e21}]}


def test_the_nav_page_says_how_the_course_goes_round_what_it_would_pass_too_close_to(client, fake):
    fake.nav_galaxy_scope = True
    fake.nav_adjusted = _adjusted()
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "Adjusted Course" in page
    assert ">Kepler</a> and <a" in page and ">Dust Ring</a>" in page and "of 2 objects" in page
    assert "3.25" in page and "0.2" in page and "6.2%" in page
    assert "Leave on" in page and "Warp travel time by the straight and the adjusted course" in page and "3 years, 6 months" in page
    assert "Passes through Rose Cloud for up to" in page and "4.2e+21 atoms per square centimeter" in page
    assert "short detour, not a proven shortest path" in page
    assert "on straight hops and" in page and "3.9" in page


def test_the_nav_page_says_how_many_unresolved_stars_a_course_through_the_core_crosses(client, fake):   # NAV.75
    fake.nav_galaxy_scope = True
    adjusted = _adjusted(bent=False)
    adjusted["passed_through"] = []
    adjusted["passed_through_unresolved"] = {"crossings": 738.1, "length_pc": 202.0, "length_ly": 659.0,
                                             "unresolved_systems": 1.5e7, "cells": 51}
    fake.nav_adjusted = adjusted
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "crosses the dense core for" in page and "about 740 stars are too faint to be drawn" in page
    assert "cannot go round the rest" in page
    del adjusted["passed_through_unresolved"]
    assert "dense core" not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)


def test_the_nav_page_says_a_course_inside_a_system_is_aimed_where_the_body_will_be(client, fake):
    fake.nav_system_scope = True
    adjusted = _adjusted(bent=False)
    adjusted.update(frame="system", unit="km", passed_through=[], moving_end=True)
    fake.nav_adjusted = adjusted
    page = client.get("/nav?from=planet:3&to=planet:4").get_data(as_text=True)
    assert "Adjusted Course" in page
    assert "Aimed at" in page and "where it will be on arrival" in page and "warp 1, 3 years, 6 months" in page


def test_the_nav_page_says_so_when_nothing_bends_the_course(client, fake):
    fake.nav_galaxy_scope = True
    adjusted = _adjusted(bent=False)
    adjusted["passed_through"] = []
    fake.nav_adjusted = adjusted
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "Adjusted Course" in page and "the direct course stands" in page
    assert "Leave on" not in page and "Warp travel time by the straight and the adjusted course" not in page


def test_a_warning_of_the_planner_is_said_in_words(client, fake):
    fake.nav_galaxy_scope = True
    fake.nav_adjusted = _adjusted(bent=False, warnings=["overlap_fallback"])
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "overlap, so the course is not bent" in page and "the direct course stands" not in page


def test_no_adjusted_panel_when_the_api_sends_none(client, fake):
    fake.nav_galaxy_scope = True
    assert "Adjusted Course" not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)


def test_the_nav_map_draws_the_bent_course_and_the_galaxy_maps_course_carries_it(client, fake):  # NAV.28
    from planetgen.web.nav_page import galaxy_course

    fake.nav_galaxy_scope = True
    fake.nav_adjusted = _adjusted()
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'class="navmap-bent-line"' in page and "The course bent round a keep-out sphere." in page
    with client.application.test_request_context("/galaxy"):
        course = galaxy_course("system:1001", "system:2001")
    assert len(course["adjusted"]) == 1 and len(course["adjusted"][0]) == 5
    assert course["adjusted"][0][1] == {"x": 0.4, "y": 0.2, "z": 0.0}

    fake.nav_adjusted = _adjusted(bent=False)
    assert 'class="navmap-bent-line"' not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    with client.application.test_request_context("/galaxy"):
        assert galaxy_course("system:1001", "system:2001")["adjusted"] == []


def test_a_course_page_carries_the_save_button_the_record_and_the_courses_list(client, fake):  # NAV.4, NAV.18
    import json
    import re as _re

    fake.nav_galaxy_scope = True
    fake.nav_adjusted = _adjusted()
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert "savedcourses.js" in page and "data-course-save-button" in page and "data-courses-list" in page
    assert page.count('data-course-db="') == 2
    raw = _re.search(r'data-course-result="([^"]*)"', page).group(1)
    import html as _html
    record = json.loads(_html.unescape(raw))
    assert record["origin"] == {"ref": "system:1001", "name": "Start 1001"}
    assert record["destination"]["ref"] == "system:1002"
    assert set(record["direct"]) == {"distance_ly", "bearing_deg", "mark_deg"}
    assert record["route"]["path"][0] == "1001" and record["route"]["path"][-1] == "1002" and record["route"]["hops"]
    assert record["adjusted"]["avoided"] == ["system:1500", "asteroid_field:4"]
    assert [hop["unknown_space"] for hop in record["route"]["hops"]] == [False, False]   # NAV.39: the flag is kept for each hop
    landing = client.get("/nav").get_data(as_text=True)
    assert "data-courses-list" in landing and "data-course-save-button" not in landing


def test_a_saved_course_keeps_which_hops_were_unknown_space(client, fake):  # NAV.39
    import html as _html
    import json
    import re as _re

    fake.nav_galaxy_scope = True
    fake.nav_unknown_space = True
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    record = json.loads(_html.unescape(_re.search(r'data-course-result="([^"]*)"', page).group(1)))
    assert [hop["unknown_space"] for hop in record["route"]["hops"]] == [False, True]


def _system_leg(kind, system_id, from_ref, to_ref, bent=True):
    au = 149597870.7
    points = [[-120.0 * au, 0.0, 0.0], [-2.0 * au, 0.5 * au, 0.0], [0.4 * au, 0.0, 0.0]] if bent else [[-120.0 * au, 0.0, 0.0], [0.4 * au, 0.0, 0.0]]
    waypoints = [{"p": points[0], "kind": "start", "ref": None}]
    if bent:
        waypoints += [{"p": points[1], "kind": "tangent_in", "ref": "star:7"}]
    waypoints.append({"p": points[-1], "kind": "end", "ref": None})
    return {"kind": kind, "from": from_ref, "to": to_ref, "system_id": system_id,
            "from_km": points[0], "to_km": points[-1],
            "direct": {"distance_ly": 0.001, "bearing_deg": 90.0, "mark_deg": 0.0, "frame": "system"},
            "adjusted": {"polyline": points, "waypoints": waypoints, "avoided": ["star:7"] if bent else [], "names": {"star:7": "Hot Star"},
                         "aimed_at": [0.45 * au, 0.0, 0.0], "moving_end": True}}


def test_the_legs_of_a_course_in_a_system_are_handed_to_that_systems_view(client, fake):  # NAV.22
    from planetgen.web.nav_page import system_course

    fake.nav_galaxy_scope = True
    fake.nav_legs = [_system_leg("into", 1002, "system:1002", "planet:4"), _system_leg("out", 1001, "planet:3", "system:1001")]
    with client.application.test_request_context("/system/1002"):
        course = system_course(1002, "system:1001", "system:1002")
        assert course["navUrl"] == "/nav?from=system:1001&to=system:1002"
        (leg,) = course["legs"]
        assert (leg["kind"], leg["label"], leg["from"], leg["to"]) == ("into", "Into the system", "the heliopause", "Other")
        assert len(leg["points"]) == 3 and leg["bent"] is True and leg["avoided"] == ["Hot Star"] and leg["aimed"] is not None
        assert leg["length_au"] == pytest.approx(120.0 + 2.0 + 2.4, rel=0.05)
        # Another system of the course, and one the course never enters, have their own legs or none.
        assert [l["kind"] for l in system_course(1001, "system:1001", "system:1002")["legs"]] == ["out"]
        assert system_course(9999, "system:1001", "system:1002") is None
        # A leg the API could not plan is the straight line between its ends, and says nothing is avoided.
        fake.nav_legs = [{**_system_leg("into", 1002, "system:1002", "planet:4", bent=False), "adjusted": None}]
        straight = system_course(1002, "system:1001", "system:1002")["legs"][0]
        assert len(straight["points"]) == 2 and straight["bent"] is False and straight["avoided"] == [] and straight["aimed"] is None


def test_a_course_page_links_to_the_system_view_of_each_system_it_has_a_leg_in(client, fake):  # NAV.22
    fake.nav_galaxy_scope = True
    fake.nav_legs = [_system_leg("out", 1001, "planet:3", "system:1001"), _system_leg("into", 1002, "system:1002", "planet:4")]
    page = client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)
    assert 'href="/system/1001?view=3d&amp;course=system:1001,system:1002">Show in start system view</a>' in page
    assert 'href="/system/1002?view=3d&amp;course=system:1001,system:1002">Show in destination system view</a>' in page
    fake.nav_legs = None
    assert "Show in system view" not in client.get("/nav?from=system:1001&to=system:1002").get_data(as_text=True)


def test_a_course_through_waypoints_joins_the_legs_at_the_waypoints(app, fake):  # NAV.49
    from planetgen.web import nav_page

    fake.nav_galaxy_scope = True
    fake.nav_adjusted = _adjusted()
    fake.systems[1003] = {**fake.systems[1002], "id": 1003, "name": "Third 1003"}
    with app.test_request_context("/galaxy"):
        course = nav_page.galaxy_course_through(["system:1001", "system:1002", "system:1003"])
    assert course["via"] is True and course["scope"] == "galaxy"
    # Each leg is origin, one stop on the way, destination; the second leg starts at the waypoint the first ended at.
    assert [point["role"] for point in course["points"]] == ["origin", "hop", "waypoint", "hop", "destination"]
    assert course["waypoints"] == [0, 2, 4]
    assert [call[2:4] for call in fake.calls if call[0] == "get_nav"] == [("system:1001", "system:1002"), ("system:1002", "system:1003")]
    assert len(course["directs"]) == 2 and course["direct"] is None
    assert course["directs"][0][1]["name"] == course["points"][2]["name"] == course["directs"][1][0]["name"]
    assert len(course["adjusted"]) == 2          # each leg's direct course bends round the same sphere in the fake
    assert course["readout"]["distance"] and [stop["name"] for stop in course["readout"]["stops"]] == [course["points"][2]["name"]]
    assert course["navUrl"] == "/nav?from=system:1001&to=system:1003"


def test_a_course_through_fewer_than_two_waypoints_is_not_drawn(app, fake):  # NAV.49
    from planetgen.web import nav_page

    with app.test_request_context("/galaxy"):
        assert nav_page.galaxy_course_through(["system:1001"]) is None
        assert nav_page.galaxy_course_through([]) is None
    assert not [call for call in fake.calls if call[0] == "get_nav"]
