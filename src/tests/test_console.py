# tests/test_console.py

"""
The engine console (OPS.437, `planetgen/console/`): the small web app that Apache proxies `/engine/` to. It signs an admin in with the site's own session, serves the live page, the event stream (OPS.436) and the work API
under `/engine/api/work`, and nothing else; the site no longer serves the event stream.

Tests that take the `mysql_config` fixture are skipped, not failed, when no MySQL test server is configured; those that take `redis_server`, when there is no Redis.
"""

import pytest

from planetgen.admin import auth as adminAuth
from planetgen.api import authz
from planetgen.api.config import Config
from planetgen.console import app as console_app
from planetgen.db import store
from planetgen.queue import eventstream, events, redisqueue
from planetgen.web.app import create_app as create_site


@pytest.fixture
def real_config(mysql_config, redis_server, monkeypatch):
    conn = store.get_control_connection(mysql_config, ensure_schema=True)
    conn.close()
    monkeypatch.setenv(store.CONTROL_DB_ENV_VAR, mysql_config.database)

    class RealConfig(Config):
        MYSQL_CONFIG = mysql_config
        WRITE_MYSQL_CONFIG = mysql_config
        CONTROL_MYSQL_CONFIG = mysql_config
        WEB_DATABASE = mysql_config.database
        SESSION_COOKIE_SECURE = False
        SECRET_KEY = "test-secret"

    return RealConfig


@pytest.fixture
def conn(redis_server):
    return redisqueue.connect(redis_server)


@pytest.fixture
def console(real_config):
    application = console_app.create_app(real_config)
    application.testing = True
    return application


@pytest.fixture
def admin_console(console, real_config, mysql_config):
    """A console client holding the session cookie the site's own login gave an admin: there is no second login."""
    site = create_site(real_config)
    site.testing = True
    site_client = site.test_client()
    _username, password = adminAuth.bootstrap_control_schema(mysql_config)
    assert site_client.post("/api/auth/login", json={"username": "admin", "password": password}).status_code == 200
    assert site_client.post("/api/auth/change-credentials", json={
        "current_password": password, "new_username": "boss", "new_password": "a-long-new-password-1",
    }).status_code == 200
    client = console.test_client()
    with site.test_request_context():
        name = authz.session_cookie_name(secure=False)
    client.set_cookie(name, site_client.get_cookie(name).value)
    return client, site_client


def test_the_page_sends_a_visitor_with_no_session_to_the_sites_login_and_shows_an_admin_the_live_page(console, admin_console):
    anonymous = console.test_client().get("/engine/")
    assert anonymous.status_code == 302 and anonymous.headers["Location"] == "/login?next=/engine/"
    page = admin_console[0].get("/engine/")
    html = page.get_data(as_text=True)
    assert page.status_code == 200 and "Job engine" in html and "/engine/static/console.js" in html
    assert page.headers["Cache-Control"] == "no-store"


def test_the_console_serves_its_own_script_and_style_and_nothing_else(console, admin_console):
    client = admin_console[0]
    assert "EventSource" in client.get("/engine/static/console.js").get_data(as_text=True)
    assert client.get("/engine/static/console.css").status_code == 200
    for path in ("/", "/admin/queue", "/api/admin/work", "/engine/nothing"):
        assert client.get(path).status_code == 404, path


def test_the_event_stream_needs_an_admin_starts_from_a_snapshot_and_replays_after_the_last_id(console, admin_console, conn, monkeypatch):
    """OPS.436, served by the console: Server-Sent Events, a `snapshot` for a first connection, the events after `Last-Event-ID` for a reconnect."""
    monkeypatch.setattr(eventstream, "SECONDS", 0.2)
    monkeypatch.setattr(eventstream, "POLL_SECONDS", 0.05)
    assert console.test_client().get("/engine/events").status_code == 401
    first = events.emit(conn, "unit.done", unit=1)
    second = events.emit(conn, "unit.done", unit=2)
    fresh = admin_console[0].get("/engine/events")
    assert fresh.mimetype == "text/event-stream" and "event: snapshot" in fresh.get_data(as_text=True)
    again = admin_console[0].get("/engine/events", headers={"Last-Event-ID": first}).get_data(as_text=True)
    assert f"id: {second}" in again and f"id: {first}" not in again and "event: snapshot" not in again


def test_the_event_stream_says_down_and_how_often_to_poll_when_redis_does_not_answer(admin_console, monkeypatch):
    monkeypatch.setattr(console_app, "_connection", lambda: None)
    body = admin_console[0].get("/engine/events").get_data(as_text=True)
    assert "event: down" in body and f'"poll_seconds":{eventstream.POLL_FALLBACK_SECONDS}' in body.replace(" ", "")


def test_the_site_no_longer_serves_the_event_stream(admin_console):
    assert admin_console[1].get("/api/admin/work/events").status_code == 404


def test_the_work_api_answers_on_the_consoles_own_prefix_for_an_admin_only(console, admin_console):
    assert console.test_client().get("/engine/api/work").status_code == 401
    body = admin_console[0].get("/engine/api/work").get_json()
    assert body["available"] is True and body["items"] == []
    assert admin_console[0].post("/engine/api/work/20260101-000000-abcdef12/control", json={"action": "cancel"}).status_code == 404
