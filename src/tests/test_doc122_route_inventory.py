# tests/test_doc122_route_inventory.py

"""
DOC.122: `docs/generated/api-routes.md` lists every route the app registers, including the ones a call registers (`edits._body_routes`
makes `DELETE /api/planets|moons|belts/<id>` and `POST .../<id>/regenerate`, which have no route decorator to find in the source).
The inventory reads its routes from the blueprints themselves, so the test holds it to the real app's own route table.
"""

import importlib.util
import os

import pytest

from planetgen.api.config import Config
from planetgen.web.app import create_app

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_spec = importlib.util.spec_from_file_location("build_reference_inventory", os.path.join(ROOT, "scripts", "build_reference_inventory.py"))
inventory = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(inventory)

pytestmark = pytest.mark.db


def _app_routes(mysql_config):
    class TestConfig(Config):
        MYSQL_CONFIG = mysql_config
        WRITE_MYSQL_CONFIG = mysql_config
        CONTROL_MYSQL_CONFIG = mysql_config
        RATELIMIT_ENABLED = False

    app = create_app(TestConfig)
    return {(rule.rule, ", ".join(name for name in inventory._METHOD_ORDER if name in rule.methods))
            for rule in app.url_map.iter_rules() if rule.rule.startswith("/api")}


def test_every_route_of_the_app_has_a_row_and_every_row_is_a_route_of_the_app(mysql_config):
    listed = {(route, methods) for route, methods, _file, _function, _text in inventory._registered_routes()}
    assert listed == _app_routes(mysql_config)


def test_the_page_names_the_routes_a_call_registers():
    page = inventory.api_routes()
    for plural in ("planets", "moons", "belts"):
        assert f"| `/api/{plural}/<uid:body_id>` | DELETE |" in page
        assert f"| `/api/{plural}/<uid:body_id>/regenerate` | POST |" in page
