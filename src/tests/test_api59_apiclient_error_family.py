# tests/test_api59_apiclient_error_family.py

"""
API.59: what a call to the API can raise is one family. `apiclient.NotFoundError` (a 404 and its kin) and `apiclient.ApiError` (any other failure)
share the base `apiclient.ApiClientError`. A page's own object still answers 404 when the API says it is not there; a side panel that is "empty when
the API cannot say" catches the base, so a 404 of its own call (an unknown `db`, no galaxy yet, a missing list) leaves the panel empty and the page
stands. One test per kind of site: the object's own page, a side panel of a page, an admin page's status panel, a helper that returns a default.
"""

import pytest

from planetgen.web import galaxy_views, sector_page
from planetgen.web.lib import apiclient

# The fixtures of the sector page's and the admin pages' fake data layers.
from tests.test_web_admin import _logged_in as _admin_logged_in
from tests.test_web_admin import app as admin_app, client as admin_client, fake as admin_fake  # noqa: F401
from tests.test_web_sector_nav import app, client, fake  # noqa: F401


def _raising(error):
    def call(*_args, **_keywords):
        raise error
    return call


@pytest.mark.parametrize("error", [apiclient.NotFoundError, apiclient.NoGalaxyError, apiclient.MovedError, apiclient.GoneError, apiclient.ApiError])
def test_every_error_of_a_call_to_the_api_is_one_family(error):
    assert issubclass(error, apiclient.ApiClientError)


def test_a_missing_thing_and_a_failed_call_are_still_told_apart():
    assert not issubclass(apiclient.ApiError, apiclient.NotFoundError) and not issubclass(apiclient.NotFoundError, apiclient.ApiError)


def test_an_objects_own_page_still_answers_404_when_the_api_says_it_is_not_there(client, fake):
    assert client.get("/sector/5").status_code == 200
    assert client.get("/sector/99").status_code == 404


@pytest.mark.parametrize("error", [apiclient.NotFoundError("No such database: 'x'"), apiclient.NoGalaxyError("no galaxy"), apiclient.ApiError("down", 502)])
def test_a_sector_page_stands_when_the_clusters_list_cannot_be_had(client, fake, monkeypatch, error):
    """The side panel: `/api/containers` answering 404 (or failing) leaves the sector's map without clusters, not the page without itself."""
    monkeypatch.setattr(apiclient, "get_containers", _raising(error))
    response = client.get("/sector/5")
    assert response.status_code == 200 and "Fake Sector" in response.get_data(as_text=True)


@pytest.mark.parametrize("error", [apiclient.NotFoundError("no such list"), apiclient.ApiError("down", 500)])
def test_the_cluster_labels_are_empty_when_the_api_cannot_say(monkeypatch, error):
    monkeypatch.setattr(apiclient, "get_containers", _raising(error))
    assert galaxy_views._cluster_labels("any") == []


@pytest.mark.parametrize("error", [apiclient.NotFoundError("no such cell"), apiclient.ApiError("down", 500)])
def test_a_neighbors_waiting_stars_list_none_when_the_api_cannot_say(app, monkeypatch, error):
    monkeypatch.setattr(apiclient, "get_bright_stars_in_cell", _raising(error))
    neighbors = [{"exists": False, "shell_index": 3, "band_index": 0, "wedge_index": 1}]
    with app.app_context():
        assert sector_page._with_bright_stars(neighbors)[0]["bright_stars"] == []


@pytest.mark.parametrize("error", [apiclient.NotFoundError("no such route"), apiclient.ApiError("down", 500)])
def test_an_admin_page_shows_its_status_panel_empty_when_the_api_cannot_say(admin_client, admin_fake, monkeypatch, error):
    """The account page asks for the two-factor status (admin_pages `_account_page`): a 404 of that call leaves the panel without a status."""
    _admin_logged_in(admin_client, admin_fake)
    monkeypatch.setattr(apiclient, "auth_totp_status", _raising(error))
    assert admin_client.get("/admin").status_code == 200


@pytest.mark.parametrize("error", [apiclient.NotFoundError("no such list"), apiclient.ApiError("down", 500)])
def test_a_list_helper_of_the_client_returns_its_default_when_the_api_cannot_say(monkeypatch, error):
    monkeypatch.setattr(apiclient, "_request", _raising(error))
    monkeypatch.setattr(apiclient, "_require_db", lambda db: None)
    assert apiclient.get_superbubbles("any") == []
