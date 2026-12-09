"""API.57: `apiclient.get_population_status` asks `GET /api/population` and nothing else; a 404 is an answer (none), not a server without the endpoint."""

from planetgen.web.lib import apiclient


def test_a_missing_population_endpoint_means_none_and_the_lists_are_not_asked(monkeypatch):
    asked = []

    def request(path, params=None):
        asked.append(path)
        raise apiclient.NotFoundError("no such route")

    monkeypatch.setattr(apiclient, "_request", request)
    assert apiclient.get_population_status("db") == apiclient.POPULATION_NONE
    assert asked == ["/population"]


def test_the_endpoints_answer_fills_the_four_flags(monkeypatch):
    monkeypatch.setattr(apiclient, "_request", lambda path, params=None: {"generated": True, "species": True})
    assert apiclient.get_population_status("db") == {"generated": True, "species": True, "polities": False, "territories": False}
