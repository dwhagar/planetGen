# tests/test_warmup.py

"""
Tests for `planetgen/web/warmup.py` (MAP.134): the Galaxy Map's opening
view built into the node cache ahead of the first visit. The API calls
are fakes, as in test_tilecache.py.
"""

from planetgen.web import warmup
from planetgen.web.lib import tilecache
from tests.test_tilecache import FakeApi, api  # noqa: F401 -- the fixture


def test_warming_caches_the_exact_nodes_and_stage_the_first_visit_asks_for(api, monkeypatch):  # noqa: F811
    monkeypatch.setattr(warmup.apiclient, "get_galaxy_shape", lambda db: None)
    keys = warmup.opening_request(None)

    done = warmup.warm_opening_view("mydb")
    assert done["nodes"] == len(keys) and done["cached"] == 0
    assert api.node_calls == [keys] and api.stage_calls == [None]

    # The first visit now reads everything from disk.
    visit = tilecache.fetch_nodes("mydb", keys)
    tilecache.fetch_stage("mydb")
    assert visit["cached"] == len(keys)
    assert api.node_calls == [keys] and api.stage_calls == [None]

    again = warmup.warm_opening_view("mydb")
    assert again["cached"] == len(keys)


def test_a_new_generation_is_warmed_again(api, monkeypatch):  # noqa: F811
    monkeypatch.setattr(warmup.apiclient, "get_galaxy_shape", lambda db: None)
    warmup.warm_opening_view("mydb")
    api.stamp = "00000000000000bb"
    api.changed = None  # a release or a re-plan: everything changes
    monkeypatch.setattr(tilecache, "STAMP_TTL_SECONDS", 0)
    assert warmup.warm_opening_view("mydb")["cached"] == 0


def test_a_page_that_answers_503_during_generation_waits_for_the_run_and_asks_again(monkeypatch):
    """The Galaxy Map's 503 while a run charts the galaxy is not a failed page: the visitor waits for the run to end and asks again."""
    from planetgen.queue import runrecord
    from planetgen.web import warmup

    class _Answer:
        def __init__(self, status):
            self.status_code = status

        def get_data(self, as_text=False):
            return ""

    answers = [_Answer(503), _Answer(200)]
    visitor = warmup._Visitor.__new__(warmup._Visitor)
    visitor.client = type("C", (), {"get": lambda self, path: answers.pop(0)})()
    visitor.pages, visitor.failed = 0, []
    holders = ["run-1", "run-1", None]
    monkeypatch.setattr(warmup.redisqueue, "connect", lambda: object())
    monkeypatch.setattr(runrecord, "active_run", lambda conn, kind=None: holders.pop(0))
    monkeypatch.setattr(runrecord, "holder_is_dead", lambda conn, holder: False)
    monkeypatch.setattr(runrecord, "busy_message", lambda conn, holder: "A generation run is live")
    monkeypatch.setattr(warmup.time, "sleep", lambda seconds: None)
    response = visitor.visit("/galaxy")
    assert response.status_code == 200
    assert visitor.failed == []
