# tests/test_rich_galaxy_warmup.py
"""
The shared test galaxy of the full suite's shards: the first process that takes `rich_galaxy` builds it and keeps its dump (`tests/rich_galaxy_cache.py`), every other file loads the dump.
The `rich-galaxy` job of `.github/workflows/ci.yml` runs this file first, with the time a build needs on a hosted machine (over an hour), so that no shard builds it under its own
limit of 1,500 s. The browser job's galaxy is another one (`tests/test_web_a11y.py` makes its own), warmed beside this one.
"""
import pytest

from planetgen.db import store

pytestmark = pytest.mark.timeout(18000)


def test_the_shared_test_galaxy_holds_stars_and_planets(rich_galaxy):
    conn = store.get_connection(rich_galaxy)
    try:
        stars = conn.execute("SELECT COUNT(*) AS n FROM stars").fetchone()["n"]
        planets = conn.execute("SELECT COUNT(*) AS n FROM planets").fetchone()["n"]
    finally:
        conn.close()
    assert stars > 0 and planets > 0, (stars, planets)
