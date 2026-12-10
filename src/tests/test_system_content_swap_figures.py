# tests/test_system_content_swap_figures.py

"""
DB.144: a system regenerated in place (`store.replace_star_system_content`: `PATCH /api/systems/<id>` with a recipe, and the wide binary re-roll)
ends as every other edit of a system's content does. Its `system_summary` row is written again for the kept row (the stand-in row's went with
it), and its sector's stored figures, the blocks above them and the galaxy's counts follow the new bodies.
"""

import pytest

from planetgen.db import galaxy_counts, store
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.util import draw
from tests.fuzz_support import deterministic_entropy
from tests.test_block_totals_follow_edits import FIGURES, galaxy  # noqa: F401 -- fixture
from tests.test_system_summary import _by_hand, _save, _stored

pytestmark = pytest.mark.db


def _another_system(seed):
    with deterministic_entropy(seed):
        draw.set_run_seed(seed)
        config = SystemConfig()
        return StarSystem(config, galactic_center_dist_ly=26000.0), config


def test_the_summary_of_a_regenerated_system_is_the_sums_of_its_new_bodies(mysql_config):
    system_id = _save(mysql_config, 3)
    made, config = _another_system(4)
    conn = store.open_write(mysql_config)
    try:
        before = _stored(conn, system_id)
        with conn:
            assert store.replace_star_system_content(conn, system_id, made, config)
        stored, counted = _stored(conn, system_id), _by_hand(conn, system_id)
        rows = conn.execute("SELECT COUNT(*) AS n FROM system_summary").fetchone()["n"]
    finally:
        conn.close()
    assert stored != before                       # the new system is not the old one
    assert stored == pytest.approx(counted, rel=1e-12)
    assert rows == 1                              # and nothing is left of the stand-in row's


def test_the_sector_figures_of_a_regenerated_system_are_what_its_rows_hold(galaxy):      # noqa: F811
    conn, sector_id = galaxy
    made, config = _another_system(4)
    system_id = conn.execute("SELECT id FROM star_systems WHERE sector_id = ? ORDER BY id LIMIT 1", (sector_id,)).fetchone()["id"]
    conn.commit()
    with conn:
        assert store.replace_star_system_content(conn, system_id, made, config)
    row = conn.execute("SELECT * FROM sector_stats WHERE shell_index = 0 AND band_index = 0 AND wedge_index = 0 AND bright_level_sol = 0").fetchone()
    stated = {name: row[name] for name in FIGURES}
    held = dict(zip(FIGURES, store._content_figures(conn, sector_id)))
    problems = galaxy_counts.problems(conn)
    conn.commit()
    assert stated == pytest.approx(held)
    assert [str(problem) for problem in problems] == []
