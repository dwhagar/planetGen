# tests/test_gen1929_one_chart_config.py

"""
GEN.1929: a star charted alone (`POST /api/uncharted-systems/<id>/generate`, `routes.generate_uncharted_system_job`) and the same star charted by its
sector's fill (`run_sector._add_preplaced_systems`) are one system. Both build the star's `SystemConfig` the same way (`FillContext.bright_row_config`:
the run's arguments, the star's population, the place's terms and the cluster's history) and under the same galaxy seed and shape, so the planets and
comets it keeps within the passing stars' reach are the same either way.
"""

import collections
import json
from types import SimpleNamespace

import pytest

from planetgen.api import routes
from planetgen.db import scatter_systems, store
from planetgen.galaxy import seed as galaxySeed
from planetgen.galaxy.frame import galactic_radius_pc
from planetgen.galaxy.profile import sector_profile
from planetgen.galaxy.spherical import sector_position_pc
from planetgen.generation import bright_stars as brightStars
from planetgen.generation import run_galaxy, run_plan, run_sector
from planetgen.physics.units import pc_to_ly
from tests import test_bright_star_scatter as scatter_tests

pytestmark = pytest.mark.db


class _Recorder:
    """Stands in for the sector a fill adds its pre-placed systems to: it keeps each system as the fill built it."""

    def __init__(self):
        self.systems = []
        self.stage_counts = collections.defaultdict(int)

    def add_preplaced_system(self, system, position, system_config=None):
        self.systems.append(system)
        return SimpleNamespace()


def _the_sector_fills_route(mysql_config, star_id):
    """The system the sector fill builds around the stored star `star_id`, as `_add_preplaced_systems` does it for the sector the star is in."""
    conn = store.get_connection(mysql_config)
    try:
        skeleton = store.get_galaxy_shape(conn)
        star = conn.execute("SELECT shell_index, band_index, wedge_index FROM bright_stars WHERE id = ?", (star_id,)).fetchone()
        address = (star["shell_index"], star["band_index"], star["wedge_index"])
        rows = [row for row in store.bright_stars_for_sector(conn, *address) if row["id"] == star_id]
        member_trees = scatter_systems.read_stored_trees(conn, "bright_stars", [star_id])
        clusters = {each.id: each for each in store.get_galaxy_components(conn, kind="cluster", ids=[r["cluster_id"] for r in rows if r.get("cluster_id")])}
        fill = brightStars.FillContext(sector_profile(address, skeleton), rows, member_trees=member_trees, clusters=clusters,
                                       orbit_epoch_unix=store.get_orbit_epoch_unix(conn))
    finally:
        conn.close()
    args = run_galaxy._default_generation_args(config=mysql_config)
    center = sector_position_pc(*address, scatter_tests.EDGE_PC)
    sector = _Recorder()
    with galaxySeed.seeded(skeleton.galaxy_seed, "sector", address, disk_scale_length_pc=skeleton.shape.disk_scale_length_pc, shape=skeleton.shape):
        run_sector._add_preplaced_systems(sector, args, fill, pc_to_ly(galactic_radius_pc(center)))
    return sector.systems[0]


def _the_single_star_route(mysql_config, star_id, monkeypatch):
    """The system `generate_uncharted_system_job` builds, taken as it is handed to the store."""
    kept = []
    real = store.insert_star_system

    def keep(conn, system, system_config=None, *rest, **keywords):
        kept.append(system)
        return real(conn, system, system_config, *rest, **keywords)

    monkeypatch.setattr(store, "insert_star_system", keep)
    routes.generate_uncharted_system_job(mysql_config, star_id)
    return kept[0]


def _what_it_holds(system):
    """The system's own listing: its star, planets, moons, belts and comets."""
    return json.dumps(system.to_dict(), sort_keys=True, default=str)


@pytest.mark.parametrize("which", [
    pytest.param("COALESCE(member_count, 0) = 0", id="a single star"),
    pytest.param("member_count > 0", id="a star with companions from its stored tree"),
    pytest.param("yerkes_class = 'V' AND initial_mass_sol >= 2.5", id="a hot star whose seed may make it a runaway"),
])
def test_a_star_charted_alone_is_the_system_its_sectors_fill_builds(mysql_config, monkeypatch, which):
    scatter_tests._seed_galaxy(mysql_config, e_value=scatter_tests.SMALL_E_VALUE)
    run_plan.scatter_bright_stars(scatter_tests._scatter_args(mysql_config, "--mass"))
    conn = store.get_connection(mysql_config)
    try:
        found = conn.execute(f"SELECT id FROM bright_stars WHERE {which} ORDER BY id LIMIT 1").fetchone()
    finally:
        conn.close()
    if found is None:
        pytest.skip("the toy galaxy's scatter holds no such star")
    star_id = found["id"]
    sector_fill = _the_sector_fills_route(mysql_config, star_id)
    alone = _the_single_star_route(mysql_config, star_id, monkeypatch)
    assert _what_it_holds(alone) == _what_it_holds(sector_fill)
