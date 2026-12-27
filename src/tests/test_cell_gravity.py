"""
DB.155: the cell gravity table (`galaxy_cell_gravity`, `db/cell_gravity.py`): one point mass to a 0.25 pc cell of unbuilt massive objects, made from the two object tables.
"""

import math

import pytest

from planetgen.db import cell_gravity, store
from planetgen.galaxy import cellkey
from planetgen.physics import constants, gravity_tree

pytestmark = pytest.mark.db

EPOCH = 946728000.0
NEAR = 10.0
"""float: Millparsecs: well inside one 250 mpc cell."""


def _star(address, x, y, z, mass_sol):
    row = dict.fromkeys(store.BRIGHT_STAR_COLUMNS)
    row.update(zip(("shell_index", "band_index", "wedge_index"), address))
    row.update(position_x_mpc=x, position_y_mpc=y, position_z_mpc=z, population="young", star_type="B5V", yerkes_class="V", mass_kg=mass_sol * constants.SOLAR_MASS_TO_KG,
               radius_km=1.0, temperature_k=15000.0, luminosity_w=1.0e28, age_gy=0.01, lifespan_gy=1.0, initial_mass_sol=mass_sol, phase_end_age_gy=1.0, seed=1, metallicity_fe_h=0.0)
    return tuple(row[name] for name in store.BRIGHT_STAR_COLUMNS)


def _point(address, kind, x, y, z, mass_sol, seed):
    row = dict.fromkeys(store.PHENOMENON_SCATTER_COLUMNS)
    row.update(zip(("shell_index", "band_index", "wedge_index"), address))
    row.update(kind=kind, position_x_mpc=x, position_y_mpc=y, position_z_mpc=z, velocity_x_kms=0.0, velocity_y_kms=0.0, velocity_z_kms=0.0, seed=seed, mass_solar=mass_sol,
               map_luminosity_sol=1.0)
    return tuple(row[name] for name in store.PHENOMENON_SCATTER_COLUMNS)


def _objects():
    """Three objects in one cell (two phenomena and a star), one alone in another, one with no mass, and one far away."""
    stars = [_star((1, 1, 1), 1000.0 + NEAR, 2000.0, 3000.0, 8.0), _star((900, 2, 2), 5.0e6, -4.0e6, 1.0e5, 3.0)]
    points = [_point((1, 1, 1), "black-hole", 1000.0 + 2 * NEAR, 2000.0 + NEAR, 3000.0, 10.0, 1), _point((1, 1, 1), "neutron-star", 1000.0, 2000.0 + 2 * NEAR, 3000.0 + NEAR, 1.4, 2),
              _point((2, 1, 1), "planetary-nebula", -7.0e5, 1.0e5, 2.0e4, 0.5, 3), _point((2, 1, 1), "supernova-remnant", -7.0e5 + 100.0, 1.0e5, 2.0e4, None, 4)]
    return stars, points


@pytest.fixture
def cells(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        stars, points = _objects()
        store.insert_bright_stars(conn, stars)
        store.insert_phenomenon_scatter(conn, points)
        conn.commit()
        cell_gravity.rebuild(conn, EPOCH)
        found = {int(r["cell_key"]): r for r in conn.execute(f"SELECT {', '.join(cell_gravity.COLUMNS)} FROM galaxy_cell_gravity").fetchall()}
    finally:
        conn.close()
    return mysql_config, found


def test_a_cell_is_the_mass_weighted_point_of_its_unbuilt_members(cells):
    _config, found = cells
    key = int(cellkey.cell_key(1.0102, 2.0, 3.0))
    row = found[key]
    assert row["source_count"] == 3 and (row["neutron_star_count"], row["black_hole_count"], row["other_count"]) == (1, 1, 1)
    assert row["mass_solar"] == pytest.approx(8.0 + 10.0 + 1.4, rel=1e-12)
    want = [(8.0 * 1000.0 + NEAR * 8.0 + 10.0 * (1000.0 + 2 * NEAR) + 1.4 * 1000.0) / 19.4,
            (8.0 * 2000.0 + 10.0 * (2000.0 + NEAR) + 1.4 * (2000.0 + 2 * NEAR)) / 19.4,
            (8.0 * 3000.0 + 10.0 * 3000.0 + 1.4 * (3000.0 + NEAR)) / 19.4]
    assert [row["center_x_mpc"], row["center_y_mpc"], row["center_z_mpc"]] == pytest.approx(want, rel=1e-12)
    assert row["epoch_unix"] == EPOCH
    assert row["compact_mass_solar"] == pytest.approx(10.0 + 1.4, rel=1e-12)       # the black hole and the neutron star, not the star
    assert row["compact_center_x_mpc"] == pytest.approx((10.0 * (1000.0 + 2 * NEAR) + 1.4 * 1000.0) / 11.4, rel=1e-12)
    summary = cell_gravity.compact_summary_of(row)
    assert summary.count == 2 and summary.mu == pytest.approx(constants.G * 11.4 * constants.SOLAR_MASS_TO_KG, rel=1e-12)
    far = found[int(cellkey.cell_key(-700.0, 100.0, 20.0))]
    assert far["compact_mass_solar"] == 0.0 and far["compact_center_x_mpc"] is None and cell_gravity.compact_summary_of(far) is None


def test_a_member_with_no_mass_adds_no_row_and_no_count(cells):
    _config, found = cells
    assert sum(r["source_count"] for r in found.values()) == 1 + 3 + 1       # the star far out, the cell of three, the nebula; the remnant with no mass is not counted
    assert len(found) == 3


def test_the_stored_row_is_the_summary_the_field_evaluator_reads(cells):
    _config, found = cells
    row = found[int(cellkey.cell_key(1.0102, 2.0, 3.0))]
    summary = cell_gravity.summary_of(row)
    assert summary.count == 3
    assert summary.mu == pytest.approx(constants.G * 19.4 * constants.SOLAR_MASS_TO_KG, rel=1e-12)
    assert summary.edge_m == pytest.approx(0.25 * constants.PARSEC_M)
    merged = gravity_tree.merge([summary, cell_gravity.summary_of(found[int(cellkey.cell_key(-700.0, 100.0, 20.0))])])
    assert merged.count == 4 and merged.mu > summary.mu


def test_the_table_equals_a_recount_and_a_built_object_leaves_its_cell(cells):
    config, _found = cells
    conn = store.get_connection(config)
    try:
        assert cell_gravity.check(conn) == {"missing": [], "extra": [], "different": []}
        conn.execute("UPDATE phenomenon_scatter SET built_at = NOW() WHERE kind = 'black-hole'")
        conn.commit()
        report = cell_gravity.check(conn)
        assert report["different"] == [int(cellkey.cell_key(1.0102, 2.0, 3.0))] and not report["missing"] and not report["extra"]
        cell_gravity.rebuild(conn, EPOCH)
        assert cell_gravity.check(conn) == {"missing": [], "extra": [], "different": []}
        assert math.isclose(conn.execute("SELECT mass_solar FROM galaxy_cell_gravity WHERE cell_key = ?", (int(cellkey.cell_key(1.0102, 2.0, 3.0)),)).fetchone()["mass_solar"], 9.4, rel_tol=1e-12)
    finally:
        conn.close()


def _current(conn):
    return cell_gravity.check(conn) == {"missing": [], "extra": [], "different": []}


def test_a_phenomenon_built_into_its_sector_leaves_its_cell_in_the_same_step(cells):
    """GEN.2207: `mark_phenomena_built` brings the table to what a recount gives, with no rebuild."""
    config, _found = cells
    conn = store.get_connection(config)
    try:
        ids = [row["id"] for row in conn.execute("SELECT id FROM phenomenon_scatter WHERE kind = 'black-hole'").fetchall()]
        store.mark_phenomena_built(conn, ids)
        conn.commit()
        assert _current(conn)
        assert math.isclose(conn.execute("SELECT mass_solar FROM galaxy_cell_gravity WHERE cell_key = ?", (int(cellkey.cell_key(1.0102, 2.0, 3.0)),)).fetchone()["mass_solar"], 9.4, rel_tol=1e-12)
    finally:
        conn.close()


def test_the_stars_of_a_deleted_cell_leave_the_table_at_once(cells):
    """GEN.2207: the stars of one sector cell deleted take their pull out of the table in the same step; a cell nothing holds keeps no row."""
    config, _found = cells
    conn = store.get_connection(config)
    try:
        alone = conn.execute("SELECT id FROM bright_stars WHERE shell_index = 900").fetchone()["id"]
        store.delete_unbuilt_bright_stars(conn, (900, 2, 2))
        conn.commit()
        assert conn.execute("SELECT COUNT(*) AS n FROM bright_stars WHERE id = ?", (alone,)).fetchone()["n"] == 0
        assert _current(conn)
        assert conn.execute("SELECT COUNT(*) AS n FROM galaxy_cell_gravity").fetchone()["n"] == 2
    finally:
        conn.close()


def test_clearing_the_phenomena_leaves_the_stars_cells_only(cells):
    """GEN.2207: a clear of the phenomenon scatter ends with the table made again from what is left."""
    config, _found = cells
    conn = store.get_connection(config)
    try:
        store.clear_phenomenon_scatter(conn)
        assert _current(conn)
        assert conn.execute("SELECT COUNT(*) AS n FROM galaxy_cell_gravity").fetchone()["n"] == 2
    finally:
        conn.close()


def test_clearing_the_bright_stars_leaves_the_phenomenon_cells_only(cells):
    """GEN.2207: the clear makes the table from the phenomena before its last step, the `TRUNCATE`, so a clear stopped part way is not taken for a done one."""
    config, _found = cells
    conn = store.get_connection(config)
    try:
        store.clear_bright_stars(conn)
        assert conn.execute("SELECT COUNT(*) AS n FROM bright_stars").fetchone()["n"] == 0
        assert _current(conn)
        assert conn.execute("SELECT COUNT(*) AS n FROM galaxy_cell_gravity").fetchone()["n"] == 2
    finally:
        conn.close()


def test_the_table_is_present_exactly_when_an_unbuilt_massive_object_waits(cells):
    """GEN.2207: a table never made for a scatter that exists fails, so the stage that makes it is not skipped; a table whole passes."""
    config, _found = cells
    conn = store.get_connection(config)
    try:
        assert cell_gravity.present(conn)
        conn.execute("DELETE FROM galaxy_cell_gravity")
        conn.commit()
        assert not cell_gravity.present(conn)
        cell_gravity.rebuild(conn, EPOCH)
        assert cell_gravity.present(conn)
    finally:
        conn.close()
