# tests/test_sector_delete_holders.py

"""
DB.142 and DB.143: a system born in one sector and refiled in another by the orbit update (`store.advance_galactic_positions`).

DB.143: the orbit update states the figures of every sector something moved in or out of again, so the galaxy's running totals
(which `galaxy_counts.refresh` moves by a sector's stored rows against what it holds, DB.121) stay right and the next edit of the sector
that gained the system does not count it twice.

DB.142: emptying the birth sector deletes the system wherever it is filed now, and the sector that held it is told as an edit of its own is:
its before-image for the parity file, its `modified_at` and checksum mark, and its figures.
"""

import math
import types

import pytest

from planetgen.db import edits, galaxy_counts, parity, repair, storage_checksum, store
from planetgen.galaxy.spherical import band_center_pc, wedge_longitude_bounds
from planetgen.physics import constants as physical_constants
from planetgen.physics.units import pc_to_ly
from tests.test_galactic_motion import EDGE_PC, SHELL, _place


def _two_sectors(mysql_config, start_ly):
    """Two saved sectors, the first with a system `start_ly` short of its leading edge and one inside; the second holds one. Returns the
    sector ids, the system that will drift (the one nearest the edge) and the years it needs to carry it a light-year forward."""
    start, end = wedge_longitude_bounds(SHELL, 0, 0)
    half_ly = pc_to_ly(band_center_pc(SHELL, 0, EDGE_PC)[0] * math.sin((end - start) / 2))
    sector, position = _place(0, [(0.0, half_ly - start_ly, 0.0), (0.0, -half_ly + 0.5, 0.0)], "Trailing")
    first = store.save_sector(sector, config=mysql_config, galaxy_position=position)
    sector, position = _place(1, [(0.0, 0.0, 0.0)], "Leading")
    second = store.save_sector(sector, config=mysql_config, galaxy_position=position)
    conn = store.get_connection(mysql_config)
    mover = conn.execute("SELECT id FROM star_systems WHERE sector_id = ? ORDER BY position_y_mpc DESC", (first,)).fetchone()["id"]
    speed_kms = store._speed_kms(conn.execute(
        "SELECT velocity_x_kms, velocity_y_kms, velocity_z_kms FROM star_systems WHERE id = ?", (mover,)).fetchone())
    years_per_ly = physical_constants.LIGHTYEAR_M / (speed_kms * 1000.0) / physical_constants.SECONDS_PER_YEAR
    return conn, first, second, mover, years_per_ly


def _refile_as_the_orbit_update_does(conn, years):
    with conn:
        motion = store.advance_galactic_positions(conn, store.orbit_clock(conn, years))
        store.refresh_after_motion(conn, motion["sectors"])
        store.refresh_edited_sectors(conn, motion["sectors"])
    return motion


def _figures(conn, sector_id, wedge):
    stats = conn.execute("SELECT actual_systems, actual_stars FROM sector_stats WHERE shell_index = ? AND band_index = 0 AND wedge_index = ?",
                         (SHELL, wedge)).fetchone()
    facet = conn.execute("SELECT n FROM sector_facets WHERE shell_index = ? AND band_index = 0 AND wedge_index = ? AND facet = 'total'"
                         " AND value = 'systems'", (SHELL, wedge)).fetchone()
    return (stats["actual_systems"], stats["actual_stars"], facet["n"])


def test_the_orbit_update_states_both_sectors_figures_after_a_refile(mysql_config, monkeypatch, capsys):
    from planetgen.cli import orbits as updateOrbits

    conn, first, second, mover, years_per_ly = _two_sectors(mysql_config, 0.02)
    try:
        argv = ["planetgen.cli.orbits", "--mysql-host", mysql_config.host, "--mysql-port", str(mysql_config.port),
                "--mysql-user", mysql_config.user, "--mysql-password", mysql_config.password or "",
                "--mysql-database", mysql_config.database]
        monkeypatch.setattr("sys.argv", argv)
        updateOrbits.main()                                 # the first run only sets the clock
        seconds = 0.05 * years_per_ly * physical_constants.SECONDS_PER_YEAR
        with conn:                      # the system's own clock is old, so that it is due and the run carries it over the edge
            conn.execute("UPDATE star_systems SET epoch_unix = UNIX_TIMESTAMP() - ?, next_update_due = NULL", (seconds,))
        updateOrbits.main()
        assert "1 changed sector" in capsys.readouterr().out
        assert conn.execute("SELECT sector_id FROM star_systems WHERE id = ?", (mover,)).fetchone()["sector_id"] == second
        assert _figures(conn, first, 0)[0] == 1 and _figures(conn, second, 1)[0] == 2
        assert galaxy_counts.totals(conn)["systems"] == 3
        with conn:
            store.refresh_edited_sectors(conn, [second])    # what any admin edit of a system there runs last (DB.83)
        assert galaxy_counts.totals(conn)["systems"] == 3
        assert [str(problem) for problem in galaxy_counts.problems(conn)] == []
    finally:
        conn.close()


def test_emptying_the_birth_sector_keeps_the_holding_sectors_figures_and_checksum(mysql_config):
    conn, first, second, mover, years_per_ly = _two_sectors(mysql_config, 0.3)
    try:
        assert _refile_as_the_orbit_update_does(conn, 1.0 * years_per_ly)["refiled"] == 1
        with conn:
            storage_checksum.seal(conn, second)             # what the parity writer does once a sector's record is current
        modified = conn.execute("SELECT modified_at FROM sectors WHERE id = ?", (second,)).fetchone()["modified_at"]
        with conn:
            counts = edits.empty_sector(conn, first)
        assert counts["systems"] == 2                       # the mover (filed in the second) and the one that stayed
        assert conn.execute("SELECT COUNT(*) AS n FROM star_systems WHERE id = ?", (mover,)).fetchone()["n"] == 0
        assert _figures(conn, second, 1)[0] == 1            # only the system born there is left, in its figures
        assert galaxy_counts.totals(conn)["systems"] == 1
        assert [str(problem) for problem in galaxy_counts.problems(conn)] == []
        assert storage_checksum.check_sector(conn, second) == "unprotected"     # marked for the parity writer to seal again, not damaged
        with conn:
            storage_checksum.seal(conn, second)
        assert storage_checksum.check_sector(conn, second) == "ok"
        assert conn.execute("SELECT modified_at FROM sectors WHERE id = ?", (second,)).fetchone()["modified_at"] > modified
    finally:
        conn.close()


def test_with_parity_on_the_repair_does_not_bring_back_a_system_that_was_emptied(mysql_config, tmp_path, monkeypatch):
    settings = types.SimpleNamespace(enabled=True, dir=str(tmp_path), group_size=4, parity_blocks=2)
    monkeypatch.setattr(parity, "get_settings", lambda: types.SimpleNamespace(parity=settings))
    monkeypatch.setattr(parity, "size_class", lambda length: 0)
    parity._STORES.clear()
    on = parity.store()
    on.file.sync = False
    try:
        conn, first, second, mover, years_per_ly = _two_sectors(mysql_config, 0.3)
        try:
            conn.commit()
            _refile_as_the_orbit_update_does(conn, 1.0 * years_per_ly)
            conn.commit()
            assert [storage_checksum.check_sector(conn, i) for i in (first, second)] == ["ok", "ok"]
            with conn:
                edits.empty_sector(conn, first)
            conn.commit()
            assert storage_checksum.check_sector(conn, second) == "ok"
            lines = []
            result = repair.repair(conn, dry_run=True, say=lines.append)
            assert [r.line() for r in result.results] == [], lines
            assert [row["id"] for row in conn.execute("SELECT id FROM star_systems ORDER BY id").fetchall()] != []
            assert conn.execute("SELECT COUNT(*) AS n FROM star_systems WHERE id = ?", (mover,)).fetchone()["n"] == 0
        finally:
            conn.close()
    finally:
        parity._STORES.clear()
