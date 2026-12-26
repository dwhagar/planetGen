# tests/test_system_tracks.py

"""GEN.2135 loader half: a stored system's planets become the tracks of the crossing screen, read only. Real database."""

from planetgen.db import store, system_tracks
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.galaxy.sector import SpaceSector
from tests.test_galactic_motion import EDGE_PC, _place  # noqa: F401


def _stored_system(mysql_config):
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    cfg.BINARY_SYSTEM = False
    cfg.PLANETS = True
    sector = SpaceSector("Tracks", edge_ly=10.0)
    sector.add_system(StarSystem(system_config=cfg), position=(0.0, 0.0, 0.0), system_config=cfg)
    store.save_sector(sector, config=mysql_config)
    conn = store.get_connection(mysql_config)
    rows = conn.execute("SELECT DISTINCT star_system_id FROM planets").fetchall()
    return conn, rows[0]["star_system_id"] if rows else None


def test_a_stored_systems_planets_load_as_tracks_and_the_screen_reads_only(mysql_config):
    conn, system_id = _stored_system(mysql_config)
    try:
        assert system_id is not None
        before = conn.execute("SELECT COUNT(*) AS n FROM planets").fetchone()["n"]
        tracks, skipped = system_tracks.tracks_of_system(conn, system_id)
        assert skipped == 0
        assert len(tracks) == conn.execute("SELECT COUNT(*) AS n FROM planets WHERE star_system_id = ?", (system_id,)).fetchone()["n"]
        assert all(t.primary_kg > t.mass_kg for t in tracks)
        pairs, _ = system_tracks.screen_system(conn, system_id)
        assert pairs == sorted(pairs)
        assert conn.execute("SELECT COUNT(*) AS n FROM planets").fetchone()["n"] == before
    finally:
        conn.close()


def test_moving_one_planet_onto_its_neighbour_makes_a_crossing_pair(mysql_config):
    conn, system_id = _stored_system(mysql_config)
    try:
        rows = conn.execute("SELECT id, distance_km FROM planets WHERE star_system_id = ? ORDER BY id", (system_id,)).fetchall()
        assert len(rows) >= 2
        conn.execute("UPDATE planets SET distance_km = ?, eccentricity = 0 WHERE id = ?", (rows[0]["distance_km"], rows[1]["id"]))
        pairs, _ = system_tracks.screen_system(conn, system_id)
        assert (f"planet:{rows[0]['id']}", f"planet:{rows[1]['id']}") in pairs
    finally:
        conn.close()


def test_a_row_the_screen_cannot_read_is_skipped_and_counted(mysql_config):
    conn, system_id = _stored_system(mysql_config)
    try:
        row = conn.execute("SELECT id FROM planets WHERE star_system_id = ? ORDER BY id", (system_id,)).fetchone()
        assert row is not None
        total = conn.execute("SELECT COUNT(*) AS n FROM planets WHERE star_system_id = ?", (system_id,)).fetchone()["n"]
        conn.execute("UPDATE planets SET eccentricity = 1.5 WHERE id = ?", (row["id"],))
        tracks, skipped = system_tracks.tracks_of_system(conn, system_id)
        assert skipped == 1 and len(tracks) == total - 1
    finally:
        conn.close()
