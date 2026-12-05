# tests/test_migration_first_producers.py

"""
GEN.1976: migration 0286 renames the age column of the second step of life, `life_age_photosynthesis_gyr`, to `life_age_first_producers_gyr` on
`planets`, `moons`, `planet_life`, `moon_life` and `rogue_planets`, and a stored `life_stage` of `photosynthesis` becomes `first_producers`.
A row keeps its age and its other stages, and no alias of the old column is left.
"""

import importlib

import pytest

from planetgen.db import store
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.util import draw
from tests.db_schema_support import downgrade_to

pytestmark = pytest.mark.fresh_database

TABLES = ("planets", "moons", "planet_life", "moon_life", "rogue_planets")


def _columns(conn, table):
    return {row["COLUMN_NAME"] for row in conn.execute("SELECT COLUMN_NAME FROM information_schema.COLUMNS WHERE TABLE_SCHEMA = DATABASE()"
                                                       " AND TABLE_NAME = ?", (table,)).fetchall()}


def test_a_database_from_before_the_rename_keeps_every_age_and_stage(mysql_config):
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    cfg.PLANETS = True
    cfg.BINARY_SYSTEM = False
    with draw.bound(5):
        system = StarSystem(system_config=cfg)
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            store.insert_star_system(conn, system, cfg)
    finally:
        conn.close()
    downgrade_to(mysql_config, 284)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        for table in TABLES:
            assert "life_age_photosynthesis_gyr" in _columns(conn, table), table
        planet_ids = [row["id"] for row in conn.execute("SELECT id FROM planets ORDER BY id").fetchall()]
        assert len(planet_ids) >= 2
        with conn:
            conn.execute("UPDATE planets SET life_stage = 'photosynthesis', life_age_photosynthesis_gyr = 3.5 WHERE id = ?", (planet_ids[0],))
            conn.execute("UPDATE planets SET life_stage = 'complex_cells', life_age_photosynthesis_gyr = 1.25 WHERE id = ?", (planet_ids[1],))
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        for table in TABLES:
            columns = _columns(conn, table)
            assert "life_age_first_producers_gyr" in columns and "life_age_photosynthesis_gyr" not in columns, table
        first = conn.execute("SELECT life_stage, life_age_first_producers_gyr AS age FROM planets WHERE id = ?", (planet_ids[0],)).fetchone()
        second = conn.execute("SELECT life_stage, life_age_first_producers_gyr AS age FROM planets WHERE id = ?", (planet_ids[1],)).fetchone()
        assert (first["life_stage"], first["age"]) == ("first_producers", 3.5)
        assert (second["life_stage"], second["age"]) == ("complex_cells", 1.25)
        assert conn.execute("SELECT COUNT(*) AS n FROM planets WHERE life_stage = 'photosynthesis'").fetchone()["n"] == 0
    finally:
        conn.close()


def test_the_migration_sits_behind_0285_and_names_the_new_step(mysql_config):
    store.get_connection(mysql_config).close()
    migration = importlib.import_module("planetgen.db.migrations.versions.0286_first_producers")
    assert (migration.revision, migration.down_revision) == ("0286", "0285")
    assert migration.NEW_STAGE == "first_producers" and migration.OLD_STAGE == "photosynthesis"
