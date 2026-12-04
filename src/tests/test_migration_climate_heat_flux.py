# tests/test_migration_climate_heat_flux.py

"""
GEN.1932: migration 0287 adds `climate_heat_flux_w_m2` to `planets`, `moons` and `rogue_planets`, the own heat a body's surface temperature was made with (the `F` of
`sigma T_s^4 = ((1 - A) S / 4 + F)(1 + G)`, `physics/climate_draws.py`). The migration can be run over a table that has the column already (a stopped run is started again),
and a row made before it keeps NULL, which every reader takes as no heat.
"""

import pytest

from planetgen.db import store
from tests.db_schema_support import load_old_schema

pytestmark = pytest.mark.fresh_database

TABLES = ("planets", "moons", "rogue_planets")
COLUMN = "climate_heat_flux_w_m2"


def _column(conn, table):
    """The column's (type, nullable) in `table`, or None where the table has none."""
    row = conn.execute("SELECT DATA_TYPE, IS_NULLABLE FROM information_schema.COLUMNS WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = ? AND COLUMN_NAME = ?",
                       (table, COLUMN)).fetchone()
    if row is None:
        return None
    kind, nullable = row.values()
    return kind.lower(), nullable


def test_the_column_is_added_by_the_migration(mysql_config):
    load_old_schema(mysql_config, 286)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert [_column(conn, table) for table in TABLES] == [None, None, None]
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert [_column(conn, table) for table in TABLES] == [("double", "YES")] * 3
    finally:
        conn.close()


def test_the_migration_can_be_run_over_tables_that_have_the_column(mysql_config):
    load_old_schema(mysql_config, 286)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        for table in TABLES[:2]:
            conn.execute(f"ALTER TABLE {table} ADD COLUMN {COLUMN} DOUBLE NULL")
        conn.commit()
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert [_column(conn, table) for table in TABLES] == [("double", "YES")] * 3
    finally:
        conn.close()
