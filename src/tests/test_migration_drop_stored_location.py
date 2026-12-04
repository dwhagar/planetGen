# tests/test_migration_drop_stored_location.py

"""
DB.138: migration 0287 drops `star_systems.location`, the stored "sector name -- nearest: ..." text. The sector's name and the stored nearest systems are read instead, so nothing is lost,
and the migration can be run over a table that has no such column (a stopped run is started again).
"""

import pytest

from planetgen.db import store
from tests.db_schema_support import load_old_schema

pytestmark = pytest.mark.fresh_database


def _column(conn):
    return conn.execute("SHOW COLUMNS FROM star_systems LIKE 'location'").fetchall()


def test_the_column_is_gone_after_the_migration(mysql_config):
    load_old_schema(mysql_config, 286)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert _column(conn)
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert not _column(conn)
        assert "location" not in [row["Field"] for row in conn.execute("SHOW COLUMNS FROM star_systems").fetchall()]
    finally:
        conn.close()


def test_the_migration_can_be_run_over_a_table_without_the_column(mysql_config):
    load_old_schema(mysql_config, 286)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        conn.execute("ALTER TABLE star_systems DROP COLUMN location")
        conn.commit()
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert not _column(conn)
    finally:
        conn.close()
