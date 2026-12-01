# tests/test_migration_planetesimals_ejected.py

"""
GEN.1918: migration 0285 (a placeholder the train renumbers) adds `star_systems.planetesimals_ejected_kg` (DOUBLE, NULL), the planetesimals the system's giants and disks threw out. Nothing is backfilled (a migration
does not draw), and the migration can be run over a table that already has the column (a stopped run is started again).
"""

import pytest

from planetgen.db import store
from tests.db_schema_support import load_old_schema

pytestmark = pytest.mark.fresh_database


def _column(conn):
    return conn.execute("SHOW COLUMNS FROM star_systems LIKE 'planetesimals_ejected_kg'").fetchall()


def test_the_column_is_added_empty_at_the_end_of_the_table(mysql_config):
    load_old_schema(mysql_config, 284)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert not _column(conn)
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        [column] = _column(conn)
        assert column["Type"].lower() == "double" and column["Null"] == "YES" and column["Default"] is None
        names = [row["Field"] for row in conn.execute("SHOW COLUMNS FROM star_systems").fetchall()]
        assert names[-1] == "planetesimals_ejected_kg"
    finally:
        conn.close()


def test_the_migration_can_be_run_over_a_table_that_has_the_column(mysql_config):
    load_old_schema(mysql_config, 284)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        conn.execute("ALTER TABLE star_systems ADD COLUMN planetesimals_ejected_kg DOUBLE NULL")
        conn.commit()
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert _column(conn)
    finally:
        conn.close()
