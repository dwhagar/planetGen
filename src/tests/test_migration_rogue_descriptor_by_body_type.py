# tests/test_migration_rogue_descriptor_by_body_type.py

"""
DB.137: migration 0286 builds `idx_rogue_planets_descriptor_name` again with the descriptor read from the body type (`body_type = 'g'`, the page's rule) instead of
`planet_type = 'gas'`, so a transitional rogue giant sorts and filters as a gas giant. The migration can be run over a table whose index has the new expression already (a
stopped run is started again), and an old database comes out with the index a new one has.
"""

import pytest

from planetgen.db import store
from tests.db_schema_support import load_old_schema

pytestmark = pytest.mark.fresh_database

INDEX = "idx_rogue_planets_descriptor_name"
NEW = "(CASE WHEN mass_bin = 'brown-dwarf' THEN 'brown dwarf' WHEN body_type = 'g' THEN 'gas giant' ELSE 'terrestrial' END) COLLATE utf8mb4_unicode_ci"


def _expression(conn):
    row = conn.execute("SELECT EXPRESSION FROM information_schema.STATISTICS WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = 'rogue_planets' "
                       "AND INDEX_NAME = ? AND SEQ_IN_INDEX = 1", (INDEX,)).fetchone()
    return row["EXPRESSION"] if row else None


def test_the_index_reads_the_body_type_after_the_migration(mysql_config):
    load_old_schema(mysql_config, 285)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert "planet_type" in _expression(conn) and "body_type" not in _expression(conn)
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert "body_type" in _expression(conn) and "planet_type" not in _expression(conn)
    finally:
        conn.close()


def test_the_migration_can_be_run_over_an_index_that_has_the_new_expression(mysql_config):
    load_old_schema(mysql_config, 285)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        conn.execute(f"ALTER TABLE rogue_planets DROP KEY {INDEX}")
        conn.execute(f"ALTER TABLE rogue_planets ADD KEY {INDEX} (({NEW}), name)")
        conn.commit()
        before = _expression(conn)
        assert "body_type" in before
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert _expression(conn) == before
    finally:
        conn.close()
