# tests/test_migration_nebula_radius_indexes.py

"""
PERF.294: migration 0284 adds `idx_nebulae_radius_ly` and `idx_supernova_remnants_radius_ly`, so the widest placed radius `query.galaxy_clouds_in_box` widens its box by is
the first placed row of an index read from its large end, not `MAX` over every row. The migration can be run over a table that has the index already (a stopped run is
started again), and the widest radius the query reads is the widest placed one.
"""

import pytest

from planetgen.db import query, store
from tests.db_schema_support import load_old_schema

pytestmark = pytest.mark.fresh_database

INDEXES = (("nebulae", "idx_nebulae_radius_ly"), ("supernova_remnants", "idx_supernova_remnants_radius_ly"))


def _has_index(conn, table, index):
    return bool(conn.execute(f"SHOW INDEX FROM {table} WHERE Key_name = ?", (index,)).fetchall())


def test_the_indexes_are_added_by_the_migration(mysql_config):
    load_old_schema(mysql_config, 283)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert not any(_has_index(conn, table, index) for table, index in INDEXES)
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert all(_has_index(conn, table, index) for table, index in INDEXES)
    finally:
        conn.close()


def test_the_migration_can_be_run_over_tables_that_have_the_indexes(mysql_config):
    load_old_schema(mysql_config, 283)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        for table, index in INDEXES:
            conn.execute(f"ALTER TABLE {table} ADD KEY {index} (radius_ly)")
        conn.commit()
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION


def test_the_margin_is_the_widest_placed_radius_and_an_unplaced_row_does_not_count(mysql_config):
    store.get_connection(mysql_config).close()
    conn = store.get_connection(mysql_config)
    try:
        conn.execute("INSERT INTO nebulae (name, nebula_class, nebula_type, radius_ly, composition, formation_cause, dominant_species, density_cm3, temperature_k, extinction_av, "
                     "galactic_orbital_period_gy, galactic_orbital_phase_deg, galactic_min_update_interval_years, center_x_pc, center_y_pc, center_z_pc, galactic_radius_pc) "
                     "VALUES (?, 'C', 'emission', ?, 'gas', 'collapse', 'none', 10, 10000, 1, 0.2, 0, 1000, 5, 6, 7, 10)", ("narrow", 3.0))
        conn.execute("INSERT INTO nebulae (name, nebula_class, nebula_type, radius_ly, composition, formation_cause, dominant_species, density_cm3, temperature_k, extinction_av, "
                     "galactic_orbital_period_gy, galactic_orbital_phase_deg, galactic_min_update_interval_years) "
                     "VALUES (?, 'C', 'emission', ?, 'gas', 'collapse', 'none', 10, 10000, 1, 0.2, 0, 1000)", ("unplaced and wider", 90.0))
        conn.commit()
        margins = query._cloud_margins_pc(conn)
        assert set(margins) == {"nebulae"}
        assert margins["nebulae"] == pytest.approx(3.0 / 3.26156, rel=1e-3)
    finally:
        conn.close()
