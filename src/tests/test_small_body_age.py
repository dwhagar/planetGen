# tests/test_small_body_age.py

"""
GEN.2046: an interstellar comet and an asteroid field keep the age of their material. It is drawn from the galaxy's age law like a rogue's parent age, on a stream of the body's
own (no other draw moves), stored in `age_gy` (migration 0289, NULL before), and the sheet's isotope lines read it: a body with no age gets none (GEN.1956 took 4.5 Gyr).
"""

import importlib

import pytest

from planetgen import tuning
from planetgen.db import store
from planetgen.describe import sheet
from planetgen.galaxy.age_law import AgeLaw
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena import small_body_age
from planetgen.generation.phenomena.asteroid_field import AsteroidField
from planetgen.generation.phenomena.rogue import InterstellarComet
from planetgen.physics import rogue_age
from planetgen.util import draw
from tests.db_schema_support import downgrade_to


def _made(kind, config, seed):
    with draw.bound(seed):
        return (InterstellarComet if kind == "comet" else AsteroidField)(config)


@pytest.mark.parametrize("kind", ["comet", "field"])
def test_a_body_is_as_old_as_the_star_it_came_from_and_older_than_its_ejection(kind):
    low, high = tuning.ROGUE_PLANET_AGE_RANGE_GY
    for seed in range(20):
        age = _made(kind, SystemConfig(), seed).age_gy
        assert max(low, rogue_age.EJECTION_TIME_GY) <= age <= high, (seed, age)


@pytest.mark.parametrize("kind", ["comet", "field"])
def test_the_configs_age_law_sets_the_age(kind):
    config = SystemConfig()
    config.AGE_LAW = AgeLaw.uniform((11.0, 12.0))
    assert all(11.0 <= _made(kind, config, seed).age_gy <= 12.0 for seed in range(10))


@pytest.mark.parametrize("kind", ["comet", "field"])
def test_one_seed_makes_one_age(kind):
    assert _made(kind, SystemConfig(), 3).age_gy == _made(kind, SystemConfig(), 3).age_gy


def test_the_age_draw_moves_no_other_number():
    """The age comes from a stream keyed by the body, so the run's own stream is where it was."""
    with draw.bound(7):
        before = draw.getstate()
        small_body_age.draw_age_gy(SystemConfig(), "comet:1.0:2.0:3.0")
        assert draw.getstate() == before


def test_the_sheet_reads_the_stored_age_and_a_row_with_none_prints_no_isotope_line():
    row = {"ice_mass_fraction": 0.3, "galactic_radius_pc": 8000.0, "age_gy": 6.0}
    older = sheet._small_body_rows(None, "interstellar_comet", 11, row)
    younger = sheet._small_body_rows(None, "interstellar_comet", 11, {**row, "age_gy": 1.0})
    assert older and younger and older != younger
    assert sheet._small_body_rows(None, "asteroid_field", 11, {**row, "age_gy": None}) == []
    assert sheet._small_body_rows(None, "interstellar_comet", 11, {**row, "age_gy": None}) == []


@pytest.mark.fresh_database
def test_a_saved_comet_and_field_keep_their_age(mysql_config):
    comet, field = _made("comet", SystemConfig(), 5), _made("field", SystemConfig(), 5)
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            comet_id = store.insert_interstellar_comet(conn, comet)
            field_id = store.insert_asteroid_field(conn, field)
        assert conn.execute("SELECT age_gy FROM interstellar_comets WHERE id = ?", (comet_id,)).fetchone()["age_gy"] == comet.age_gy
        assert conn.execute("SELECT age_gy FROM asteroid_fields WHERE id = ?", (field_id,)).fetchone()["age_gy"] == field.age_gy
    finally:
        conn.rollback()
        conn.close()


@pytest.mark.fresh_database
def test_a_database_from_before_the_column_gets_it_empty_and_keeps_its_rows(mysql_config):
    comet, field = _made("comet", SystemConfig(), 9), _made("field", SystemConfig(), 9)
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            comet_id = store.insert_interstellar_comet(conn, comet)
            field_id = store.insert_asteroid_field(conn, field)
    finally:
        conn.close()
    downgrade_to(mysql_config, 288)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        for table in ("interstellar_comets", "asteroid_fields"):
            assert not conn.execute("SELECT COLUMN_NAME FROM information_schema.COLUMNS WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = ? AND COLUMN_NAME = 'age_gy'",
                                    (table,)).fetchall(), table
    finally:
        conn.close()
    assert store.migrate_database(mysql_config) == store.SCHEMA_VERSION
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert conn.execute("SELECT age_gy FROM interstellar_comets WHERE id = ?", (comet_id,)).fetchone()["age_gy"] is None
        assert conn.execute("SELECT age_gy FROM asteroid_fields WHERE id = ?", (field_id,)).fetchone()["age_gy"] is None
    finally:
        conn.close()


def test_the_migration_sits_behind_0288(mysql_config):
    store.get_connection(mysql_config).close()
    migration = importlib.import_module("planetgen.db.migrations.versions.0289_interstellar_age")
    assert (migration.revision, migration.down_revision) == ("0289", "0288")
    assert migration.TABLES == ("interstellar_comets", "asteroid_fields")
