# tests/test_db_batching.py

"""
Database-integration tests for batched sector writes (PERF.12-14):
the schema checked once per process, ids from `id_blocks` (schema v45),
`Connection.batched`'s multi-row INSERTs, the bulk name reservation, the
retry on a deadlock, and several processes saving sectors at once.

Every test here takes the `mysql_config` fixture (see `conftest.py`) --
skipped, not failed, when no MySQL test server is configured/reachable.
"""

import multiprocessing
import pickle

import pymysql
import pytest

from planetgen.db import store
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.rogue import RoguePlanet
from planetgen.galaxy.sector import SpaceSector
from planetgen.generation.system import StarSystem


def _sector(name, system_names, rogue_names=()):
    sector = SpaceSector(name, edge_ly=11.5)
    for index, system_name in enumerate(system_names):
        cfg = SystemConfig()
        cfg.STAR_TYPE = "G2V"
        cfg.BINARY_SYSTEM = False
        system = StarSystem(system_config=cfg)
        system.name = system_name
        for planet in system.primary.orbiters:      # the carbon sink a planet keeps for the life stage (GEN.1309 A) holds a closure, which is not stored and does not pickle
            for body in (planet, *getattr(planet, "moons", ())):
                if body.body_type != "a":
                    body.build.co2_sink = None
        sector.add_system(system, position=(float(index), 0.0, 0.0), system_config=cfg)
    for index, rogue_name in enumerate(rogue_names):
        rogue = RoguePlanet(SystemConfig(), name=rogue_name)
        sector.add_phenomenon(rogue, "rogue-planet", position=(0.0, float(index) + 0.5, 0.0))
    return sector


class _Counter:
    """Counts the statements a `Connection` actually sends."""

    def __init__(self, monkeypatch):
        self.statements = []
        self.rows = 0
        real_run, real_flush = store.Connection._run, store.Connection.flush
        counter = self

        def run(conn, sql, params):
            counter.statements.append(sql.split(None, 1)[0].upper())
            return real_run(conn, sql, params)

        def flush(conn):
            if conn._batch:
                counter.rows += sum(len(rows) for rows in conn._batch.values())
                counter.statements.extend(
                    ["INSERT"] * sum(-(-len(rows) // store._BATCH_ROWS) for rows in conn._batch.values()))
            return real_flush(conn)

        monkeypatch.setattr(store.Connection, "_run", run)
        monkeypatch.setattr(store.Connection, "flush", flush)


def test_schema_is_applied_once_per_process(mysql_config, monkeypatch):
    store.get_connection(mysql_config).close()
    calls = []
    monkeypatch.setattr(store, "_ensure_schema", lambda conn: calls.append(conn))
    for _ in range(3):
        store.get_connection(mysql_config).close()
    assert calls == []


def test_a_planet_that_carries_its_co2_sink_is_pickled_without_it_and_copied_with_it():
    """A body keeps the sink of its carbon (a closure over the body, GEN.1309 A) while it is built; a pickle of a sector, sent to another process, leaves it out and a copy keeps it."""
    import copy

    def local_sink():
        return 1.0     # a closure: it cannot be pickled
    sector = _sector("Pickled Sector", [f"Pickle {n}" for n in range(8)])      # eight systems: a bounded search for a planet that is not a belt
    planet = next((obj for entry in sector.entries for obj in entry.star_system.primary.orbiters if obj.body_type != "a"), None)
    assert planet is not None, "none of the eight generated systems has a planet that is not a belt"
    planet.build.co2_sink = local_sink
    assert pickle.loads(pickle.dumps(planet)).build.co2_sink is None
    assert copy.copy(planet).build.co2_sink is local_sink and copy.deepcopy(planet).build.co2_sink is local_sink and copy.copy(planet).build is not planet.build
    assert planet.build.co2_sink is local_sink


def test_sector_rows_are_written_in_a_few_multi_row_inserts(mysql_config, monkeypatch):
    sector = _sector("Batch Sector", [f"Batchstar {n}" for n in range(8)], ["Lonely Wanderer"])
    store.get_connection(mysql_config).close()
    counter = _Counter(monkeypatch)
    sector_id = store.save_sector(sector, config=mysql_config)

    conn = store.get_connection(mysql_config)
    try:
        planets = conn.execute("SELECT COUNT(*) AS n FROM planets").fetchone()["n"]
        moons = conn.execute("SELECT COUNT(*) AS n FROM moons").fetchone()["n"]
        systems = conn.execute("SELECT COUNT(*) AS n FROM star_systems WHERE sector_id = ?", (sector_id,)).fetchone()
        assert systems["n"] == 8
        assert conn.execute("SELECT COUNT(*) AS n FROM rogue_planets").fetchone()["n"] == 1
        # One INSERT per table/statement shape, not one per row.
        # The tables with thousands of rows (a belt's members, the isotope records) take one statement for each `_BATCH_ROWS` of them.
        # The life ages (GEN.1746 slice 3) are wide too: a body keeps one row for each stretch between two mass extinctions, and the young, bombarded worlds of a sector have dozens of them (4,500 rows in one sector of eight systems).
        wide = sum(-(-conn.execute(f"SELECT COUNT(*) AS n FROM {table}").fetchone()["n"] // store._BATCH_ROWS)
                   for table in ("belt_members", "planet_isotopes", "moon_isotopes", "planet_life_ages", "moon_life_ages"))
        # 40 before Train 53; 46 now: the two adaptation tables (GEN.1809) each add their one statement (+2), and the count of one run has wavered by up to 3 statements above 40 even without them (main alone reached 42 against 40 on a second box in one run), so +4 keeps one statement of margin.
        # Train 75: 48; a sector whose bodies include a comet writes two more tables (`comets`, `comet_composition`) and the draws of the train's sector made one (43 non-wide statements on main's, 46 on the train's)
        assert counter.statements.count("INSERT") < 48 + wide < planets + moons + 16 + wide
        # Every child points at a parent written in the same save.
        orphans = conn.execute(
            "SELECT COUNT(*) AS n FROM moons m LEFT JOIN planets p ON p.id = m.planet_id WHERE p.id IS NULL"
        ).fetchone()["n"]
        assert orphans == 0
        loaded = store.load_sector(conn, sector_id)
        assert sorted(entry.star_system.name for entry in loaded.entries) == sorted(
            entry.star_system.name for entry in sector.entries)
    finally:
        conn.close()


def test_ids_come_from_id_blocks_above_existing_rows(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            conn.execute("INSERT INTO system_configs (id, name) VALUES (5000, NULL)")
        store.forget_id_blocks(mysql_config._key())
        with conn:
            first = store.insert_system_config(conn, SystemConfig())
            second = store.insert_system_config(conn, SystemConfig())
        assert first == 5001 and second == 5002
        next_id = conn.execute("SELECT next_id FROM id_blocks WHERE table_name = 'system_configs'").fetchone()
        assert next_id["next_id"] > second
    finally:
        conn.close()


def test_inserts_fall_back_to_auto_increment_without_id_blocks(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            conn.execute("DROP TABLE id_blocks")
        store.forget_id_blocks(mysql_config._key())
        with conn:
            config_id = store.insert_system_config(conn, SystemConfig())
        assert conn.execute("SELECT id FROM system_configs").fetchone()["id"] == config_id
    finally:
        conn.close()




def test_equal_names_in_one_sector_get_greek_letters(mysql_config):
    sector = _sector("Twin Sector", ["Kemaral", "Kemaral", "Kemaral"], ["Kemaral"])
    store.save_sector(sector, config=mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        systems = sorted(r["name"] for r in conn.execute("SELECT name FROM star_systems").fetchall())
        rogue = conn.execute("SELECT name FROM rogue_planets").fetchone()["name"]
        assert systems == ["Alpha Kemaral", "Beta Kemaral", "Gamma Kemaral"]
        assert rogue == "Delta Kemaral"
        registry = conn.execute(
            "SELECT occurrence_count, first_star_system_id, first_object_table FROM system_name_registry"
            " WHERE base_name = 'Kemaral'"
        ).fetchone()
        first = conn.execute("SELECT id FROM star_systems WHERE name = 'Alpha Kemaral'").fetchone()["id"]
        assert registry["occurrence_count"] == 4
        assert registry["first_star_system_id"] == first
        assert registry["first_object_table"] is None
    finally:
        conn.close()


def test_a_stored_holder_is_renamed_by_a_later_sector(mysql_config):
    store.save_sector(_sector("First Sector", ["Ossiran"]), config=mysql_config)
    store.save_sector(_sector("Second Sector", ["Ossiran"]), config=mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        names = sorted(r["name"] for r in conn.execute("SELECT name FROM star_systems").fetchall())
        assert names == ["Alpha Ossiran", "Beta Ossiran"]
    finally:
        conn.close()


def test_a_deadlocked_save_is_retried_with_the_generated_names(mysql_config, monkeypatch):
    sector = _sector("Retry Sector", ["Retrystar"])
    real_insert = store.insert_sector
    attempts = []

    def flaky(conn, sector_arg, galaxy_position=None, **kwargs):
        attempts.append(sector_arg.entries[0].star_system.name)
        sector_id = real_insert(conn, sector_arg, galaxy_position=galaxy_position, **kwargs)
        if len(attempts) == 1:
            sector_arg.entries[0].star_system.name = "Mangled"
            raise pymysql.err.OperationalError(1213, "Deadlock found when trying to get lock")
        return sector_id

    monkeypatch.setattr(store, "insert_sector", flaky)
    monkeypatch.setattr(store.time, "sleep", lambda seconds: None)
    sector_id = store.save_sector(sector, config=mysql_config)
    assert attempts == ["Retrystar", "Retrystar"]
    conn = store.get_connection(mysql_config)
    try:
        rows = conn.execute("SELECT sector_id, name FROM star_systems").fetchall()
        assert [(r["sector_id"], r["name"]) for r in rows] == [(sector_id, "Retrystar")]
        assert conn.execute("SELECT COUNT(*) AS n FROM sectors").fetchone()["n"] == 1
    finally:
        conn.close()


def test_other_errors_are_not_retried(mysql_config, monkeypatch):
    calls = []

    def broken(conn, sector_arg, galaxy_position=None, **kwargs):
        calls.append(1)
        raise pymysql.err.OperationalError(1146, "Table doesn't exist")

    monkeypatch.setattr(store, "insert_sector", broken)
    with pytest.raises(pymysql.err.OperationalError):
        store.save_sector(_sector("Broken Sector", []), config=mysql_config)
    assert calls == [1]


def _save_in_worker(args):
    config, payload = args
    sector = pickle.loads(payload)
    return store.save_sector(sector, config=config)


def test_parallel_writers_with_the_same_names_finish_cleanly(mysql_config):
    """Four processes save sectors whose systems and rogue planets all
    share names, the worst case for the name registry's locks: every
    save succeeds (deadlocks, if any, are retried) and no two rows end
    up with the same name."""
    store.get_connection(mysql_config).close()
    payloads = [
        pickle.dumps(_sector("Crowded Sector", [f"Common {n}" for n in range(4)], ["Drifter", "Drifter"]))
        for _ in range(4)
    ]
    with multiprocessing.get_context("spawn").Pool(4) as pool:
        sector_ids = pool.map(_save_in_worker, [(mysql_config, payload) for payload in payloads])
    assert len(set(sector_ids)) == 4
    conn = store.get_connection(mysql_config)
    try:
        for table in ("sectors", "star_systems", "rogue_planets"):
            duplicates = conn.execute(
                f"SELECT name FROM {table} GROUP BY name HAVING COUNT(*) > 1"
            ).fetchall()
            assert duplicates == [], table
        assert conn.execute("SELECT COUNT(*) AS n FROM star_systems").fetchone()["n"] == 16
        assert conn.execute("SELECT COUNT(*) AS n FROM rogue_planets").fetchone()["n"] == 8
    finally:
        conn.close()
