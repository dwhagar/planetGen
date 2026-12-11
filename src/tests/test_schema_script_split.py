# tests/test_schema_script_split.py

"""
DB.139: a DDL script is split by the server, not on every semicolon. A `;` inside a comment (a column's trailing comment broke Train 73's `schema.sql`), a string default or a full-line
comment must not cut a statement. The connection that sends the script is the only one opened with the multi-statements flag, and it lives only inside `Connection.executescript`.
"""

import pymysql
import pytest
from pymysql.constants import CLIENT

from planetgen.db import store

pytestmark = pytest.mark.fresh_database

_SCRIPT = """
-- a full-line comment; with a semicolon
CREATE TABLE IF NOT EXISTS script_a (
    id    BIGINT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    kept  VARCHAR(32) NOT NULL DEFAULT 'x;y',  -- a trailing comment; with a semicolon
    note  TEXT                                  -- named old_note until v2; kept
);
-- between the statements; still a comment
CREATE TABLE IF NOT EXISTS script_b (id BIGINT UNSIGNED PRIMARY KEY);
-- a last comment with nothing after it;
"""


def test_a_semicolon_in_a_comment_or_a_string_does_not_cut_a_statement(mysql_config):
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        conn.executescript(_SCRIPT)
        tables = {next(iter(row.values())) for row in conn.execute("SHOW TABLES").fetchall()}
        assert {"script_a", "script_b"} <= tables
        conn.execute("INSERT INTO script_a (note) VALUES ('n')")
        conn.commit()
        assert conn.execute("SELECT kept FROM script_a").fetchone()["kept"] == "x;y"
    finally:
        conn.close()


def test_a_failing_statement_stops_the_script_and_raises_its_own_error(mysql_config):
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        with pytest.raises(pymysql.err.Error):
            conn.executescript("CREATE TABLE script_ok (id INT);\nCREATE TABLE script_bad (id INT BAD);\nCREATE TABLE script_after (id INT);")
        tables = {next(iter(row.values())) for row in conn.execute("SHOW TABLES").fetchall()}
        assert "script_ok" in tables and "script_after" not in tables
    finally:
        conn.close()


def test_the_normal_connection_never_takes_several_statements_at_once(mysql_config):
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        assert not conn._conn.client_flag & CLIENT.MULTI_STATEMENTS
        with pytest.raises(pymysql.err.Error):
            conn._conn.cursor().execute("SELECT 1; SELECT 2")
    finally:
        conn.close()
    for pool_kwargs in ({}, {"statement_timeout_s": 5}):
        conn = store.get_connection(mysql_config, ensure_schema=False, **pool_kwargs)
        try:
            assert not conn._conn.client_flag & CLIENT.MULTI_STATEMENTS
        finally:
            conn.close()


def test_the_script_connection_is_closed_after_the_script(mysql_config, monkeypatch):
    opened = []
    real = store.login.connect

    def spy(**kwargs):
        connection = real(**kwargs)
        opened.append((kwargs.get("client_flag", 0), connection))
        return connection

    monkeypatch.setattr(store.login, "connect", spy)
    conn = store.get_connection(mysql_config, ensure_schema=False)
    try:
        before = len(opened)
        conn.executescript("CREATE TABLE IF NOT EXISTS script_c (id INT);")
        made = opened[before:]
    finally:
        conn.close()
    assert len(made) == 1
    flag, script_connection = made[0]
    assert flag & CLIENT.MULTI_STATEMENTS
    assert not script_connection.open
