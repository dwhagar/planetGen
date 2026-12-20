# planetgen/db/alembic_runner.py

"""
Runs the Alembic revisions in `planetgen/db/migrations/` against a
planetGen content database (DB.11).

Each revision's id is its schema version as four digits (`0062`), so the
head revision's number is `store.SCHEMA_VERSION`. The history starts at
the baseline (v130, DB.98): a database below it is refused, and every
version after it is a revision here. `store.migrate_database` calls
`upgrade`, and `record` writes the `schema_migrations` row for each
version reached.
"""

import os

import sqlalchemy
from alembic import command
from alembic.config import Config
from alembic.runtime.migration import MigrationContext
from alembic.script import ScriptDirectory

from planetgen.db import login

MIGRATIONS_DIR = os.environ.get("PLANETGEN_MIGRATIONS_DIR") or os.path.join(os.path.dirname(__file__), "migrations")
"""str: The directory holding `env.py` and `versions/`. `PLANETGEN_MIGRATIONS_DIR`
points it elsewhere (the update-step test runs a database through an extra
revision that way)."""

BASELINE_VERSION = 130
"""int: The first revision: a database below it is refused with
`SchemaTooOldError`, which points to `legacy/bump_database_to_8_0.py` (DB.126). Moving it up deletes the revisions, the old-schema
fixtures and the migration tests below it (DB.98, DB.127) and puts those revisions in `legacy/db_revisions/`."""


def revision_id(version):
    """The revision id for a schema version: `62` -> `"0062"`."""
    return f"{version:04d}"


DDL_LOCK_WAIT_S = 3600
"""int: How long a migration's statements wait for a lock (`lock_wait_timeout`,
metadata locks on a busy table) before failing, instead of MySQL's one year
default or a server's short one (DB.15)."""


def _config(scripts_dir=None, connection=None, on_progress=None):
    """
    An Alembic `Config` for the revisions in `scripts_dir` (`MIGRATIONS_DIR` by default). The open `connection` and the `on_progress`
    callback ride in its attributes, where `env.py` and `report_progress` find them.
    """
    cfg = Config()
    cfg.set_main_option("script_location", scripts_dir or MIGRATIONS_DIR)
    if connection is not None:
        cfg.attributes["connection"] = connection
    if on_progress is not None:
        cfg.attributes["on_progress"] = on_progress
    return cfg


def report_progress(label, done, total):
    """Called from inside a revision's `upgrade()` that works in batches:
    `done` of `total` units of `label` (rows, tables) are finished. Does
    nothing when the migration is run without a progress display (DB.15)."""
    from alembic import context

    callback = context.config.attributes.get("on_progress") if context.config is not None else None
    if callback is not None:
        callback(label, done, total)


def revisions(scripts_dir=None):
    """Every revision, oldest first, as `(schema version, revision id)`.

    Raises:
        RuntimeError: The revisions are not one line of consecutively
            numbered ids starting at the baseline.
    """
    script = ScriptDirectory.from_config(_config(scripts_dir))
    ordered = list(reversed(list(script.walk_revisions())))
    found = []
    for position, rev in enumerate(ordered):
        version = BASELINE_VERSION + position
        if rev.revision != revision_id(version):
            raise RuntimeError(f"migration revision {rev.revision!r} should be {revision_id(version)!r}: "
                               f"ids are the schema version, in order, from {revision_id(BASELINE_VERSION)}")
        found.append((version, rev.revision))
    return found


def head_version(scripts_dir=None):
    """The schema version of the newest revision."""
    return revisions(scripts_dir)[-1][0]


def pending(version, scripts_dir=None):
    """The `(schema version, revision id)` pairs still to run on a
    database at `version`."""
    return [(v, r) for v, r in revisions(scripts_dir) if v > max(version, BASELINE_VERSION)]


def _engine(config):
    """
    A SQLAlchemy engine on the database of `config`: each connection is opened by `login.connect`, in UTC, waits up to
    `DDL_LOCK_WAIT_S` for a lock, and is closed after use (no pool).
    """
    return sqlalchemy.create_engine(
        "mysql+pymysql://",
        creator=lambda: login.connect(
            host=config.host, port=config.port, user=config.user, password=config.password,
            database=config.database, charset="utf8mb4", autocommit=False,
            init_command=f"SET time_zone = '+00:00', SESSION lock_wait_timeout = {DDL_LOCK_WAIT_S}",
        ),
        poolclass=sqlalchemy.pool.NullPool,
    )


def upgrade(config, from_version, record, on_step=None, step_offset=0, total=None, scripts_dir=None,
            on_progress=None):
    """
    Records the database as being at `from_version` in Alembic's own
    `alembic_version` table (a database that has only run the legacy steps
    has none yet) and runs every later revision, calling
    `record(version)` after each.

    Args:
        config (MySQLConfig): The database.
        from_version (int): The schema version it is at (at least the
            baseline).
        record (callable): Called as `record(version)` after each revision.
        on_step (callable, optional): Called as `on_step(number, total,
            from_version, to_version)` before each revision, `number`
            counting from `step_offset + 1`.
        step_offset (int): The steps an update reported before these.
        total (int, optional): The step count `on_step` reports; defaults
            to `step_offset` plus the revisions pending here.
        scripts_dir (str, optional): The revisions to run;
            `MIGRATIONS_DIR` by default.
        on_progress (callable, optional): Called as `on_progress(label,
            done, total)` by a revision that works in batches
            (`report_progress`), so a long step shows its own bar.

    Returns:
        int: The schema version the database is at now.
    """
    todo = pending(from_version, scripts_dir)
    if total is None:
        total = step_offset + len(todo)
    engine = _engine(config)
    try:
        with engine.connect() as connection:
            cfg = _config(scripts_dir, connection, on_progress)
            current = MigrationContext.configure(connection).get_current_revision()
            if current != revision_id(from_version):
                command.stamp(cfg, revision_id(from_version), purge=current is not None)
                connection.commit()
            version = from_version
            for number, (target, rev) in enumerate(todo, start=step_offset + 1):
                if on_step is not None:
                    on_step(number, total, version, target)
                command.upgrade(cfg, rev)
                connection.commit()
                record(target)
                version = target
    finally:
        engine.dispose()
    return version
