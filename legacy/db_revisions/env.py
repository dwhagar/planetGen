# legacy/db_revisions/env.py

"""
Alembic environment for planetGen's content database. Always run online,
on the connection `legacy/bump_database_to_8_0.py` hands in through
`config.attributes["connection"]` -- there is no alembic.ini, no offline
(SQL script) mode, and no database URL to configure.
"""

from alembic import context

config = context.config


def run_migrations_online():
    """Runs the revisions on the connection in `config.attributes["connection"]`; raises RuntimeError when there is
    none. (The message still names `alembic_runner`, which ran these revisions before they moved to `legacy/`.)"""
    connection = config.attributes.get("connection")
    if connection is None:
        raise RuntimeError("planetGen migrations run through planetgen.db.alembic_runner, "
                           "which supplies the database connection")
    context.configure(connection=connection, target_metadata=None)
    with context.begin_transaction():
        context.run_migrations()


if context.is_offline_mode():
    raise RuntimeError("planetGen migrations have no offline mode")
run_migrations_online()
