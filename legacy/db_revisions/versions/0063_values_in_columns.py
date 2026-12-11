"""Values in their own columns (DB.13): a run's command line, and the search indexes.

Schema v63. `generation_runs.arguments` (one JSON text) becomes one
`generation_run_arguments` row per argument, and the size and spectral
columns the search filters on get indexes. `schema.sql` has already created
the new table by the time this runs, so each step first checks what exists.
"""

import json

import sqlalchemy as sa
from alembic import op

revision = "0063"
down_revision = "0062"
branch_labels = None
depends_on = None

NEW_INDEXES = (
    ("star_systems", "idx_star_systems_quadrant", "quadrant"),
    ("stars", "idx_stars_radius_km", "radius_km"),
    ("stars", "idx_stars_star_type", "star_type"),
    ("planets", "idx_planets_radius_km", "radius_km"),
    ("moons", "idx_moons_radius_km", "radius_km"),
)
"""tuple: `(table, index, column)` of each index the search filters read."""
ARGUMENT_LENGTH = 1024
"""int: The longest argument value kept, in characters (the width of `generation_run_arguments.value`)."""


def _exists(connection, sql, **params):
    """Whether the `COUNT(*)` query `sql`, given `params`, counts anything."""
    return connection.execute(sa.text(sql), params).scalar() > 0


def upgrade():
    """Creates `generation_run_arguments`. While `generation_runs.arguments` is still there, copies each run's JSON list into it,
    one row a value (a run whose arguments are empty or do not parse gives none, and a value is cut at `ARGUMENT_LENGTH`), and
    drops the column. Then adds each index of `NEW_INDEXES` that is missing.
    """
    connection = op.get_bind()
    connection.execute(sa.text(
        "CREATE TABLE IF NOT EXISTS generation_run_arguments ("
        " run_id BIGINT UNSIGNED NOT NULL, position INT NOT NULL, value VARCHAR(1024) NOT NULL,"
        " PRIMARY KEY (run_id, position),"
        " CONSTRAINT fk_generation_run_arguments_run FOREIGN KEY (run_id)"
        " REFERENCES generation_runs(id) ON DELETE CASCADE"
        ") ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_unicode_ci"))
    if _exists(connection, "SELECT COUNT(*) FROM information_schema.columns WHERE table_schema = DATABASE()"
                           " AND table_name = 'generation_runs' AND column_name = 'arguments'"):
        for run_id, arguments in connection.execute(sa.text("SELECT id, arguments FROM generation_runs")).fetchall():
            try:
                values = [str(value) for value in json.loads(arguments)]
            except (TypeError, ValueError):
                values = []
            for position, value in enumerate(values):
                connection.execute(sa.text(
                    "INSERT IGNORE INTO generation_run_arguments (run_id, position, value)"
                    " VALUES (:run_id, :position, :value)"),
                    {"run_id": run_id, "position": position, "value": value[:ARGUMENT_LENGTH]})
        connection.execute(sa.text("ALTER TABLE generation_runs DROP COLUMN arguments"))
    for table, name, column in NEW_INDEXES:
        if not _exists(connection, "SELECT COUNT(*) FROM information_schema.statistics WHERE table_schema = DATABASE()"
                                   " AND table_name = :tbl AND index_name = :idx", tbl=table, idx=name):
            connection.execute(sa.text(f"CREATE INDEX {name} ON {table} ({column})"))
