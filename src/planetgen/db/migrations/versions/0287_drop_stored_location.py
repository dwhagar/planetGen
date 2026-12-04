"""A system's stored location text is dropped (DB.138).

Schema v287 (a placeholder: the train that merges this renumbers it to the next free revision, 0290 by TODO's list). `star_systems.location` held "sector name -- nearest: A (4.2 ly), ..." written once
when the sector was saved (schema v3) and rewritten after each galactic motion. Both halves are rows the database already keeps: the sector's name (`sectors.name`) and the nearest systems
(`nearest_systems`, v41, refreshed after every motion). Every reader now reads those, and the stored copy went stale (a neighbor's name suffix, a renamed sector or system), so the column goes.
Nothing is lost: the text was derived. A column already gone is skipped, so a stopped run can be started again. `star_systems` holds a full-text index, which the server will not rebuild
instantly, so the instant form is tried and the plain `ALTER TABLE` follows (as migrations 0281 and 0285 did). Downgrading adds the column back empty; the next galactic motion does not fill it
(nothing writes it any more).
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0287"
down_revision = "0286"
branch_labels = None
depends_on = None


def upgrade():
    connection = op.get_bind()
    if helpers.exists_column(connection, "star_systems", "location"):
        try:
            helpers.drop_column_instant(connection, "star_systems", "location")
        except Exception:      # the table's full-text index refuses the instant form
            connection.execute(sa.text("ALTER TABLE star_systems DROP COLUMN location"))


def downgrade():
    connection = op.get_bind()
    if not helpers.exists_column(connection, "star_systems", "location"):
        try:
            helpers.add_column_instant(connection, "star_systems", "location", "TEXT NULL")
        except Exception:
            connection.execute(sa.text("ALTER TABLE star_systems ADD COLUMN location TEXT NULL"))
