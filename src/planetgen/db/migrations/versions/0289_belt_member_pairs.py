"""The pair a belt member is half of (GEN.2004, slice c).

Schema v289 (a placeholder: the train that merges this renumbers it to the next free revision). `belt_members` gains `pair_rank` (the `member_rank` of the other body of its pair), `pair_separation_m`
(the distance between the two, m), `pair_period_s` (their period about each other, s), `pair_eccentricity` (the eccentricity of that orbit) and `pair_offset_m` (the distance of the body from the
pair's barycenter, m), all NULL for a body that has no partner. The pairs are drawn by `physics/belt_pairs.py` when a belt is made: a belt made before has NULL here and no pairs, and a migration does not draw.
A column already there is skipped, so a stopped run can be started again.
"""

from alembic import op
import sqlalchemy as sa

from planetgen.db.migrations import helpers

revision = "0289"
down_revision = "0288"
branch_labels = None
depends_on = None

COLUMNS = (("pair_rank", "INT NULL"), ("pair_separation_m", "DOUBLE NULL"), ("pair_period_s", "DOUBLE NULL"), ("pair_eccentricity", "DOUBLE NULL"), ("pair_offset_m", "DOUBLE NULL"))
"""tuple: The columns `belt_members` gains, each with its definition."""


def upgrade():
    connection = op.get_bind()
    for column, definition in COLUMNS:
        if not helpers.exists_column(connection, "belt_members", column):
            connection.execute(sa.text(f"ALTER TABLE belt_members ADD COLUMN {column} {definition}"))


def downgrade():
    connection = op.get_bind()
    for column, _definition in reversed(COLUMNS):
        if helpers.exists_column(connection, "belt_members", column):
            connection.execute(sa.text(f"ALTER TABLE belt_members DROP COLUMN {column}"))
