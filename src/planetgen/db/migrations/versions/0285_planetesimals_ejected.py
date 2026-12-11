"""The planetesimals a system threw out (GEN.1918).

Schema v285 (the next number after 0284, kept by TODO: Lane 02's GEN.688 slice 1 takes 0286). `star_systems` gains `planetesimals_ejected_kg` (DOUBLE, NULL, the last column): the
planetesimals the system's giants threw out of their chaotic zones (`planetesimal_ejection`) and the debris of what its outer disks ejected, less the bodies of rogue mass, in kilograms; the light fields of a
sector read the sum of it over the sector's systems (`topup_stage.field_budget_kg`). NULL on a system stored before v285, which nothing backfills (a migration does not draw): the field budget counts it as 0. A column
already there is skipped, so a stopped run can be started again. The table holds a full-text index, which the server will not add a column to instantly, so the instant form is tried and the plain `ALTER TABLE` (the columns of
migration 0281 were dropped the same way) follows.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0285"
down_revision = "0284"
branch_labels = None
depends_on = None


def upgrade():
    """Adds `star_systems.planetesimals_ejected_kg` when it is not there yet (a plain add when the instant one is refused)."""
    connection = op.get_bind()
    if not helpers.exists_column(connection, "star_systems", "planetesimals_ejected_kg"):
        try:
            helpers.add_column_instant(connection, "star_systems", "planetesimals_ejected_kg", "DOUBLE NULL")
        except Exception:      # the table's full-text index refuses the instant form (error 1846)
            connection.execute(sa.text("ALTER TABLE star_systems ADD COLUMN planetesimals_ejected_kg DOUBLE NULL"))


def downgrade():
    """Takes the revision back: drops the column (a plain drop when the instant one is refused)."""
    connection = op.get_bind()
    if helpers.exists_column(connection, "star_systems", "planetesimals_ejected_kg"):
        try:
            helpers.drop_column_instant(connection, "star_systems", "planetesimals_ejected_kg")
        except Exception:
            connection.execute(sa.text("ALTER TABLE star_systems DROP COLUMN planetesimals_ejected_kg"))
