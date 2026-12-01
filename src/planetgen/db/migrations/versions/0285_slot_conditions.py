"""A slot of a system file names conditions, not a class letter (GEN.688).

Schema v285 (a placeholder: Lane 06's GEN.1918 holds 0285 in Train 71's queue, so this becomes 0286 when that merges). `system_config_slots` loses `planet_class` and gains `conditions`: the text a
slot asked for (`generation/condition_request.request_text`, read back by `condition_request.parse`), such as `mass_earth>=1.0, mass_earth<10.0`. A request no longer names a class
letter anywhere, so a slot stored before v285 keeps its type and moon count and loses the letter it named; nothing is backfilled (a migration does not draw and the letter is not a request any
more). A column already there or already gone is skipped, so a stopped run can be started again.
"""

from alembic import op

from planetgen.db.migrations import helpers

revision = "0285"
down_revision = "0284"
branch_labels = None
depends_on = None

TABLE = "system_config_slots"


def upgrade():
    connection = op.get_bind()
    if not helpers.exists_column(connection, TABLE, "conditions"):
        helpers.add_column_instant(connection, TABLE, "conditions", "TEXT NULL", after="type")
    if helpers.exists_column(connection, TABLE, "planet_class"):
        helpers.drop_column_instant(connection, TABLE, "planet_class")


def downgrade():
    connection = op.get_bind()
    if not helpers.exists_column(connection, TABLE, "planet_class"):
        helpers.add_column_instant(connection, TABLE, "planet_class", "VARCHAR(16) NULL", after="type")
    if helpers.exists_column(connection, TABLE, "conditions"):
        helpers.drop_column_instant(connection, TABLE, "conditions")
