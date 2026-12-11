"""The second step of life is named for what it is, the first producers (GEN.1976).

Schema v288. The second hard step of a world's life schedule, the one every class passes after its first life (`tuning.LIFE_MILESTONES`), was
named `photosynthesis` for every class, though most of the worlds that reach it are hydrogen eaters under ice that never see light. It is the first producers
now, a name that says no energy source. `planets`, `moons`, `planet_life`, `moon_life` and `rogue_planets` rename their column `life_age_photosynthesis_gyr`
to `life_age_first_producers_gyr`, and every `life_stage` that holds the old key holds `first_producers`. A row keeps its other values and the age in
the column; there is no alias of the old column or the old key. The words a page prints for the step are the class's own (`physics.life_class_text`,
`life_classes.LifeClass.producer_step`). Every step skips work that is already done, so a stopped run can be started again.
"""

from alembic import op

from planetgen.db.migrations import helpers

revision = "0288"
down_revision = "0287"
branch_labels = None
depends_on = None

TABLES = ("planets", "moons", "planet_life", "moon_life", "rogue_planets")
"""tuple: The tables that hold the step's age column and a `life_stage`."""

# The step's age column, by its old and its new name.
OLD_COLUMN, NEW_COLUMN = "life_age_photosynthesis_gyr", "life_age_first_producers_gyr"
# The step's `life_stage` value, old and new.
OLD_STAGE, NEW_STAGE = "photosynthesis", "first_producers"


def upgrade():
    """Renames the step's age column and rewrites its `life_stage` value in each table of `TABLES`, the rows a page at a time."""
    connection = op.get_bind()
    for table in TABLES:
        if helpers.exists_column(connection, table, OLD_COLUMN) and not helpers.exists_column(connection, table, NEW_COLUMN):
            op.execute(f"ALTER TABLE {table} RENAME COLUMN {OLD_COLUMN} TO {NEW_COLUMN}, ALGORITHM=INPLACE")
        if helpers.exists_column(connection, table, "life_stage"):
            helpers.batched_update(connection, table, "life_stage = :new", "life_stage = :old", params={"old": OLD_STAGE, "new": NEW_STAGE},
                                   label=f"{table} life stage")


def downgrade():
    """Takes the revision back: the old column name and the old stage value."""
    connection = op.get_bind()
    for table in TABLES:
        if helpers.exists_column(connection, table, NEW_COLUMN) and not helpers.exists_column(connection, table, OLD_COLUMN):
            op.execute(f"ALTER TABLE {table} RENAME COLUMN {NEW_COLUMN} TO {OLD_COLUMN}, ALGORITHM=INPLACE")
        if helpers.exists_column(connection, table, "life_stage"):
            helpers.batched_update(connection, table, "life_stage = :old", "life_stage = :new", params={"old": OLD_STAGE, "new": NEW_STAGE},
                                   label=f"{table} life stage")
