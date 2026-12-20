"""The age and [Fe/H] a scattered tree was drawn at (GEN.1893).

Schema v283 (a placeholder: the train that merges this renumbers it to the next free revision). `scatter_members` gains `tree_age_yr` and `tree_fe_h` (DOUBLE, NULL): a phenomenon row's tree is drawn at an age
(from the compact remnant age range, or the progenitor's life for a planetary nebula's star) and at the [Fe/H] of the row's place, neither of which its row holds, so each member of the tree keeps them and a
build makes the same stars. NULL on a star row's members (the star's own row holds both) and on a row made before v283, so nothing is backfilled (a migration does not draw). A column already there is skipped,
so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0283"
down_revision = "0282"
branch_labels = None
depends_on = None

_COLUMNS = ("tree_age_yr", "tree_fe_h")
"""tuple: The DOUBLE columns added to `scatter_members`."""


def upgrade():
    """Adds each column of `_COLUMNS` that `scatter_members` lacks, one statement a column."""
    connection = op.get_bind()
    for column in _COLUMNS:
        if not helpers.exists_column(connection, "scatter_members", column):
            connection.execute(sa.text(f"ALTER TABLE scatter_members ADD COLUMN {column} DOUBLE NULL"))


def downgrade():
    """Takes the revision back: drops each column of `_COLUMNS` that is there."""
    connection = op.get_bind()
    for column in _COLUMNS:
        if helpers.exists_column(connection, "scatter_members", column):
            connection.execute(sa.text(f"ALTER TABLE scatter_members DROP COLUMN {column}"))
