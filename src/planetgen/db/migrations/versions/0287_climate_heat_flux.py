"""The own heat a body's surface temperature was made with (GEN.1932).

Schema v287 (a placeholder: the train that merges this renumbers it to the next free revision; TODO has set 0289 aside for it). `planets`, `moons` and `rogue_planets` gain
`climate_heat_flux_w_m2` (DOUBLE, nullable): the heat flow of the interior and the tides in the surface balance, the `F` of `sigma T_s^4 = ((1 - A) S / 4 + F)(1 + G)`
(`physics/climate_draws.py`), 0 for a giant, whose own heat is inside its `G`. A row made before v287 keeps NULL, which reads as 0: its temperature was made without the heat unless it has no
star, and it gets the heat when the galaxy is regenerated (a migration does not draw). A column already there is skipped, so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0287"
down_revision = "0286"
branch_labels = None
depends_on = None

TABLES = ("planets", "moons", "rogue_planets")
"""tuple: The tables that gain the column."""

COLUMN = "climate_heat_flux_w_m2"


def upgrade():
    connection = op.get_bind()
    for table in TABLES:
        if not helpers.exists_column(connection, table, COLUMN):
            connection.execute(sa.text(f"ALTER TABLE {table} ADD COLUMN {COLUMN} DOUBLE NULL"))


def downgrade():
    connection = op.get_bind()
    for table in TABLES:
        if helpers.exists_column(connection, table, COLUMN):
            connection.execute(sa.text(f"ALTER TABLE {table} DROP COLUMN {COLUMN}"))
