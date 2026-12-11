"""An interstellar comet and an asteroid field keep the age of their material (GEN.2046).

Schema v291. `interstellar_comets` and `asteroid_fields` gain `age_gy` (DOUBLE, nullable): the age of the body's material, Gy, drawn from the galaxy's age law the way a rogue's parent age is
(`physics/rogue_age.draw_age`) on a stream of the body's own, so no other draw moves. A body with no star has no age to read, and the sheet's isotope lines took 4.5 Gyr for it in silence (GEN.1956). A row
made before v291 has it NULL, keeps what it has, and its sheet prints no isotope lines; nothing is backfilled. Each column is skipped when it is already there, so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0291"
down_revision = "0290"
branch_labels = None
depends_on = None

TABLES = ("interstellar_comets", "asteroid_fields")


def upgrade():
    connection = op.get_bind()
    for table in TABLES:
        if not helpers.exists_column(connection, table, "age_gy"):
            connection.execute(sa.text(f"ALTER TABLE {table} ADD COLUMN age_gy DOUBLE NULL, ALGORITHM=INSTANT"))


def downgrade():
    connection = op.get_bind()
    for table in TABLES:
        if helpers.exists_column(connection, table, "age_gy"):
            connection.execute(sa.text(f"ALTER TABLE {table} DROP COLUMN age_gy"))
