"""A belt of collisional debris keeps the time of its collision (GEN.2143).

Schema v293. `asteroid_belts` gains `event_age_yr` (DOUBLE, nullable): for a belt of collisional debris, the time of the collision behind it on the body-age clock, years since the
system formed (`generation/belt.belt_age_gy` grinds the rubble from then, not from the star's birth). A belt of any other cause has NULL, and so has a belt made before v293: it keeps
what it has and nothing is backfilled. The column is skipped when it is already there, so a stopped migration can run again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0293"
down_revision = "0292"
branch_labels = None
depends_on = None


def upgrade():
    connection = op.get_bind()
    if not helpers.exists_column(connection, "asteroid_belts", "event_age_yr"):
        connection.execute(sa.text("ALTER TABLE asteroid_belts ADD COLUMN event_age_yr DOUBLE NULL, ALGORITHM=INSTANT"))


def downgrade():
    connection = op.get_bind()
    if helpers.exists_column(connection, "asteroid_belts", "event_age_yr"):
        connection.execute(sa.text("ALTER TABLE asteroid_belts DROP COLUMN event_age_yr"))
