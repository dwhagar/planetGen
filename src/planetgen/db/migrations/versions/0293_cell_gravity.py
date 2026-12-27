"""The cell gravity table (DB.155).

Schema v293. One table, `galaxy_cell_gravity`: for each 0.25 pc cell of space (its Morton `cell_key`, `galaxy/cellkey.py`, the key the object tables already hold as a generated column) that holds at least one massive object nothing has been built from (a scattered neutron star, black hole
or other massive phenomenon not yet built, a bright star no system was built around) the point mass of its contents: the mass, the mass-weighted center, the count of each kind and the mass and center of the neutron stars and black holes alone (the compact objects the smooth galaxy has no individual place for)
(`db/cell_gravity.py`). A sector that is generated has its own full tables and leaves the cell table. The table is derived data: it is not filled here, and `cell_gravity.rebuild` makes it
from the two object tables. A table already there is skipped, so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

revision = "0293"
down_revision = "0292"
branch_labels = None
depends_on = None

CELLS = """
    CREATE TABLE IF NOT EXISTS galaxy_cell_gravity (
        cell_key             BIGINT UNSIGNED NOT NULL,
        source_count         BIGINT UNSIGNED NOT NULL,
        neutron_star_count   BIGINT UNSIGNED NOT NULL,
        black_hole_count     BIGINT UNSIGNED NOT NULL,
        other_count          BIGINT UNSIGNED NOT NULL,
        mass_solar           DOUBLE NOT NULL,
        center_x_mpc         DOUBLE NOT NULL,
        center_y_mpc         DOUBLE NOT NULL,
        center_z_mpc         DOUBLE NOT NULL,
        compact_mass_solar   DOUBLE NOT NULL,
        compact_center_x_mpc DOUBLE NULL,
        compact_center_y_mpc DOUBLE NULL,
        compact_center_z_mpc DOUBLE NULL,
        epoch_unix           DOUBLE NOT NULL,
        PRIMARY KEY (cell_key)
    ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4 COLLATE=utf8mb4_unicode_ci"""
"""str: The `galaxy_cell_gravity` table, made only when it is missing (IF NOT EXISTS)."""


def upgrade():
    """Makes `galaxy_cell_gravity` when it is missing."""
    op.get_bind().execute(sa.text(CELLS))


def downgrade():
    """Drops `galaxy_cell_gravity`."""
    op.get_bind().execute(sa.text("DROP TABLE IF EXISTS galaxy_cell_gravity"))
