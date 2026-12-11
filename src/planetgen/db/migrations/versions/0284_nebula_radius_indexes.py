"""An index on the radius of a nebula and of a supernova remnant (PERF.294).

Schema v284 (a placeholder: the train that merges this renumbers it to the next free revision). `query.galaxy_clouds_in_box` widens its box by the widest placed radius of each table, which it read
as `MAX(radius_ly)` over the whole table on every request: a read of every row (505 rows for 500 stored nebulae in the big-galaxy budget test, TEST.135). With `idx_nebulae_radius_ly` and
`idx_supernova_remnants_radius_ly` the widest radius is the first placed row of the index read from its large end. No stored value changes (no epoch, `generation-affects: none`). An index already there
is left alone, so a stopped run can be started again.
"""

from alembic import op

from planetgen.db.migrations import helpers

revision = "0284"
down_revision = "0283"
branch_labels = None
depends_on = None

INDEXES = (("nebulae", "idx_nebulae_radius_ly"), ("supernova_remnants", "idx_supernova_remnants_radius_ly"))
"""tuple: `(table, index)` of each `radius_ly` index added."""


def upgrade():
    """Adds the `radius_ly` index of each table of `INDEXES` (`helpers` skips one already there)."""
    connection = op.get_bind()
    for table, index in INDEXES:
        helpers.add_index_online(connection, table, index, ("radius_ly",))


def downgrade():
    """Takes the revision back: drops the two indexes."""
    connection = op.get_bind()
    for table, index in INDEXES:
        if helpers.exists_index(connection, table, index):
            helpers.drop_index_online(connection, table, index)
