"""The Phenomena table's descriptor of a rogue planet is read from its body type (DB.137).

Schema v286 (a placeholder: the train that merges this renumbers it to the next free revision). The descriptor of a `rogue_planets` row, "gas giant" or "terrestrial" (a brown dwarf is
"brown dwarf" first), was told by `planet_type = 'gas'`, but a rogue giant between the classes is `transitional` and is a giant all the same, so it listed as terrestrial. The page's rule
is the body type (`body_type = 'g'`, `PlanetaryObject.is_giant`), which the planet chain stores for every rogue it builds. `query._PHENOMENON_TABLES` and `idx_rogue_planets_descriptor_name`
now say it. No column and no stored value changes: the index is built again with the new expression (it cannot build online, the server refuses it for an expression, so readers carry on and
writes to `rogue_planets` wait while it builds, `LOCK=SHARED`). An index that has the new expression already is left alone, so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0286"
down_revision = "0285"
branch_labels = None
depends_on = None

INDEX = "idx_rogue_planets_descriptor_name"
"""str: The rogue planets' descriptor sort index."""
DESCRIPTOR = ("(CASE WHEN mass_bin = 'brown-dwarf' THEN 'brown dwarf' WHEN body_type = 'g' THEN 'gas giant' "
              "ELSE 'terrestrial' END) COLLATE utf8mb4_unicode_ci")
"""str: The key part of the rogue planets' descriptor sort index."""


def _already_by_body_type(connection):
    """Whether the index is there and its first key part reads `body_type`."""
    expression = connection.execute(sa.text(
        "SELECT EXPRESSION FROM information_schema.STATISTICS WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = 'rogue_planets'"
        " AND INDEX_NAME = :name AND SEQ_IN_INDEX = 1"), {"name": INDEX}).scalar()
    return bool(expression) and "body_type" in expression


def upgrade():
    """Makes the descriptor index again on `body_type`, unless it reads `body_type` already."""
    connection = op.get_bind()
    if _already_by_body_type(connection):
        return    # done already
    helpers.drop_index_online(connection, "rogue_planets", INDEX)
    helpers.add_expression_indexes(connection, "rogue_planets", {INDEX: [DESCRIPTOR, "name"]})


def downgrade():
    """Refuses: the migrations of this database only go forward."""
    raise NotImplementedError("the migrations of this database only go forward")
