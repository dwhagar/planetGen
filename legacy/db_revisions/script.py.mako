## The template Alembic fills to write a new revision. None is written here (the legacy history ends at 0130),
## so nothing reads it. A line that starts with two hashes is a Mako comment and is not written out.
"""${message}

Schema v${up_revision} (revision ${up_revision}, after ${down_revision | comma,n}).
"""

from alembic import op
import sqlalchemy as sa
${imports if imports else ""}

revision = ${repr(up_revision)}
down_revision = ${repr(down_revision)}
branch_labels = None
depends_on = None


def upgrade():
    ${upgrades if upgrades else "pass"}
