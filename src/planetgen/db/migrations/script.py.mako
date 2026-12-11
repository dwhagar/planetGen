## The layout of a revision, which a new one copies (README.md, step 2): there is no alembic.ini, so `alembic revision`
## does not run here. `revision` and `down_revision` chain the revisions, each id the schema version as four digits;
## `branch_labels` and `depends_on` stay None, as the history is one line. A line that starts with two hashes is a Mako
## comment and is not written out.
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
