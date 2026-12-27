"""One event record with a time on the body-age clock (GEN.2141).

Schema v292. `orbital_events` takes the five new kinds of `physics/event_record.py` (`impact`, `instability`, `flyby`, `hop`, `secular_peak`; its CHECK `chk_orbital_events_kind` lists the twelve),
the time of the event on the body-age clock (`event_age_yr`: years since the system formed, GEN.2142; NULL for a row written before v292) and the forecast of a fuse (an event stored before it happens,
GEN.2152): `forecast_basis` (`integrated` or `law`, NULL for an event that has happened), `forecast_horizon_yr`, `forecast_integrator` and `forecast_grid`. `orbital_event_bodies.fate` takes `ejected`.
A CHECK keeps `forecast_basis` to its two values, and an index on `event_age_yr` answers which events fall due next. No row changes. Each step is skipped when it is already there, so a stopped run can be started again.
"""

import sqlalchemy as sa
from alembic import op

from planetgen.db.migrations import helpers

revision = "0292"
down_revision = "0291"
branch_labels = None
depends_on = None

KINDS = ("collision", "merger", "split", "ejection", "capture", "unbind", "warning", "impact", "instability", "flyby", "hop", "secular_peak")
"""tuple: The values `orbital_events.kind` may take, the five new ones last."""
OLD_KINDS = KINDS[:7]
"""tuple: The values before this revision, which `downgrade` puts back."""
FATES = ("destroyed", "survived", "absorbed", "created", "ejected")
"""tuple: The values `orbital_event_bodies.fate` may take, `ejected` added last."""
OLD_FATES = FATES[:4]
"""tuple: The values before this revision."""
COLUMNS = (("event_age_yr", "DOUBLE NULL"), ("forecast_basis", "VARCHAR(12) NULL"), ("forecast_horizon_yr", "DOUBLE NULL"),
           ("forecast_integrator", "VARCHAR(16) NULL"), ("forecast_grid", "VARCHAR(48) NULL"))
"""tuple: The columns added to `orbital_events`, each with its definition."""
KIND_CHECK = "chk_orbital_events_kind"
BASIS_CHECK = "chk_orbital_events_forecast_basis"
FATE_CHECK = "chk_orbital_event_bodies_fate"
AGE_INDEX = "idx_orbital_events_age"


def _clause(name):
    """The text of the CHECK `name`, or `None` when there is none."""
    return op.get_bind().execute(sa.text(
        "SELECT CHECK_CLAUSE FROM information_schema.CHECK_CONSTRAINTS WHERE CONSTRAINT_SCHEMA = DATABASE()"
        " AND CONSTRAINT_NAME = :name"), {"name": name}).scalar()


def _replace(table, name, condition):
    """Makes the CHECK `name` of `table` say `condition`, dropping the one there first."""
    drop = f"DROP CHECK {name}, " if _clause(name) is not None else ""
    op.execute(f"ALTER TABLE {table} {drop}ADD CONSTRAINT {name} CHECK ({condition})")


def _listed(values):
    return ", ".join(f"'{value}'" for value in values)


def upgrade():
    """Adds the columns, the three CHECKs and the index, each when it is not there yet."""
    connection = op.get_bind()
    for column, definition in COLUMNS:
        helpers.add_column_instant(connection, "orbital_events", column, definition)
    clause = _clause(KIND_CHECK)
    if clause is None or "'secular_peak'" not in clause:
        _replace("orbital_events", KIND_CHECK, f"kind IN ({_listed(KINDS)})")
    if _clause(BASIS_CHECK) is None:
        _replace("orbital_events", BASIS_CHECK, f"forecast_basis IS NULL OR forecast_basis IN ({_listed(('integrated', 'law'))})")
    clause = _clause(FATE_CHECK)
    if clause is None or "'ejected'" not in clause:
        _replace("orbital_event_bodies", FATE_CHECK, f"fate IS NULL OR fate IN ({_listed(FATES)})")
    helpers.add_index_online(connection, "orbital_events", AGE_INDEX, ["event_age_yr", "id"])


def downgrade():
    """Takes the revision back: deletes the events of the new kinds and the bodies that were ejected, then the index, the columns and the old CHECKs."""
    connection = op.get_bind()
    op.execute(f"DELETE FROM orbital_events WHERE kind NOT IN ({_listed(OLD_KINDS)})")
    op.execute("UPDATE orbital_event_bodies SET fate = 'destroyed' WHERE fate = 'ejected'")
    helpers.drop_index_online(connection, "orbital_events", AGE_INDEX)
    if _clause(BASIS_CHECK) is not None:
        op.execute(f"ALTER TABLE orbital_events DROP CHECK {BASIS_CHECK}")
    _replace("orbital_events", KIND_CHECK, f"kind IN ({_listed(OLD_KINDS)})")
    _replace("orbital_event_bodies", FATE_CHECK, f"fate IS NULL OR fate IN ({_listed(OLD_FATES)})")
    for column, _ in COLUMNS:
        helpers.drop_column_instant(connection, "orbital_events", column)
