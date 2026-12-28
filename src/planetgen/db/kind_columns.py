# planetgen/db/kind_columns.py

"""
The columns of the kind tables, in one place (GEN.565, DB.74 slices 1 and 2)
============================================================================

Ten tables hold the objects with mass: the stars, planets, moons, belts, comets, black holes, neutron stars, rogue planets, interstellar comets and asteroid fields. The mass object chain
(GEN.550) stores them as one core table, which holds what every body has, and three profile tables, which hold what each family adds (DB.74). That split moves data and rewrites every statement
that names these tables, so it is built in three slices, and this module is the first two, which change no schema and no output:

1. *What is shared.* `by_name` reads the columns of each kind table from the schema (`db.models`), and `shared`, `core_candidates` and `type_conflicts` say which names more than one kind holds, which of those every
   family holds, and where two kinds declare one name with two types (the split cannot put such a name in the core until it is settled). `tests/test_kind_columns.py` pins the counts, so a column added to one
   kind shows whether it belongs in the core.
2. *Ask by name.* A reader that wants some columns of some rows of a kind asks `read(conn, table, ids, names)`, and `select_list` checks each name against the table's own columns. `home(table, name)` says which table holds a column:
   the kind table itself today, and the core or the family's profile table once the migration (slice 3, with DB.73 and DB.154) has run, so a reader written against it needs no change then.

Families: `stellar` (stars, black holes, neutron stars), `planetary` (planets, moons, rogue planets) and `small` (belts, comets, interstellar comets, asteroid fields): the three profile tables.

(derived: a column is shared by the names the schema declares, not by a list kept here.)
"""

from planetgen.db import kind_tables, models

FAMILIES = {
    "stellar": ("stars", "black_holes", "neutron_stars"),
    "planetary": ("planets", "moons", "rogue_planets"),
    "small": ("asteroid_belts", "comets", "interstellar_comets", "asteroid_fields"),
}
"""dict: Family -> its kind tables: the three profile tables of DB.74."""

KINDS = tuple(table for tables in FAMILIES.values() for table in tables)
"""tuple: The ten kind tables the core table and the profile tables replace."""

SHARED_MIN_KINDS = 3
"""int: How many kind tables hold a column for it to be shared. (stand-in, tier T4, tweak L0: the DB.74 item counts the columns that three or more tables share)"""


def family_of(table):
    """The family a kind table is in (`ValueError` for a table that is not one of the ten)."""
    for family, tables in FAMILIES.items():
        if table in tables:
            return family
    raise ValueError(f"{table!r} is not a kind table of the mass object chain: {KINDS}")


def definitions(table):
    """`{column: (type text, nullable)}` of one kind table, as the schema declares it."""
    family_of(table)
    return {column.name: (str(column.type), bool(column.nullable)) for column in models.metadata.tables[table].columns}


def by_name():
    """`{column name: {kind table: (type text, nullable)}}` over the ten kind tables, in the order of `KINDS`."""
    found = {}
    for table in KINDS:
        for name, definition in definitions(table).items():
            found.setdefault(name, {})[table] = definition
    return found


def shared():
    """The names held by `SHARED_MIN_KINDS` kind tables or more."""
    return sorted(name for name, held in by_name().items() if len(held) >= SHARED_MIN_KINDS)


def type_conflicts():
    """The names two kinds declare with different types: the core cannot hold such a name until the types agree."""
    return sorted(name for name, held in by_name().items() if len({kind for kind, _null in held.values()}) > 1)


def nullability_differs():
    """The names every kind declares with one type but some as NULL-able and some not: the core holds them NULL-able and the generator's own checks keep the rest (`object_rows.required_columns_left_empty`)."""
    return sorted(name for name, held in by_name().items()
                  if len({kind for kind, _null in held.values()}) == 1 and len({null for _kind, null in held.values()}) > 1)


def core_candidates():
    """The names that a kind of every family holds with one type: what the core table can hold once, for every mass object."""
    conflicting = set(type_conflicts())
    return sorted(name for name, held in by_name().items()
                  if name not in conflicting and all(any(table in held for table in tables) for tables in FAMILIES.values()))


def home(table, name):
    """
    The table that holds column `name` of a `table` row: the kind table itself until the split is made (DB.74 slice 3). `ValueError` for a name the kind has no column of.
    """
    if name not in definitions(table):
        raise ValueError(f"{table} has no column {name!r}")
    return table


def select_list(table, names):
    """`names` as the columns of a `SELECT` over `table`, each checked against the table's own columns (`home`), so a misspelling is an error here and not a database error later."""
    for name in names:
        home(table, name)
    return ", ".join(names)


_BATCH = 500
"""int: Ids a `read` statement asks for. (a numerical setting: an engineering size, it changes no result)"""


def read(conn, table, ids, names):
    """`{id: {column: value}}` of the rows of kind table `table` with these `ids`, the columns `names` only (asked by name: `select_list`)."""
    wanted = tuple(names)
    listing = select_list(table, ("id", *[name for name in wanted if name != "id"]))
    ids = [int(value) for value in ids]
    found = {}
    for start in range(0, len(ids), _BATCH):
        chunk = ids[start:start + _BATCH]
        for row in conn.execute(f"SELECT {listing} FROM {table} WHERE id IN ({', '.join('?' for _ in chunk)})", chunk).fetchall():
            found[int(row["id"])] = {name: row[name] for name in wanted}
    return found


def registry_agrees():
    """The kind tables of `KINDS` that the registry (`db.kind_tables`) does not list: none while the two agree."""
    listed = {row.table for row in kind_tables.KIND_TABLES}
    return [table for table in KINDS if table not in listed]
