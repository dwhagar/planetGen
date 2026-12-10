# planetgen/db/storage_checksum.py

"""
The storage checksum of a sector and the flag that says it is out of date (DB.45; docs/design/operations/db-check-and-parity-repair.md
sections 5.2 and 5.3).

**The checksum** is the SHA-256 of a lossless, id-preserving dump of everything a sector holds as the database stores it: its `sectors`
row, every object filed in it (star systems, their stars, planets, moons, belts and comets, the phenomena filed by `sector_id`,
the facilities) and those objects' child rows (gases, interior layers, reflection spectra, compositions, nebula balls, orbit nodes). Every
column of every row is in it, `id`, foreign keys and `uid` included, with a value written exactly: an integer as its digits, a float as
its 64 bits (so a flipped low bit of a DOUBLE changes the checksum, which GEN.58's nine-digit rounding would hide), bytes in hex, a
string as its UTF-8 bytes. The rows come in table order and then sorted by their primary key, compared as text (`repr`, so the same at
every read), so the order they were saved in does not count.

Left out (`VOLATILE_COLUMNS`): what the daily orbit update rewrites (`store.advance_orbital_phases`, `advance_galactic_positions`,
`advance_facility_orbits`, `advance_comet_orbits`: phases, positions, velocities, reflex offsets, binary positions, comet anomalies, the
`location` text and each row's clocks), so a tick of the simulation never makes a sector look damaged; and the columns that cannot
describe themselves (`storage_checksum`, `parity_dirty`, `leaf_digest`, `content_leaf`), and `modified_at`, which any write bumps. Not in it either: the
address-keyed rows (`bright_stars`, `phenomenon_scatter`), which exist without a sector, and the rebuilt tables (stats, paths, nearest
systems, the object index).

**The flag** is `sectors.parity_dirty` (DB.44): 1 means the stored checksum, and the parity record made from the same export (DB.9), may
no longer describe the sector. Every writer of a column the checksum covers sets it in its own transaction (`mark_sector`,
`mark_system`, `mark_systems`, `mark_star`, `mark_rows`), without touching `modified_at`. A sector that exists before the flag, and a
new one, is 1. `seal` computes the checksum from the rows as they read back, stores it and clears the flag: the parity writer calls it
once the parity record is current. `check_sector` tells the three states apart, which is what DB.8's `storage` check reports: `ok`, `unprotected`
(the flag is set, or no checksum is stored yet: not damage) and `damaged` (the flag is clear and the rows no longer hash to the checksum).

`tests/test_storage_checksum.py` pins the orbit update's columns against the real update and lists every function that writes a covered
table, so a new writer cannot be added without deciding how it marks the sector.
"""

import hashlib
import struct
from datetime import date, datetime, time, timedelta
from decimal import Decimal

from planetgen.db import fingerprint

# What a sector holds, as the fingerprint lists it (`db/fingerprint.py`): the checksum reads the same tables.
SECTOR_TABLES = fingerprint.SECTOR_TABLES
SYSTEM_TABLES = fingerprint.SYSTEM_TABLES
STAR_TABLES = fingerprint.STAR_TABLES
CHILD_TABLES = fingerprint.CHILD_TABLES

CONTENT_TABLES = ("sectors",) + tuple(dict.fromkeys(SECTOR_TABLES + SYSTEM_TABLES + STAR_TABLES)) + tuple(
    table for table, _column, _parent in CHILD_TABLES)
"""tuple: Every table a sector's checksum reads (the fingerprint's inventory without the address-keyed and plan tables)."""

_POSITION = ("position_x_km", "position_y_km", "position_z_km", "velocity_x_kms", "velocity_y_kms", "velocity_z_kms")
"""tuple: A body's position and velocity in its system, which the orbit update moves."""

_GALACTIC = ("center_x_pc", "center_y_pc", "center_z_pc", "galactic_radius_pc", "quadrant", "velocity_x_kms", "velocity_y_kms",
             "velocity_z_kms", "galactic_orbital_phase_deg")
"""tuple: An object's place in the galaxy and its galactic orbit, which the orbit update moves."""

_BINARY = ("binary_galactic_orbital_phase_deg",
           "binary_planetary_wobble_x_km", "binary_planetary_wobble_y_km", "binary_planetary_wobble_z_km")
"""tuple: A binary system's phase on its galactic orbit and the pair's wobble from circumbinary planets, which the orbit
update moves."""

_CLOCKS = ("epoch_unix", "next_update_due")
"""tuple: Each row's clocks: when it was last moved and when it is next due."""

VOLATILE_COLUMNS = {
    "sectors": ("storage_checksum", "parity_dirty", "leaf_digest", "content_leaf", "modified_at"),
    "star_systems": ("sector_id", "position_x_mpc", "position_y_mpc", "position_z_mpc", "galaxy_x_pc", "galaxy_y_pc", "galaxy_z_pc", "quadrant", "location", "velocity_x_kms",
                     "velocity_y_kms", "velocity_z_kms", "modified_at") + _BINARY + _CLOCKS,
    "orbit_nodes": ("mean_anomaly_deg",) + _CLOCKS,                  # GEN.313: the orbit update advances a node of a star tree
    "stars": ("galactic_orbital_phase_deg", "reflex_offset_x_km", "reflex_offset_y_km", "reflex_offset_z_km") + _CLOCKS,
    "planets": _POSITION + ("distance_km", "orbital_speed_kms", "reflex_offset_x_km", "reflex_offset_y_km", "reflex_offset_z_km") + _CLOCKS,
    "moons": _POSITION + ("distance_km", "orbital_speed_kms") + _CLOCKS,
    "asteroid_belts": _POSITION + _CLOCKS,
    "comets": _POSITION + ("mean_anomaly_deg", "parabolic_mean_anomaly", "distance_km", "orbital_speed_kms") + _CLOCKS,
    "facilities": ("sector_id", "orbit_phase_deg", "orbit_distance_km", "orbital_speed_kms", "modified_at") + _GALACTIC + _CLOCKS,
    **{table: ("sector_id", "modified_at") + _GALACTIC + _CLOCKS for table in (
        "black_holes", "neutron_stars", "nebulae", "supernova_remnants", "quasars", "rogue_planets", "interstellar_comets",
        "asteroid_fields")},
    # A field also ages in the orbit update (its radius, birth age and class: GEN.1107, `store._age_asteroid_fields`), so
    # this entry replaces the one the line above made for it.
    "asteroid_fields": ("sector_id", "modified_at", "radius_ly", "birth_age_yr", "field_class") + _GALACTIC + _CLOCKS,
}
"""dict: Per table, the columns the checksum leaves out: what the orbit update rewrites (the design's section 5.2 table, found by
`tests/test_storage_checksum.py` against the real update), a refiled object's `sector_id`, and the columns that cannot describe themselves.
A column named here that a table does not have is ignored."""

_IN_BATCH = 500
"""int: The most ids one `IN (...)` list holds when sectors are marked (`_mark_each`, `mark_rows`)."""


class StorageChecksumError(ValueError):
    """A sector that has no row."""


def _encode(value):
    """One stored value as bytes that tell it from every other value of every type (a tag, then its exact form)."""
    if value is None:
        return b"N"
    if isinstance(value, bool):
        value = int(value)
    if isinstance(value, int):
        return b"I" + str(value).encode("ascii")
    if isinstance(value, float):
        return b"F" + struct.pack("<d", value).hex().encode("ascii")
    if isinstance(value, Decimal):
        return b"D" + str(value).encode("ascii")
    if isinstance(value, (bytes, bytearray, memoryview)):
        return b"B" + bytes(value).hex().encode("ascii")
    if isinstance(value, str):
        return b"S" + value.encode("utf-8")
    if isinstance(value, datetime):
        return b"T" + value.isoformat(timespec="microseconds").encode("ascii")
    if isinstance(value, date):
        return b"A" + value.isoformat().encode("ascii")
    if isinstance(value, time):
        return b"M" + value.isoformat(timespec="microseconds").encode("ascii")
    if isinstance(value, timedelta):
        return b"L" + str(value.total_seconds()).encode("ascii")
    raise TypeError(f"the storage checksum has no encoding for a {type(value).__name__}")


encode_value = _encode
"""callable: `_encode` for the sector export (`sector_export`), whose stream is read back by value."""


def _feed(digest, parts):
    """Adds each part of a record, with its length, so no two records can run together into the same bytes."""
    for part in parts:
        digest.update(struct.pack("<I", len(part)))
        digest.update(part)


class _Reader:
    """Reads one sector's rows, remembering each table's covered columns and primary key."""

    def __init__(self, conn):
        self.conn = conn
        # Per table, what `columns` read: `(covered columns, order-by columns)`.
        self._columns = {}

    def columns(self, table):
        """`(covered columns, order-by columns)` of `table`: every column but the volatile ones, in table order; the primary key
        (else every covered column) to sort by."""
        if table not in self._columns:
            rows = self.conn.execute(
                "SELECT column_name AS name, column_key AS k, extra AS x FROM information_schema.columns"
                " WHERE table_schema = DATABASE() AND table_name = ? ORDER BY ordinal_position", (table,)).fetchall()
            left_out = set(VOLATILE_COLUMNS.get(table, ()))
            # A generated column (`cell_key`) is worked out from the others, so it adds nothing a flip could hide in.
            covered = [row["name"] for row in rows if row["name"] not in left_out and "GENERATED" not in (row["x"] or "").upper()]
            key = [row["name"] for row in rows if row["k"] == "PRI"]
            self._columns[table] = (covered, [c for c in key if c in covered] or covered)
        return self._columns[table]

    def select(self, table, where, params=()):
        """The covered columns of the rows of `table` that match `where`, sorted by the order-by columns."""
        covered, order = self.columns(table)
        names = ", ".join(f"`{c}`" for c in covered)
        sort = ", ".join(f"`{c}`" for c in order)
        return self.conn.execute(f"SELECT {names} FROM `{table}` WHERE {where} ORDER BY {sort}", tuple(params)).fetchall()

    def select_in(self, table, column, ids):
        """`fingerprint.select_in` over this reader's `select`."""
        return fingerprint.select_in(self.select, table, column, ids)


def reader(conn):
    """A `_Reader` for `conn`: `columns(table)` gives a table's covered columns and the columns that order (and identify) its rows,
    which the sector repair (DB.47) writes by."""
    return _Reader(conn)


def _ids(rows):
    """The `id` of each row that has one."""
    return [row["id"] for row in rows if "id" in row.keys()]


def sector_rows(conn, sector_id):
    """
    The rows a sector's checksum covers: `[(table, covered columns, [row, ...])]` in `CONTENT_TABLES` order, each table's rows sorted by
    their primary key compared as text (`repr`; the order-by columns of a table that has no primary key).

    Raises:
        StorageChecksumError: The sector has no row.
    """
    reader = _Reader(conn)
    found = {"sectors": reader.select("sectors", "id = ?", (sector_id,))}
    if not found["sectors"]:
        raise StorageChecksumError(f"sector {sector_id} has no row")
    seen = {}

    def keep(table, rows):
        # A facility is found by its sector and by its system: each row is kept once, under its key, and the table's
        # rows are sorted again once they are all in.
        have = seen.setdefault(table, {})
        for row in rows:
            have[tuple(row[c] for c in reader.columns(table)[1])] = row
        found[table] = [have[key] for key in sorted(have, key=repr)]

    for table in SECTOR_TABLES:
        keep(table, reader.select(table, "sector_id = ?", (sector_id,)))
    systems = _ids(found.get("star_systems", []))
    for table in SYSTEM_TABLES:
        keep(table, reader.select_in(table, "star_system_id", systems))
    stars = _ids(found.get("stars", []))
    for table in STAR_TABLES:
        keep(table, reader.select_in(table, "star_id", stars))
    # DB.73: a moon of a rogue planet has no system or planet; it is filed with the rogue planet it orbits.
    keep("moons", reader.select_in("moons", "rogue_planet_id", _ids(found.get("rogue_planets", []))))
    for table, column, parent in CHILD_TABLES:
        keep(table, reader.select_in(table, column, _ids(found.get(parent, []))))
    return [(table, reader.columns(table)[0], found.get(table, [])) for table in CONTENT_TABLES]


def checksum_of(tables):
    """The storage checksum, 32 bytes, of `tables`, `sector_rows`'s list (or the same read back from an export,
    `sector_export.parse`): the rows themselves, so a sector rebuilt from its export can be checked against the checksum
    stored for it."""
    digest = hashlib.sha256()
    for table, covered, rows in tables:
        # Each table opens with its name and its row count, so no row can pass from one table to the next unseen.
        _feed(digest, [b"table", table.encode("ascii"), str(len(rows)).encode("ascii")])
        for row in rows:
            _feed(digest, [_encode(row[column]) for column in covered])
    return digest.digest()


def checksum(conn, sector_id):
    """The storage checksum of a sector, 32 bytes, from the rows as they are stored now."""
    return checksum_of(sector_rows(conn, sector_id))


def seal(conn, sector_id, value=None):
    """
    Stores the checksum of a sector, worked out from the rows as they read back, and clears its `parity_dirty` flag (the parity
    record has been made from the same rows). Returns the checksum. Call it in the transaction that wrote the rows, after the write.
    `value` is the checksum of rows the caller has just read (the parity writer's export), so they are not read twice.
    """
    value = checksum(conn, sector_id) if value is None else value
    # `modified_at = modified_at` keeps the column's automatic time as it was: a seal is not a change to the sector.
    conn.execute("UPDATE sectors SET storage_checksum = ?, parity_dirty = 0, modified_at = modified_at WHERE id = ?",
                 (value, sector_id))
    return value


# The three states `check_sector` tells apart (the module docstring).
OK = "ok"
UNPROTECTED = "unprotected"
DAMAGED = "damaged"


def check_sector(conn, sector_id):
    """
    `ok`, `unprotected` or `damaged` for one sector: a sector whose flag is set, or that has no checksum yet, is `unprotected` (a writer
    changed it since the last seal, or it was never sealed: not damage); one whose flag is clear is `ok` when the rows still hash to the
    stored checksum and `damaged` when they do not.
    """
    row = conn.execute("SELECT storage_checksum AS c, parity_dirty AS d FROM sectors WHERE id = ?", (sector_id,)).fetchone()
    if row is None:
        raise StorageChecksumError(f"sector {sector_id} has no row")
    if row["d"] or row["c"] is None:
        return UNPROTECTED
    return OK if bytes(row["c"]) == checksum(conn, sector_id) else DAMAGED


MARK_SECTOR_SQL = "UPDATE sectors SET parity_dirty = 1, modified_at = modified_at WHERE parity_dirty = 0 AND id = ?"
"""str: Marks one sector (`?` its id), leaving `modified_at` as it was."""

MARK_SYSTEM_SQL = ("UPDATE sectors SET parity_dirty = 1, modified_at = modified_at WHERE parity_dirty = 0"
                   " AND id = (SELECT sector_id FROM star_systems WHERE id = ?)")
"""str: Marks the sector of one star system (`?` its id)."""


def _mark(conn, where, params):
    """Sets the flag of the sectors that `where` (SQL on `sectors`, `params` in its placeholders) selects and that are not
    marked yet, leaving `modified_at` as it was. A connection that has `parity_touch` (`store.Connection`) notes the same
    sectors first, so that their parity is brought up to date once the transaction commits."""
    touch = getattr(conn, "parity_touch", None)
    if touch is not None:
        touch(where, tuple(params))
    conn.execute(f"UPDATE sectors SET parity_dirty = 1, modified_at = modified_at WHERE parity_dirty = 0 AND ({where})", tuple(params))


def mark_sector(conn, sector_id):
    """Marks a sector's storage checksum out of date. A `None` sector (an object not filed in one) is nothing to mark."""
    if sector_id is not None:
        _mark(conn, "id = ?", (sector_id,))


def _mark_each(conn, ids, where_of):
    """`_mark` for the distinct, non-null `ids`, `_IN_BATCH` at a time: `where_of(marks)` is the condition with the placeholders in."""
    ids = sorted({int(i) for i in ids if i is not None})
    for first in range(0, len(ids), _IN_BATCH):
        chunk = ids[first:first + _IN_BATCH]
        _mark(conn, where_of(", ".join("?" * len(chunk))), chunk)


def mark_system(conn, star_system_id):
    """Marks the sector that holds a star system, for a change to the system or to anything under it (its stars, planets, moons,
    belts, comets, facilities and their child rows)."""
    if star_system_id is not None:
        _mark(conn, "id = (SELECT sector_id FROM star_systems WHERE id = ?)", (star_system_id,))


def mark_systems(conn, star_system_ids):
    """`mark_system` for each of `star_system_ids`."""
    _mark_each(conn, star_system_ids, lambda marks: f"id IN (SELECT sector_id FROM star_systems WHERE id IN ({marks}))")


def mark_star(conn, star_id):
    """Marks the sector that holds a star, through the star's system (every star row has one: `stars.star_system_id` is never
    NULL). A star's compact remnant is a row of another table (`black_holes`, `neutron_stars`) that carries its own `sector_id`."""
    if star_id is not None:
        _mark(conn, "id = (SELECT s.sector_id FROM stars t JOIN star_systems s ON s.id = t.star_system_id WHERE t.id = ?)", (star_id,))


def mark_rows(conn, table, row_ids):
    """Marks the sectors of rows of `table` that carry a `sector_id` (a phenomenon, a facility) or a `star_system_id` (a moon of a rogue planet: its `rogue_planet_id`)."""
    ids = sorted({int(i) for i in row_ids if i is not None})
    if table not in CONTENT_TABLES:
        raise ValueError(f"{table} is not a table a sector's checksum covers")
    for first in range(0, len(ids), _IN_BATCH):
        chunk = ids[first:first + _IN_BATCH]
        marks = ", ".join("?" * len(chunk))
        # A table filed both ways (facilities) runs both conditions, and a moon also runs the rogue planet condition below
        # (a rogue planet's moon has no system: DB.152); one filed neither way (`sectors` itself, a child table) marks
        # nothing here.
        if table in SECTOR_TABLES:
            _mark(conn, f"id IN (SELECT sector_id FROM `{table}` WHERE id IN ({marks}))", chunk)
        if table in SYSTEM_TABLES:
            _mark(conn, f"id IN (SELECT sector_id FROM star_systems WHERE id IN"
                        f" (SELECT star_system_id FROM `{table}` WHERE id IN ({marks})))", chunk)
        if table == "moons":
            # DB.73/DB.152: a rogue planet's moon has no system; the sector it is filed in is its rogue planet's.
            _mark(conn, f"id IN (SELECT sector_id FROM rogue_planets WHERE id IN"
                        f" (SELECT rogue_planet_id FROM moons WHERE id IN ({marks})))", chunk)
